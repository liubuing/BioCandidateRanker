"""Resolve BRENDA protein/accession mappings without inventing assayed constructs.

BRENDA rows remain database annotations.  UniProt, PDB, and AlphaFold sequences
are reference material only.  An exact assayed sequence is emitted only when a
bound construct FASTA matches its receipt and both chain gates pass.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, Protocol

from biocandidate.data.variants import apply_substitutions

from .evidence import EvidenceVerifier, binding_role, read_fasta_sequences
from .identity import (
    canonical_json,
    file_identity,
    read_json,
    read_jsonl,
    utc_now,
    write_json,
    write_jsonl,
)

SCHEMA_VERSION = "public-sequence-resolution/1"
ROLE_BRENDA = "brenda_embedded"
ROLE_REFERENCE = "uniprot_reference_or_representative"
ROLE_CONSTRUCT = "source_backed_assayed_construct"
ROLE_UNRESOLVED = "unresolved"
SEQUENCE_ROLES = (ROLE_BRENDA, ROLE_REFERENCE, ROLE_CONSTRUCT, ROLE_UNRESOLVED)

_UNIPROT_ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
_CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_RETRYABLE_STATUSES = {
    "not_found_or_deleted",
    "unresolved",
    "transport_error",
    "invalid_response",
    "response_too_large",
}
_TERMINAL_STATUSES = {"resolved", "merged", "deleted", "ambiguous", "noncanonical_sequence"}
_DEFAULT_LEGACY_DIR = Path("artifacts/external/public-database-pilot-20261118")


class CacheIntegrityError(ValueError):
    """A cached response, receipt, or entry failed its SHA256 contract."""


class _BudgetExceeded(RuntimeError):
    pass


class _BatchFailure(RuntimeError):
    def __init__(self, reason: str, attempts: list[dict[str, Any]]) -> None:
        super().__init__(reason)
        self.reason = reason
        self.attempts = attempts


class _TransportResponse(Protocol):
    status: int
    headers: Mapping[str, str]

    def read(self, limit: int = -1) -> bytes:
        ...


class Transport(Protocol):
    def __call__(self, url: str, timeout: float) -> _TransportResponse:
        ...


def _urllib_transport(url: str, timeout: float) -> _TransportResponse:
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "BioCandidateRanker-public-research/1",
        },
    )
    return urllib.request.urlopen(request, timeout=timeout)


def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _string_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [_text(item) for item in value if _text(item)]
    text = _text(value)
    return [text] if text else []


def _sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _entry_hash(entry: dict[str, Any]) -> str:
    body = {key: value for key, value in entry.items() if key != "cache_sha256"}
    return hashlib.sha256(canonical_json(body).encode("utf-8")).hexdigest()


def _with_entry_hash(entry: dict[str, Any]) -> dict[str, Any]:
    entry = dict(entry)
    entry.pop("cache_sha256", None)
    entry["cache_sha256"] = _entry_hash(entry)
    return entry


def _atomic_write_bytes(path: Path, body: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("wb") as handle:
        handle.write(body)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def _repo_path(repo_root: Path, shown: str) -> Path:
    path = Path(shown)
    return path if path.is_absolute() else repo_root / path


def _header_value(headers: Mapping[str, str], name: str) -> str | None:
    lowered = name.lower()
    for key, value in headers.items():
        if key.lower() == lowered:
            return _text(value) or None
    return None


def _retry_after(value: str | None, now: float) -> float | None:
    if not value:
        return None
    try:
        return max(0.0, float(value))
    except ValueError:
        try:
            target = parsedate_to_datetime(value).timestamp()
        except (TypeError, ValueError, OverflowError):
            return None
        return max(0.0, target - now)


class UniProtCache:
    """Batch UniProt JSON cache with bounded HTTPS requests and SHA256 receipts."""

    def __init__(
        self,
        cache_dir: str | Path,
        repo_root: str | Path,
        *,
        transport: Transport | None = None,
        offline: bool = False,
        batch_size: int = 50,
        rate_limit_per_second: float = 1.0,
        timeout: float = 30.0,
        max_response_bytes: int = 8 * 1024 * 1024,
        max_attempts: int = 4,
        backoff_seconds: float = 0.5,
        max_retry_after: float = 60.0,
        max_batches: int | None = None,
        max_seconds: float | None = None,
        clock: Any = time.monotonic,
        sleep: Any = time.sleep,
        legacy_dir: str | Path | None = None,
        now: Any = utc_now,
    ) -> None:
        if batch_size <= 0 or max_attempts <= 0 or max_response_bytes <= 0:
            raise ValueError("cache limits must be positive")
        if rate_limit_per_second <= 0:
            raise ValueError("rate_limit_per_second must be positive")
        self.cache_dir = Path(cache_dir)
        self.repo_root = Path(repo_root).resolve()
        self.transport = transport or _urllib_transport
        self.offline = offline
        self.batch_size = batch_size
        self.rate_limit_per_second = rate_limit_per_second
        self.timeout = timeout
        self.max_response_bytes = max_response_bytes
        self.max_attempts = max_attempts
        self.backoff_seconds = backoff_seconds
        self.max_retry_after = max_retry_after
        self.max_batches = max_batches
        self.max_seconds = max_seconds
        self.clock = clock
        self.sleep = sleep
        self.legacy_dir = (
            Path(legacy_dir) if legacy_dir is not None else self.repo_root / _DEFAULT_LEGACY_DIR
        )
        self.now = now
        self.endpoint = "https://rest.uniprot.org/uniprotkb/search"
        self._entries: dict[str, dict[str, Any]] | None = None
        self._last_request_at: float | None = None
        self._deadline: float | None = None
        self._budget_exhausted = False
        self._counts: Counter[str] = Counter()
        self.errors: list[dict[str, Any]] = []

    def _resolve_path(self, shown: str) -> Path:
        return _repo_path(self.repo_root, shown)

    def _identity(self, path: Path) -> dict[str, Any]:
        return file_identity(path, root=self.repo_root)

    def _verify_entry(self, entry: dict[str, Any], source: Path) -> None:
        recorded_hash = entry.get("cache_sha256")
        if not recorded_hash or recorded_hash != _entry_hash(entry):
            raise CacheIntegrityError(f"cache entry SHA256 mismatch: {source}")
        sequence = entry.get("sequence")
        if sequence is not None and _sequence_hash(sequence) != entry.get("sequence_sha256"):
            raise CacheIntegrityError(f"cached sequence SHA256 mismatch: {entry.get('accession')}")
        receipt_shown = _text(entry.get("receipt_path"))
        if not receipt_shown:
            raise CacheIntegrityError(f"cache entry has no receipt: {source}")
        receipt_path = self._resolve_path(receipt_shown)
        try:
            receipt_identity = self._identity(receipt_path)
        except OSError as exc:
            raise CacheIntegrityError(f"cache receipt missing: {receipt_shown}") from exc
        if receipt_identity["sha256"] != entry.get("receipt_sha256"):
            raise CacheIntegrityError(f"cache receipt SHA256 mismatch: {receipt_shown}")
        receipt = read_json(receipt_path)
        response_shown = _text(entry.get("response_path"))
        if response_shown:
            response_path = self._resolve_path(response_shown)
            try:
                response_identity = self._identity(response_path)
            except OSError as exc:
                raise CacheIntegrityError(f"cache response missing: {response_shown}") from exc
            response = receipt.get("response") or receipt
            if (
                response_identity["sha256"] != entry.get("response_sha256")
                or response_identity["size_bytes"] != entry.get("response_size_bytes")
                or response_identity["sha256"] != response.get("sha256")
                or response_identity["size_bytes"] != response.get(
                    "bytes", response.get("size_bytes")
                )
            ):
                raise CacheIntegrityError(f"cache response SHA256 mismatch: {response_shown}")

    def _load_entries(self) -> dict[str, dict[str, Any]]:
        if self._entries is not None:
            return self._entries
        entries: dict[str, dict[str, Any]] = {}
        self._import_legacy(entries)
        entry_files = sorted(
            (self.cache_dir / "entries").glob("entries-*.jsonl"),
            key=lambda path: (path.stat().st_mtime_ns, path.name),
        )
        for path in entry_files:
            for entry in read_jsonl(path):
                self._verify_entry(entry, path)
                accession = _text(entry.get("accession"))
                if not accession:
                    raise CacheIntegrityError(f"cache entry has no accession: {path}")
                entries[accession] = self._refresh_entry_from_response(entry)
        self._entries = entries
        return entries

    def _refresh_entry_from_response(self, entry: dict[str, Any]) -> dict[str, Any]:
        """Upgrade older cache metadata in memory without writing during offline runs."""
        if entry.get("source") != "uniprot_rest" or not entry.get("response_path"):
            return entry
        response_path = self._resolve_path(entry["response_path"])
        if response_path.suffix.lower() != ".json":
            return entry
        try:
            payload = json.loads(response_path.read_text(encoding="utf-8"))
            fresh = self._parse_results(
                payload, [entry["accession"]], _text(entry.get("url"))
            )[entry["accession"]]
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError):
            return entry
        refreshed = dict(entry)
        for key in (
            "status", "reason", "canonical_accession", "sequence", "sequence_sha256",
            "sequence_length", "sequence_version", "entry_status", "entry_name",
            "protein_existence",
        ):
            refreshed[key] = fresh.get(key)
        return _with_entry_hash(refreshed)

    def _import_legacy(self, entries: dict[str, dict[str, Any]]) -> None:
        summary_path = self.legacy_dir / "reference-sequences.json"
        if not summary_path.is_file():
            return
        summary = read_json(summary_path)
        requested = set(_string_list(summary.get("validated_accessions")))
        requested.update(_string_list(summary.get("unresolved_accessions")))
        fasta_files = sorted(self.legacy_dir.glob("uniprot-reference-batch-*.fasta"))
        seen: set[str] = set()
        for fasta_path in fasta_files:
            receipt_path = fasta_path.with_name(fasta_path.name + ".receipt.json")
            if not receipt_path.is_file():
                raise CacheIntegrityError(f"legacy receipt missing: {receipt_path}")
            receipt = read_json(receipt_path)
            fasta_identity = self._identity(fasta_path)
            receipt_identity = self._identity(receipt_path)
            if fasta_identity["sha256"] != receipt.get("sha256"):
                raise CacheIntegrityError(f"legacy FASTA SHA256 mismatch: {fasta_path.name}")
            for record in read_fasta_sequences(fasta_path):
                match = re.match(r"^(?:sp|tr|iso)\|([^|]+)\|", record["header"])
                accession = match.group(1) if match else record["header"].split()[0]
                if accession in seen:
                    continue
                seen.add(accession)
                sequence = record["sequence"]
                valid = bool(sequence) and set(sequence) <= _CANONICAL_AMINO_ACIDS
                version_match = re.search(r"\bSV=(\d+)\b", record["header"])
                entry = {
                    "schema_version": 1,
                    "accession": accession,
                    "status": "resolved" if valid else "unresolved",
                    "reason": None if valid else "legacy_noncanonical_sequence",
                    "canonical_accession": accession if valid else None,
                    "sequence": sequence if valid else None,
                    "sequence_sha256": record["sha256"] if valid else None,
                    "sequence_length": len(sequence) if valid else None,
                    "sequence_version": int(version_match.group(1)) if version_match else None,
                    "entry_status": "unknown_legacy_fasta",
                    "entry_name": None,
                    "protein_existence": None,
                    "source": "uniprot_legacy_fasta",
                    "url": receipt.get("url"),
                    "retrieved_at_utc": receipt.get("retrieved_at_utc"),
                    "response_path": fasta_identity["path"],
                    "response_sha256": fasta_identity["sha256"],
                    "response_size_bytes": fasta_identity["size_bytes"],
                    "receipt_path": receipt_identity["path"],
                    "receipt_sha256": receipt_identity["sha256"],
                }
                entries[accession] = _with_entry_hash(entry)
                if requested:
                    requested.add(accession)
        summary_identity = self._identity(summary_path)
        for accession in sorted(requested - seen):
            entries[accession] = _with_entry_hash({
                "schema_version": 1,
                "accession": accession,
                "status": "not_found_or_deleted",
                "reason": "legacy_pilot_unresolved",
                "canonical_accession": None,
                "sequence": None,
                "sequence_sha256": None,
                "sequence_length": None,
                "sequence_version": None,
                "entry_status": "unknown_legacy_summary",
                "entry_name": None,
                "protein_existence": None,
                "source": "uniprot_legacy_summary",
                "url": None,
                "retrieved_at_utc": None,
                "response_path": None,
                "response_sha256": None,
                "response_size_bytes": None,
                "receipt_path": summary_identity["path"],
                "receipt_sha256": summary_identity["sha256"],
            })
        self._counts["legacy_accessions_available"] = len(entries)

    @property
    def entries(self) -> dict[str, dict[str, Any]]:
        return self._load_entries()

    def _check_budget(self) -> None:
        if self._deadline is not None and self.clock() >= self._deadline:
            self._budget_exhausted = True
            raise _BudgetExceeded("UniProt network time budget exhausted")

    def _sleep_bounded(self, seconds: float) -> None:
        if seconds <= 0:
            return
        if self._deadline is not None and self.clock() + seconds >= self._deadline:
            self._budget_exhausted = True
            raise _BudgetExceeded("UniProt retry would exceed network time budget")
        self.sleep(seconds)

    def _wait_rate_limit(self) -> None:
        self._check_budget()
        if self._last_request_at is not None:
            delay = 1.0 / self.rate_limit_per_second - (self.clock() - self._last_request_at)
            self._sleep_bounded(delay)
        self._last_request_at = self.clock()

    def _request(self, url: str) -> tuple[bytes, list[dict[str, Any]]]:
        attempts: list[dict[str, Any]] = []
        for attempt in range(1, self.max_attempts + 1):
            self._wait_rate_limit()
            timeout = self.timeout
            if self._deadline is not None:
                remaining = self._deadline - self.clock()
                if remaining <= 0:
                    self._budget_exhausted = True
                    raise _BudgetExceeded("UniProt network time budget exhausted")
                timeout = min(timeout, remaining)
            started = self.now()
            self._counts["network_requests"] += 1
            try:
                response = self.transport(url, timeout)
                status = int(response.status)
                body = response.read(self.max_response_bytes + 1)
                headers = response.headers
            except urllib.error.HTTPError as exc:
                response = exc
                status = int(exc.code)
                try:
                    body = exc.read(self.max_response_bytes + 1)
                except OSError:
                    body = b""
                headers = exc.headers
            except (TimeoutError, urllib.error.URLError, OSError) as exc:
                attempts.append({
                    "attempt": attempt,
                    "started_at_utc": started,
                    "error": f"{type(exc).__name__}: {exc}",
                })
                if attempt == self.max_attempts:
                    raise _BatchFailure("transport_error", attempts) from exc
                self._sleep_bounded(self.backoff_seconds * (2 ** (attempt - 1)))
                continue
            if len(body) > self.max_response_bytes:
                reason = "response_too_large"
                attempts.append({
                    "attempt": attempt,
                    "started_at_utc": started,
                    "status": status,
                    "observed_bytes": len(body),
                    "error": reason,
                })
                raise _BatchFailure(reason, attempts)
            attempts.append({
                "attempt": attempt,
                "started_at_utc": started,
                "status": status,
                "bytes": len(body),
                "sha256": hashlib.sha256(body).hexdigest(),
            })
            if status == 200:
                return body, attempts
            retryable = status == 429 or 500 <= status < 600
            if not retryable or attempt == self.max_attempts:
                raise _BatchFailure(f"http_{status}", attempts)
            delay = _retry_after(_header_value(headers, "Retry-After"), self.clock())
            if delay is None:
                delay = self.backoff_seconds * (2 ** (attempt - 1))
            delay = min(delay, self.max_retry_after)
            if status == 429:
                self._counts["retry_after_events"] += 1
            self._sleep_bounded(delay)
        raise _BatchFailure("transport_error", attempts)

    def _query_url(self, accessions: list[str]) -> str:
        query = " OR ".join(f'accession:"{accession}"' for accession in accessions)
        return self.endpoint + "?" + urllib.parse.urlencode({
            "query": query,
            "format": "json",
            "size": str(len(accessions)),
        })

    def _write_receipt(self, key: str, payload: dict[str, Any]) -> dict[str, Any]:
        path = self.cache_dir / "receipts" / f"{key}.json"
        write_json(path, payload)
        return self._identity(path)

    def _base_entry(self, accession: str, url: str) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "accession": accession,
            "status": "unresolved",
            "reason": None,
            "canonical_accession": None,
            "sequence": None,
            "sequence_sha256": None,
            "sequence_length": None,
            "sequence_version": None,
            "entry_status": None,
            "entry_name": None,
            "protein_existence": None,
            "source": "uniprot_rest",
            "url": url,
            "retrieved_at_utc": self.now(),
            "response_path": None,
            "response_sha256": None,
            "response_size_bytes": None,
            "receipt_path": None,
            "receipt_sha256": None,
        }

    def _parse_results(
        self, payload: Any, batch: list[str], url: str
    ) -> dict[str, dict[str, Any]]:
        if not isinstance(payload, dict) or not isinstance(payload.get("results"), list):
            raise ValueError("UniProt response has no results list")
        matched: dict[str, list[dict[str, Any]]] = {accession: [] for accession in batch}
        for result in payload["results"]:
            if not isinstance(result, dict):
                continue
            accessions = {
                _text(result.get(key)) for key in ("primaryAccession", "accession")
            }
            secondary = result.get("secondaryAccessions")
            if isinstance(secondary, list):
                accessions.update(_text(item) for item in secondary)
            for accession in batch:
                if accession in accessions:
                    matched[accession].append(result)
        parsed: dict[str, dict[str, Any]] = {}
        for accession in batch:
            entry = self._base_entry(accession, url)
            candidates = matched[accession]
            if not candidates:
                entry["status"] = "not_found_or_deleted"
                entry["reason"] = "no_uniprot_entry_returned"
                parsed[accession] = entry
                continue
            if len(candidates) > 1:
                entry["status"] = "ambiguous"
                entry["reason"] = "multiple_uniprot_entries_returned"
                entry["candidate_accessions"] = sorted({
                    _text(item.get("primaryAccession") or item.get("accession"))
                    for item in candidates
                })
                parsed[accession] = entry
                continue
            result = candidates[0]
            primary = _text(result.get("primaryAccession") or result.get("accession"))
            entry_type = _text(result.get("entryType") or result.get("entryStatus"))
            if not entry_type:
                entry_type = "reviewed" if result.get("reviewed") is True else "unreviewed"
            entry["canonical_accession"] = primary or None
            entry["entry_status"] = entry_type or "unknown"
            entry["entry_name"] = _text(result.get("uniProtkbId") or result.get("id")) or None
            entry["protein_existence"] = _text(result.get("proteinExistence")) or None
            if "deleted" in entry_type.lower() or "inactive" in entry_type.lower():
                entry["status"] = "deleted"
                entry["reason"] = "uniprot_entry_inactive_or_deleted"
                parsed[accession] = entry
                continue
            sequence_info = result.get("sequence")
            sequence = _text(sequence_info.get("value")) if isinstance(sequence_info, dict) else ""
            sequence = "".join(sequence.split()).upper()
            version = sequence_info.get("version") if isinstance(sequence_info, dict) else None
            if not isinstance(version, int):
                version = (result.get("entryAudit") or {}).get("sequenceVersion")
            entry["sequence_version"] = int(version) if isinstance(version, int) else None
            if not sequence or not set(sequence) <= _CANONICAL_AMINO_ACIDS:
                entry["status"] = "noncanonical_sequence"
                entry["reason"] = "missing_or_noncanonical_uniprot_sequence"
                parsed[accession] = entry
                continue
            merged = bool(primary and primary != accession)
            entry.update({
                "status": "merged" if merged else "resolved",
                "reason": f"merged_into:{primary}" if merged else None,
                "sequence": sequence,
                "sequence_sha256": _sequence_hash(sequence),
                "sequence_length": len(sequence),
                "sequence_version": int(version) if isinstance(version, int) else None,
            })
            parsed[accession] = entry
        return parsed

    def _persist_batch(
        self,
        key: str,
        batch: list[str],
        url: str,
        entries: list[dict[str, Any]],
        receipt: dict[str, Any],
    ) -> None:
        receipt_identity = self._write_receipt(key, receipt)
        for entry in entries:
            entry["receipt_path"] = receipt_identity["path"]
            entry["receipt_sha256"] = receipt_identity["sha256"]
        write_jsonl(
            self.cache_dir / "entries" / f"entries-{key}.jsonl",
            [_with_entry_hash(entry) for entry in entries],
        )
        for entry in entries:
            self._entries[entry["accession"]] = _with_entry_hash(entry)

    def _fetch_batch(self, batch: list[str], url: str, key: str) -> None:
        receipt: dict[str, Any] = {
            "schema_version": 1,
            "requested_accessions": batch,
            "url": url,
            "retrieved_at_utc": self.now(),
            "attempts": [],
            "response": None,
            "error": None,
        }
        try:
            body, attempts = self._request(url)
        except _BatchFailure as exc:
            receipt["attempts"] = exc.attempts
            receipt["error"] = exc.reason
            entries = []
            for accession in batch:
                entry = self._base_entry(accession, url)
                entry["reason"] = exc.reason
                if exc.reason in _RETRYABLE_STATUSES:
                    entry["status"] = "unresolved"
                entries.append(entry)
            self._persist_batch(key, batch, url, entries, receipt)
            self.errors.append({"url": url, "error": exc.reason})
            self._counts["network_batches_failed"] += 1
            return
        receipt["attempts"] = attempts
        response_path = self.cache_dir / "responses" / f"{key}.json"
        _atomic_write_bytes(response_path, body)
        response_identity = self._identity(response_path)
        receipt["response"] = response_identity
        try:
            payload = json.loads(body.decode("utf-8"))
            parsed = self._parse_results(payload, batch, url)
        except (UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
            receipt["error"] = "invalid_response"
            parsed = {}
            for accession in batch:
                entry = self._base_entry(accession, url)
                entry["reason"] = "invalid_response"
                parsed[accession] = entry
            self.errors.append({"url": url, "error": f"invalid_response: {exc}"})
        entries = []
        for accession in batch:
            entry = parsed[accession]
            entry["response_path"] = response_identity["path"]
            entry["response_sha256"] = response_identity["sha256"]
            entry["response_size_bytes"] = response_identity["size_bytes"]
            entries.append(entry)
        self._persist_batch(key, batch, url, entries, receipt)
        self._counts["network_batches_succeeded"] += 1

    def ensure(self, accessions: Iterable[str]) -> dict[str, dict[str, Any]]:
        """Return one cache/synthetic entry per accession, fetching only gaps."""
        entries = self._load_entries()
        requested = sorted({_text(accession) for accession in accessions if _text(accession)})
        invalid = [accession for accession in requested if not _UNIPROT_ACCESSION.fullmatch(accession)]
        pending = [
            accession for accession in requested
            if accession not in invalid
            and (accession not in entries or entries[accession].get("status") in _RETRYABLE_STATUSES)
        ]
        if self.offline:
            self._counts["offline_cache_hits"] = sum(
                accession in entries for accession in requested
            )
        else:
            self._deadline = (
                None if self.max_seconds is None else self.clock() + self.max_seconds
            )
            for start in range(0, len(pending), self.batch_size):
                if self.max_batches is not None and self._counts["network_batches"] >= self.max_batches:
                    self._budget_exhausted = True
                    break
                batch = pending[start:start + self.batch_size]
                url = self._query_url(batch)
                key = hashlib.sha256(url.encode("utf-8")).hexdigest()
                self._counts["network_batches"] += 1
                try:
                    self._fetch_batch(batch, url, key)
                except _BudgetExceeded:
                    self._budget_exhausted = True
                    break
        result: dict[str, dict[str, Any]] = {}
        for accession in requested:
            if accession in entries:
                result[accession] = entries[accession]
            elif accession in invalid:
                result[accession] = {
                    "accession": accession,
                    "status": "unresolved",
                    "reason": "invalid_uniprot_accession_syntax",
                    "sequence": None,
                    "sequence_sha256": None,
                    "sequence_version": None,
                    "entry_status": None,
                    "canonical_accession": None,
                }
            else:
                result[accession] = {
                    "accession": accession,
                    "status": "cache_miss" if self.offline else "not_attempted_budget",
                    "reason": "offline_cache_miss" if self.offline else "network_budget_not_attempted",
                    "sequence": None,
                    "sequence_sha256": None,
                    "sequence_version": None,
                    "entry_status": None,
                    "canonical_accession": None,
                }
        return result

    def report(self) -> dict[str, Any]:
        entries = self.entries
        statuses = Counter(entry.get("status") for entry in entries.values())
        return {
            "directory": str(self.cache_dir),
            "offline": self.offline,
            "entries": len(entries),
            "entry_status_counts": dict(sorted(statuses.items())),
            "legacy_accessions_available": self._counts["legacy_accessions_available"],
            "offline_cache_hits": self._counts["offline_cache_hits"],
            "network_batches": self._counts["network_batches"],
            "network_batches_succeeded": self._counts["network_batches_succeeded"],
            "network_batches_failed": self._counts["network_batches_failed"],
            "network_requests": self._counts["network_requests"],
            "persisted_batch_receipts": len(list((self.cache_dir / "receipts").glob("*.json"))),
            "persisted_responses": len(list((self.cache_dir / "responses").glob("*.json"))),
            "retry_after_events": self._counts["retry_after_events"],
            "budget_exhausted": self._budget_exhausted,
            "errors": self.errors,
            "resumable": True,
        }


class _ConstructEvidence:
    """Resolve only bound construct FASTA records with both chain gates passing."""

    def __init__(self, repo_root: Path) -> None:
        self.repo_root = repo_root
        self.verifier = EvidenceVerifier(repo_root)
        self.cache: dict[str, Any] = {}

    def _record(self, evidence: dict[str, Any]) -> dict[str, Any]:
        shown = _text(evidence.get("path"))
        expected_sha = _text(evidence.get("sha256"))
        if not shown or not expected_sha:
            raise ValueError("construct evidence requires path and sha256")
        role = binding_role(shown)
        if role != "construct_sequence_fasta":
            raise ValueError(f"evidence role is not construct proof: {role}")
        identity = self.verifier.identity(shown, expected_sha256=expected_sha, role=role)
        selector = _text(evidence.get("header"))
        index = evidence.get("record_index")
        variant = _text(evidence.get("variant") or evidence.get("mutations"))
        key = canonical_json([identity["sha256"], selector, index, variant])
        if key in self.cache:
            return self.cache[key]
        records = read_fasta_sequences(self.repo_root / shown)
        if selector:
            records = [record for record in records if record["header"] == selector]
        elif isinstance(index, int) and not isinstance(index, bool):
            records = [records[index]] if 0 <= index < len(records) else []
        elif len(records) != 1:
            raise ValueError("construct FASTA record selector is ambiguous")
        if len(records) != 1:
            raise ValueError("construct FASTA record not found")
        sequence = records[0]["sequence"]
        if variant:
            sequence = apply_substitutions(sequence, variant)
        resolved = {
            "sequence": sequence,
            "sequence_sha256": _sequence_hash(sequence),
            "sequence_length": len(sequence),
            "variant": variant or None,
            "fasta_header": records[0]["header"],
            "evidence_identity": identity,
        }
        self.cache[key] = resolved
        return resolved

    def resolve_row(self, row: dict[str, Any]) -> tuple[dict[str, dict[str, Any]], list[str]]:
        gates = row.get("gates") or {}
        chain_pass = all(
            (gates.get(name) or {}).get("status") == "pass"
            for name in ("sequence_or_accession", "processed_chain_boundary")
        )
        metadata = row.get("protein_metadata") or []
        protein_keys = {
            _protein_key(row, item) for item in metadata if isinstance(item, dict)
        }
        resolved: dict[str, dict[str, Any]] = {}
        reasons: list[str] = []
        raw = row.get("construct_evidence") or []
        evidence_items = raw if isinstance(raw, list) else [raw]
        for evidence in evidence_items:
            if not isinstance(evidence, dict):
                reasons.append("invalid_construct_evidence")
                continue
            evidence_gates = evidence.get("gates") or gates
            evidence_chain_pass = all(
                (evidence_gates.get(name) or {}).get("status") == "pass"
                for name in ("sequence_or_accession", "processed_chain_boundary")
            )
            selected: set[str] = set()
            protein_id = _text(evidence.get("protein_id"))
            accession = _text(evidence.get("accession"))
            accessions = set(_string_list(evidence.get("accessions")))
            for item in metadata:
                if not isinstance(item, dict):
                    continue
                item_accessions = set(_string_list(item.get("accessions")))
                if protein_id and _text(item.get("id")) != protein_id:
                    continue
                if accession and accession not in item_accessions:
                    continue
                if accessions and not accessions.intersection(item_accessions):
                    continue
                selected.add(_protein_key(row, item))
            if not protein_id and not accession and not accessions and len(protein_keys) == 1:
                selected = protein_keys
            if not selected:
                reasons.append("construct_evidence_protein_mismatch_or_ambiguous")
                continue
            try:
                record = self._record(evidence)
            except (OSError, ValueError) as exc:
                reasons.append(f"construct_evidence_invalid:{exc}")
                continue
            if not evidence_chain_pass:
                reasons.append("construct_chain_gates_not_passed")
                continue
            for protein_key in selected:
                previous = resolved.get(protein_key)
                if previous and previous["sequence_sha256"] != record["sequence_sha256"]:
                    reasons.append("multiple_conflicting_construct_sequences")
                    resolved.pop(protein_key, None)
                    continue
                resolved[protein_key] = record
        if not chain_pass and not evidence_items:
            return resolved, reasons
        return resolved, sorted(set(reasons))


def _protein_key(row: dict[str, Any], metadata: dict[str, Any]) -> str:
    return f"{_text(row.get('ec'))}:{_text(metadata.get('id'))}"


def _row_relations(row: dict[str, Any]) -> list[dict[str, Any]]:
    metadata = row.get("protein_metadata") or []
    relations: list[dict[str, Any]] = []
    seen: set[tuple[str | None, str | None]] = set()

    def add(protein_id: str | None, protein_key: str | None, accession: str | None,
            item: dict[str, Any]) -> None:
        key = (protein_key, accession)
        if key in seen:
            return
        seen.add(key)
        relations.append({
            "protein_id": protein_id,
            "protein_key": protein_key,
            "accession": accession,
            "metadata": item,
        })

    if isinstance(metadata, list) and metadata:
        for item in metadata:
            if not isinstance(item, dict):
                continue
            accessions = sorted(set(_string_list(item.get("accessions"))))
            for accession in accessions or [None]:
                add(_text(item.get("id")) or None, _protein_key(row, item), accession, item)
        return relations
    for accession in sorted(set(_string_list(row.get("accessions")))) or [None]:
        add(None, None, accession, {})
    return relations


def _embedded_sequences(metadata: dict[str, Any]) -> tuple[list[str], list[str]]:
    raw = metadata.get("sequences")
    if raw is None:
        raw = metadata.get("sequence")
    sequences: list[str] = []
    reasons: list[str] = []
    for value in _string_list(raw):
        sequence = "".join(value.split()).upper()
        if not sequence or not set(sequence) <= _CANONICAL_AMINO_ACIDS:
            reasons.append("noncanonical_brenda_embedded_sequence")
        elif sequence not in sequences:
            sequences.append(sequence)
    return sequences, reasons


def _brenda_source(row: dict[str, Any]) -> dict[str, Any]:
    provenance = row.get("provenance") or {}
    return {
        "database": "BRENDA",
        "release": provenance.get("release"),
        "source_pointer": row.get("source_pointer"),
        "ec": row.get("ec"),
        "endpoint": row.get("endpoint"),
        "source_annotation_index": row.get("source_annotation_index"),
        "archive_sha256": (provenance.get("archive") or {}).get("sha256"),
        "literature_keys": row.get("literature_keys") or [],
    }


def _mapping_record(
    row: dict[str, Any],
    relation: dict[str, Any],
    cache_entry: dict[str, Any] | None,
    construct: dict[str, Any] | None,
    construct_reasons: list[str],
) -> dict[str, Any]:
    accession = relation["accession"]
    embedded, embedded_reasons = _embedded_sequences(relation.get("metadata") or {})
    sequence: str | None = None
    role = ROLE_UNRESOLVED
    status = "unresolved"
    reason: str | None = None
    source: dict[str, Any] = {}
    version = None
    entry_status = None
    canonical = None
    if construct is not None:
        role = ROLE_CONSTRUCT
        status = "resolved_source_backed_construct"
        sequence = construct["sequence"]
        source = {
            "kind": "bound_construct_fasta",
            "variant": construct["variant"],
            "fasta_header": construct["fasta_header"],
            "evidence_identity": construct["evidence_identity"],
        }
    elif len(embedded) == 1:
        role = ROLE_BRENDA
        status = "resolved_brenda_embedded"
        sequence = embedded[0]
        source = {"kind": "brenda_protein_metadata"}
    elif len(embedded) > 1:
        role = ROLE_BRENDA
        status = "ambiguous_brenda_embedded_sequences"
        reason = "multiple_brenda_embedded_sequences"
        source = {"kind": "brenda_protein_metadata"}
    elif cache_entry and cache_entry.get("status") in {"resolved", "merged"}:
        role = ROLE_REFERENCE
        status = "resolved_reference" if cache_entry["status"] == "resolved" else "resolved_merged_reference"
        sequence = cache_entry.get("sequence")
        version = cache_entry.get("sequence_version")
        entry_status = cache_entry.get("entry_status")
        canonical = cache_entry.get("canonical_accession")
        source = {
            "kind": "uniprot_reference",
            "receipt_path": cache_entry.get("receipt_path"),
            "receipt_sha256": cache_entry.get("receipt_sha256"),
            "response_sha256": cache_entry.get("response_sha256"),
            "retrieved_at_utc": cache_entry.get("retrieved_at_utc"),
            "url": cache_entry.get("url"),
        }
    elif accession is None:
        reason = "no_accession"
        if relation["protein_id"] is None:
            reason = "no_protein_metadata_or_accession"
    else:
        reason = _text(cache_entry.get("reason")) if cache_entry else "cache_miss"
        status = _text(cache_entry.get("status")) if cache_entry else "cache_miss"
        source = {"kind": "uniprot_cache", "entry_status": (cache_entry or {}).get("entry_status")}
    if role == ROLE_UNRESOLVED and construct_reasons:
        reason = ";".join(construct_reasons)
    if role == ROLE_UNRESOLVED and embedded_reasons:
        reason = ";".join(embedded_reasons)
    mapping_id_body = [row.get("row_id"), relation.get("protein_key"), accession]
    return {
        "schema_version": SCHEMA_VERSION,
        "mapping_id": "seqmap-" + hashlib.sha256(
            canonical_json(mapping_id_body).encode("utf-8")
        ).hexdigest()[:20],
        "row_id": row.get("row_id"),
        "protein_id": relation.get("protein_id"),
        "protein_key": relation.get("protein_key"),
        "ec": row.get("ec"),
        "accession": accession,
        "brenda_source": _brenda_source(row),
        "sequence_role": role,
        "resolution_status": status,
        "unresolved_reason": reason,
        "sequence": sequence,
        "sequence_sha256": _sequence_hash(sequence) if sequence else None,
        "sequence_length": len(sequence) if sequence else None,
        "sequence_version": version,
        "entry_status": entry_status,
        "canonical_accession": canonical,
        "sequence_source": source,
        "embedded_sequence_candidates": [
            {"sequence": item, "sequence_sha256": _sequence_hash(item), "sequence_length": len(item)}
            for item in embedded
        ],
        "actual_assayed_sequence": sequence if role == ROLE_CONSTRUCT else None,
        "reference_sequence_used_as_exact": False,
    }


def _profile_input(path: Path) -> dict[str, Any]:
    accessions: Counter[str] = Counter()
    protein_keys: set[str] = set()
    pairs: set[tuple[str, str]] = set()
    row_ids: set[str] = set()
    counts: Counter[str] = Counter()
    for row in read_jsonl(path):
        counts["input_rows"] += 1
        row_id = _text(row.get("row_id"))
        if not row_id:
            raise ValueError("BRENDA research row has no row_id")
        if row_id in row_ids:
            raise ValueError(f"duplicate BRENDA row_id: {row_id}")
        row_ids.add(row_id)
        relations = _row_relations(row)
        counts["expected_mapping_records"] += len(relations)
        counts["rows_with_accession"] += bool(row.get("accessions"))
        counts["rows_with_embedded_sequence"] += bool(row.get("sequences"))
        counts["rows_with_protein_metadata"] += bool(row.get("protein_metadata"))
        counts["rows_with_multiple_proteins"] += len(row.get("protein_metadata") or []) > 1
        counts["rows_with_multiple_accessions"] += len(row.get("accessions") or []) > 1
        for relation in relations:
            accession = relation["accession"]
            if accession:
                accessions[accession] += 1
            if relation["protein_key"]:
                protein_keys.add(relation["protein_key"])
            if relation["protein_key"] and accession:
                pairs.add((relation["protein_key"], accession))
    return {
        "counts": counts,
        "accessions": accessions,
        "protein_keys": protein_keys,
        "pairs": pairs,
        "row_ids": row_ids,
    }


def _iter_records(
    path: Path,
    repo_root: Path,
    resolved: dict[str, dict[str, Any]],
    stats: dict[str, Any],
) -> Iterator[dict[str, Any]]:
    resolver = _ConstructEvidence(repo_root)
    seen_rows: set[str] = set()
    for row in read_jsonl(path):
        row_id = _text(row.get("row_id"))
        if row_id in seen_rows:
            raise ValueError(f"duplicate BRENDA row_id in output pass: {row_id}")
        seen_rows.add(row_id)
        relations = _row_relations(row)
        constructs, construct_reasons = resolver.resolve_row(row)
        row_roles: set[str] = set()
        seen_relations: set[tuple[str | None, str | None]] = set()
        for relation in relations:
            relation_key = (relation.get("protein_key"), relation.get("accession"))
            if relation_key in seen_relations:
                continue
            seen_relations.add(relation_key)
            accession = relation.get("accession")
            cache_entry = resolved.get(accession) if accession else None
            construct = constructs.get(relation.get("protein_key"))
            record = _mapping_record(row, relation, cache_entry, construct, construct_reasons)
            role = record["sequence_role"]
            stats["role_counts"][role] += 1
            stats["mapping_records"] += 1
            row_roles.add(role)
            if accession:
                if cache_entry:
                    stats["accession_status_counts"][cache_entry.get("status") or "unknown"] += 1
                else:
                    stats["accession_status_counts"]["not_requested"] += 1
                if role == ROLE_REFERENCE:
                    stats["accessions_with_reference"].add(accession)
                if record["sequence"]:
                    stats["accessions_with_any_sequence"].add(accession)
                else:
                    stats["unresolved_accessions"].add(accession)
                if relation.get("protein_key"):
                    if role == ROLE_REFERENCE:
                        stats["pairs_with_reference"].add((relation["protein_key"], accession))
                    if record["sequence"]:
                        stats["pairs_with_any_sequence"].add((relation["protein_key"], accession))
            protein_key = relation.get("protein_key")
            if protein_key:
                if record["sequence"]:
                    stats["proteins_with_any_sequence"].add(protein_key)
                if role == ROLE_REFERENCE:
                    stats["proteins_with_reference"].add(protein_key)
                if role == ROLE_CONSTRUCT:
                    stats["proteins_with_actual"].add(protein_key)
            if role == ROLE_UNRESOLVED:
                stats["unresolved_reason_counts"][record["unresolved_reason"] or "unknown"] += 1
            yield record
        if ROLE_CONSTRUCT in row_roles:
            row_role = ROLE_CONSTRUCT
        elif ROLE_BRENDA in row_roles:
            row_role = ROLE_BRENDA
        elif ROLE_REFERENCE in row_roles:
            row_role = ROLE_REFERENCE
        else:
            row_role = ROLE_UNRESOLVED
        stats["row_role_counts"][row_role] += 1
        if row_role != ROLE_UNRESOLVED:
            stats["rows_with_any_sequence"] += 1
        if row_role == ROLE_REFERENCE:
            stats["rows_with_reference"] += 1
        if row_role == ROLE_BRENDA:
            stats["rows_with_embedded"] += 1
        if row_role == ROLE_CONSTRUCT:
            stats["rows_with_actual"] += 1


def _empty_stats() -> dict[str, Any]:
    return {
        "role_counts": Counter(),
        "row_role_counts": Counter(),
        "accession_status_counts": Counter(),
        "unresolved_reason_counts": Counter(),
        "accessions_with_reference": set(),
        "accessions_with_any_sequence": set(),
        "unresolved_accessions": set(),
        "pairs_with_reference": set(),
        "pairs_with_any_sequence": set(),
        "proteins_with_any_sequence": set(),
        "proteins_with_reference": set(),
        "proteins_with_actual": set(),
        "mapping_records": 0,
        "rows_with_any_sequence": 0,
        "rows_with_reference": 0,
        "rows_with_embedded": 0,
        "rows_with_actual": 0,
    }


def _counter_dict(counter: Counter[str]) -> dict[str, int]:
    return dict(sorted(counter.items(), key=lambda item: str(item[0])))


def _build_summary(
    *,
    input_identity: dict[str, Any],
    output_identity: dict[str, Any],
    profile: dict[str, Any],
    stats: dict[str, Any],
    cache: UniProtCache,
    offline: bool,
    prior_offline: dict[str, Any] | None,
) -> dict[str, Any]:
    counts = profile["counts"]
    input_rows = counts["input_rows"]
    mapping_records = stats["mapping_records"]
    role_counts = {role: stats["role_counts"].get(role, 0) for role in SEQUENCE_ROLES}
    unique_accessions = set(profile["accessions"])
    resolved_reference = len(stats["accessions_with_reference"])
    unresolved_accessions = sorted(stats["unresolved_accessions"])
    accession_status_counts = _counter_dict(stats["accession_status_counts"])
    conservation = {
        "input_rows": input_rows,
        "distinct_output_row_ids": len(profile["row_ids"]),
        "expected_mapping_records": counts["expected_mapping_records"],
        "actual_mapping_records": mapping_records,
        "unique_input_accessions": len(unique_accessions),
        "unique_accessions_with_any_sequence_plus_unresolved": (
            len(stats["accessions_with_any_sequence"]) + len(unresolved_accessions)
        ),
        "sequence_role_counts_sum": sum(role_counts.values()),
        "row_role_counts_sum": sum(stats["row_role_counts"].values()),
        "ok": (
            len(profile["row_ids"]) == input_rows
            and counts["expected_mapping_records"] == mapping_records
            and sum(role_counts.values()) == mapping_records
            and sum(stats["row_role_counts"].values()) == input_rows
            and len(stats["accessions_with_any_sequence"]) + len(unresolved_accessions)
            == len(unique_accessions)
        ),
    }
    summary = {
        "schema_version": SCHEMA_VERSION,
        "workflow": "sequence_resolution",
        "generated_at_utc": utc_now(),
        "offline": offline,
        "input": input_identity,
        "outputs": {"sequence_resolution": output_identity},
        "counts": {
            "input_rows": input_rows,
            "output_mapping_records": mapping_records,
            "unique_accessions": len(unique_accessions),
            "unique_protein_keys": len(profile["protein_keys"]),
            "unique_protein_accession_pairs": len(profile["pairs"]),
            "rows_with_accession": counts["rows_with_accession"],
            "rows_with_embedded_sequence": counts["rows_with_embedded_sequence"],
            "rows_with_protein_metadata": counts["rows_with_protein_metadata"],
            "rows_with_multiple_proteins": counts["rows_with_multiple_proteins"],
            "rows_with_multiple_accessions": counts["rows_with_multiple_accessions"],
        },
        "sequence_roles": {
            "mapping_records": role_counts,
            "rows": {
                role: stats["row_role_counts"].get(role, 0) for role in SEQUENCE_ROLES
            },
        },
        "coverage": {
            "rows_with_any_sequence": stats["rows_with_any_sequence"],
            "rows_with_uniprot_reference": stats["rows_with_reference"],
            "rows_with_brenda_embedded": stats["rows_with_embedded"],
            "rows_with_actual_assayed_construct": stats["rows_with_actual"],
            "rows_unresolved": input_rows - stats["rows_with_any_sequence"],
            "unique_accessions_with_reference_sequence": resolved_reference,
            "unique_accessions_with_any_sequence": len(stats["accessions_with_any_sequence"]),
            "unique_accessions_unresolved": len(unresolved_accessions),
            "protein_keys_with_any_sequence": len(stats["proteins_with_any_sequence"]),
            "protein_keys_with_reference_sequence": len(stats["proteins_with_reference"]),
            "protein_keys_with_actual_assayed_construct": len(stats["proteins_with_actual"]),
            "protein_keys_without_sequence": len(profile["protein_keys"]) - len(
                stats["proteins_with_any_sequence"]
            ),
            "protein_accession_pairs_with_reference_sequence": len(
                stats["pairs_with_reference"]
            ),
            "protein_accession_pairs_with_any_sequence": len(
                stats["pairs_with_any_sequence"]
            ),
            "protein_accession_pairs_without_sequence": len(profile["pairs"]) - len(
                stats["pairs_with_any_sequence"]
            ),
        },
        "unresolved": {
            "mapping_records": role_counts[ROLE_UNRESOLVED],
            "reason_counts": _counter_dict(stats["unresolved_reason_counts"]),
            "accession_status_counts": accession_status_counts,
            "unique_accessions": unresolved_accessions,
        },
        "cache": cache.report(),
        "count_conservation": conservation,
        "policy": {
            "sequence_roles": list(SEQUENCE_ROLES),
            "reference_sequence_used_as_exact": False,
            "uniprot_pdb_alphafold_promoted_to_actual_assayed_construct": 0,
            "actual_assayed_construct_rule": (
                "Bound construct_sequences.fasta with matching SHA256 and passing "
                "sequence_or_accession plus processed_chain_boundary gates only"
            ),
            "new_measurements_or_admissions": 0,
            "claim_boundary": (
                "BRENDA rows remain database annotations. UniProt/PDB/AlphaFold references "
                "do not establish the actual assayed construct."
            ),
        },
    }
    if prior_offline is not None:
        summary["prior_offline_baseline"] = prior_offline
    return summary


def run(output_root: Path, repo_root: Path, *, offline: bool = False) -> dict[str, Any]:
    """Write ``output_root/next`` sequence mappings, summary, and resumable cache."""
    output_root = Path(output_root)
    repo_root = Path(repo_root).resolve()
    output_dir = output_root / "next"
    output_dir.mkdir(parents=True, exist_ok=True)
    input_path = repo_root / "artifacts/public-research-20261216/brenda/research_rows.jsonl"
    input_identity = file_identity(input_path, root=repo_root, role="brenda_research_rows")
    profile = _profile_input(input_path)
    summary_path = output_dir / "sequence_summary.json"
    prior_offline = None
    if not offline and summary_path.is_file():
        prior = read_json(summary_path)
        if prior.get("offline") is True:
            prior_offline = {
                "generated_at_utc": prior.get("generated_at_utc"),
                "coverage": prior.get("coverage"),
                "cache": prior.get("cache"),
            }
        elif isinstance(prior.get("prior_offline_baseline"), dict):
            prior_offline = prior["prior_offline_baseline"]
    cache = UniProtCache(
        output_dir / "sequence-cache",
        repo_root,
        offline=offline,
        max_batches=None if offline else int(os.environ.get("BIOCANDIDATE_UNIPROT_MAX_BATCHES", "24")),
        max_seconds=None if offline else float(os.environ.get("BIOCANDIDATE_UNIPROT_MAX_SECONDS", "120")),
    )
    resolved = cache.ensure(profile["accessions"])
    stats = _empty_stats()
    output_path = output_dir / "sequence_resolution.jsonl"
    write_jsonl(
        output_path,
        _iter_records(input_path, repo_root, resolved, stats),
    )
    output_identity = file_identity(output_path, root=repo_root, role="sequence_resolution_sidecar")
    final_input_identity = file_identity(input_path, root=repo_root, role="brenda_research_rows")
    if (
        final_input_identity["sha256"] != input_identity["sha256"]
        or final_input_identity["size_bytes"] != input_identity["size_bytes"]
    ):
        raise ValueError("BRENDA research_rows.jsonl changed during sequence resolution")
    if len(resolved) != len(profile["accessions"]):
        raise ValueError("UniProt cache result does not cover every input accession")
    summary = _build_summary(
        input_identity=input_identity,
        output_identity=output_identity,
        profile=profile,
        stats=stats,
        cache=cache,
        offline=offline,
        prior_offline=prior_offline,
    )
    write_json(summary_path, summary)
    if not summary["count_conservation"]["ok"]:
        raise ValueError("sequence resolution count conservation failed")
    return summary


__all__ = [
    "ROLE_BRENDA",
    "ROLE_CONSTRUCT",
    "ROLE_REFERENCE",
    "ROLE_UNRESOLVED",
    "SCHEMA_VERSION",
    "SEQUENCE_ROLES",
    "CacheIntegrityError",
    "UniProtCache",
    "run",
]
