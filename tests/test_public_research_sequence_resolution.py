"""Focused tests for BRENDA sequence resolution and the UniProt cache."""

from __future__ import annotations

import hashlib
import json
import urllib.parse
from pathlib import Path

import pytest

from biocandidate.public_research import sequence_resolution as sr
from biocandidate.public_research.identity import read_json, read_jsonl, write_jsonl


class _Response:
    def __init__(self, status: int, body: bytes, headers: dict[str, str] | None = None) -> None:
        self.status = status
        self.body = body
        self.headers = headers or {}

    def read(self, limit: int = -1) -> bytes:
        return self.body if limit < 0 else self.body[:limit]


class _Transport:
    def __init__(self, handler) -> None:
        self.handler = handler
        self.calls: list[tuple[str, float]] = []

    def __call__(self, url: str, timeout: float) -> _Response:
        self.calls.append((url, timeout))
        return self.handler(url, timeout)


def _payload(*results: dict) -> bytes:
    return json.dumps({"results": list(results)}).encode("utf-8")


def _result(accession: str, sequence: str = "ACDE", version: int = 2, **extra) -> dict:
    return {
        "primaryAccession": accession,
        "accession": accession,
        "uniProtkbId": "TEST_HUMAN",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "proteinExistence": "evidence at protein level",
        "sequence": {"value": sequence},
        "entryAudit": {"sequenceVersion": version},
        **extra,
    }


def _row(row_id: str, metadata: list[dict], **extra) -> dict:
    accessions = sorted({a for item in metadata for a in item.get("accessions", [])})
    row = {
        "row_id": row_id,
        "ec": "1.1.1.1",
        "endpoint": "turnover_number",
        "source_pointer": f"/data/1.1.1.1/turnover_number/{row_id}",
        "source_annotation_index": 0,
        "protein_ids": [item["id"] for item in metadata],
        "protein_metadata": metadata,
        "accessions": accessions,
        "sequences": sorted({s for item in metadata for s in item.get("sequences", [])}),
        "literature_keys": [],
        "provenance": {"release": "2026.1", "archive": {"sha256": "a" * 64}},
    }
    row.update(extra)
    return row


def _write_input(repo_root: Path, rows: list[dict]) -> Path:
    path = repo_root / "artifacts/public-research-20261216/brenda/research_rows.jsonl"
    write_jsonl(path, rows)
    return path


def _cache(repo_root: Path, transport=None, **kwargs) -> sr.UniProtCache:
    return sr.UniProtCache(
        repo_root / "artifacts/public-research-20261216/next/sequence-cache",
        repo_root,
        transport=transport,
        **kwargs,
    )


def test_fake_transport_https_batch_reference_role_and_count_conservation(tmp_path: Path):
    accessions = ["P12345", "Q8XYZ2", "A0A000A000"]

    def handler(url: str, timeout: float) -> _Response:
        parsed = urllib.parse.urlparse(url)
        query = urllib.parse.parse_qs(parsed.query)["query"][0]
        assert parsed.scheme == "https"
        assert parsed.netloc == "rest.uniprot.org"
        assert timeout > 0
        assert all(f'accession:"{accession}"' in query for accession in accessions)
        return _Response(200, _payload(*(_result(accession) for accession in accessions)))

    transport = _Transport(handler)
    cache = _cache(tmp_path, transport, rate_limit_per_second=1e9)
    resolved = cache.ensure(accessions)
    assert all(resolved[accession]["status"] == "resolved" for accession in accessions)
    assert resolved["P12345"]["sequence_version"] == 2
    assert resolved["P12345"]["entry_status"] == "UniProtKB reviewed (Swiss-Prot)"
    assert len(transport.calls) == 1

    rows = [
        _row("row-1", [
            {"id": "p1", "accessions": ["P12345", "Q8XYZ2"]},
            {"id": "p2", "accessions": ["A0A000A000"]},
        ]),
        _row("row-2", []),
    ]
    _write_input(tmp_path, rows)
    summary = sr.run(
        tmp_path / "artifacts/public-research-20261216",
        tmp_path,
        offline=True,
    )
    output = tmp_path / "artifacts/public-research-20261216/next/sequence_resolution.jsonl"
    records = list(read_jsonl(output))
    assert len(records) == 4
    assert {(record["protein_id"], record["accession"]) for record in records} == {
        ("p1", "P12345"), ("p1", "Q8XYZ2"), ("p2", "A0A000A000"), (None, None),
    }
    references = [record for record in records if record["sequence_role"] == sr.ROLE_REFERENCE]
    assert len(references) == 3
    assert all(record["actual_assayed_sequence"] is None for record in references)
    assert all(record["reference_sequence_used_as_exact"] is False for record in references)
    assert summary["count_conservation"]["ok"] is True
    assert summary["count_conservation"]["actual_mapping_records"] == 4
    assert summary["count_conservation"]["row_role_counts_sum"] == 2
    assert summary["coverage"]["rows_with_actual_assayed_construct"] == 0


@pytest.mark.parametrize("target", ["entry", "response"])
def test_cache_tampering_is_detected(tmp_path: Path, target: str):
    transport = _Transport(lambda url, timeout: _Response(200, _payload(_result("P12345"))))
    cache = _cache(tmp_path, transport, rate_limit_per_second=1e9)
    cache.ensure(["P12345"])
    cache_dir = tmp_path / "artifacts/public-research-20261216/next/sequence-cache"
    if target == "entry":
        path = next((cache_dir / "entries").glob("entries-*.jsonl"))
        entry = read_json(path)
        entry["sequence"] = "AAAA"
        write_jsonl(path, [entry])
    else:
        path = next((cache_dir / "responses").glob("*.json"))
        path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(sr.CacheIntegrityError, match="SHA256 mismatch"):
        _cache(tmp_path, offline=True).ensure(["P12345"])


def test_429_and_5xx_back_off_then_succeed(tmp_path: Path):
    responses = [
        _Response(429, b"rate limited", {"Retry-After": "2"}),
        _Response(500, b"server error"),
        _Response(200, _payload(_result("P12345"))),
    ]
    transport = _Transport(lambda url, timeout: responses.pop(0))
    now = [0.0]
    sleeps: list[float] = []

    def sleep(seconds: float) -> None:
        sleeps.append(seconds)
        now[0] += seconds

    cache = sr.UniProtCache(
        tmp_path / "cache",
        tmp_path,
        transport=transport,
        rate_limit_per_second=1e9,
        max_attempts=3,
        backoff_seconds=0.25,
        clock=lambda: now[0],
        sleep=sleep,
    )
    entry = cache.ensure(["P12345"])["P12345"]
    assert entry["status"] == "resolved"
    assert sleeps == [2.0, 0.5]
    assert cache.report()["network_requests"] == 3
    assert cache.report()["retry_after_events"] == 1


def test_timeout_is_retried_within_attempt_bound(tmp_path: Path):
    calls = [0]

    def handler(url: str, timeout: float) -> _Response:
        calls[0] += 1
        if calls[0] == 1:
            raise TimeoutError("fake timeout")
        return _Response(200, _payload(_result("P12345")))

    sleeps: list[float] = []
    cache = sr.UniProtCache(
        tmp_path / "cache",
        tmp_path,
        transport=_Transport(handler),
        rate_limit_per_second=1e9,
        max_attempts=2,
        sleep=sleeps.append,
    )
    assert cache.ensure(["P12345"])["P12345"]["status"] == "resolved"
    assert sleeps and sleeps[0] == 0.5
    assert all(value == 0.5 or value < 1e-6 for value in sleeps)


def test_response_byte_limit_fails_closed(tmp_path: Path):
    cache = sr.UniProtCache(
        tmp_path / "cache",
        tmp_path,
        transport=_Transport(lambda url, timeout: _Response(200, b"123456789")),
        max_response_bytes=4,
    )
    entry = cache.ensure(["P12345"])["P12345"]
    assert entry["status"] == "unresolved"
    assert entry["reason"] == "response_too_large"
    assert entry["sequence"] is None


def test_merged_deleted_ambiguous_and_missing_entries_are_distinct(tmp_path: Path):
    payload = _payload(
        _result("Q12345", secondaryAccessions=["P12345"]),
        _result("Q8XYZ2", entryType="Inactive"),
        _result("A0A000A000", uniProtkbId="FIRST"),
        _result("A0A000A000", uniProtkbId="SECOND"),
        _result("P33333", entryType="deleted"),
    )
    cache = _cache(
        tmp_path,
        _Transport(lambda url, timeout: _Response(200, payload)),
        rate_limit_per_second=1e9,
    )
    entries = cache.ensure(["P12345", "Q8XYZ2", "A0A000A000", "P11111", "P33333"])
    assert entries["P12345"]["status"] == "merged"
    assert entries["P12345"]["canonical_accession"] == "Q12345"
    assert entries["P12345"]["sequence"] == "ACDE"
    assert entries["Q8XYZ2"]["status"] == "deleted"
    assert entries["P33333"]["status"] == "deleted"
    assert entries["A0A000A000"]["status"] == "ambiguous"
    assert entries["P11111"]["status"] == "not_found_or_deleted"


def test_noncanonical_uniprot_sequence_stays_unresolved(tmp_path: Path):
    cache = _cache(
        tmp_path,
        _Transport(lambda url, timeout: _Response(
            200, _payload(_result("P12345", sequence="ACDX"))
        )),
        rate_limit_per_second=1e9,
    )
    entry = cache.ensure(["P12345"])["P12345"]
    assert entry["status"] == "noncanonical_sequence"
    assert entry["sequence"] is None
    assert entry["sequence_version"] == 2


def test_offline_legacy_fasta_is_read_without_network_or_cache_writes(tmp_path: Path):
    legacy = tmp_path / "legacy"
    legacy.mkdir()
    fasta = legacy / "uniprot-reference-batch-0.fasta"
    body = b">sp|P12345|TEST_HUMAN Test OS=Human SV=3\nACDE\n"
    fasta.write_bytes(body)
    receipt = {
        "url": "https://rest.uniprot.org/uniprotkb/stream?format=fasta",
        "retrieved_at_utc": "2026-01-01T00:00:00Z",
        "status": 200,
        "bytes": len(body),
        "sha256": hashlib.sha256(body).hexdigest(),
    }
    (legacy / "uniprot-reference-batch-0.fasta.receipt.json").write_text(
        json.dumps(receipt), encoding="utf-8"
    )
    (legacy / "reference-sequences.json").write_text(
        json.dumps({"requested_accessions": 2, "validated_reference_sequences": 1,
                    "unresolved_accessions": ["P22222"]}),
        encoding="utf-8",
    )

    def no_network(url: str, timeout: float):
        raise AssertionError("offline cache must not use transport")

    cache = sr.UniProtCache(
        tmp_path / "cache",
        tmp_path,
        transport=no_network,
        offline=True,
        legacy_dir=legacy,
    )
    entries = cache.ensure(["P12345", "P22222"])
    assert entries["P12345"]["sequence_version"] == 3
    assert entries["P12345"]["status"] == "resolved"
    assert entries["P22222"]["status"] == "not_found_or_deleted"
    assert not (tmp_path / "cache").exists()


@pytest.mark.parametrize("gate_status", ["pass", "remain"])
def test_source_backed_construct_requires_fasta_and_chain_gates(tmp_path: Path, gate_status: str):
    fasta = tmp_path / "evidence/construct_sequences.fasta"
    fasta.parent.mkdir(parents=True)
    fasta.write_text(">construct-1\nACDE\n", encoding="ascii")
    rows = [_row("row-1", [{"id": "p1", "accessions": ["P12345"]}],
                 construct_evidence=[{
                     "path": "evidence/construct_sequences.fasta",
                     "sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
                     "record_index": 0,
                     "variant": "A1G",
                 }],
                 gates={
                     "sequence_or_accession": {"status": gate_status},
                     "processed_chain_boundary": {"status": gate_status},
                 })]
    _write_input(tmp_path, rows)
    sr.run(tmp_path / "artifacts/public-research-20261216", tmp_path, offline=True)
    record = next(read_jsonl(
        tmp_path / "artifacts/public-research-20261216/next/sequence_resolution.jsonl"
    ))
    if gate_status == "pass":
        assert record["sequence_role"] == sr.ROLE_CONSTRUCT
        assert record["sequence"] == "GCDE"
        assert record["actual_assayed_sequence"] == "GCDE"
    else:
        assert record["sequence_role"] == sr.ROLE_UNRESOLVED
        assert record["actual_assayed_sequence"] is None
        assert record["unresolved_reason"] == "construct_chain_gates_not_passed"


@pytest.mark.parametrize("name", ["structure.cif", "model.pdb", "alphafold.pdb"])
def test_structure_sequences_never_become_assayed_constructs(tmp_path: Path, name: str):
    structure = tmp_path / "evidence" / name
    structure.parent.mkdir(parents=True)
    structure.write_text("ATOM\n", encoding="ascii")
    rows = [_row("row-1", [{"id": "p1", "accessions": ["P12345"]}],
                 construct_evidence=[{
                     "path": f"evidence/{name}",
                     "sha256": hashlib.sha256(structure.read_bytes()).hexdigest(),
                 }],
                 gates={
                     "sequence_or_accession": {"status": "pass"},
                     "processed_chain_boundary": {"status": "pass"},
                 })]
    _write_input(tmp_path, rows)
    sr.run(tmp_path / "artifacts/public-research-20261216", tmp_path, offline=True)
    record = next(read_jsonl(
        tmp_path / "artifacts/public-research-20261216/next/sequence_resolution.jsonl"
    ))
    assert record["sequence_role"] == sr.ROLE_UNRESOLVED
    assert record["actual_assayed_sequence"] is None
    assert record["reference_sequence_used_as_exact"] is False


def test_brenda_embedded_sequence_is_not_automatically_an_assayed_construct(tmp_path: Path):
    rows = [_row("row-1", [{"id": "p1", "accessions": [], "sequences": ["ACDE"]}])]
    _write_input(tmp_path, rows)
    summary = sr.run(tmp_path / "artifacts/public-research-20261216", tmp_path, offline=True)
    record = next(read_jsonl(
        tmp_path / "artifacts/public-research-20261216/next/sequence_resolution.jsonl"
    ))
    assert record["sequence_role"] == sr.ROLE_BRENDA
    assert record["sequence"] == "ACDE"
    assert record["actual_assayed_sequence"] is None
    assert summary["coverage"]["rows_with_actual_assayed_construct"] == 0


def test_invalid_accession_is_not_sent_to_network(tmp_path: Path):
    def no_network(url: str, timeout: float):
        raise AssertionError("invalid accession must not be queried")

    cache = _cache(tmp_path, _Transport(no_network))
    entry = cache.ensure(["not an accession"])["not an accession"]
    assert entry["status"] == "unresolved"
    assert entry["reason"] == "invalid_uniprot_accession_syntax"
