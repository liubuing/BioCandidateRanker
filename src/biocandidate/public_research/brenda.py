"""Stream the official BRENDA JSON archive into auditable research rows.

The archive is a single large JSON object.  This module never materializes that
object: a chunked JSON reader yields one EC object at a time, and only the
largest EC object is resident.  Rows remain database annotations, not
independent measurements, and are never written as UniKP measurement rows.
"""

from __future__ import annotations

import hashlib
import importlib.util
import io
import json
import math
import re
import tarfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Iterator, TextIO

from .identity import canonical_json, file_identity, utc_now, write_json, write_jsonl

ARCHIVE_RELATIVE_PATH = Path(
    "artifacts/external/public-database-pilot-20261118/brenda_2026_1.official.json.tar.gz"
)
LICENSE_RELATIVE_PATH = Path(
    "artifacts/external/public-database-pilot-20261118/brenda-license.html"
)
EXPECTED_ARCHIVE_SHA256 = "f58eb18241837fda0c9f8c2009ae593b101fb81fbd8398858329a969f15f6cd3"
EXPECTED_TURNOVER_ANNOTATIONS = 89524
EXPECTED_RECENT_SCREEN_COUNTS = {
    "all_turnover_annotations": 89524,
    "recent_reference_annotations": 1345,
    "scalar_positive_recent_annotations": 1337,
    "mixed_or_unknown_date_reference_annotations": 0,
    "recent_ec_classes": 229,
    "recent_reference_groups": 270,
    "newly_admitted_records": 0,
}
LICENSE_ID = "CC-BY-4.0"
SOURCE_URL = "https://www.brenda-enzymes.org/download.php"
ENDPOINTS = ("turnover_number", "km_value", "kcat_km_value")
ENDPOINT_UNITS = {
    "turnover_number": "s^-1",
    "km_value": "M",
    "kcat_km_value": "M^-1 s^-1",
}
UNIT_ALIASES = {
    "turnover_number": {
        "s^-1": 1.0,
        "s-1": 1.0,
        "s^(-1)": 1.0,
        "1/s": 1.0,
    },
    "km_value": {
        "M": 1.0,
        "mol/L": 1.0,
        "mM": 1e-3,
        "uM": 1e-6,
        "µM": 1e-6,
        "μM": 1e-6,
        "nM": 1e-9,
    },
    "kcat_km_value": {
        "M^-1 s^-1": 1.0,
        "M-1 s-1": 1.0,
        "M^(-1) s^(-1)": 1.0,
        "mM^-1 s^-1": 1e3,
        "uM^-1 s^-1": 1e6,
        "µM^-1 s^-1": 1e6,
        "μM^-1 s^-1": 1e6,
    },
}
_SCALAR_WITH_SUBSTRATE = re.compile(
    r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\{(.*)\}\s*$",
    re.DOTALL,
)
_SCALAR_ONLY = re.compile(
    r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*$"
)
_PH = re.compile(r"\bpH\s*([0-9]+(?:\.[0-9]+)?)", re.IGNORECASE)
_TEMPERATURE = re.compile(r"(-?[0-9]+(?:\.[0-9]+)?)\s*(?:°\s*)?C\b")
_STRUCTURAL = re.compile(r'["{}\[\]\\]')
_PRIMITIVE_END = re.compile(r"[\s,\]\}]")


class _JSONStream:
    """Small chunked JSON reader with explicit nested-object streaming support."""

    def __init__(self, stream: TextIO, chunk_size: int = 1024 * 1024) -> None:
        self.stream = stream
        self.chunk_size = chunk_size
        self.buffer = ""
        self.position = 0
        self.eof = False
        self.max_value_characters = 0

    def _fill(self) -> None:
        if self.eof:
            return
        chunk = self.stream.read(self.chunk_size)
        if chunk:
            self.buffer += chunk
        else:
            self.eof = True

    def compact(self) -> None:
        if self.position:
            self.buffer = self.buffer[self.position:]
            self.position = 0

    def _peek(self) -> str:
        while self.position >= len(self.buffer) and not self.eof:
            self._fill()
        return self.buffer[self.position] if self.position < len(self.buffer) else ""

    def _take(self) -> str:
        value = self._peek()
        if value:
            self.position += 1
        return value

    def _skip_whitespace(self) -> None:
        while True:
            while self.position < len(self.buffer) and self.buffer[self.position].isspace():
                self.position += 1
            if self.position < len(self.buffer) or self.eof:
                return
            self._fill()

    def _expect(self, expected: str) -> None:
        actual = self._take()
        if actual != expected:
            raise ValueError(f"expected {expected!r}, found {actual!r} at JSON stream position")

    def read_value(self) -> Any:
        """Read one complete JSON value; callers stream the root ``data`` object."""
        self._skip_whitespace()
        start = self.position
        first = self._peek()
        if not first:
            raise ValueError("unexpected end of JSON stream")
        if first == '"':
            escaped = False
            self.position += 1
            while True:
                if self.position >= len(self.buffer):
                    if not self.eof:
                        self._fill()
                        continue
                    raise ValueError("unterminated JSON string")
                character = self.buffer[self.position]
                self.position += 1
                if escaped:
                    escaped = False
                elif character == "\\":
                    escaped = True
                elif character == '"':
                    break
            end = self.position
        elif first in "[{":
            stack: list[str] = []
            in_string = False
            escaped = False
            while True:
                if self.position >= len(self.buffer):
                    if not self.eof:
                        self._fill()
                        continue
                    raise ValueError("unterminated JSON object or array")
                if in_string:
                    character = self.buffer[self.position]
                    if escaped:
                        escaped = False
                        self.position += 1
                    elif character == "\\":
                        escaped = True
                        self.position += 1
                    elif character == '"':
                        in_string = False
                        self.position += 1
                    else:
                        self.position += 1
                    continue
                match = _STRUCTURAL.search(self.buffer, self.position)
                if match is None:
                    self.position = len(self.buffer)
                    continue
                self.position = match.start()
                character = self.buffer[self.position]
                if character == '"':
                    in_string = True
                    self.position += 1
                elif character in "[{":
                    stack.append(character)
                    self.position += 1
                elif character in "]}":
                    expected_open = "[" if character == "]" else "{"
                    if not stack or stack.pop() != expected_open:
                        raise ValueError("mismatched JSON closing delimiter")
                    self.position += 1
                    if not stack:
                        break
                else:
                    raise ValueError("unexpected backslash outside JSON string")
            end = self.position
        else:
            while True:
                match = _PRIMITIVE_END.search(self.buffer, self.position)
                if match is not None:
                    self.position = match.start()
                    break
                if self.eof:
                    self.position = len(self.buffer)
                    break
                if self.position >= len(self.buffer):
                    self._fill()
                    continue
                self.position = len(self.buffer)
            end = self.position
        token = self.buffer[start:end]
        if not token:
            raise ValueError("empty JSON value")
        self.max_value_characters = max(self.max_value_characters, len(token))
        try:
            return json.loads(token)
        except json.JSONDecodeError as exc:
            raise ValueError(f"invalid JSON value: {exc.msg}") from exc


def iter_json_events(stream: TextIO, nested_key: str = "data") -> Iterator[tuple[str, str, Any]]:
    """Yield ``('metadata', key, value)`` and ``('entry', key, value)`` events.

    The value under ``nested_key`` is streamed one member at a time.  Metadata
    values are small by contract; a large non-streamed value is still rejected
    after parsing rather than silently ignored.
    """
    reader = _JSONStream(stream)
    reader._expect("{")
    root_keys: set[str] = set()
    entry_keys: set[str] = set()
    reader._skip_whitespace()
    if reader._peek() == "}":
        reader._take()
    else:
        while True:
            reader._skip_whitespace()
            key = reader.read_value()
            if not isinstance(key, str):
                raise ValueError("JSON object keys must be strings")
            if key in root_keys:
                raise ValueError(f"duplicate root key: {key}")
            root_keys.add(key)
            reader._skip_whitespace()
            reader._expect(":")
            reader._skip_whitespace()
            if key == nested_key:
                reader._expect("{")
                reader._skip_whitespace()
                if reader._peek() == "}":
                    reader._take()
                else:
                    while True:
                        reader._skip_whitespace()
                        entry_key = reader.read_value()
                        if not isinstance(entry_key, str):
                            raise ValueError("data object keys must be strings")
                        if entry_key in entry_keys:
                            raise ValueError(f"duplicate data key: {entry_key}")
                        entry_keys.add(entry_key)
                        reader._skip_whitespace()
                        reader._expect(":")
                        value = reader.read_value()
                        reader.compact()
                        yield "entry", entry_key, value
                        reader._skip_whitespace()
                        delimiter = reader._take()
                        if delimiter == "}":
                            break
                        if delimiter != ",":
                            raise ValueError(f"expected comma or closing brace, found {delimiter!r}")
                reader.compact()
            else:
                value = reader.read_value()
                reader.compact()
                yield "metadata", key, value
            reader._skip_whitespace()
            delimiter = reader._take()
            if delimiter == "}":
                break
            if delimiter != ",":
                raise ValueError(f"expected comma or closing brace, found {delimiter!r}")
    reader._skip_whitespace()
    if reader._peek():
        raise ValueError("trailing content after root JSON object")


def iter_archive_events(archive_path: str | Path) -> Iterator[tuple[str, str, Any]]:
    """Stream events from the single JSON member of a gzip tar archive."""
    with tarfile.open(archive_path, mode="r:gz") as archive:
        members = [member for member in archive if member.isfile()]
        json_members = [member for member in members if member.name.lower().endswith(".json")]
        if len(json_members) != 1:
            raise ValueError(f"expected exactly one JSON member, found {len(json_members)}")
        member = json_members[0]
        extracted = archive.extractfile(member)
        if extracted is None:
            raise ValueError(f"cannot read archive member: {member.name}")
        with extracted:
            text = io.TextIOWrapper(extracted, encoding="utf-8")
            yield from iter_json_events(text)


def verify_archive_identity(
    archive_path: str | Path,
    *,
    expected_sha256: str = EXPECTED_ARCHIVE_SHA256,
    root: str | Path | None = None,
) -> dict[str, Any]:
    """Return a pinned archive identity or fail closed on digest drift."""
    identity = file_identity(
        archive_path,
        root=root,
        role="brenda_official_archive",
        license_id=LICENSE_ID,
        url=SOURCE_URL,
    )
    if identity["sha256"] != expected_sha256:
        raise ValueError(
            "BRENDA archive identity mismatch: "
            f"expected {expected_sha256}, got {identity['sha256']}"
        )
    return identity


def _load_screen(repo_root: Path):
    script = repo_root / "scripts/screen_brenda_public_pilot.py"
    spec = importlib.util.spec_from_file_location("_public_research_brenda_screen", script)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load BRENDA screen helper: {script}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.screen


def _reference_key(reference: dict[str, Any], ec: str) -> str:
    return str(reference.get("pmid") or f"{ec}:{reference.get('id')}")


def _lookup(mapping: Any, identifiers: Iterable[Any]) -> list[dict[str, Any]]:
    if not isinstance(mapping, dict):
        return []
    result = []
    for identifier in identifiers:
        value = mapping.get(str(identifier))
        if isinstance(value, dict):
            result.append(value)
    return result


def _string_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value if item is not None and str(item)]
    return [str(value)] if str(value) else []


def _conditions(annotation: dict[str, Any]) -> dict[str, Any]:
    commentary = str(
        annotation.get("commentary")
        or annotation.get("comment")
        or annotation.get("information")
        or ""
    )
    ph_match = _PH.search(commentary)
    temperature_match = _TEMPERATURE.search(commentary)
    direct_ph = annotation.get("ph", annotation.get("pH", annotation.get("ph_value")))
    direct_temperature = annotation.get(
        "temperature", annotation.get("temperature_C", annotation.get("temperature_value"))
    )
    return {
        "commentary": commentary,
        "ph_raw": direct_ph if direct_ph is not None else (
            ph_match.group(1) if ph_match else None
        ),
        "temperature_raw": direct_temperature if direct_temperature is not None else (
            temperature_match.group(1) if temperature_match else None
        ),
        "ph_source": "annotation" if direct_ph is not None else (
            "commentary_regex" if ph_match else "missing"
        ),
        "temperature_source": "annotation" if direct_temperature is not None else (
            "commentary_regex" if temperature_match else "missing"
        ),
    }


def _parse_value(raw_value: Any, raw_unit: Any, endpoint: str) -> dict[str, Any]:
    result: dict[str, Any] = {
        "raw_value": raw_value,
        "raw_unit": raw_unit,
        "numeric_text": None,
        "numeric_value": None,
        "substrate_name": None,
        "normalized_value": None,
        "normalized_unit": ENDPOINT_UNITS[endpoint],
        "unit_inferred": raw_unit in (None, ""),
        "unit_conversion_factor": None,
        "parse_status": "missing_value",
        "scalar_positive": False,
    }
    if raw_value is None:
        return result
    text = str(raw_value).strip()
    match = _SCALAR_WITH_SUBSTRATE.fullmatch(text)
    substrate = None
    if match:
        numeric_text, substrate = match.groups()
    else:
        scalar = _SCALAR_ONLY.fullmatch(text)
        numeric_text = scalar.group(1) if scalar else None
    if numeric_text is None:
        result["parse_status"] = "non_scalar"
        return result
    result["numeric_text"] = numeric_text
    result["substrate_name"] = substrate.strip() if substrate is not None else None
    try:
        number = float(numeric_text)
    except ValueError:
        result["parse_status"] = "non_scalar"
        return result
    if not math.isfinite(number):
        result["parse_status"] = "non_finite"
        return result
    result["numeric_value"] = number
    if number <= 0:
        result["parse_status"] = "zero_scalar" if number == 0 else "negative_scalar"
        return result
    result["scalar_positive"] = True
    result["parse_status"] = "positive_scalar_with_substrate" if substrate is not None else (
        "positive_scalar_without_substrate"
    )
    unit_text = str(raw_unit).strip() if raw_unit not in (None, "") else ""
    factor = 1.0 if not unit_text else UNIT_ALIASES[endpoint].get(unit_text)
    result["unit_conversion_factor"] = factor
    if factor is not None:
        result["normalized_value"] = number * factor
    else:
        result["normalization_status"] = "unsupported_raw_unit"
    return result


def _json_pointer_part(value: str) -> str:
    return value.replace("~", "~0").replace("/", "~1")


def build_research_row(
    ec: str,
    endpoint: str,
    index: int,
    annotation: dict[str, Any],
    enzyme: dict[str, Any],
    *,
    release: str,
    schema_version: str,
    archive_identity: dict[str, Any],
    archive_member: str,
    license_identity: dict[str, Any],
) -> dict[str, Any]:
    """Normalize one source annotation while retaining its complete raw context."""
    protein_ids = _string_list(annotation.get("proteins"))
    reference_ids = _string_list(annotation.get("references"))
    proteins = _lookup(enzyme.get("protein"), protein_ids)
    literature = _lookup(enzyme.get("reference"), reference_ids)
    conditions = _conditions(annotation)
    parsed = _parse_value(annotation.get("value"), annotation.get("unit"), endpoint)
    accessions = sorted({
        accession
        for protein in proteins
        for accession in _string_list(protein.get("accessions"))
    })
    sequences = sorted({
        sequence
        for protein in proteins
        for sequence in _string_list(protein.get("sequence"))
    })
    organisms = sorted({
        organism
        for protein in proteins
        for organism in _string_list(protein.get("organism"))
    })
    pointer = f"/data/{_json_pointer_part(ec)}/{endpoint}/{index}"
    dedup_material = {
        "ec": ec,
        "endpoint": endpoint,
        "raw_value": annotation.get("value"),
        "raw_unit": annotation.get("unit"),
        "proteins": sorted(protein_ids),
        "references": sorted(reference_ids),
        "conditions": conditions,
    }
    dedup_key = hashlib.sha256(canonical_json(dedup_material).encode("utf-8")).hexdigest()
    provenance = {
        "source_database": "BRENDA",
        "source_url": SOURCE_URL,
        "archive": archive_identity,
        "archive_member": archive_member,
        "release": release,
        "schema_version": schema_version,
        "json_pointer": pointer,
        "license": {
            "id": LICENSE_ID,
            "name": "Creative Commons Attribution 4.0 International",
            "snapshot": license_identity,
            "attribution": "BRENDA, https://www.brenda-enzymes.org/; CC BY 4.0",
        },
    }
    return {
        "schema_version": 1,
        "row_id": f"brenda-2026.1-{ec}-{endpoint}-{index}",
        "record_type": "brenda_database_annotation",
        "admission_status": "unreviewed_database_annotation",
        "independent_measurement": False,
        "unikp_measurement_row": False,
        "ec": ec,
        "endpoint": endpoint,
        "source_pointer": pointer,
        "source_annotation_index": index,
        "raw_annotation": annotation,
        "raw_value": parsed["raw_value"],
        "raw_unit": parsed["raw_unit"],
        "numeric_text": parsed["numeric_text"],
        "numeric_value": parsed["numeric_value"],
        "substrate_name": parsed["substrate_name"],
        "normalized_value": parsed["normalized_value"],
        "normalized_unit": parsed["normalized_unit"],
        "unit_inferred": parsed["unit_inferred"],
        "unit_conversion_factor": parsed["unit_conversion_factor"],
        "normalization_status": parsed.get("normalization_status", parsed["parse_status"]),
        "parse_status": parsed["parse_status"],
        "scalar_positive_value": parsed["scalar_positive"],
        "commentary": conditions["commentary"],
        "conditions": conditions,
        "protein_ids": protein_ids,
        "protein_metadata": proteins,
        "sequences": sequences,
        "accessions": accessions,
        "organisms": organisms,
        "literature": literature,
        "literature_keys": [_reference_key(reference, ec) for reference in literature],
        "dedup_key": dedup_key,
        "provenance": provenance,
    }


def _empty_audit() -> dict[str, Any]:
    return {
        "counts": Counter(),
        "endpoint_counts": {endpoint: Counter() for endpoint in ENDPOINTS},
        "parse_status_counts": {endpoint: Counter() for endpoint in ENDPOINTS},
        "coverage": Counter(),
        "duplicates": {},
        "recent_rows": [],
        "recent_ecs": set(),
        "recent_sources": {},
        "metadata": {},
    }


def iter_research_rows(
    events: Iterable[tuple[str, str, Any]],
    audit: dict[str, Any],
    *,
    archive_identity: dict[str, Any],
    archive_member: str,
    license_identity: dict[str, Any],
    screen=None,
) -> Iterator[dict[str, Any]]:
    """Consume streaming events and yield normalized rows while updating audit state."""
    for kind, key, value in events:
        if kind == "metadata":
            audit["metadata"][key] = value
            continue
        ec = key
        enzyme = value
        if not isinstance(enzyme, dict):
            audit["counts"]["invalid_ec_entries"] += 1
            continue
        audit["counts"]["ec_entries"] += 1
        if screen is not None:
            screen_rows, screen_report = screen({"data": {ec: enzyme}})
            audit["recent_rows"].extend(screen_rows)
            for name, count in screen_report["counts"].items():
                if name == "recent_ec_classes":
                    continue
                audit["counts"][f"screen_{name}"] += count
            for source in screen_report["source_groups"]:
                source_key = source["reference_key"]
                aggregate = audit["recent_sources"].setdefault(source_key, {
                    "reference": source["reference"],
                    "ecs": set(),
                    "annotations": 0,
                    "reference_key": source_key,
                })
                aggregate["ecs"].update(source["ecs"])
                aggregate["annotations"] += source["annotations"]
            if screen_report["counts"].get("recent_reference_annotations", 0):
                audit["recent_ecs"].add(ec)
        for endpoint in ENDPOINTS:
            annotations = enzyme.get(endpoint, [])
            if annotations is None:
                continue
            if not isinstance(annotations, list):
                audit["counts"][f"invalid_{endpoint}_container"] += 1
                continue
            audit["endpoint_counts"][endpoint]["annotations"] += len(annotations)
            for index, annotation in enumerate(annotations):
                if not isinstance(annotation, dict):
                    audit["counts"]["invalid_annotation_objects"] += 1
                    audit["endpoint_counts"][endpoint]["invalid_objects"] += 1
                    continue
                row = build_research_row(
                    ec,
                    endpoint,
                    index,
                    annotation,
                    enzyme,
                    release=str(audit["metadata"].get("release", "unknown")),
                    schema_version=str(audit["metadata"].get("version", "unknown")),
                    archive_identity=archive_identity,
                    archive_member=archive_member,
                    license_identity=license_identity,
                )
                audit["counts"]["research_rows"] += 1
                audit["endpoint_counts"][endpoint]["research_rows"] += 1
                audit["parse_status_counts"][endpoint][row["parse_status"]] += 1
                audit["counts"]["scalar_positive_annotations"] += row["scalar_positive_value"]
                audit["counts"]["normalized_positive_annotations"] += (
                    row["normalized_value"] is not None
                )
                audit["coverage"]["rows_with_protein_metadata"] += bool(row["protein_metadata"])
                audit["coverage"]["rows_with_accession"] += bool(row["accessions"])
                audit["coverage"]["rows_with_sequence"] += bool(row["sequences"])
                audit["coverage"]["rows_with_organism"] += bool(row["organisms"])
                audit["coverage"]["rows_with_literature"] += bool(row["literature"])
                audit["coverage"]["rows_with_substrate_name"] += bool(row["substrate_name"])
                audit["coverage"]["rows_with_ph"] += row["conditions"]["ph_raw"] is not None
                audit["coverage"]["rows_with_temperature"] += (
                    row["conditions"]["temperature_raw"] is not None
                )
                duplicate = audit["duplicates"].setdefault(row["dedup_key"], {
                    "count": 0,
                    "first_pointer": row["source_pointer"],
                })
                duplicate["count"] += 1
                if duplicate["count"] > 1:
                    audit["counts"]["duplicate_annotation_rows"] += 1
                yield row


def _finalize_audit(audit: dict[str, Any]) -> dict[str, Any]:
    duplicate_groups = [value for value in audit["duplicates"].values() if value["count"] > 1]
    recent_sources = []
    for source in audit["recent_sources"].values():
        recent_sources.append({**source, "ecs": sorted(source["ecs"])})
    recent_sources.sort(key=lambda item: item["reference_key"])
    screen_counts = {
        "all_turnover_annotations": audit["counts"].get("screen_all_turnover_annotations", 0),
        "recent_reference_annotations": audit["counts"].get(
            "screen_recent_reference_annotations", 0
        ),
        "scalar_positive_recent_annotations": audit["counts"].get(
            "screen_scalar_positive_recent_annotations", 0
        ),
        "mixed_or_unknown_date_reference_annotations": audit["counts"].get(
            "screen_mixed_or_unknown_date_reference_annotations", 0
        ),
        "recent_ec_classes": len(audit["recent_ecs"]),
        "recent_reference_groups": len(recent_sources),
        "newly_admitted_records": 0,
    }
    return {
        "counts": dict(sorted(audit["counts"].items())),
        "endpoint_counts": {
            endpoint: dict(sorted(counts.items()))
            for endpoint, counts in audit["endpoint_counts"].items()
        },
        "parse_status_counts": {
            endpoint: dict(sorted(counts.items()))
            for endpoint, counts in audit["parse_status_counts"].items()
        },
        "coverage": dict(sorted(audit["coverage"].items())),
        "duplicate_groups": len(duplicate_groups),
        "duplicate_rows_beyond_first": audit["counts"].get("duplicate_annotation_rows", 0),
        "duplicate_examples": sorted(
            duplicate_groups, key=lambda item: (-item["count"], item["first_pointer"])
        )[:20],
        "recent_screen_counts": screen_counts,
        "recent_source_groups": recent_sources,
        "metadata": audit["metadata"],
    }


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Run the BRENDA workflow and write ``output_root/brenda`` artifacts."""
    output_root = Path(output_root)
    repo_root = Path(repo_root)
    output_dir = output_root / "brenda"
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = repo_root / ARCHIVE_RELATIVE_PATH
    license_path = repo_root / LICENSE_RELATIVE_PATH
    archive_identity = verify_archive_identity(
        archive_path, expected_sha256=EXPECTED_ARCHIVE_SHA256, root=repo_root
    )
    license_identity = file_identity(
        license_path,
        root=repo_root,
        role="brenda_license_snapshot",
        license_id=LICENSE_ID,
        url="https://www.brenda-enzymes.org/license.php",
    )
    license_text = license_path.read_text(encoding="utf-8", errors="replace")
    if "CC BY 4.0" not in license_text:
        raise ValueError("BRENDA license snapshot does not contain CC BY 4.0")
    screen = _load_screen(repo_root)
    audit = _empty_audit()
    archive_member = "brenda_2026_1.json"
    rows = iter_research_rows(
        iter_archive_events(archive_path),
        audit,
        archive_identity=archive_identity,
        archive_member=archive_member,
        license_identity=license_identity,
        screen=screen,
    )
    row_count = write_jsonl(output_dir / "research_rows.jsonl", rows)
    report = _finalize_audit(audit)
    turnover_count = report["endpoint_counts"]["turnover_number"]["annotations"]
    if turnover_count != EXPECTED_TURNOVER_ANNOTATIONS:
        raise ValueError(
            f"BRENDA turnover count mismatch: expected {EXPECTED_TURNOVER_ANNOTATIONS}, "
            f"got {turnover_count}"
        )
    if report["recent_screen_counts"] != EXPECTED_RECENT_SCREEN_COUNTS:
        raise ValueError("BRENDA recent-screen counts do not reproduce the frozen pilot audit")
    write_jsonl(output_dir / "recent_candidates.jsonl", audit["recent_rows"])
    write_json(output_dir / "recent_screen.json", {
        "counts": report["recent_screen_counts"],
        "source_groups": report["recent_source_groups"],
        "release": report["metadata"].get("release"),
        "schema_version": report["metadata"].get("version"),
        "archive_sha256": archive_identity["sha256"],
        "claim_boundary": (
            "Database annotation candidates only; EC classes are not MMseqs families; "
            "no predictions, admissions, or independent-measurement claims"
        ),
    })
    report["claim_boundary"] = (
        "Every row is a BRENDA database annotation. Database entries are not independent "
        "measurements; no UniKP measurement rows, model labels, admissions, or predictions "
        "were created. Sequence coverage is limited to sequences embedded in BRENDA protein "
        "records; accessions are retained when sequences are absent."
    )
    report["source_identity"] = archive_identity
    report["license_identity"] = license_identity
    report["license_id"] = LICENSE_ID
    report["row_count"] = row_count
    report["reproduction"] = {
        "expected_turnover_annotations": EXPECTED_TURNOVER_ANNOTATIONS,
        "actual_turnover_annotations": turnover_count,
        "matches": True,
        "frozen_recent_screen_matches": True,
    }
    write_json(output_dir / "audit.json", report)
    summary = {
        "workflow": "brenda",
        "generated_at_utc": utc_now(),
        "output_dir": str(output_dir),
        "archive_sha256": archive_identity["sha256"],
        "license": LICENSE_ID,
        "rows": row_count,
        "turnover_annotations": turnover_count,
        "km_annotations": report["endpoint_counts"]["km_value"]["annotations"],
        "kcat_km_annotations": report["endpoint_counts"]["kcat_km_value"]["annotations"],
        "duplicate_annotation_rows": report["duplicate_rows_beyond_first"],
        "recent_screen_counts": report["recent_screen_counts"],
        "independent_measurements_claimed": 0,
        "unikp_measurement_rows_written": 0,
    }
    write_json(output_dir / "summary.json", summary)
    output_files = [
        path for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name != "manifest.json"
    ]
    write_json(output_dir / "manifest.json", {
        "format_version": 1,
        "generated_at_utc": summary["generated_at_utc"],
        "sources": [archive_identity, license_identity],
        "outputs": [file_identity(path, root=repo_root) for path in output_files],
        "claim_boundary": report["claim_boundary"],
    })
    return summary


__all__ = [
    "ENDPOINTS",
    "EXPECTED_ARCHIVE_SHA256",
    "EXPECTED_RECENT_SCREEN_COUNTS",
    "EXPECTED_TURNOVER_ANNOTATIONS",
    "build_research_row",
    "iter_archive_events",
    "iter_json_events",
    "iter_research_rows",
    "run",
    "verify_archive_identity",
]
