import hashlib
import io
import json
import tarfile
from pathlib import Path

import pytest

from biocandidate.public_research import brenda
from biocandidate.public_research.identity import file_identity, read_json, read_jsonl


ROOT = Path(__file__).resolve().parents[1]


def _events(enzyme):
    return iter([
        ("metadata", "release", "test-release"),
        ("metadata", "version", "2.0.0"),
        ("entry", "1.1.1.1", enzyme),
    ])


def _scan(enzyme):
    audit = brenda._empty_audit()
    rows = list(brenda.iter_research_rows(
        _events(enzyme),
        audit,
        archive_identity={"path": "archive.tar.gz", "sha256": "a" * 64, "size_bytes": 1},
        archive_member="brenda.json",
        license_identity={"path": "license.html", "sha256": "b" * 64, "size_bytes": 1},
    ))
    return rows, brenda._finalize_audit(audit)


def _enzyme():
    return {
        "protein": {
            "1": {
                "id": "1",
                "organism": "Synthetic organism",
                "accessions": ["P00001"],
                "sequence": "ACDEFG",
            }
        },
        "reference": {"1": {"id": "1", "pmid": 123456, "year": 2024, "title": "Paper"}},
        "turnover_number": [
            {
                "proteins": ["1"],
                "references": ["1"],
                "value": "1.5 {ethanol}",
                "comment": "pH 7.0, 25°C",
            },
            {
                "proteins": ["1"],
                "references": ["1"],
                "value": "1.5 {ethanol}",
                "comment": "pH 7.0, 25°C",
            },
            {"proteins": ["1"], "references": ["1"], "value": "2-4 {range}"},
            {"proteins": ["1"], "references": ["1"], "value": "0 {zero}"},
        ],
        "km_value": [
            {"proteins": ["1"], "references": ["1"], "value": "0.5 {glucose}", "unit": "mM"}
        ],
        "kcat_km_value": [
            {"proteins": ["1"], "references": ["1"], "value": "not-a-number {x}"}
        ],
    }


def test_streaming_parser_handles_metadata_after_data_and_braces_in_strings():
    payload = (
        '{"data":{"ec-1":{"text":"a } brace and \\"quote\\"",'
        '"nested":[1,{"x":2}]},"ec-2":{}},"release":"2026.1","version":"2"}'
    )
    events = list(brenda.iter_json_events(io.StringIO(payload)))
    assert [event[:2] for event in events] == [
        ("entry", "ec-1"),
        ("entry", "ec-2"),
        ("metadata", "release"),
        ("metadata", "version"),
    ]
    assert events[0][2]["text"] == 'a } brace and "quote"'
    assert events[0][2]["nested"] == [1, {"x": 2}]


def test_archive_identity_accepts_matching_digest_and_rejects_drift(tmp_path):
    archive = tmp_path / "synthetic.tar.gz"
    payload = b'{"release":"x","version":"2","data":{}}'
    with tarfile.open(archive, "w:gz") as handle:
        member = tarfile.TarInfo("brenda_2026_1.json")
        member.size = len(payload)
        handle.addfile(member, io.BytesIO(payload))
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    identity = brenda.verify_archive_identity(archive, expected_sha256=digest)
    assert identity["sha256"] == digest
    with pytest.raises(ValueError, match="identity mismatch"):
        brenda.verify_archive_identity(archive, expected_sha256="0" * 64)


def test_real_archive_identity_is_pinned():
    archive = ROOT / brenda.ARCHIVE_RELATIVE_PATH
    if not archive.is_file():
        pytest.skip("official BRENDA archive is not present")
    identity = brenda.verify_archive_identity(archive)
    assert identity["sha256"] == brenda.EXPECTED_ARCHIVE_SHA256


def test_counts_units_duplicates_and_provenance():
    rows, report = _scan(_enzyme())
    assert len(rows) == 6
    assert report["endpoint_counts"]["turnover_number"]["annotations"] == 4
    assert report["endpoint_counts"]["km_value"]["annotations"] == 1
    assert report["endpoint_counts"]["kcat_km_value"]["annotations"] == 1
    assert report["counts"]["research_rows"] == 6
    assert report["counts"]["duplicate_annotation_rows"] == 1
    assert report["duplicate_groups"] == 1
    assert rows[0]["dedup_key"] == rows[1]["dedup_key"]
    assert rows[0]["source_pointer"] == "/data/1.1.1.1/turnover_number/0"
    assert rows[0]["normalized_value"] == 1.5
    assert rows[0]["normalized_unit"] == "s^-1"
    assert rows[0]["unit_inferred"] is True
    assert rows[0]["conditions"]["ph_raw"] == "7.0"
    assert rows[0]["conditions"]["temperature_raw"] == "25"
    assert rows[0]["sequences"] == ["ACDEFG"]
    assert rows[0]["accessions"] == ["P00001"]
    assert rows[0]["organisms"] == ["Synthetic organism"]
    assert rows[0]["literature"][0]["pmid"] == 123456
    assert rows[0]["provenance"]["license"]["id"] == "CC-BY-4.0"
    assert rows[0]["independent_measurement"] is False
    assert rows[0]["unikp_measurement_row"] is False
    assert rows[2]["parse_status"] == "non_scalar"
    assert rows[3]["parse_status"] == "zero_scalar"
    assert rows[4]["raw_unit"] == "mM"
    assert rows[4]["normalized_value"] == pytest.approx(0.0005)
    assert rows[4]["unit_conversion_factor"] == pytest.approx(0.001)
    assert rows[5]["parse_status"] == "non_scalar"


def test_unknown_raw_unit_is_preserved_without_silent_conversion():
    enzyme = _enzyme()
    enzyme["km_value"][0]["unit"] = "furlong"
    rows, _ = _scan(enzyme)
    assert rows[4]["raw_unit"] == "furlong"
    assert rows[4]["normalized_value"] is None
    assert rows[4]["normalization_status"] == "unsupported_raw_unit"


def test_frozen_pilot_count_and_recent_screen_are_reproduced():
    rows, report = _scan(_enzyme())
    assert len(rows) == 6
    frozen = read_json(ROOT / "artifacts/external/public-database-pilot-20261118/brenda-screen.json")
    assert frozen["counts"]["all_turnover_annotations"] == brenda.EXPECTED_TURNOVER_ANNOTATIONS
    assert brenda.EXPECTED_RECENT_SCREEN_COUNTS["recent_reference_annotations"] == 1345
    assert report["recent_screen_counts"]["newly_admitted_records"] == 0


def test_run_interface_writes_only_database_annotations(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    archive = repo / brenda.ARCHIVE_RELATIVE_PATH
    archive.parent.mkdir(parents=True)
    payload = json.dumps({
        "release": "test",
        "version": "2",
        "data": {"1.1.1.1": _enzyme()},
    }).encode("utf-8")
    with tarfile.open(archive, "w:gz") as handle:
        member = tarfile.TarInfo("brenda_2026_1.json")
        member.size = len(payload)
        handle.addfile(member, io.BytesIO(payload))
    license_path = repo / brenda.LICENSE_RELATIVE_PATH
    license_path.write_text("CC BY 4.0", encoding="utf-8")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()

    def screen(data):
        count = sum(len(enzyme.get("turnover_number", [])) for enzyme in data["data"].values())
        return [], {"counts": {"all_turnover_annotations": count}, "source_groups": []}

    monkeypatch.setattr(brenda, "EXPECTED_ARCHIVE_SHA256", digest)
    monkeypatch.setattr(brenda, "EXPECTED_TURNOVER_ANNOTATIONS", 4)
    monkeypatch.setattr(brenda, "EXPECTED_RECENT_SCREEN_COUNTS", {
        "all_turnover_annotations": 4,
        "recent_reference_annotations": 0,
        "scalar_positive_recent_annotations": 0,
        "mixed_or_unknown_date_reference_annotations": 0,
        "recent_ec_classes": 0,
        "recent_reference_groups": 0,
        "newly_admitted_records": 0,
    })
    monkeypatch.setattr(brenda, "_load_screen", lambda _root: screen)
    summary = brenda.run(tmp_path / "output", repo)
    assert summary["rows"] == 6
    assert summary["turnover_annotations"] == 4
    assert summary["unikp_measurement_rows_written"] == 0
    output = tmp_path / "output" / "brenda"
    assert read_json(output / "summary.json")["archive_sha256"] == digest
    assert all(row["unikp_measurement_row"] is False for row in read_jsonl(output / "research_rows.jsonl"))
    identities = read_json(output / "manifest.json")["outputs"]
    assert any(item["path"].endswith("research_rows.jsonl") for item in identities)
    assert file_identity(output / "research_rows.jsonl")["size_bytes"] > 0
