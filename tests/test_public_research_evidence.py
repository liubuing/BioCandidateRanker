"""Focused tests for the public-fulltext-evidence-review/1 conversion helpers."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from biocandidate.public_research.evidence import (
    SCHEMA_VERSION,
    EvidenceVerifier,
    build_annotation_disposition,
    build_measurement_review,
    candidate_endpoints,
    classify_direct_evidence,
    compute_evidence_hash,
    mark_duplicate_measurements,
)


def _identity(path: str, role: str = "test") -> dict:
    return {"path": path, "sha256": "0" * 64, "size_bytes": 0, "role": role}


def _review(candidate_id: str = "candidate-1", *, status: str = "pass") -> dict:
    return {
        "source_id": "europepmc-PMC12345678",
        "candidate_id": candidate_id,
        "conclusion": "pending" if status == "remain" else "passed",
        "original_kcat_s_1": "10",
        "sequence_sha256": hashlib.sha256(b"ACDEFGHIK").hexdigest(),
        "substrate_cid": 123,
        "gates": {
            "license": {
                "status": "pass",
                "finding": "Original article expressly CC-BY-4.0 covering the measurement table.",
                "locators": [],
            },
            "sequence_or_accession": {"status": status, "finding": "chain", "locators": []},
            "processed_chain_boundary": {"status": status, "finding": "chain", "locators": []},
            "direct_kcat": {"status": status, "finding": "direct kcat", "locators": []},
            "exclusions": {"status": "pass", "finding": "ordinary measurement", "locators": []},
            "range_smax_5x_km": {"status": "pass", "finding": "range", "locators": []},
            "active_enzyme_denominator": {"status": "pass", "finding": "active", "locators": []},
            "leakage_mmseqs": {"status": "pass", "finding": "cold", "locators": []},
            "substrate_structure": {"status": "pass", "finding": "single", "locators": []},
            "temporal": {"status": "pass", "finding": "2025", "locators": []},
        },
        "pending_reasons": [] if status == "pass" else ["chain unresolved"],
        "prior_batch60_disposition": "confirmed_current_gates",
    }


def _candidate(candidate_id: str = "candidate-1") -> dict:
    return {
        "candidate_id": candidate_id,
        "article_doi": "10.1000/example",
        "source_table": "Table 1",
        "source_row": "WT; substrate",
        "sequence_id": "construct-1",
        "construct": "exact tagged construct",
        "uniprot_accession": "P12345",
        "variable_substrate": "substrate",
        "substrate_pubchem_cid": "123",
        "substrate_isomeric_smiles": "CCO",
        "kcat_s-1": "10",
        "km_mM": "2",
        "kcat_per_km_M-1_s-1": "5000",
        "assay_pH": "7.0",
        "assay_temperature_C": "25",
        "assay_buffer": "50 mM phosphate",
        "assay_method": "direct initial-rate assay",
        "status_at_normalization": "accepted_homology_cold_pool",
    }


def _measurement(review: dict | None = None, candidate: dict | None = None,
                 *, status: str = "pass", extra_bindings: list[dict] | None = None,
                 sequence_record: dict | None = None) -> dict:
    review = review or _review(status=status)
    candidate = candidate or _candidate(review["candidate_id"])
    sequence = "ACDEFGHIK"
    sequence_record = sequence_record or {
        "header": "construct-1",
        "sequence": sequence,
        "sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
    }
    return build_measurement_review(
        review,
        candidate,
        0,
        candidate_path="source/candidate_records.csv",
        article={
            "doi": "10.1000/example",
            "pmid": "12345678",
            "pmcid": "PMC12345678",
            "title": "Example",
            "article_license": "cc-by-4.0",
            "article_license_raw": "CC BY 4.0",
        },
        primary_identity=_identity("source/primary.xml", "primary_article_xml"),
        bindings=extra_bindings or [],
        final85_identity=_identity("configs/final85.json", "final85"),
        report_identity=_identity("source/review.json", "report"),
        sequence_record=sequence_record,
    )


def test_annotation_licenses_are_separate_and_annotation_never_becomes_measurement():
    row = build_annotation_disposition(
        {"candidate_id": "brenda-1", "source_key": "12345678",
         "status": "held_source_rights_and_substrate_assignment"},
        source_review=None,
        article={"article_license": "cc-by-nc-nd-4.0", "article_license_raw": "CC BY-NC-ND 4.0"},
        primary_identity=None,
        source_review_identity=_identity("source-review.json"),
        ledger_identity=_identity("ledger.json"),
    )
    assert row["schema_version"] == SCHEMA_VERSION
    assert row["layer"] == "annotation_dispositions"
    assert row["licenses"]["article"]["id"] == "cc-by-nc-nd-4.0"
    assert row["licenses"]["measurement_table"]["id"] is None
    assert row["licenses"]["storage"]["id"] is None
    assert row["measurement_created"] is False
    assert row["direct_evidence"] is False
    assert row["enzyme"]["exact_assayed_sequence"] is None


def test_endpoints_from_one_curve_are_merged_not_counted_as_measurements():
    endpoints = candidate_endpoints(_candidate(), _review())
    assert endpoints["label_count"] == 3
    assert endpoints["kcat"]["value"] == 10.0
    assert endpoints["km"]["value"] == pytest.approx(0.002)
    assert endpoints["kcat_per_km"]["value"] == pytest.approx(5000.0)
    assert "one_curve_one_measurement" in endpoints["merge_policy"]


def test_efficiency_is_derived_once_from_same_curve_when_not_reported():
    candidate = _candidate()
    candidate.pop("kcat_per_km_M-1_s-1")
    endpoints = candidate_endpoints(candidate, _review())
    assert endpoints["label_count"] == 3
    assert endpoints["kcat_per_km"]["derived_from"] == ["kcat", "km"]
    assert endpoints["kcat_per_km"]["value"] == pytest.approx(5000.0)


def test_evidence_hash_changes_and_file_identity_detects_tampering(tmp_path: Path):
    row = _measurement()
    original = row["evidence_hash"]
    assert compute_evidence_hash(row) == original
    row["source_locator"]["source_row"] = "different row"
    assert compute_evidence_hash(row) != original

    source = tmp_path / "evidence.txt"
    source.write_text("trusted", encoding="utf-8")
    verifier = EvidenceVerifier(tmp_path)
    identity = verifier.identity(source, role="test")
    assert identity["sha256"] == hashlib.sha256(b"trusted").hexdigest()
    source.write_text("tampered", encoding="utf-8")
    with pytest.raises(ValueError, match="SHA256 mismatch"):
        verifier.identity(source, expected_sha256=identity["sha256"])


@pytest.mark.parametrize("status", ["inactive", "censored", "not_detected"])
def test_negative_and_censored_attempts_are_retained(status: str):
    review = _review(status="remain")
    review["original_kcat_s_1"] = None
    candidate = _candidate()
    candidate["status"] = status
    candidate["reason"] = "no detectable turnover"
    candidate["detection_limit"] = "0.01"
    candidate["detection_limit_unit"] = "s^-1"
    candidate.pop("kcat_s-1")
    candidate.pop("km_mM")
    candidate.pop("kcat_per_km_M-1_s-1")
    row = _measurement(review, candidate, status="remain")
    assert row["status"] == status
    assert row["attempt"]["retained"] is True
    assert row["attempt"]["censored"] is (status in {"censored", "not_detected"})
    assert row["attempt"]["detection_limit"]["value"] == pytest.approx(0.01)
    assert row["eligible_for_gold_seed"] is False


def test_uniprot_and_pdb_bindings_do_not_establish_exact_assayed_chain():
    structure_binding = _identity("source/10XN.cif", "structure_only_not_chain_proof")
    pending = _measurement(status="remain", extra_bindings=[structure_binding])
    assert pending["enzyme"]["stored_sequence_hash_match"] is True
    assert pending["enzyme"]["exact_assayed_sequence"] is None
    assert pending["enzyme"]["reference_sequence_used_as_exact"] is False
    assert pending["enzyme"]["structure_only_bindings_not_used_as_chain_proof"] == ["source/10XN.cif"]

    passed = _measurement(status="pass", extra_bindings=[structure_binding])
    assert passed["enzyme"]["exact_assayed_sequence"] == "ACDEFGHIK"
    assert passed["enzyme"]["exact_sequence_basis"]


@pytest.mark.parametrize("kind", [
    "prediction", "fba", "process_titer", "relative_activity", "activity_only",
])
def test_predictions_fba_titer_and_relative_activity_are_not_direct_evidence(kind: str):
    review = _review()
    candidate = _candidate()
    candidate["evidence_kind"] = kind
    endpoints = candidate_endpoints(candidate, review)
    assert classify_direct_evidence(review, candidate, endpoints) is False


def test_identical_curve_reviews_are_retained_but_counted_once():
    first = _measurement(_review("candidate-1"), _candidate("candidate-1"))
    second = _measurement(_review("candidate-2"), _candidate("candidate-2"))
    assert first["measurement_id"] == second["measurement_id"]
    mark_duplicate_measurements([first, second])
    assert first["counts_as_measurement"] is True
    assert second["counts_as_measurement"] is False
    assert second["duplicate_of"] == "candidate-1"
    assert "duplicate_measurement" in second["reason_codes"]
    assert compute_evidence_hash(second) == second["evidence_hash"]
