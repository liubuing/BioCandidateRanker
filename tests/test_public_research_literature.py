"""Integration tests for the read-only literature workflow and its outputs."""

from __future__ import annotations

from pathlib import Path

import pytest

from biocandidate.data.normalized_kinetics import (
    CANONICAL_KINETIC_UNITS,
    read_normalized_kinetics_jsonl,
)
from biocandidate.public_research.evidence import compute_evidence_hash
from biocandidate.public_research.identity import read_json, read_jsonl, sha256_file
from biocandidate.public_research.literature import (
    FINAL85_PATH,
    ROUTE3_PLAN_PATH,
    ROUTE3_RECEIPT_PATH,
    SOURCE_REVIEW_PATH,
    run,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def real_run(tmp_path_factory: pytest.TempPathFactory):
    output_root = tmp_path_factory.mktemp("public-research")
    protected = [REPO_ROOT / path for path in (
        SOURCE_REVIEW_PATH, FINAL85_PATH, ROUTE3_PLAN_PATH, ROUTE3_RECEIPT_PATH,
    )]
    before = {path: sha256_file(path) for path in protected}
    summary = run(output_root=output_root, repo_root=REPO_ROOT)
    after = {path: sha256_file(path) for path in protected}
    assert before == after
    output_dir = output_root / "literature"
    return summary, output_dir


def _rows(path: Path) -> list[dict]:
    return list(read_jsonl(path))


def test_real_inputs_count_conservation_and_no_new_admissions(real_run):
    summary, output_dir = real_run
    annotations = _rows(output_dir / "annotations.jsonl")
    measurements = _rows(output_dir / "measurements.jsonl")
    gold = _rows(output_dir / "gold_seed.jsonl")
    report = read_json(output_dir / "bias_report.json")

    assert len(annotations) == 408
    assert len(measurements) == 85
    assert len(gold) == 36
    assert summary["counts"]["measurement_units"] == 85
    assert summary["counts"]["passed_measurement_reviews"] == 36
    assert summary["counts"]["pending_measurement_reviews"] == 49
    assert summary["counts"]["annotations_promoted_to_measurements"] == 0
    assert summary["counts"]["new_admissions"] == 0
    assert report["count_conservation"]["ok"] is True
    assert report["count_conservation"]["gold_seed_equals_passed_and_eligible"] is True
    assert all(row["measurement_created"] is False for row in annotations)
    assert all(row["new_admission"] is False for row in measurements)


def test_gold_seed_obeys_strict_normalized_kinetics_contract(real_run):
    _, output_dir = real_run
    result = read_normalized_kinetics_jsonl(output_dir / "gold_seed.jsonl")
    assert len(result.records) == 36
    for row in _rows(output_dir / "gold_seed.jsonl"):
        assert row["schema_version"] == 1
        assert row["sequence"]
        assert row["substrate_smiles"]
        assert row["labels"]
        for task, label in row["labels"].items():
            assert task in CANONICAL_KINETIC_UNITS
            assert label["unit"] == CANONICAL_KINETIC_UNITS[task]
            assert label["evidence"] == "direct"
            assert label["provenance"]


def test_real_output_keeps_article_table_and_storage_licenses_separate(real_run):
    _, output_dir = real_run
    annotations = _rows(output_dir / "annotations.jsonl")
    measurements = _rows(output_dir / "measurements.jsonl")
    assert all(row["licenses"]["measurement_table"]["id"] is None for row in annotations)
    assert all(row["licenses"]["storage"]["id"] is None for row in annotations)
    assert all(row["licenses"]["article"]["id"] == "cc-by-4.0" for row in measurements)
    assert all(row["licenses"]["measurement_table"]["id"] == "cc-by-4.0" for row in measurements)
    assert all(row["licenses"]["storage"]["id"] is None for row in measurements)


def test_exact_chain_requires_both_chain_gates_not_just_fasta_or_structure(real_run):
    _, output_dir = real_run
    measurements = _rows(output_dir / "measurements.jsonl")
    exact = [row for row in measurements if row["enzyme"]["exact_assayed_sequence"]]
    unresolved = [row for row in measurements if not row["enzyme"]["exact_assayed_sequence"]]
    assert len(exact) == 44
    assert len(unresolved) == 41
    assert all(row["enzyme"]["stored_sequence_hash_match"] for row in measurements)
    assert all(row["enzyme"]["reference_sequence_used_as_exact"] is False for row in measurements)
    assert all(not row["eligible_for_gold_seed"] for row in unresolved)
    assert all(row["enzyme"]["sequence_status"] == "unresolved_not_exact_assayed_sequence"
               for row in unresolved)


def test_evidence_hashes_are_recomputable_for_every_output_row(real_run):
    _, output_dir = real_run
    for name in ("annotations.jsonl", "measurements.jsonl"):
        for row in _rows(output_dir / name):
            assert compute_evidence_hash(row) == row["evidence_hash"]


def test_route3_planning_stays_planned_and_contributes_no_measurements(real_run):
    summary, output_dir = real_run
    report = read_json(output_dir / "bias_report.json")
    assert report["route3"]["status"] == "execution_package_design_planned_not_executed"
    assert report["route3"]["wet_experiment_performed"] is False
    assert report["route3"]["measurements_created"] == 0
    assert report["route3"]["measurement_reviews_created"] == 0
    assert summary["counts"]["route3_measurements_created"] == 0
    assert summary["counts"]["measurement_reviews"] == 85
