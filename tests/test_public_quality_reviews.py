import csv
import hashlib
import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from scripts.finalize_public_quality_reviews import finalize


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_mapping(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["source_id", "candidate_id", "retained_after_family_cap"])
        writer.writerows(rows)


@pytest.fixture
def quality_case(tmp_path):
    """One new hold, one older hold, and an admitted public row sharing a candidate ID."""
    # The sandbox's Windows temp prefix can exceed MAX_PATH before snapshot filenames.
    root = Path("\\\\?\\" + str(tmp_path)) if os.name == "nt" else tmp_path
    sources = root / "artifacts/external/temporal-absolute-kinetics"
    old_source = sources / "inherited"
    public_source = sources / "public"
    old_source.mkdir(parents=True)
    public_source.mkdir()
    old_table = old_source / "candidate_records.csv"
    old_table.write_text(
        "candidate_id,kcat_s-1,status_at_normalization\n"
        "reviewed,1.00,accepted_homology_cold_pool\n"
        "keep,3,accepted_homology_cold_pool\n"
        "prior-held,2,accepted_homology_cold_pool\n",
        encoding="utf-8",
    )
    public_table = public_source / "candidate_records.csv"
    public_table.write_text(
        "candidate_id,kcat_s-1,status_at_normalization\n"
        "reviewed,7,accepted_homology_cold_pool\n",
        encoding="utf-8",
    )
    source_audits = [old_source / "homology-audit.json", public_source / "homology-audit.json"]
    for path in source_audits:
        write_json(path, {"source_evidence": "preserve this historical audit"})

    register = root / "artifacts/external/pool-quality-register-20261005/records.json"
    write_json(register, [
        {
            "source_id": "inherited", "candidate_id": candidate,
            "absolute_status": "carry_forward_pass", "original_kcat_s_1": value,
            "absolute_reasons": [],
        }
        for candidate, value in [("reviewed", "1.00"), ("keep", "3"), ("prior-held", "2")]
    ])
    evidence = root / "artifacts/review-evidence.txt"
    evidence.write_text("Actual substrate maximum 1 mM, mean Km 1 mM; below 5 Km.\n")

    def make_review(path, candidate, value):
        write_json(path, {
            "schema_version": 1, "reviewed_on": "2026-11-21", "predictions_permitted": False,
            "records": [{
                "source_id": "inherited", "candidate_id": candidate,
                "absolute_status": "pending", "original_kcat_s_1": value,
                "absolute_reasons": ["actual substrate maximum below five mean Km"],
                "candidate_csv_sha256": sha(old_table),
                "evidence_sha256": {evidence.relative_to(root).as_posix(): sha(evidence)},
            }],
        })

    prior_review = root / "configs/prior-quality-review.json"
    review = root / "configs/proposed-quality-review.json"
    make_review(prior_review, "prior-held", "2")
    make_review(review, "reviewed", "1")

    previous_audit = root / "artifacts/previous-global/readiness-audit.json"
    previous_mapping = previous_audit.parent / "global-accepted-mapping.csv"
    previous_rows = [
        ("inherited", "reviewed", True), ("inherited", "keep", True),
        ("inherited", "prior-held", False), ("public", "reviewed", True),
    ]
    write_mapping(previous_mapping, previous_rows)
    write_json(previous_audit, {
        "artifacts": {"mapping_manifest_sha256": sha(previous_mapping)},
        "counts": {"records_after_global_family_cap": 3},
    })
    current = {"records": 3, "global_families": 2, "unique_substrates": 3}
    public_record = {
        "source_id": "public", "candidate_id": "reviewed", "original_kcat_s_1": "7",
        "absolute_status": "carry_forward_pass", "absolute_reasons": [],
        "candidate_csv_sha256": sha(public_table), "source_audit_sha256": sha(source_audits[1]),
    }
    journal = root / "configs/public_kinetics_admissions.json"
    prior_name = prior_review.relative_to(root).as_posix()
    write_json(journal, {
        "current": current, "records": [public_record],
        "global_readiness_audit": previous_audit.relative_to(root).as_posix(),
        "global_readiness_audit_sha256": sha(previous_audit),
        "quality_review_journal": prior_name, "quality_review_journal_sha256": sha(prior_review),
    })
    policy = root / "configs/external_data_blockers.json"
    unrelated_workstream = {"id": "unrelated", "current": {"records": 99}}
    write_json(policy, {"workstreams": [{
        "id": "absolute_kinetics_expansion", "current": current,
        "quality_hold": {"records": 1}, "quality_review_journal": prior_name,
        "minimum_external_delta": {"records": 297},
    }, unrelated_workstream]})

    audit_dir = root / "artifacts/proposed-global"
    mapping = audit_dir / "global-accepted-mapping.csv"
    current_rows = [(s, c, retained and c != "reviewed" if s == "inherited" else retained)
                    for s, c, retained in previous_rows]
    write_mapping(mapping, current_rows)
    manifest = root / "artifacts/proposed-quality-manifest.json"
    review_name = review.relative_to(root).as_posix()
    write_json(manifest, {
        "preview_quality_review": review_name,
        "inputs": [{"path": review_name, "sha256": sha(review)}],
    })
    audit = audit_dir / "readiness-audit.json"
    write_json(audit, {
        "sources": [{"blockers": []}],
        "mmseqs": {"observed_version": "5d152c612b6ad2a56f657b7a02c127eceaea2a75"},
        "quality_selection": {"manifest": manifest.relative_to(root).as_posix(),
                              "sha256": sha(manifest)},
        "artifacts": {"mapping_manifest_sha256": sha(mapping)},
        "counts": {"records_after_global_family_cap": 2, "global_families": 2,
                   "substrates_after_global_family_cap": 2},
    })
    (root / "artifacts/external/public-database-pilot-20261118").mkdir(parents=True)
    immutable = [old_table, public_table, *source_audits, register, prior_review,
                 previous_audit, previous_mapping, evidence]
    return SimpleNamespace(
        root=root, review=review, prior_review=prior_review, journal=journal, policy=policy,
        audit=audit, audit_dir=audit_dir, mapping=mapping, manifest=manifest,
        previous_audit=previous_audit, previous_mapping=previous_mapping,
        previous_rows=previous_rows, current_rows=current_rows, evidence=evidence,
        receipt=root / "receipt.json", public_record=public_record,
        immutable={path: path.read_bytes() for path in immutable},
        unrelated_workstream=unrelated_workstream,
    )


def assert_rejected_without_state_change(case, message):
    before = {path: path.read_bytes() for path in [case.journal, case.policy]}
    with pytest.raises(ValueError, match=message):
        finalize(case.root, case.review, case.audit_dir, case.receipt)
    assert {path: path.read_bytes() for path in before} == before
    assert not case.receipt.exists()
    assert not list(case.root.rglob("admission-journal-snapshots/*.json"))


def test_exact_inherited_hold_preserves_public_admissions_and_historical_evidence(quality_case):
    case = quality_case
    original_journal = case.journal.read_bytes()
    result = finalize(case.root, case.review, case.audit_dir, case.receipt)

    journal = read_json(case.journal)
    policy = read_json(case.policy)["workstreams"]
    receipt = read_json(case.receipt)
    assert journal["current"] == {"records": 2, "global_families": 2, "unique_substrates": 2}
    assert policy[0]["current"] == journal["current"] == result["current"]
    assert policy[0]["quality_hold"]["records"] == 2
    assert policy[1] == case.unrelated_workstream
    assert journal["records"] == [case.public_record]
    assert receipt["held_ids"] == [["inherited", "reviewed"]]
    assert receipt["new_quality_holds"] == 1
    assert receipt["newly_admitted_records"] == 0
    assert receipt["predictions_permitted"] is False
    assert (case.root / journal["previous_journal_snapshot"]).read_bytes() == original_journal
    assert {path: path.read_bytes() for path in case.immutable} == case.immutable
    assert journal["quality_review_journals"] == [
        case.prior_review.relative_to(case.root).as_posix(),
        case.review.relative_to(case.root).as_posix(),
    ]
    assert journal["global_readiness_audit_sha256"] == sha(case.audit)


def test_an_additional_undeclared_identity_loss_is_rejected_even_when_counts_match(quality_case):
    case = quality_case
    write_mapping(case.mapping, [
        (s, c, False if s == "inherited" and c == "keep" else retained)
        for s, c, retained in case.current_rows
    ])
    audit = read_json(case.audit)
    audit["artifacts"]["mapping_manifest_sha256"] = sha(case.mapping)
    audit["counts"]["records_after_global_family_cap"] = 1
    write_json(case.audit, audit)
    assert_rejected_without_state_change(case, "exactly the reviewed holds")


@pytest.mark.parametrize("tamper, message", [
    ("unbound_review", "bind"),
    ("missing_review_input", "bind"),
    ("changed_review", "bind"),
    ("changed_manifest", "bind"),
    ("changed_mapping", "mapping changed"),
    ("changed_previous_audit", "previous global audit changed"),
    ("changed_evidence", "evidence changed"),
])
def test_unbound_or_changed_inputs_cannot_mutate_operational_state(quality_case, tamper, message):
    case = quality_case
    if tamper in {"unbound_review", "missing_review_input", "changed_manifest"}:
        manifest = read_json(case.manifest)
        if tamper == "missing_review_input":
            manifest["inputs"] = []
        else:
            manifest["preview_quality_review"] = "configs/unrelated-review.json"
        write_json(case.manifest, manifest)
        if tamper != "changed_manifest":
            audit = read_json(case.audit)
            audit["quality_selection"]["sha256"] = sha(case.manifest)
            write_json(case.audit, audit)
    elif tamper == "changed_review":
        review = read_json(case.review)
        review["records"][0]["absolute_reasons"].append("a later unbound review change")
        write_json(case.review, review)
    elif tamper == "changed_mapping":
        with case.mapping.open("a", encoding="utf-8") as handle:
            handle.write("unreviewed,extra,True\n")
    elif tamper == "changed_previous_audit":
        write_json(case.previous_audit, {"changed": True})
    elif tamper == "changed_evidence":
        case.evidence.write_text("A different experiment, without the original evidence.\n")
    assert_rejected_without_state_change(case, message)


def test_changed_previous_mapping_is_rejected_even_if_retained_identities_are_unchanged(quality_case):
    case = quality_case
    # A hash-bound audit must bind the whole mapping, including rows excluded by its cap.
    write_mapping(case.previous_mapping, [
        (s, "changed-excluded-row" if not retained else c, retained)
        for s, c, retained in case.previous_rows
    ])
    assert_rejected_without_state_change(case, "mapping")


def test_repeated_finalization_cannot_deduct_or_add_the_same_hold_twice(quality_case):
    case = quality_case
    finalize(case.root, case.review, case.audit_dir, case.receipt)
    paths = [case.journal, case.policy, case.receipt]
    before = {path: path.read_bytes() for path in paths}
    snapshots = list(case.root.rglob("admission-journal-snapshots/*.json"))
    assert len(snapshots) == 1
    with pytest.raises(ValueError, match="already finalized"):
        finalize(case.root, case.review, case.audit_dir, case.receipt)
    assert {path: path.read_bytes() for path in paths} == before
    assert list(case.root.rglob("admission-journal-snapshots/*.json")) == snapshots
    assert read_json(case.journal)["current"]["records"] == 2
    assert read_json(case.policy)["workstreams"][0]["quality_hold"]["records"] == 2
