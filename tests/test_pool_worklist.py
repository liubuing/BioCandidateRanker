import json
import hashlib

import pytest

from scripts.prepare_pool_worklist import prepare


def setup_pool(root):
    def write(name, value):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value), encoding="utf-8")

    write("artifacts/external/pool-quality-register-20261005/records.json", [{
        "source_id": "sample", "candidate_id": "one", "absolute_status": "carry_forward_pass",
        "original_kcat_s_1": "1.0", "absolute_reasons": []}])
    write("artifacts/data-pool-management/report.json", {"sources": [], "supporting_materials": []})
    write("configs/external_data_blockers.json", {"workstreams": [{
        "id": "absolute_kinetics_expansion", "historical_pool": {"records": 1},
        "current": {"records": 1}, "quality_hold": {"records": 0},
        "minimum_external_delta": {"records": 299}}]})
    table = root / "artifacts/external/temporal-absolute-kinetics/sample/candidate_records.csv"
    table.parent.mkdir(parents=True)
    table.write_text("candidate_id,kcat_s-1,status_at_normalization\n"
                     "one,1,accepted_homology_cold_pool\n", encoding="utf-8")
    return table


def test_manifest_binds_source_tables_without_prediction_permission(tmp_path):
    setup_pool(tmp_path)
    report = prepare(tmp_path)
    manifest = json.loads((tmp_path / report["quality_manifest"]).read_text(encoding="utf-8"))
    assert manifest["predictions_permitted"] is False
    assert len(manifest["source_tables"][0]["sha256"]) == 64
    assert manifest["carry_forward"] == [{"source_id": "sample", "candidate_id": "one"}]
    assert report == prepare(tmp_path)


def test_changed_source_value_fails_before_manifest_creation(tmp_path):
    table = setup_pool(tmp_path)
    table.write_text(table.read_text().replace("one,1,", "one,2,"))
    with pytest.raises(ValueError, match="value changed"):
        prepare(tmp_path)
    assert not (tmp_path / "artifacts/data-pool-management/worklist.json").exists()


def test_duplicate_source_identity_is_rejected(tmp_path):
    table = setup_pool(tmp_path)
    with table.open("a") as handle:
        handle.write("one,1,accepted_homology_cold_pool\n")
    with pytest.raises(ValueError, match="duplicate candidate"):
        prepare(tmp_path)


def add_admission(root):
    source = root / "artifacts/external/temporal-absolute-kinetics/new-source"
    source.mkdir(parents=True)
    table = source / "candidate_records.csv"
    table.write_text("candidate_id,kcat_s-1,status_at_normalization\n"
                     "two,2,accepted_homology_cold_pool\n")
    audit = source / "homology-audit.json"
    audit.write_text("{}")
    global_path = root / "artifacts/current-global.json"
    global_path.write_text("{}")
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    current = {"records": 2}
    journal = {"current": current, "global_readiness_audit": "artifacts/current-global.json",
               "global_readiness_audit_sha256": sha(global_path), "records": [{
                   "source_id": "new-source", "candidate_id": "two", "absolute_status": "carry_forward_pass",
                   "original_kcat_s_1": "2", "absolute_reasons": [], "candidate_csv_sha256": sha(table),
                   "source_audit_sha256": sha(audit)}]}
    (root / "configs/admissions.json").write_text(json.dumps(journal))
    policy_path = root / "configs/external_data_blockers.json"
    policy = json.loads(policy_path.read_text())
    policy["workstreams"][0].update(current=current, admission_journal="configs/admissions.json")
    policy_path.write_text(json.dumps(policy))
    return global_path


def test_finalized_admission_extends_manifest_without_rewriting_inherited_register(tmp_path):
    setup_pool(tmp_path)
    inherited = tmp_path / "artifacts/external/pool-quality-register-20261005/records.json"
    original = inherited.read_bytes()
    add_admission(tmp_path)
    report = prepare(tmp_path)
    manifest = json.loads((tmp_path / report["quality_manifest"]).read_text())
    assert report["counts"]["carry_forward_pass"] == 2
    assert len(manifest["source_tables"]) == 2
    assert inherited.read_bytes() == original
    assert manifest["predictions_permitted"] is False


def test_changed_admission_global_audit_invalidates_worklist(tmp_path):
    setup_pool(tmp_path)
    global_path = add_admission(tmp_path)
    global_path.write_text('{"changed": true}')
    with pytest.raises(ValueError, match="global audit changed"):
        prepare(tmp_path)


@pytest.mark.parametrize("change", ["review_content", "policy_path", "missing_digest"])
def test_finalized_review_cannot_be_replaced_at_the_same_count(tmp_path, change):
    setup_pool(tmp_path)
    add_admission(tmp_path)
    review = quality_review(tmp_path)
    review_name = "configs/quality-reviews.json"
    policy_path = tmp_path / "configs/external_data_blockers.json"
    policy = json.loads(policy_path.read_text())
    policy["workstreams"][0].update(current={"records": 1}, quality_hold={"records": 1},
                                      quality_review_journals=[review_name])
    policy_path.write_text(json.dumps(policy))
    journal_path = tmp_path / "configs/admissions.json"
    journal = json.loads(journal_path.read_text())
    journal.update(current={"records": 1}, quality_review_journals=[review_name],
                   quality_review_journal_sha256={review_name: hashlib.sha256(review.read_bytes()).hexdigest()})
    journal_path.write_text(json.dumps(journal))
    result = prepare(tmp_path)
    assert result["counts"] == {"carry_forward_pass": 1, "pending": 1}
    worklist = tmp_path / "artifacts/data-pool-management/worklist.json"
    original = worklist.read_bytes()
    if change == "review_content":
        amended = json.loads(review.read_text())
        amended["records"][0]["absolute_reasons"] = ["different disposition evidence"]
        review.write_text(json.dumps(amended))
    elif change == "policy_path":
        alternate = tmp_path / "configs/alternate-review.json"
        alternate.write_bytes(review.read_bytes())
        policy["workstreams"][0]["quality_review_journals"] = ["configs/alternate-review.json"]
        policy_path.write_text(json.dumps(policy))
    else:
        journal["quality_review_journal_sha256"] = {}
        journal_path.write_text(json.dumps(journal))
    with pytest.raises(ValueError, match="quality-review"):
        prepare(tmp_path)
    assert worklist.read_bytes() == original


def quality_review(root, **changes):
    table = root / "artifacts/external/temporal-absolute-kinetics/sample/candidate_records.csv"
    evidence = root / "artifacts/review-evidence.txt"
    evidence.write_text("Original maximum1mM;Km1mM;fails5Km")
    row = {"source_id": "sample", "candidate_id": "one", "absolute_status": "pending",
           "original_kcat_s_1": "1", "candidate_csv_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
           "absolute_reasons": ["maximum<5Km"],
           "evidence_sha256": {"artifacts/review-evidence.txt": hashlib.sha256(evidence.read_bytes()).hexdigest()}}
    row.update(changes)
    path = root / "configs/quality-reviews.json"
    path.write_text(json.dumps({"schema_version": 1, "predictions_permitted": False, "records": [row]}))
    return path


def test_previewed_hold_is_bound_without_changing_operational_worklist(tmp_path):
    setup_pool(tmp_path)
    before = prepare(tmp_path)
    worklist = tmp_path / "artifacts/data-pool-management/worklist.json"
    original = worklist.read_bytes()
    review = quality_review(tmp_path)
    preview = prepare(tmp_path, review)
    assert preview["counts"] == {"carry_forward_pass": 0, "pending": 1}
    assert worklist.read_bytes() == original
    assert prepare(tmp_path) == before


def test_finalized_hold_preserves_original_register_and_numeric_label(tmp_path):
    table = setup_pool(tmp_path)
    register = tmp_path / "artifacts/external/pool-quality-register-20261005/records.json"
    originals = register.read_bytes(), table.read_bytes()
    quality_review(tmp_path)
    path = tmp_path / "configs/external_data_blockers.json"
    policy = json.loads(path.read_text())
    policy["workstreams"][0].update(current={"records": 0}, quality_hold={"records": 1},
                                      quality_review_journal="configs/quality-reviews.json")
    path.write_text(json.dumps(policy))
    result = prepare(tmp_path)
    assert result["counts"] == {"carry_forward_pass": 0, "pending": 1}
    assert (register.read_bytes(), table.read_bytes()) == originals


@pytest.mark.parametrize("changes, message", [
    ({"original_kcat_s_1": "2"}, "change an original label"),
    ({"candidate_id": "unknown"}, "unknown quality-review identity"),
    ({"absolute_status": "carry_forward_pass"}, "only add evidence-based"),
])
def test_quality_amendments_cannot_change_labels_or_relax_holds(tmp_path, changes, message):
    setup_pool(tmp_path)
    review = quality_review(tmp_path, **changes)
    with pytest.raises(ValueError, match=message):
        prepare(tmp_path, review)


def test_changed_quality_evidence_prevents_manifest_creation(tmp_path):
    setup_pool(tmp_path)
    review = quality_review(tmp_path)
    (tmp_path / "artifacts/review-evidence.txt").write_text("Different assay")
    with pytest.raises(ValueError, match="quality-review evidence changed"):
        prepare(tmp_path, review)
