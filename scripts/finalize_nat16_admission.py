"""Publish completed source admission and quality-aware counts, without scoring."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE_ID = "strenda-HYQ0CA"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    global_dir = ROOT / "artifacts/external/temporal-global-family-audit-20261119"
    audit_path = global_dir / "readiness-audit.json"
    audit = json.loads(audit_path.read_text())
    if any(s["blockers"] for s in audit["sources"]):
        raise ValueError("global audit has unresolved source mapping")
    if audit["mmseqs"]["observed_version"] != audit["mmseqs"]["required_version"]:
        raise ValueError("global clustering did not run with the pinned version")
    mapping_path = global_dir / "global-accepted-mapping.csv"
    if sha(mapping_path) != audit["artifacts"]["mapping_manifest_sha256"]:
        raise ValueError("global mapping changed")
    with mapping_path.open(newline="") as handle:
        mapping = list(csv.DictReader(handle))
    selected = [r for r in mapping if r["source_id"] == SOURCE_ID]
    if len(selected) != 1 or selected[0]["retained_after_family_cap"] != "True":
        raise ValueError("new measurement was not retained by global family cap")
    family = selected[0]["global_family_id"]
    if sum(r["global_family_id"] == family for r in mapping) != 1:
        raise ValueError("new source does not constitute a distinct single-record family")
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / SOURCE_ID
    with (source / "candidate_records.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1 or rows[0]["candidate_id"] != selected[0]["candidate_id"]:
        raise ValueError("new source identity changed")
    c = audit["counts"]
    current = {"records": c["records_after_global_family_cap"], "global_families": c["global_families"],
               "unique_substrates": c["substrates_after_global_family_cap"]}
    row = rows[0]
    journal = {"schema_version": 1, "updated_on": "2026-11-19",
               "global_readiness_audit": audit_path.relative_to(ROOT).as_posix(),
               "global_readiness_audit_sha256": sha(audit_path), "predictions_permitted": False,
               "records": [{"source_id": SOURCE_ID, "candidate_id": row["candidate_id"],
                            "article_doi": row["article_doi"], "absolute_status": "carry_forward_pass",
                            "absolute_reasons": [], "original_kcat_s_1": row["kcat_s-1"],
                            "candidate_csv_sha256": sha(source / "candidate_records.csv"),
                            "source_audit_sha256": sha(source / "homology-audit.json")}], "current": current}
    journal_path = ROOT / "configs/public_kinetics_admissions.json"
    if journal_path.exists() and json.loads(journal_path.read_text()) != journal:
        raise ValueError("existing admission journal differs; reconcile rather than overwrite")
    journal_path.write_text(json.dumps(journal, indent=2) + "\n", encoding="utf-8")
    blockers_path = ROOT / "configs/external_data_blockers.json"
    blockers = json.loads(blockers_path.read_text())
    policy = next(w for w in blockers["workstreams"] if w["id"] == "absolute_kinetics_expansion")
    policy["current"] = current
    policy["admission_journal"] = journal_path.relative_to(ROOT).as_posix()
    policy["latest_quality_aware_global_audit"] = audit_path.relative_to(ROOT).as_posix()
    policy["minimum_external_delta"] = {"records": max(0, policy["required"]["records"] - current["records"]),
        "new_global_families": max(0, policy["required"]["global_families"] - current["global_families"]),
        "unique_substrates": max(0, policy["required"]["unique_substrates"] - current["unique_substrates"])}
    policy["raw_pool_delta_scope"] = "Historical 209-row baseline only; use minimum_external_delta for current quality-aware gaps"
    blockers["updated_on"] = "2026-11-19"
    blockers_path.write_text(json.dumps(blockers, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    receipt = {"newly_admitted_records": 1, "new_global_families": 1, "new_family_id": family,
               "current_quality_aware_pool": current, "remaining": policy["minimum_external_delta"],
               "quality_hold_records_still_excluded": audit["quality_selection"]["excluded_held_records"],
               "global_audit_sha256": sha(audit_path), "admission_journal_sha256": sha(journal_path),
               "predictions_permitted": False, "pool_readiness_passes": audit["readiness_gate_passes"]}
    (ROOT / "artifacts/external/public-database-pilot-20261118/nat16-admission-receipt.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
