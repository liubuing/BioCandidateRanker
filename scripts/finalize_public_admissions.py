"""Append audited public source admissions without losing earlier records or evidence."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def finalize(root, audit_dir, source_ids, receipt_path):
    root, audit_dir = root.resolve(), audit_dir.resolve()
    audit_path = audit_dir / "readiness-audit.json"
    audit = json.loads(audit_path.read_text())
    if any(source["blockers"] for source in audit["sources"]):
        raise ValueError("unresolved source evidence in global audit")
    if audit["mmseqs"]["observed_version"] != "5d152c612b6ad2a56f657b7a02c127eceaea2a75":
        raise ValueError("global clustering version mismatch")
    mapping_path = audit_dir / "global-accepted-mapping.csv"
    if sha(mapping_path) != audit["artifacts"]["mapping_manifest_sha256"]:
        raise ValueError("global mapping changed")
    with mapping_path.open(newline="") as handle:
        mapping = {(r["source_id"], r["candidate_id"]): r for r in csv.DictReader(handle)}
    journal_path = root / "configs/public_kinetics_admissions.json"
    journal = json.loads(journal_path.read_text())
    previous_ids = {(r["source_id"], r["candidate_id"]) for r in journal["records"]}
    if any(key not in mapping or mapping[key]["retained_after_family_cap"] != "True" for key in previous_ids):
        raise ValueError("previously admitted public records no longer retained; reconcile explicitly")
    additions = []
    review_dates = [journal.get("updated_on", "")]
    for source_id in source_ids:
        source = root / "artifacts/external/temporal-absolute-kinetics" / source_id
        with (source / "candidate_records.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        source_audit = json.loads((source / "homology-audit.json").read_text())
        review_dates.append(source_audit.get("audited_on", ""))
        candidate_meta = source_audit.get("candidate_records", {})
        if not isinstance(candidate_meta, dict) or candidate_meta.get("sha256") != sha(source / "candidate_records.csv"):
            raise ValueError("candidate CSV differs from finalized source audit")
        if candidate_meta.get("count") != len(rows) or source_audit.get("accepted_records") != sum(
                r["status_at_normalization"] == "accepted_homology_cold_pool" for r in rows):
            raise ValueError("source counts differ from finalized audit")
        for row in rows:
            if row["status_at_normalization"] != "accepted_homology_cold_pool":
                continue
            key = source_id, row["candidate_id"]
            if key not in mapping or mapping[key]["retained_after_family_cap"] != "True":
                raise ValueError("source admission was not retained by global cap")
            if key not in previous_ids:
                additions.append({"source_id": source_id, "candidate_id": row["candidate_id"],
                    "article_doi": row["article_doi"], "absolute_status": "carry_forward_pass", "absolute_reasons": [],
                    "original_kcat_s_1": row["kcat_s-1"], "candidate_csv_sha256": sha(source/'candidate_records.csv'),
                    "source_audit_sha256": sha(source/'homology-audit.json')})
    if len({(r['source_id'],r['candidate_id']) for r in additions}) != len(additions):
        raise ValueError("duplicate new admission identity")
    policy_path = root / "configs/external_data_blockers.json"
    policies = json.loads(policy_path.read_text())
    policy = next(w for w in policies["workstreams"] if w["id"] == "absolute_kinetics_expansion")
    c = audit["counts"]
    current = {"records": c["records_after_global_family_cap"], "global_families": c["global_families"],
               "unique_substrates": c["substrates_after_global_family_cap"]}
    if current["records"] != policy["current"]["records"] + len(additions):
        raise ValueError("global count does not equal inherited pool plus distinct additions")
    if not additions and journal["global_readiness_audit_sha256"] == sha(audit_path):
        return {"already_recorded": True, "newly_admitted_records": 0, "current": current,
                "predictions_permitted": False}
    snapshot = root / "artifacts/external/public-database-pilot-20261118/admission-journal-snapshots" / (sha(journal_path)+".json")
    snapshot.parent.mkdir(exist_ok=True)
    if not snapshot.exists():
        snapshot.write_bytes(journal_path.read_bytes())
    previous = policy["current"]
    journal["records"].extend(additions)
    journal.update(updated_on=max(review_dates), current=current, global_readiness_audit=audit_path.relative_to(root).as_posix(),
                   global_readiness_audit_sha256=sha(audit_path), previous_journal_snapshot=snapshot.relative_to(root).as_posix())
    journal_path.write_text(json.dumps(journal,indent=2)+"\n",encoding="utf-8")
    policy.update(current=current, latest_quality_aware_global_audit=audit_path.relative_to(root).as_posix(),
                  minimum_external_delta={"records": max(0,300-current['records']),
                      "new_global_families": max(0,30-current['global_families']), "unique_substrates": max(0,50-current['unique_substrates'])})
    policy_path.write_text(json.dumps(policies,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    receipt = {"newly_admitted_records": len(additions), "new_global_families": current["global_families"]-previous["global_families"],
               "current": current, "remaining": policy["minimum_external_delta"], "admitted_ids": additions,
               "global_audit_sha256": sha(audit_path), "admission_journal_sha256": sha(journal_path), "predictions_permitted": False}
    receipt_path.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    return {k:v for k,v in receipt.items() if k!='admitted_ids'}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--audit-dir", type=Path, required=True)
    parser.add_argument("--sources", nargs="+", required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(finalize(ROOT,args.audit_dir,args.sources,args.receipt),indent=2))
