"""Finalize added inherited holds only after a bound global audit confirms the exact delta."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

try:
    from .prepare_pool_worklist import apply_inherited_holds
except ImportError:
    from prepare_pool_worklist import apply_inherited_holds


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def kept(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return {(r["source_id"], r["candidate_id"]) for r in csv.DictReader(handle)
                if r["retained_after_family_cap"] == "True"}


def finalize(root, review_path, audit_dir, receipt_path):
    review_path, audit_dir = review_path.resolve(), audit_dir.resolve()
    journal_path = root / "configs/public_kinetics_admissions.json"
    policy_path = root / "configs/external_data_blockers.json"
    journal, policies, review = read(journal_path), read(policy_path), read(review_path)
    policy = next(w for w in policies["workstreams"] if w["id"] == "absolute_kinetics_expansion")
    if journal["current"] != policy["current"]:
        raise ValueError("current admission and quality state disagree")
    reviews = policy.get("quality_review_journals")
    if reviews is None:
        reviews = [policy["quality_review_journal"]] if policy.get("quality_review_journal") else []
    relative_review = review_path.relative_to(root).as_posix()
    if relative_review in reviews:
        raise ValueError("quality review already finalized")
    register = root / "artifacts/external/pool-quality-register-20261005/records.json"
    inherited = read(register)
    for name in reviews:
        inherited = apply_inherited_holds(root, inherited, root / name)
    apply_inherited_holds(root, inherited, review_path)
    held = {(r["source_id"], r["candidate_id"]) for r in review["records"]}
    audit_path = audit_dir / "readiness-audit.json"
    audit = read(audit_path)
    if (any(s["blockers"] for s in audit["sources"])
            or audit["mmseqs"]["observed_version"] != "5d152c612b6ad2a56f657b7a02c127eceaea2a75"):
        raise ValueError("global source or version blockers")
    manifest_path = root / audit["quality_selection"]["manifest"]
    manifest = read(manifest_path)
    if (sha(manifest_path) != audit["quality_selection"]["sha256"]
            or manifest.get("preview_quality_review") != relative_review
            or not any(i["path"] == relative_review and i["sha256"] == sha(review_path)
                       for i in manifest["inputs"])):
        raise ValueError("global audit does not bind the proposed quality review")
    mapping_path = audit_dir / "global-accepted-mapping.csv"
    if sha(mapping_path) != audit["artifacts"]["mapping_manifest_sha256"]:
        raise ValueError("global mapping changed")
    previous_audit_path = root / journal["global_readiness_audit"]
    if sha(previous_audit_path) != journal["global_readiness_audit_sha256"]:
        raise ValueError("previous global audit changed")
    previous_mapping_path = previous_audit_path.parent / "global-accepted-mapping.csv"
    if sha(previous_mapping_path) != read(previous_audit_path)["artifacts"]["mapping_manifest_sha256"]:
        raise ValueError("previous global mapping changed")
    previous = kept(previous_mapping_path)
    current_ids = kept(mapping_path)
    if previous - current_ids != held or current_ids - previous:
        raise ValueError("global mapping delta is not exactly the reviewed holds")
    public_ids = {(r["source_id"], r["candidate_id"]) for r in journal["records"]}
    if not public_ids <= current_ids:
        raise ValueError("finalized public additions unexpectedly dropped")
    c = audit["counts"]
    current = {"records": c["records_after_global_family_cap"], "global_families": c["global_families"],
               "unique_substrates": c["substrates_after_global_family_cap"]}
    if current["records"] != policy["current"]["records"] - len(held) or len(current_ids) != current["records"]:
        raise ValueError("quality count delta disagrees with reviewed identities")
    old_sha = sha(journal_path)
    snapshot = root / "artifacts/external/public-database-pilot-20261118/admission-journal-snapshots" / (old_sha + ".json")
    snapshot.parent.mkdir(exist_ok=True)
    if not snapshot.exists():
        snapshot.write_bytes(journal_path.read_bytes())
    reviews = [*reviews, relative_review]
    journal.pop("quality_review_journal", None)
    journal.pop("quality_review_journal_sha256", None)
    journal.update(current=current, updated_on=review["reviewed_on"],
        global_readiness_audit=audit_path.relative_to(root).as_posix(), global_readiness_audit_sha256=sha(audit_path),
        previous_journal_snapshot=snapshot.relative_to(root).as_posix(), quality_review_journals=reviews,
        quality_review_journal_sha256={name: sha(root / name) for name in reviews})
    policy.pop("quality_review_journal", None)
    policy.update(current=current, quality_review_journals=reviews,
        latest_quality_aware_global_audit=audit_path.relative_to(root).as_posix(),
        quality_hold={"records": policy["quality_hold"]["records"] + len(held),
                      "reason": "Original holds plus evidence-bound inherited quality reviews; historical source labels preserved"},
        minimum_external_delta={"records": max(0, 300-current["records"]),
            "new_global_families": max(0, 30-current["global_families"]), "unique_substrates": max(0, 50-current["unique_substrates"])})
    journal_path.write_text(json.dumps(journal, indent=2) + "\n", encoding="utf-8")
    policy_path.write_text(json.dumps(policies, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    receipt = {"newly_admitted_records": 0, "new_quality_holds": len(held), "held_ids": sorted(held),
        "current": current, "remaining": policy["minimum_external_delta"], "review_sha256": sha(review_path),
        "global_audit_sha256": sha(audit_path), "previous_admission_journal_sha256": old_sha,
        "admission_journal_sha256": sha(journal_path), "original_quality_register_sha256": sha(register),
        "source_labels_modified": False, "historical_v12_modified": False, "predictions_permitted": False}
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return {k: v for k, v in receipt.items() if k != "held_ids"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--review", type=Path, required=True)
    parser.add_argument("--audit-dir", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(finalize(Path(__file__).resolve().parents[1], args.review, args.audit_dir, args.receipt), indent=2))
