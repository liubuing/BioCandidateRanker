"""Bind inherited quality dispositions to current source rows and write an operational worklist.

Does not admit new measurements, change labels, or authorize model evaluation.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from decimal import Decimal
from pathlib import Path


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def apply_inherited_holds(root: Path, records: list[dict], review_path: Path) -> list[dict]:
    """Apply evidence-bound holds without rewriting historical labels or dispositions."""
    review = json.loads(review_path.read_text(encoding="utf-8"))
    if review.get("schema_version") != 1 or review.get("predictions_permitted") is not False:
        raise ValueError("invalid quality-review contract")
    result = [dict(record) for record in records]
    by_id = {(r["source_id"], r["candidate_id"]): r for r in result}
    seen = set()
    for amendment in review["records"]:
        key = amendment["source_id"], amendment["candidate_id"]
        if key in seen or key not in by_id:
            raise ValueError("duplicate or unknown quality-review identity")
        seen.add(key)
        record = by_id[key]
        if (record["absolute_status"] != "carry_forward_pass"
                or amendment.get("absolute_status") != "pending"
                or not amendment.get("absolute_reasons")):
            raise ValueError("quality reviews can only add evidence-based inherited holds")
        if Decimal(record["original_kcat_s_1"]) != Decimal(amendment["original_kcat_s_1"]):
            raise ValueError("quality review cannot change an original label")
        table = root / "artifacts/external/temporal-absolute-kinetics" / key[0] / "candidate_records.csv"
        if sha(table) != amendment["candidate_csv_sha256"]:
            raise ValueError("quality-review source table changed")
        evidence = amendment.get("evidence_sha256", {})
        if not evidence or any(sha(root / path) != expected for path, expected in evidence.items()):
            raise ValueError("quality-review evidence changed or missing")
        record.update(absolute_status="pending", absolute_reasons=amendment["absolute_reasons"])
    return result


def prepare(root: Path, preview_quality_review: Path | None = None) -> dict:
    register = root / "artifacts/external/pool-quality-register-20261005/records.json"
    report_path = root / "artifacts/data-pool-management/report.json"
    blockers = root / "configs/external_data_blockers.json"
    records = json.loads(register.read_text(encoding="utf-8"))
    report = json.loads(report_path.read_text(encoding="utf-8"))
    policy = next(s for s in json.loads(blockers.read_text(encoding="utf-8"))["workstreams"]
                  if s["id"] == "absolute_kinetics_expansion")
    extra_inputs = []
    additions = []
    quality_reviews = policy.get("quality_review_journals")
    if quality_reviews is None:
        quality_reviews = [policy["quality_review_journal"]] if policy.get("quality_review_journal") else []
    if len(quality_reviews) != len(set(quality_reviews)):
        raise ValueError("duplicate quality-review journals")
    for review in quality_reviews:
        quality_review_path = root / review
        records = apply_inherited_holds(root, records, quality_review_path)
        extra_inputs.append(quality_review_path)
    if preview_quality_review is not None:
        records = apply_inherited_holds(root, records, preview_quality_review)
        extra_inputs.append(preview_quality_review)
    if policy.get("admission_journal"):
        journal_path = root / policy["admission_journal"]
        journal = json.loads(journal_path.read_text(encoding="utf-8"))
        journal_reviews = journal.get("quality_review_journals")
        if journal_reviews is None:
            journal_reviews = ([journal["quality_review_journal"]]
                               if journal.get("quality_review_journal") else [])
        review_hashes = journal.get("quality_review_journal_sha256", {})
        if isinstance(review_hashes, str) and len(journal_reviews) == 1:
            review_hashes = {journal_reviews[0]: review_hashes}
        if (not isinstance(review_hashes, dict) or journal_reviews != quality_reviews
                or set(review_hashes) != set(quality_reviews)):
            raise ValueError("admission journal quality-review identities disagree with policy")
        if any(sha(root / path) != review_hashes[path] for path in quality_reviews):
            raise ValueError("finalized quality-review journal changed")
        global_path = root / journal["global_readiness_audit"]
        if sha(global_path) != journal["global_readiness_audit_sha256"]:
            raise ValueError("admission journal global audit changed")
        if journal["current"] != policy["current"]:
            raise ValueError("admission journal and current pool counts disagree")
        additions = journal["records"]
        for record in additions:
            source_dir = root / "artifacts/external/temporal-absolute-kinetics" / record["source_id"]
            if (sha(source_dir / "candidate_records.csv") != record["candidate_csv_sha256"]
                    or sha(source_dir / "homology-audit.json") != record["source_audit_sha256"]):
                raise ValueError("admitted source evidence changed")
            if record["absolute_status"] != "carry_forward_pass":
                raise ValueError("admission journal contains a non-admitted record")
        records.extend(additions)
        extra_inputs.extend([journal_path, global_path])
    for key in ("public_primary_review_queue", "public_source_review_ledger"):
        if policy.get(key):
            extra_inputs.append(root / policy[key])
    source_tables = {}
    identities = []
    seen = set()
    for record in records:
        source = record["source_id"]
        candidate = record["candidate_id"]
        if (source, candidate) in seen:
            raise ValueError(f"duplicate quality-register identity: {source}/{candidate}")
        seen.add((source, candidate))
        if source not in source_tables:
            table_path = root / "artifacts/external/temporal-absolute-kinetics" / source \
                / "candidate_records.csv"
            with table_path.open(encoding="utf-8-sig", newline="") as handle:
                rows = list(csv.DictReader(handle))
            if len({r["candidate_id"] for r in rows}) != len(rows):
                raise ValueError(f"duplicate candidate IDs: {source}")
            source_tables[source] = {r["candidate_id"]: r for r in rows}
            identities.append({"path": table_path.relative_to(root).as_posix(),
                               "sha256": sha(table_path)})
        row = source_tables[source][candidate]
        if row["status_at_normalization"] != "accepted_homology_cold_pool":
            raise ValueError(f"historical source admission changed: {source}/{candidate}")
        if Decimal(row["kcat_s-1"]) != Decimal(record["original_kcat_s_1"]):
            raise ValueError(f"source value changed: {source}/{candidate}")
    counts = Counter(r["absolute_status"] for r in records)
    if set(counts) - {"carry_forward_pass", "pending"}:
        raise ValueError("unknown quality status")
    if (len(records) != policy["historical_pool"]["records"] + len(additions)
            or (preview_quality_review is None and (
                counts["carry_forward_pass"] != policy["current"]["records"]
                or counts["pending"] != policy["quality_hold"]["records"]))):
        raise ValueError("quality register and blocker counts disagree")
    manifest = {
        "schema_version": 1, "scope": "Inherited dispositions, explicit evidence-bound quality amendments and finalized admissions; not a blanket re-review",
        "predictions_permitted": False, "source_tables": sorted(identities, key=lambda x: x["path"]),
        "inputs": [{"path": p.relative_to(root).as_posix(), "sha256": sha(p)}
                   for p in (register, blockers, report_path, *extra_inputs)],
        "counts": {"carry_forward_pass": counts["carry_forward_pass"], "pending": counts["pending"]},
        "carry_forward": [{"source_id": r["source_id"], "candidate_id": r["candidate_id"]}
                          for r in records if r["absolute_status"] == "carry_forward_pass"],
        "held": [{"source_id": r["source_id"], "candidate_id": r["candidate_id"],
                  "reasons": r["absolute_reasons"]}
                 for r in records if r["absolute_status"] == "pending"],
        "remaining": policy["minimum_external_delta"],
    }
    if preview_quality_review is not None:
        manifest["preview_quality_review"] = preview_quality_review.relative_to(root).as_posix()
        manifest["remaining"] = dict(manifest["remaining"], records=max(
            0, policy.get("required", {}).get("records", 300) - counts["carry_forward_pass"]))
    queue = {
        "schema_version": 1, "predictions_permitted": False,
        "public_primary_review_queue": policy.get("public_primary_review_queue"),
        "public_source_review_ledger": policy.get("public_source_review_ledger"),
        "pending_source_directories": [s["source_id"] for s in report["sources"]
                                       if s["layer"] == "pending"],
        "supporting_material_directories": report.get("supporting_materials", []),
        "priority_evidence_tasks": [
            {"topic": "CtNDT eight held rows", "action": "Resolve repeat-count and table/figure conflicts; retain holds until new evidence",
             "evidence": "docs/POOL_QUALITY_REGISTER_20261005_CN.md"},
            {"topic": "LcOe 229 / PMC11312515", "action": "Resolve assayed construct versus GenBank/PDB discrepancies; three staged rows remain unadmitted",
             "evidence": "docs/SMALL_MOLECULE_FOLLOWUP_20261007_CN.md"},
            {"topic": "CaCA and PSA_Lip", "action": "Resolve deposited-loop conflict and mature-chain boundary respectively; do not infer missing constructs",
             "evidence": "docs/TARGETED_FOLLOWUP_20261004_CN.md"},
            {"topic": "Ranking campaigns", "action": "Close existing comparability and error-definition gaps; freeze a statistical plan before any evaluation",
             "evidence": "docs/RANKING_CANDIDATES_REVIEW_20261006_CN.md"}
        ],
        "stop_rule": "Without new evidence, retain the documented gap and stop repeating the same review. No model-based acceptance.",
    }
    for review in quality_reviews:
        queue["priority_evidence_tasks"].append({
            "topic": "Additional inherited quality holds",
            "action": "Use the versioned review's per-record reasons; reopen only on new evidence. Preserve historical source rows.",
            "evidence": review,
        })
    output = root / "artifacts/data-pool-management"
    payload = json.dumps(manifest, ensure_ascii=False, sort_keys=True, indent=2) + "\n"
    target = output / "quality-manifests" / (hashlib.sha256(payload.encode()).hexdigest() + ".json")
    target.parent.mkdir(exist_ok=True)
    if not target.exists():
        target.write_text(payload, encoding="utf-8")
    queue["quality_manifest"] = target.relative_to(root).as_posix()
    if preview_quality_review is None:
        (output / "worklist.json").write_text(json.dumps(queue, ensure_ascii=False, indent=2) + "\n",
                                              encoding="utf-8")
    return {"counts": manifest["counts"], "pending_sources": len(queue["pending_source_directories"]),
            "quality_manifest": queue["quality_manifest"], "predictions_permitted": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--preview-quality-review", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    preview = (root / args.preview_quality_review).resolve() if args.preview_quality_review else None
    print(json.dumps(prepare(root, preview), indent=2))
