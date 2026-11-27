"""Flag discovery fragments for construct review without changing admission decisions."""
from __future__ import annotations

import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"


def sequence_id(sequence: str) -> str:
    return "catlog-ref-" + hashlib.sha256(sequence.encode("ascii")).hexdigest()[:20]


def audit_rows(rows, searched_ids, hits):
    """A short construct can be legitimate; a longer reference hit is only a review flag."""
    flagged = []
    for row in rows:
        sequence = row.get("sequence") or ""
        reference = row.get("wild_type_sequence") or ""
        if not sequence or not reference or len(sequence) >= .8 * len(reference) or sequence not in reference:
            continue
        ref_id = sequence_id(reference)
        matches = hits.get(ref_id, [])
        result = ("reference_homology_hit" if matches else
                  "reference_no_hit" if ref_id in searched_ids else "reference_not_screened")
        flagged.append({
            "record_key": row["record_key"], "pmcid": row.get("resolved_pmcid"),
            "pmid": row.get("resolved_pmid"), "doi": row.get("resolved_doi"),
            "query_length": len(sequence), "wild_type_length": len(reference),
            "query_fraction_of_wild_type": len(sequence) / len(reference),
            "database_construct_note": row.get("sequence_variant_note"),
            "full_reference_sequence_id": ref_id, "full_reference_screen": result,
            "full_reference_hits": matches,
            "disposition": "construct_reconciliation_required_not_automatic_exclusion",
        })
    return flagged


def main():
    candidates = PILOT / "catlog-no-hit-recent-candidates.jsonl"
    query_path = PILOT / "catlog-reference-queries.fasta"
    hit_path = PILOT / "catlog-reference-hits.tsv"
    log_path = PILOT / "catlog-reference-homology.log"
    target_path = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
    log = log_path.read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("cached reference-screen version differs from the frozen version")
    if hashlib.sha256(target_path.read_bytes()).hexdigest() != TARGET_SHA:
        raise ValueError("development reference target changed")
    searched_ids = {line[1:] for line in query_path.read_text(encoding="ascii").splitlines()
                    if line.startswith(">")}
    hits = defaultdict(list)
    for line in hit_path.read_text(encoding="ascii").splitlines():
        query, target, identity, query_coverage, target_coverage = line.split("\t")
        hits[query].append({"target": target, "identity": float(identity),
                            "query_coverage": float(query_coverage),
                            "target_coverage": float(target_coverage)})
    rows = [json.loads(line) for line in candidates.read_text(encoding="utf-8").splitlines()]
    flagged = audit_rows(rows, searched_ids, hits)
    group_counts = Counter((r["pmid"], r["pmcid"]) for r in flagged)
    inputs = [candidates, query_path, hit_path, log_path, target_path]
    report = {
        "schema_version": 1, "audited_on": "2026-11-20",
        "scope": "Discovery sequence-fragment triage; neither an exact-construct homology gate nor admissions",
        "cached_reference_screen_version": VERSION,
        "input_sha256": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in inputs},
        "candidate_annotations": len(rows), "flagged_annotations": len(flagged),
        "flagged_source_groups": len(group_counts),
        "full_reference_screen_counts": dict(Counter(r["full_reference_screen"] for r in flagged)),
        "rows": flagged, "newly_admitted_records": 0, "predictions_permitted": False,
        "interpretation": "Legitimate isolated domains also trigger this length flag. Do not remove or repair sequences automatically. A hit for a full precursor does not by itself prove a hit for its measured domain.",
    }
    output = PILOT / "catlog-reference-fragment-audit-20261120.json"
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("flagged_annotations", "flagged_source_groups",
                                           "full_reference_screen_counts", "newly_admitted_records")}))


if __name__ == "__main__":
    main()
