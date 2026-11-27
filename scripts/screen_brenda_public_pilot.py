"""Stage recent BRENDA turnover annotations, without asserting experimental eligibility."""
from __future__ import annotations

import hashlib
import json
import re
import tarfile
from collections import Counter
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/external/public-database-pilot-20261118"


def screen(data: dict) -> tuple[list, dict]:
    rows = []
    stats = Counter()
    references = {}
    for ec, enzyme in data["data"].items():
        for index, row in enumerate(enzyme.get("turnover_number", [])):
            stats["all_turnover_annotations"] += 1
            cited = [enzyme.get("reference", {}).get(str(i), {})
                     for i in row.get("references", [])]
            recent = [r for r in cited if isinstance(r.get("year"), int) and r["year"] >= 2023]
            if not recent:
                continue
            stats["recent_reference_annotations"] += 1
            match = re.fullmatch(r"\s*([+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\{(.+)\}\s*",
                                 row.get("value", ""))
            proteins = [enzyme.get("protein", {}).get(str(p), {}) for p in row.get("proteins", [])]
            entry = {"candidate_id": f"brenda-2026.1-{ec}-turnover-{index}", "ec": ec,
                     "source_pointer": f"/data/{ec}/turnover_number/{index}",
                     "raw_annotation": row, "all_references": cited,
                     "recent_references": recent, "protein_metadata": proteins,
                     "scalar_positive_value": bool(match and Decimal(match[1]).is_finite()
                                                   and Decimal(match[1]) > 0),
                     "parsed_value": match[1] if match else None,
                     "substrate_name": match[2] if match else None,
                     "all_references_recent": bool(cited) and len(recent) == len(cited),
                     "admission_status": "unreviewed_database_candidate",
                     "unresolved": ["primary-source measurement and assay review", "exact assayed sequence",
                                    "defined substrate structure", "development homology and exact overlap"]}
            rows.append(entry)
            stats["scalar_positive_recent_annotations"] += entry["scalar_positive_value"]
            stats["mixed_or_unknown_date_reference_annotations"] += not entry["all_references_recent"]
            for reference in recent:
                key = str(reference.get("pmid") or f"{ec}:{reference.get('id')}")
                references.setdefault(key, {"reference": reference, "ecs": set(), "annotations": 0})
                references[key]["ecs"].add(ec)
                references[key]["annotations"] += 1
    stats["recent_ec_classes"] = len({r["ec"] for r in rows})
    stats["recent_reference_groups"] = len(references)
    stats["newly_admitted_records"] = 0
    sources = [{**v, "ecs": sorted(v["ecs"]), "reference_key": k} for k, v in references.items()]
    return rows, {"counts": dict(stats), "source_groups": sources}


def main():
    archive = OUT / "brenda_2026_1.official.json.tar.gz"
    with tarfile.open(archive) as handle:
        member = next(m for m in handle if m.isfile() and m.name.endswith(".json"))
        with handle.extractfile(member) as stream:
            data = json.load(stream)
    rows, report = screen(data)
    report.update(release=data["release"], schema_version=data["version"],
                  archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                  claim_boundary="Database annotation candidates only; EC classes are not MMseqs families; no predictions or admissions")
    (OUT / "brenda-recent-candidates.jsonl").write_text(
        "".join(json.dumps(r, ensure_ascii=False) + "\n" for r in rows), encoding="utf-8")
    (OUT / "brenda-screen.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n",
                                           encoding="utf-8")
    print(json.dumps(report["counts"], indent=2))


if __name__ == "__main__":
    main()
