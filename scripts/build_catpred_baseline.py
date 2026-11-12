"""Build the CatPred-DB standalone kcat baseline package.

治理角色: converts the acquired CatPred-DB kcat splits (train/val/test CSVs)
into strict v1 normalized-kinetics JSONL plus the identity manifest and the
frozen split manifest the train CLI requires. The source CSVs are read-only
inputs; outputs live under artifacts/catpred-baseline/. The CatPred val split
maps to the project's "validation" partition name. Km splits are not converted
here: UniKP has no Km, so the standalone kcat baseline never mixes endpoints.

Rows keep temperature and pH as extra JSON fields. The strict v1 adapter
ignores them; a future contract v2 reader may promote them to model inputs
without rebuilding this file.

中文：把已入库的 CatPred-DB kcat 分片转换为严格 v1 normalized-kinetics JSONL,
并生成训练 CLI 所需的身份清单与冻结划分清单。源 CSV 只读；输出位于
artifacts/catpred-baseline/。CatPred 的 val 分片映射为项目的 validation 分区。
Km 分片不在此转换：UniKP 无 Km,独立 kcat 基线不混用端点。行内保留
temperature 与 pH 字段供未来契约 v2 使用。
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.data.manifest import build_manifest  # noqa: E402

CATPRED = ROOT / "artifacts" / "external" / "catpred-db"
OUT = ROOT / "artifacts" / "catpred-baseline"
SPLIT_MAP = {"train": "train", "val": "validation", "test": "test"}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    jsonl_path = OUT / "kcat-normalized.jsonl"
    rows_written = 0
    per_split = {"train": 0, "validation": 0, "test": 0}
    with jsonl_path.open("w", encoding="utf-8") as out, \
            open(CATPRED / "kcat" / "kcat_train.csv", encoding="utf-8-sig", newline="") as fh:
        writer_ended = False
        for split_csv in ("train", "val", "test"):
            with open(CATPRED / "kcat" / f"kcat_{split_csv}.csv", encoding="utf-8-sig", newline="") as src:
                reader = csv.DictReader(src)
                for row in reader:
                    sequence = (row.get("sequence") or "").strip()
                    smiles = (row.get("reactant_smiles") or "").strip()
                    try:
                        log10_value = float(row["log10_value"])
                    except (KeyError, TypeError, ValueError):
                        continue
                    if not sequence or not smiles:
                        continue
                    split = SPLIT_MAP[split_csv]
                    record = {
                        "schema_version": 1,
                        "sequence": sequence,
                        "substrate_smiles": smiles,
                        "organism": "",
                        "ec": (row.get("ec") or "").strip(),
                        "enzyme_type": "wildtype",
                        "substrate_name": "",
                        "reaction": (row.get("reaction_smiles") or "").strip(),
                        "source_dataset": "catpred-db",
                        "source_row": rows_written,
                        "split": split,
                        "labels": {
                            "log10_kcat": {
                                "value": log10_value,
                                "unit": "log10(s^-1)",
                                "evidence": "direct",
                                "provenance": {
                                    "source": "RosettaCommons/CatPred-DB (CC-BY-4.0)",
                                    "upstream_split": split_csv,
                                    "uniprot": (row.get("uniprot") or "").strip(),
                                    "sequence_source": (row.get("sequence_source") or "").strip(),
                                    "temperature_C": (row.get("temperature") or "").strip(),
                                    "ph": (row.get("ph") or "").strip(),
                                    "taxonomy_id": (row.get("taxonomy_id") or "").strip(),
                                },
                            }
                        },
                    }
                    out.write(json.dumps(record, ensure_ascii=False) + "\n")
                    rows_written += 1
                    per_split[split] += 1
                    writer_ended = True
        if not writer_ended:
            print("no rows written; aborting")
            return 1

    identity = build_manifest(jsonl_path)
    manifest_path = OUT / "kcat-manifest.json"
    manifest_path.write_text(
        json.dumps({"identity": {
            "sha256": identity.sha256,
            "size_bytes": identity.size_bytes,
            "row_count": identity.row_count,
        }}, indent=1),
        encoding="utf-8")

    split_rows = []
    with jsonl_path.open(encoding="utf-8") as fh:
        for line_number, line in enumerate(fh):
            record = json.loads(line)
            split_rows.append({"source_row": record["source_row"], "split": record["split"]})
    split_manifest = {
        "format_version": 1,
        "parameters": {
            "source_identity": {
                "sha256": identity.sha256,
                "size_bytes": identity.size_bytes,
                "row_count": identity.row_count,
            },
            "method": "CatPred-DB official stage splits, val mapped to validation",
            "source": "artifacts/external/catpred-db (see acquisition_manifest.json)",
        },
        "rows": split_rows,
        "split_counts": per_split,
    }
    (OUT / "kcat-split.json").write_text(json.dumps(split_manifest, indent=1), encoding="utf-8")

    print(json.dumps({
        "jsonl": str(jsonl_path),
        "rows": rows_written,
        "split_counts": per_split,
        "identity": {"sha256": identity.sha256, "size_bytes": identity.size_bytes},
        "manifest": str(manifest_path),
        "split_manifest": str(OUT / "kcat-split.json"),
    }, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
