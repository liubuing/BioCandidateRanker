"""Audit sequence and pair overlap between the UniKP development corpus and CatPred-DB.

治理角色: this is the precondition gate for any CatPred-DB training integration.
It never modifies either source. Keys are exact-match only: whitespace-stripped
uppercase sequences and RDKit canonical substrate SMILES (UniKP `Smiles`;
CatPred `substrate_smiles` for Km and `reactant_smiles` for kcat). Nothing is
fuzzy-matched; unparseable structures are counted and excluded from pair keys.

中文：审计 UniKP 开发语料与 CatPred-DB 之间的序列与酶-底物对重叠。键仅取精确匹配：
去空白大写序列与 RDKit 规范化底物 SMILES；不解析的结构计入失败数并从对键中排除。
"""

from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
UNIKP_PATH = Path(
    "C:/biological/Metabolic model prediction/Integrated_Yeast_MetaTwin_Deployment/"
    "04_prediction_plugins/UniKP/datasets/Kcat_combination_0918_wildtype_mutant.json"
)
CATPRED = ROOT / "artifacts" / "external" / "catpred-db"
OUT = CATPRED / "overlap-audit.json"


def canon(smiles: str) -> str | None:
    """Return RDKit canonical SMILES, or None when unparseable."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol is not None else None


def seq_key(sequence: str) -> str:
    return "".join(sequence.split()).upper()


def log10_or_none(value: str, unit: str) -> float | None:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if v <= 0:
        return None
    if unit and unit not in {"s^(-1)", "s-1", "s^-1", "1/s"}:
        return None
    return __import__("math").log10(v)


def main() -> int:
    if not UNIKP_PATH.is_file():
        print(json.dumps({"valid": False, "issue": f"missing UniKP source: {UNIKP_PATH}"}))
        return 1

    # --- load UniKP corpus ---
    unikp = json.loads(UNIKP_PATH.read_text(encoding="utf-8"))
    unikp_pairs: set[tuple[str, str]] = set()
    unikp_seqs: set[str] = set()
    unikp_values: dict[tuple[str, str], list[float]] = defaultdict(list)
    unikp_smiles_fail = 0
    unikp_value_fail = 0
    for row in unikp:
        s = seq_key(row.get("Sequence") or "")
        c = canon(row.get("Smiles") or "")
        if not s:
            continue
        unikp_seqs.add(s)
        if c is None:
            unikp_smiles_fail += 1
            continue
        lv = log10_or_none(row.get("Value"), row.get("Unit") or "")
        if lv is None:
            unikp_value_fail += 1
            continue
        pair = (s, c)
        unikp_pairs.add(pair)
        unikp_values[pair].append(lv)

    # --- load CatPred-DB ---
    catpred: dict[str, dict] = {}
    for endpoint, folder, smiles_col in (
        ("kcat", "kcat", "reactant_smiles"),
        ("km", "km", "substrate_smiles"),
    ):
        stats = {
            "rows": 0,
            "parse_failures": 0,
            "sequence_overlap_rows": 0,
            "pair_overlap_rows": 0,
            "unique_sequences": set(),
            "unique_pairs": set(),
            "overlap_pairs": set(),
            "overlap_seq_only": set(),
            "value_agreement_abs_diff": [],
        }
        for split in ("train", "val", "test"):
            path = CATPRED / folder / f"{folder}_{split}.csv"
            with open(path, encoding="utf-8-sig", newline="") as fh:
                for row in csv.DictReader(fh):
                    stats["rows"] += 1
                    s = seq_key(row.get("sequence") or "")
                    c = canon(row.get(smiles_col) or "")
                    lv = None
                    try:
                        lv = float(row.get("log10_value"))
                    except (TypeError, ValueError):
                        pass
                    if not s:
                        continue
                    in_unikp_seq = s in unikp_seqs
                    if in_unikp_seq:
                        stats["sequence_overlap_rows"] += 1
                        stats["overlap_seq_only"].add(s)
                    if c is None:
                        stats["parse_failures"] += 1
                        continue
                    stats["unique_sequences"].add(s)
                    pair = (s, c)
                    stats["unique_pairs"].add(pair)
                    if pair in unikp_pairs:
                        stats["pair_overlap_rows"] += 1
                        stats["overlap_pairs"].add(pair)
                        # The UniKP corpus is kcat-only. For kcat rows an overlap is a
                        # candidate duplicate measurement, so values are comparable.
                        # For Km rows an overlap only means the pair also has a UniKP
                        # kcat entry: complementary endpoint, no value comparison.
                        if endpoint == "kcat" and lv is not None:
                            ref = statistics.median(unikp_values[pair])
                            stats["value_agreement_abs_diff"].append(abs(lv - ref))
        catpred[endpoint] = {
            "rows": stats["rows"],
            "parse_failures": stats["parse_failures"],
            "unique_sequences": len(stats["unique_sequences"]),
            "unique_pairs": len(stats["unique_pairs"]),
            "sequence_overlap_rows": stats["sequence_overlap_rows"],
            "sequence_overlap_unique": len(stats["overlap_seq_only"]),
            "pair_overlap_rows": stats["pair_overlap_rows"],
            "pair_overlap_unique": len(stats["overlap_pairs"]),
            "value_agreement": {
                "n_pairs_compared": len(stats["value_agreement_abs_diff"]),
                "median_abs_log10_diff": (
                    statistics.median(stats["value_agreement_abs_diff"])
                    if stats["value_agreement_abs_diff"] else None
                ),
                "fraction_within_0.1_log": (
                    sum(1 for d in stats["value_agreement_abs_diff"] if d <= 0.1)
                    / len(stats["value_agreement_abs_diff"])
                ) if stats["value_agreement_abs_diff"] else None,
                "interpretation": (
                    "kcat-only: pairs within 0.1 log10 of the UniKP median are consistent with the same underlying measurement"
                    if endpoint == "kcat"
                    else "not computed: UniKP is kcat-only, so a Km overlap marks a complementary endpoint (pair has UniKP kcat), not a duplicate measurement"
                ),
            },
        }

    # per-split overlap for the independent-test question
    per_split = {}
    for endpoint, folder, smiles_col in (
        ("kcat", "kcat", "reactant_smiles"),
        ("km", "km", "substrate_smiles"),
    ):
        per_split[endpoint] = {}
        for split in ("train", "val", "test"):
            pairs_hit = 0
            rows = 0
            with open(CATPRED / folder / f"{folder}_{split}.csv", encoding="utf-8-sig", newline="") as fh:
                for row in csv.DictReader(fh):
                    s = seq_key(row.get("sequence") or "")
                    c = canon(row.get(smiles_col) or "")
                    if not s or c is None:
                        continue
                    rows += 1
                    if (s, c) in unikp_pairs:
                        pairs_hit += 1
            per_split[endpoint][split] = {"rows_with_both_keys": rows, "pair_overlap_rows": pairs_hit}

    result = {
        "schema_version": 1,
        "audited_on": "2026-11-09",
        "purpose": "precondition gate for CatPred-DB training integration",
        "match_policy": "exact keys only: whitespace-stripped uppercase sequence x RDKit canonical SMILES; no fuzzy matching",
        "unikp_side": {
            "rows": len(unikp),
            "unique_sequences": len(unikp_seqs),
            "unique_pairs": len(unikp_pairs),
            "smiles_parse_failures": unikp_smiles_fail,
            "rejected_values": unikp_value_fail,
            "note": "values kept only in s^-1 units; UniKP corpus is kcat-only",
        },
        "catpred_side": catpred,
        "catpred_per_split_pair_overlap": per_split,
        "governance_reading": {
            "independent_test_rule": "CatPred test rows whose sequence or (sequence, substrate) pair exists in the UniKP development corpus cannot be claimed as homology-cold external test while UniKP-trained checkpoints are in scope; sequence-level overlap is the stronger leak and requires MMseqs2 family control on top of pair accounting",
            "kcat_duplicate_rule": "CatPred kcat rows overlapping UniKP pairs with |delta log10| <= 0.1 are candidate duplicate measurements of the same underlying literature row; keep or drop per a frozen protocol decision, never silently",
            "km_complement_rule": "CatPred Km rows sharing a pair with UniKP add a complementary endpoint (UniKP has no Km); they are new label content, not duplicates, but remain sequence-level non-independent",
        },
    }
    OUT.write_text(json.dumps(result, indent=1), encoding="utf-8")
    summary = {
        "unikp_pairs": len(unikp_pairs),
        "unikp_seqs": len(unikp_seqs),
        "kcat": {k: v for k, v in catpred["kcat"].items() if k != "value_agreement"},
        "km": {k: v for k, v in catpred["km"].items() if k != "value_agreement"},
        "kcat_value_agreement": catpred["kcat"]["value_agreement"],
        "km_value_agreement": catpred["km"]["value_agreement"],
        "per_split": per_split,
        "output": str(OUT),
    }
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
