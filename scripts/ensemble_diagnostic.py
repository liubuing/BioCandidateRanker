"""Ensemble test-split predictions from the three draft checkpoints.

Averages per-row means from the chunk-transformer reference, the unfrozen
ESM-2 t12, and the conditional (v2) model on the CatPred-DB kcat test split,
and reports ensemble metrics against each member. Diagnostic only: no claim.

中文: 在 CatPred-DB kcat test 分片上把参照、解冻、条件化三个模型的逐行均值做平均,
报告集成指标与成员对比。仅诊断,无声明。
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from biocandidate.data.collate import EnzymeSubstrateCollator  # noqa: E402
from biocandidate.data.schema import EnzymeSubstrateRecord, EvidenceTier  # noqa: E402
from biocandidate.training import load_checkpoint  # noqa: E402

import train_conditional_kcat as ck  # noqa: E402

CATPRED = ROOT / "artifacts" / "external" / "catpred-db"
RUNS = ROOT / "artifacts" / "catpred-baseline" / "draft-runs"


def _optional_float(value):
    if value in ("", "NaN", "nan", None):
        return None
    return float(value)


def test_records():
    rows = []
    with open(CATPRED / "kcat" / "kcat_test.csv", encoding="utf-8-sig", newline="") as fh:
        for i, row in enumerate(csv.DictReader(fh)):
            try:
                value = float(row["log10_value"])
            except (TypeError, ValueError):
                continue
            rows.append((row, value, i, _optional_float(row.get("temperature")),
                         _optional_float(row.get("ph"))))
    return rows


def make_record(row, index):
    return EnzymeSubstrateRecord(
        sequence=(row.get("sequence") or "").strip(),
        substrate_smiles=(row.get("reactant_smiles") or "").strip(),
        organism="", ec=(row.get("ec") or "").strip(), enzyme_type="wildtype",
        candidate_id=f"cpd-{index}", substrate_name="", reaction=(row.get("reaction_smiles") or "").strip(),
        evidence_tier=EvidenceTier.DIRECT, source_dataset="catpred-db",
        source_row=index, split="test", kinetic_label_metadata=(),
        log10_kcat=None, log10_km=None, log10_kcat_per_km=None)


def predict_member(model, collator, records, device, conditions=None):
    model.eval()
    means = []
    with torch.no_grad():
        for start in range(0, len(records), 64):
            chunk = records[start:start + 64]
            batch = collator(chunk)
            if conditions is not None:
                model.context._conditions = conditions[start:start + 64].to(device)
                for key in list(batch):
                    batch[key] = batch[key].to(device)
            else:
                for key in list(batch):
                    batch[key] = batch[key].to(device)
            output = model(batch)
            if conditions is not None:
                model.context._conditions = None
            means.append(output["mean"][:, 0].cpu())
    return torch.cat(means)


def metrics(mean, y):
    resid = mean - y
    rmse = math.sqrt(torch.mean(resid ** 2).item())
    mae = torch.mean(resid.abs()).item()
    import numpy as np
    pearson = float(np.corrcoef(mean.numpy(), y.numpy())[0, 1])
    return {"rmse": round(rmse, 4), "mae": round(mae, 4), "pearson": round(pearson, 4)}


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--conditional-checkpoint",
        type=Path,
        default=ROOT / "artifacts" / "catpred-baseline" / "conditional-seed42" / "best.pt",
    )
    parser.add_argument("--allow-retracted", action="store_true",
                        help="score a checkpoint listed in configs/catpred_retractions.json")
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    data = test_records()
    records = [make_record(row, i) for row, _, i, _, _ in data]
    y = torch.tensor([v for _, v, _, _, _ in data], dtype=torch.float32)
    collator = EnzymeSubstrateCollator(context_buckets=4096, fba_context_dim=8,
                                       task_names=("log10_kcat",))

    # The frozen three-member definition is chunk + unfrozen ESM-2 + conditional.
    # t30 is an extra diagnostic, never part of "mean_of_3".
    preds = {}
    for name in ("chunk-transformer-seed42", "esm2-t12-unfrozen-seed42"):
        checkpoint = RUNS / name / "best.pt"
        ck.assert_checkpoint_allowed(checkpoint, args.allow_retracted)
        model, _ = load_checkpoint(checkpoint, device)
        preds[name] = predict_member(model, collator, records, device)

    conditional_checkpoint = args.conditional_checkpoint
    conditional_sha256 = ck.assert_checkpoint_allowed(
        conditional_checkpoint, args.allow_retracted)
    payload = torch.load(conditional_checkpoint, map_location=device, weights_only=False)
    from biocandidate import BioCandidateRanker
    config = ck.ModelConfig(**payload["config"])
    model = BioCandidateRanker(config).to(device)
    model.context = ck.ConditionedContextEncoder(model.context, config.d_model).to(device)
    model.load_state_dict(payload["model_state"])
    stats = payload["condition_stats"]
    cond_rows = [
        {"temperature": temp, "ph": ph} for _, _, _, temp, ph in data
    ]
    cond = torch.stack([ck.condition_tensor(row, stats) for row in cond_rows])
    preds["conditional-v2-seed42"] = predict_member(
        model, collator, records, device, conditions=cond)

    extra = {}
    t30_checkpoint = RUNS / "esm2-t30-frozen-seed42" / "best.pt"
    if t30_checkpoint.is_file():
        ck.assert_checkpoint_allowed(t30_checkpoint, args.allow_retracted)
        t30_model, _ = load_checkpoint(t30_checkpoint, device)
        extra["esm2-t30-frozen-seed42"] = predict_member(t30_model, collator, records, device)

    members = {name: metrics(p, y) for name, p in preds.items()}
    ensemble3 = torch.stack([preds[name] for name in (
        "chunk-transformer-seed42", "esm2-t12-unfrozen-seed42", "conditional-v2-seed42")]).mean(dim=0)
    two = torch.stack([preds["chunk-transformer-seed42"],
                       preds["esm2-t12-unfrozen-seed42"]]).mean(dim=0)
    four = None
    if "esm2-t30-frozen-seed42" in extra:
        four = torch.stack([
            preds["chunk-transformer-seed42"],
            preds["esm2-t12-unfrozen-seed42"],
            preds["conditional-v2-seed42"],
            extra["esm2-t30-frozen-seed42"],
        ]).mean(dim=0)

    result = {
        "period": "draft ensemble diagnostic",
        "member_definition": "chunk-transformer-seed42 + esm2-t12-unfrozen-seed42 + conditional-v2-seed42",
        "member_count": len(preds),
        "members": members,
        "extra_members": {name: metrics(p, y) for name, p in extra.items()},
        "ensemble_mean_of_3": metrics(ensemble3, y),
        "ensemble_mean_of_2_ref_unfrozen": metrics(two, y),
        "ensemble_mean_of_4_with_t30": metrics(four, y) if four is not None else None,
        "best_member": min(members, key=lambda k: members[k]["rmse"]),
        "test_rows": len(records),
        "conditional_checkpoint": str(conditional_checkpoint.relative_to(ROOT)),
        "conditional_checkpoint_sha256": conditional_sha256,
        "condition_coverage": {
            "rows": len(cond_rows),
            "temperature_present": sum(row["temperature"] is not None for row in cond_rows),
            "ph_present": sum(row["ph"] is not None for row in cond_rows),
            "both_present": sum(row["temperature"] is not None and row["ph"] is not None
                                for row in cond_rows),
            "neither_present": sum(row["temperature"] is None and row["ph"] is None
                                   for row in cond_rows),
        },
        "claim_boundary": "diagnostic average of draft checkpoints; not frozen evidence",
    }
    out = RUNS / "ensemble-diagnostic.json"
    out.write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
