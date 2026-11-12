"""Family-cold benchmark: evaluate the three family-cold members and their row-level ensemble.

Members (trained under artifacts/catpred-baseline/familycold/ with
kcat-split-familycold.json): chunk-transformer, conditional-v2, esm2-t12 frozen.
Reports per-member and row-level ensemble metrics on the family-cold test split,
plus coverage. The official-split numbers are recorded separately in
split-leakage-audit.json as leaky-split comparisons only.

中文: 在家族冷划分上评估三成员及其逐行集成;官方划分数字仅作为泄漏划分对照记录。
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
FC = ROOT / "artifacts" / "catpred-baseline" / "familycold"


def load_rows_familycold_test() -> list[tuple[dict, float]]:
    """Rebuild CatPred rows in JSONL order, then keep the family-cold test rows."""
    order = []
    for split_csv in ("train", "val", "test"):
        with open(CATPRED / "kcat" / f"kcat_{split_csv}.csv", encoding="utf-8-sig", newline="") as fh:
            for r in csv.DictReader(fh):
                try:
                    v = float(r["log10_value"])
                except (TypeError, ValueError):
                    continue
                if not (r.get("sequence") or "").strip() or not (r.get("reactant_smiles") or "").strip():
                    continue
                order.append((r, v))
    manifest = json.loads((ROOT / "artifacts" / "catpred-baseline" / "kcat-split-familycold.json").read_text(encoding="utf-8"))
    assign = {int(row["source_row"]): row["split"] for row in manifest["rows"]}
    assert len(order) == len(assign)
    return [order[i] for i in range(len(order)) if assign[i] == "test"]


def make_record(row, index):
    return EnzymeSubstrateRecord(
        sequence=(row.get("sequence") or "").strip(),
        substrate_smiles=(row.get("reactant_smiles") or "").strip(),
        organism="", ec=(row.get("ec") or "").strip(), enzyme_type="wildtype",
        candidate_id=f"fc-{index}", substrate_name="",
        reaction=(row.get("reaction_smiles") or "").strip(),
        evidence_tier=EvidenceTier.DIRECT, source_dataset="catpred-db",
        source_row=index, split="test", kinetic_label_metadata=(),
        log10_kcat=None, log10_km=None, log10_kcat_per_km=None)


def metrics(mean, sd, y):
    resid = mean - y
    rmse = math.sqrt(torch.mean(resid ** 2).item())
    mae = torch.mean(resid.abs()).item()
    import numpy as np
    pearson = float(np.corrcoef(mean.numpy(), y.numpy())[0, 1])
    cov1 = torch.mean(((y - mean).abs() <= sd).float()).item()
    cov2 = torch.mean(((y - mean).abs() <= 2 * sd).float()).item()
    return {"rmse": round(rmse, 4), "mae": round(mae, 4), "pearson": round(pearson, 4),
            "coverage_1sigma": round(cov1, 3), "coverage_2sigma": round(cov2, 3)}


def predict_cli(model, records, device):
    collator = EnzymeSubstrateCollator(context_buckets=4096, fba_context_dim=8,
                                       task_names=("log10_kcat",))
    model.eval()
    means, sds = [], []
    with torch.no_grad():
        for start in range(0, len(records), 64):
            batch = collator(records[start:start + 64])
            for key in list(batch):
                batch[key] = batch[key].to(device)
            output = model(batch)
            means.append(output["mean"][:, 0].cpu())
            sds.append(output["standard_deviation"][:, 0].cpu())
    return torch.cat(means), torch.cat(sds)


def main() -> int:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    data = load_rows_familycold_test()
    records = [make_record(r, i) for i, (r, _) in enumerate(data)]
    y = torch.tensor([v for _, v in data], dtype=torch.float32)
    print("family-cold test rows:", len(records))

    preds = {}
    for name in ("chunk-seed42", "esm2-t12-frozen-seed42"):
        model, _ = load_checkpoint(FC / name / "best.pt", device)
        preds[name] = predict_cli(model, records, device)

    conditional_checkpoint = FC / "conditional-seed42" / "best.pt"
    ck.assert_checkpoint_allowed(conditional_checkpoint)
    payload = torch.load(conditional_checkpoint, map_location=device, weights_only=False)
    config = ck.ModelConfig(**payload["config"])
    from biocandidate import BioCandidateRanker
    model = BioCandidateRanker(config).to(device)
    model.context = ck.ConditionedContextEncoder(model.context, config.d_model).to(device)
    model.load_state_dict(payload["model_state"])
    stats = payload["condition_stats"]
    cond = torch.stack([torch.tensor([
        ((float(r["temperature"]) - stats["t_mean"]) / stats["t_std"]) if r.get("temperature") not in ("", "NaN", "nan", None) else 0.0,
        ((float(r["ph"]) - stats["p_mean"]) / stats["p_std"]) if r.get("ph") not in ("", "NaN", "nan", None) else 0.0,
        0.0 if (r.get("temperature") in ("", "NaN", "nan", None) and r.get("ph") in ("", "NaN", "nan", None)) else 1.0,
    ]) for r, _ in data])
    collator = EnzymeSubstrateCollator(context_buckets=4096, fba_context_dim=8, task_names=("log10_kcat",))
    model.eval()
    means, sds = [], []
    with torch.no_grad():
        for start in range(0, len(records), 64):
            batch = collator(records[start:start + 64])
            batch["conditions"] = cond[start:start + 64].to(device)
            model.context._conditions = batch["conditions"]
            for key in list(batch):
                if key != "conditions":
                    batch[key] = batch[key].to(device)
            output = model(batch)
            model.context._conditions = None
            means.append(output["mean"][:, 0].cpu())
            sds.append(output["standard_deviation"][:, 0].cpu())
    preds["conditional-seed42"] = (torch.cat(means), torch.cat(sds))

    result = {"schema_version": 1, "split": "family-cold (20% clusters, 80/10/10, zero cluster overlap)",
              "test_rows": len(records), "members": {}}
    all_means = [m for m, _ in preds.values()]
    all_sds = [s for _, s in preds.values()]
    for name, (m, s) in preds.items():
        result["members"][name] = metrics(m, s, y)
    ens_mean = torch.stack(all_means).mean(dim=0)
    ens_sd = torch.stack(all_sds).pow(2).sum(dim=0).sqrt().div(len(all_sds))
    result["ensemble_of_3"] = metrics(ens_mean, ens_sd, y)
    result["ensemble_note"] = "mean of per-member means; independence-approximated sd"
    result["claim_boundary"] = ("family-cold benchmark on CatPred-DB; members trained only on "
                                "the family-cold train partition; cross-corpus independence from "
                                "UniKP is NOT claimed (72% of sequences share 30/80 families per "
                                "cross-corpus-family-audit.json)")
    out = FC / "benchmark.json"
    out.write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
