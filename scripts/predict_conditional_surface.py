"""Predict 10-HDA candidate kcat activity surfaces with the conditional (v2) model.

This is an exploratory surface, not the 10-HDA specialty prior. The specialty
prior is artifacts/full-homology-baseline/best.pt (UniKP); this script scores a
CatPred-DB conditional checkpoint and records its SHA256 so the two roles cannot
be conflated. Retracted checkpoints are refused by default.

中文: 用条件化 v2 模型对 10-HDA 候选池在温度×pH 网格上打分。这是探索性表面,
不是 10-HDA 专精先验;专精先验是 full-homology-baseline(UniKP),本脚本使用
CatPred-DB 条件 checkpoint 并记录 SHA256。默认拒绝已撤回 checkpoint。
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from biocandidate import BioCandidateRanker  # noqa: E402
from biocandidate.data.collate import EnzymeSubstrateCollator  # noqa: E402
from biocandidate.data.schema import EnzymeSubstrateRecord, EvidenceTier  # noqa: E402

import train_conditional_kcat as ck  # noqa: E402

OUT = ROOT / "artifacts" / "10hda-small-model"
DEFAULT_CHECKPOINT = ROOT / "artifacts" / "catpred-baseline" / "conditional-seed42" / "best.pt"
TEMPERATURES = [20.0, 25.0, 30.0, 37.0]
INTERPOLATION_RANGE_C = (25.0, 37.0)
PHS = [6.0, 6.5, 7.0, 7.5, 8.0]
PRIOR_ROLE = "exploratory_conditional_surface_not_specialty_prior"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, default=DEFAULT_CHECKPOINT)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    parser.add_argument("--allow-retracted", action="store_true",
                        help="score a checkpoint listed in configs/catpred_retractions.json")
    args = parser.parse_args()

    checkpoint = args.checkpoint
    if not checkpoint.is_absolute():
        checkpoint = ROOT / checkpoint
    out_dir = args.output_dir
    if not out_dir.is_absolute():
        out_dir = ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    checkpoint_sha256 = ck.assert_checkpoint_allowed(
        checkpoint, args.allow_retracted)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    payload = torch.load(checkpoint, map_location=device, weights_only=False)
    stats = payload["condition_stats"]
    config = ck.ModelConfig(**{k: v for k, v in payload["config"].items()})
    model = BioCandidateRanker(config).to(device)
    model.context = ck.ConditionedContextEncoder(model.context, config.d_model).to(device)
    model.load_state_dict(payload["model_state"])
    model.eval()

    collator = EnzymeSubstrateCollator(context_buckets=config.context_buckets,
                                       fba_context_dim=config.fba_context_dim,
                                       task_names=("log10_kcat",))

    tasks = {}
    for name in ("task1_10h2da_pathway", "task2_10hda_terminal_oxidation"):
        payload_in = json.loads((ROOT / "artifacts" / "10h2da-yeast-prediction" / f"{name}.json").read_text(encoding="utf-8"))
        tasks[name] = payload_in["candidates"]

    rows = []
    for task_name, candidates in tasks.items():
        records = []
        metas = []
        for index, cand in enumerate(candidates):
            record = EnzymeSubstrateRecord(
                sequence=cand["sequence"], substrate_smiles=cand["substrate_smiles"],
                organism=cand.get("organism", ""), ec=cand.get("ec", ""),
                enzyme_type=cand.get("enzyme_type", "wildtype"),
                candidate_id=cand.get("candidate_id", f"cand-{index}"),
                substrate_name=cand.get("substrate_name", ""),
                reaction=cand.get("reaction", ""), evidence_tier=EvidenceTier.UNKNOWN,
                source_dataset=f"{task_name}", source_row=index, split="test",
                kinetic_label_metadata=(), log10_kcat=None, log10_km=None,
                log10_kcat_per_km=None)
            records.append(record)
            metas.append(cand)
        for temp in TEMPERATURES:
            for ph in PHS:
                batch = collator(records)
                cond = torch.stack([
                    torch.tensor([((temp - stats["t_mean"]) / stats["t_std"]),
                                  ((ph - stats["p_mean"]) / stats["p_std"]), 1.0])
                    for _ in records])
                batch["conditions"] = cond.to(device)
                model.context._conditions = batch["conditions"]
                for key in list(batch):
                    if key != "conditions":
                        batch[key] = batch[key].to(device)
                with torch.no_grad():
                    output = model(batch)
                model.context._conditions = None
                mean = output["mean"][:, 0].cpu()
                sd = output["standard_deviation"][:, 0].cpu()
                for index, cand in enumerate(metas):
                    rows.append({
                        "task": task_name,
                        "candidate_id": cand.get("candidate_id", f"cand-{index}"),
                        "uniprot": cand.get("uniprot", ""),
                        "substrate_name": cand.get("substrate_name", ""),
                        "temperature_C": temp,
                        "ph": ph,
                        "predicted_log10_kcat": round(float(mean[index]), 4),
                        "predicted_sd_log10": round(float(sd[index]), 4),
                        "extrapolated": not (INTERPOLATION_RANGE_C[0] <= temp <= INTERPOLATION_RANGE_C[1]),
                    })

    surface_csv = out_dir / "conditional_activity_surface.csv"
    with open(surface_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # per-candidate optimum over the scanned grid
    best = {}
    for row in rows:
        key = (row["task"], row["candidate_id"])
        if key not in best or row["predicted_log10_kcat"] > best[key]["predicted_log10_kcat"]:
            best[key] = row
    opt_csv = out_dir / "conditional_optimum_summary.csv"
    with open(opt_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in sorted(best.values(), key=lambda r: (r["task"], -r["predicted_log10_kcat"])):
            writer.writerow(row)

    summary = {
        "prior_role": PRIOR_ROLE,
        "checkpoint": str(checkpoint.relative_to(ROOT)),
        "checkpoint_sha256": checkpoint_sha256,
        "surface_csv": str(surface_csv),
        "optimum_csv": str(opt_csv),
        "grid": {"temperatures_C": TEMPERATURES, "ph": PHS},
        "rows": len(rows),
        "claim_boundary": "Exploratory kcat surface from a CatPred-DB conditional checkpoint; "
                          "not the 10-HDA specialty prior, not a titer claim, not a fermentation "
                          "setpoint recommendation.",
    }
    (out_dir / "conditional_surface_summary.json").write_text(
        json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
