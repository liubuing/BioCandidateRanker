"""Fit per-member scalar calibration on validation, apply to test, report coverage.

治理角色: the CLI fit-calibration path requires a cluster column our split manifest
does not carry (and the checkpoint binds the split identity, so the manifest cannot be
edited). This standalone script replicates the scalar method on the validation
partition only, saves per-member artifacts, and reports test coverage before/after
for each member and the three-member ensemble (independence-approximated sd).

中文: 在 validation 分片上为每个成员拟合标量校准(闭式解),保存成员级工件,并报告
成员与三模型集成在校准前后的 test 覆盖率;集成 sd 按独立性近似合成。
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
OUT = ROOT / "artifacts" / "catpred-baseline" / "calibration"


def load_split(split):
    fname = "kcat_val.csv" if split == "validation" else f"kcat_{split}.csv"
    rows = []
    with open(CATPRED / "kcat" / fname, encoding="utf-8-sig", newline="") as fh:
        for i, row in enumerate(csv.DictReader(fh)):
            try:
                value = float(row["log10_value"])
            except (TypeError, ValueError):
                continue
            rows.append((row, value, i))
    return rows


def make_record(row, index):
    return EnzymeSubstrateRecord(
        sequence=(row.get("sequence") or "").strip(),
        substrate_smiles=(row.get("reactant_smiles") or "").strip(),
        organism="", ec=(row.get("ec") or "").strip(), enzyme_type="wildtype",
        candidate_id=f"cpd-{index}", substrate_name="",
        reaction=(row.get("reaction_smiles") or "").strip(),
        evidence_tier=EvidenceTier.DIRECT, source_dataset="catpred-db",
        source_row=index, split="test", kinetic_label_metadata=(),
        log10_kcat=None, log10_km=None, log10_kcat_per_km=None)


def member_predict(model, records, device, conditions=None):
    collator = EnzymeSubstrateCollator(context_buckets=4096, fba_context_dim=8,
                                       task_names=("log10_kcat",))
    model.eval()
    means, sds = [], []
    with torch.no_grad():
        for start in range(0, len(records), 64):
            chunk = records[start:start + 64]
            batch = collator(chunk)
            if conditions is not None:
                model.context._conditions = conditions[start:start + 64].to(device)
            for key in list(batch):
                batch[key] = batch[key].to(device)
            output = model(batch)
            if conditions is not None:
                model.context._conditions = None
            means.append(output["mean"][:, 0].cpu())
            sds.append(output["standard_deviation"][:, 0].cpu())
    return torch.cat(means), torch.cat(sds)


def coverage(mean, sd, y):
    return {
        "coverage_1sigma": round(torch.mean(((y - mean).abs() <= sd).float()).item(), 3),
        "coverage_2sigma": round(torch.mean(((y - mean).abs() <= 2 * sd).float()).item(), 3),
        "mean_sd": round(torch.mean(sd).item(), 4),
    }


def main() -> int:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    OUT.mkdir(parents=True, exist_ok=True)
    val = load_split("validation")
    test = load_split("test")

    val_records = [make_record(r, i) for r, _, i in val]
    test_records = [make_record(r, i) for r, _, i in test]
    val_y = torch.tensor([v for _, v, _ in val], dtype=torch.float32)
    test_y = torch.tensor([v for _, v, _ in test], dtype=torch.float32)

    # condition tensors for the conditional member
    conditional_checkpoint = ROOT / "artifacts" / "catpred-baseline" / "conditional-seed42" / "best.pt"
    ck.assert_checkpoint_allowed(conditional_checkpoint)
    ck_stats = torch.load(conditional_checkpoint,
                          map_location=device, weights_only=False)["condition_stats"]

    def cond_tensor(row):
        temp = float(row["temperature"]) if row.get("temperature") not in ("", "NaN", "nan", None) else None
        ph = float(row["ph"]) if row.get("ph") not in ("", "NaN", "nan", None) else None
        c = [0.0, 0.0, 0.0]
        if temp is not None:
            c[0] = (temp - ck_stats["t_mean"]) / ck_stats["t_std"]
        if ph is not None:
            c[1] = (ph - ck_stats["p_mean"]) / ck_stats["p_std"]
        c[2] = 0.0 if (temp is None and ph is None) else 1.0
        return torch.tensor(c, dtype=torch.float32)

    members = {
        "chunk-transformer-seed42": (RUNS / "chunk-transformer-seed42" / "best.pt", None),
        "esm2-t12-unfrozen-seed42": (RUNS / "esm2-t12-unfrozen-seed42" / "best.pt", None),
    }

    results = {}
    val_means, val_sds, test_means, test_sds = [], [], [], []
    for name, (ckpt, _) in members.items():
        model, _ = load_checkpoint(ckpt, device)
        vm, vs = member_predict(model, val_records, device)
        tm, ts = member_predict(model, test_records, device)
        scale = math.sqrt(torch.mean(((val_y - vm) ** 2) / (vs ** 2)).item())
        cal_path = OUT / f"{name}-scalar.json"
        cal_path.write_text(json.dumps({
            "schema_version": 1, "fit_partition": "validation", "method": "scalar-closed-form",
            "member": name, "scale": round(scale, 6), "validation_count": len(val_y),
            "fit_rule": "scale^2 = mean((y-mu)^2 / sd^2) on validation residuals",
        }, indent=1), encoding="utf-8")
        results[name] = {
            "scale": round(scale, 4),
            "test_before": coverage(tm, ts, test_y),
            "test_after": coverage(tm, ts * scale, test_y),
        }
        val_means.append(vm); val_sds.append(vs * scale)
        test_means.append(tm); test_sds.append(ts * scale)

    # conditional member
    payload = torch.load(conditional_checkpoint,
                         map_location=device, weights_only=False)
    from biocandidate import BioCandidateRanker
    config = ck.ModelConfig(**payload["config"])
    model = BioCandidateRanker(config).to(device)
    model.context = ck.ConditionedContextEncoder(model.context, config.d_model).to(device)
    model.load_state_dict(payload["model_state"])
    val_cond = torch.stack([cond_tensor(r) for r, _, _ in val])
    test_cond = torch.stack([cond_tensor(r) for r, _, _ in test])
    vm, vs = member_predict(model, val_records, device, conditions=val_cond)
    tm, ts = member_predict(model, test_records, device, conditions=test_cond)
    scale = math.sqrt(torch.mean(((val_y - vm) ** 2) / (vs ** 2)).item())
    (OUT / "conditional-v2-seed42-scalar.json").write_text(json.dumps({
        "schema_version": 1, "fit_partition": "validation", "method": "scalar-closed-form",
        "member": "conditional-v2-seed42", "scale": round(scale, 6),
        "validation_count": len(val_y),
        "fit_rule": "scale^2 = mean((y-mu)^2 / sd^2) on validation residuals",
    }, indent=1), encoding="utf-8")
    results["conditional-v2-seed42"] = {
        "scale": round(scale, 4),
        "test_before": coverage(tm, ts, test_y),
        "test_after": coverage(tm, ts * scale, test_y),
    }
    val_means.append(vm); val_sds.append(vs * scale)
    test_means.append(tm); test_sds.append(ts * scale)

    # ensemble: mean of calibrated means, independence-approximated sd
    ens_val_mean = torch.stack(val_means).mean(dim=0)
    ens_val_sd = torch.stack(val_sds).pow(2).sum(dim=0).sqrt().div(len(val_sds))
    ens_test_mean = torch.stack(test_means).mean(dim=0)
    ens_test_sd = torch.stack(test_sds).pow(2).sum(dim=0).sqrt().div(len(test_sds))
    ens_scale = math.sqrt(torch.mean(((val_y - ens_val_mean) ** 2) / (ens_val_sd ** 2)).item())
    results["ensemble-of-3"] = {
        "scale_on_calibrated_members": round(ens_scale, 4),
        "test_before": coverage(ens_test_mean, ens_test_sd, test_y),
        "test_after": coverage(ens_test_mean, ens_test_sd * ens_scale, test_y),
        "ensemble_rmse": round(math.sqrt(torch.mean((ens_test_mean - test_y) ** 2).item()), 4),
    }

    summary = {
        "schema_version": 1,
        "fit_partition": "validation",
        "test_rows": len(test_y),
        "nominal": {"coverage_1sigma": 0.683, "coverage_2sigma": 0.955},
        "results": results,
        "claim_boundary": "per-member scalar calibration fitted on validation only; ensemble sd is an independence approximation; uncertainty remains uncalibrated-in-the-publication sense until an independent fit is available",
    }
    (OUT / "calibration-summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
