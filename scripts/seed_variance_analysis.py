"""Seed-variance analysis for the chunk and conditional members.

Reads per-seed test metrics for the chunk-transformer reference and the
conditional (v2) member, then reports each member's mean +/- sample SD and the
arithmetic mean of the three member RMSEs per seed. The unfrozen member stays
single-seed (Windows backward cost). The arithmetic mean is NOT a row-level
ensemble; row-level ensemble RMSE is produced by ensemble_diagnostic.py.

中文: 汇总参照与条件化成员的三种子 test 指标，报告各成员均值±样本 SD，以及每个
种子下三个成员 RMSE 的算术平均。该算术平均不是逐行集成；逐行集成见
ensemble_diagnostic.py。
"""

from __future__ import annotations

import json
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "artifacts" / "catpred-baseline" / "draft-runs"
COND = ROOT / "artifacts" / "catpred-baseline"


def rmse(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))["model_metrics"]["log10_kcat"]["rmse"]


def cond_metrics(seed_dir):
    payload = json.loads((COND / seed_dir / "result.json").read_text(encoding="utf-8"))
    if payload.get("loader_isolation_verified") is not True:
        raise SystemExit(
            f"{seed_dir}/result.json predates the loader-isolation fix; "
            "rerun scripts/train_conditional_kcat.py before using it")
    return payload["test_metrics"]


def main() -> int:
    chunk_seeds = {}
    cond_seeds = {}
    for seed in (42, 7, 123):
        p = RUNS / f"chunk-transformer-seed{seed}" / "test_metrics.json"
        if p.is_file():
            chunk_seeds[seed] = rmse(p)
        d = COND / f"conditional-seed{seed}" / "result.json"
        if d.is_file():
            cond_seeds[seed] = cond_metrics(f"conditional-seed{seed}")["rmse"]

    unfrozen = rmse(RUNS / "esm2-t12-unfrozen-seed42" / "test_metrics.json")

    result = {
        "schema_version": 1,
        "period": "M1 seed-variance analysis",
        "members": {
            "chunk-transformer": {"per_seed": chunk_seeds},
            "conditional-v2": {"per_seed": cond_seeds},
            "esm2-t12-unfrozen": {"per_seed": {42: unfrozen}, "note": "single-seed member"},
        },
    }
    for name, seeds in (("chunk-transformer", chunk_seeds), ("conditional-v2", cond_seeds)):
        values = list(seeds.values())
        if len(values) >= 2:
            result["members"][name]["mean"] = round(statistics.mean(values), 4)
            result["members"][name]["sample_sd"] = round(statistics.stdev(values), 4)
            result["members"][name]["min"] = round(min(values), 4)
            result["members"][name]["max"] = round(max(values), 4)

    mean_of_member_rmse_per_seed = {}
    for seed in (42, 7, 123):
        if seed in chunk_seeds and seed in cond_seeds:
            mean_of_member_rmse_per_seed[seed] = round(
                statistics.mean([chunk_seeds[seed], cond_seeds[seed], unfrozen]), 4)
    result["mean_of_member_rmse_per_seed"] = mean_of_member_rmse_per_seed
    result["mean_of_member_rmse_note"] = (
        "This is the arithmetic mean of the three members' RMSE values, not a row-level "
        "ensemble prediction. Row-level ensemble RMSE belongs in ensemble-diagnostic.json.")
    if len(mean_of_member_rmse_per_seed) >= 2:
        values = list(mean_of_member_rmse_per_seed.values())
        result["mean_of_member_rmse_mean"] = round(statistics.mean(values), 4)
        result["mean_of_member_rmse_sample_sd"] = round(statistics.stdev(values), 4)
    result["unfrozen_test_rmse"] = unfrozen
    result["claim_boundary"] = ("Member-level seed variability under the draft protocol; "
                                "not a row-level ensemble and not an external benchmark.")
    out = RUNS / "m1-seed-variance.json"
    out.write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
