"""Evaluate Tamer DHFR kcat landscape predictions: the second mutation-sensitivity test.

Reads the predict CLI outputs for trajg/trajr (32 variants each), joins them to
the log-scaled experimental fitness from the landscape collection, and computes
Spearman/Pearson of predicted vs experimental log kcat, plus a random-rank
expectation context. Mirrors the Lunzer IMDH evaluation semantics: ranking
within the landscape is the only interpretable comparison.

中文: 把 trajg/trajr 预测与实验 log 尺度 kcat 拼接,计算 Spearman/Pearson 与随机
排序期望。语义与 Lunzer IMDH 评估一致:仅景观内排序可解释。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VARIANTS = ROOT / "artifacts" / "external" / "fitness-landscapes" / "tamer_variants.json"


def spearman(x: list[float], y: list[float]) -> float:
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = ranks(x), ranks(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    vx = sum((a - mx) ** 2 for a in rx) ** 0.5
    vy = sum((b - my) ** 2 for b in ry) ** 0.5
    return cov / (vx * vy) if vx and vy else 0.0


def pearson(x: list[float], y: list[float]) -> float:
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(x, y))
    vx = sum((a - mx) ** 2 for a in x) ** 0.5
    vy = sum((b - my) ** 2 for b in y) ** 0.5
    return cov / (vx * vy) if vx and vy else 0.0


def main() -> int:
    variants = json.loads(VARIANTS.read_text(encoding="utf-8"))
    runs = sorted(p.name.replace("-predictions.json", "")
                  for p in (ROOT / "artifacts" / "catpred-baseline" / "draft-runs").glob("*-tamer-*.json"))
    if not runs:
        print(json.dumps({"valid": False, "issue": "no tamer prediction files found"}))
        return 1
    results = {}
    for run in runs:
        stem = run[:-len("-tamer-trajg.json")] if run.endswith("-tamer-trajg.json") else run.rsplit("-tamer-", 1)[0]
        traj = "trajr" if run.endswith("trajr.json") else "trajg"
        payload = json.loads((ROOT / "artifacts" / "catpred-baseline" / "draft-runs" / f"{stem}-tamer-{traj}.json").read_text(encoding="utf-8"))
        preds = {c["candidate_id"]: c["tasks"]["log10_kcat"] for c in payload["predictions"]}
        exp, pred = [], []
        missing = []
        for v in variants[traj]:
            key = f"{traj}-{v['mut_code']}"
            if key not in preds:
                missing.append(key)
                continue
            exp.append(v["fitness_log_scaled"])
            pred.append(preds[key]["mean"])
        if missing:
            results[f"{stem}/{traj}"] = {"error": f"missing candidates: {missing[:5]}"}
            continue
        results[f"{stem}/{traj}"] = {
            "n_variants": len(exp),
            "spearman": round(spearman(pred, exp), 4),
            "pearson": round(pearson(pred, exp), 4),
            "experimental_range": [round(min(exp), 3), round(max(exp), 3)],
        }
    # random-rank expectation for n=32: E[spearman] ~ 0, 95% |rho| < 2/sqrt(31) ~ 0.359
    summary = {
        "schema_version": 1,
        "landscape": "Tamer et al. 2019 PNAS DHFR catalytic-power trajectories (32 variants each; log-scaled experimental kcat from the combinatorially-complete collection)",
        "positions": {"pos1": 21, "pos2": 26, "pos3": 28, "pos4": 30, "pos5": 94},
        "interpretation_rule": "within-landscape ranking only; random-rank 95% band |rho| < 0.36 at n=32",
        "results": results,
        "claim_boundary": "draft-period transfer probe on a second kinetics landscape; not a frozen benchmark",
    }
    out = ROOT / "artifacts" / "catpred-baseline" / "draft-runs" / "tamer-landscape-evaluation.json"
    out.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
