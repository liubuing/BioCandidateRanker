"""Quantify the substrate-dilution hypothesis on the frozen internal test.

Joins the three current-code-retrain seed predictions with the frozen test
table and the UniKP corpus, computes substrate descriptors per row, and asks
one question per EC family: **do the prior's residuals depend on substrate
features inside a family?** If yes, the four hash-bucket context fields are
carrying family-level priors that substrate structure should be refining —
the motivating evidence for the specialist head's substrate-context input
(``src/biocandidate/substrate_context.py``).

Exploratory diagnostic only: the internal test was already observed during
the 2026-09-28 retrain, no multiple-comparison correction is applied, and
nothing here selects or trains anything. Claim boundary: evidence for a
feature-motivation, not a model validation.

Provenance: SHA256 of every input file is recorded in the output.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
# python -I drops the user site-packages where torch/rdkit/numpy live; re-add
# that trusted path while keeping the working directory unimportable.
_USER_SITE = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
if _USER_SITE not in sys.path:
    sys.path.insert(0, _USER_SITE)

from biocandidate.substrate_context import (  # noqa: E402
    SUBSTRATE_FEATURE_IDS,
    descriptor_vector,
)

TEST_CSV = ROOT / "artifacts/external/sota-homology-cold/data/test.csv"
PREDICTIONS = {
    f"seed{seed}": ROOT / f"artifacts/current-code-retrain/internal-test/seed{seed}-predictions.csv"
    for seed in (7, 42, 123)
}
UNIKP_SOURCE = Path(
    r"C:\biological\Metabolic model prediction\Integrated_Yeast_MetaTwin_Deployment"
    r"\04_prediction_plugins\UniKP\datasets\Kcat_combination_0918_wildtype_mutant.json"
)
OUT = ROOT / "artifacts/10hda-small-model/substrate_residual_analysis.json"

MIN_FAMILY_ROWS = 30
SPOTLIGHT_FAMILIES = ("1.1.1", "1.2.1")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pearson(xs: list[float], ys: list[float]) -> float | None:
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    dx = [x - mx for x in xs]
    dy = [y - my for y in ys]
    vx = math.sqrt(sum(d * d for d in dx))
    vy = math.sqrt(sum(d * d for d in dy))
    if vx == 0 or vy == 0:
        return None
    return sum(a * b for a, b in zip(dx, dy)) / (vx * vy)


def spearman(xs: list[float], ys: list[float]) -> float | None:
    def ranks(values: list[float]) -> list[float]:
        order = sorted(range(len(values)), key=lambda i: values[i])
        out = [0.0] * len(values)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out

    return pearson(ranks(xs), ranks(ys))


def ols_r2(features: list[list[float]], targets: list[float]) -> float | None:
    import numpy as np

    x = np.array(features, dtype=float)
    y = np.array(targets, dtype=float)
    if x.ndim != 2 or x.shape[0] != len(y) or x.shape[0] <= x.shape[1] + 1:
        return None
    design = np.column_stack([np.ones(len(y)), x])
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    residual = y - design @ beta
    ss_res = float(residual @ residual)
    ss_tot = float(((y - y.mean()) ** 2).sum())
    if ss_tot == 0:
        return None
    return 1.0 - ss_res / ss_tot


def load_test_rows() -> list[dict]:
    with TEST_CSV.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        row["log10_kcat"] = float(row["log10_kcat"])
    return rows


def load_predictions() -> dict[str, dict[str, float]]:
    out = {}
    for seed, path in PREDICTIONS.items():
        with path.open(encoding="utf-8", newline="") as handle:
            out[seed] = {
                row["pair_id"]: float(row["prediction"])
                for row in csv.DictReader(handle)
            }
    return out


def load_corpus_context() -> dict[tuple[str, str], dict[str, str]]:
    """(sequence, canonical smiles) -> {ec, organism} from the UniKP corpus."""
    from biocandidate.data.unikp import read_unikp_json

    result = read_unikp_json(UNIKP_SOURCE)
    ctx: dict[tuple[str, str], dict[str, str]] = {}
    for record in result.records:
        key = (record.sequence, record.substrate_smiles)
        ctx.setdefault(key, {"ec": record.ec, "organism": record.organism})
    return ctx


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=str(OUT))
    args = parser.parse_args()

    rows = load_test_rows()
    preds = load_predictions()
    corpus = load_corpus_context()

    joined = 0
    ec_missing = 0
    cache: dict[str, list[float]] = {}
    records = []
    for row in rows:
        pair = row["pair_id"]
        if not all(pair in preds[seed] for seed in preds):
            continue
        smiles = row["smiles"]
        if smiles not in cache:
            try:
                cache[smiles] = descriptor_vector(smiles)
            except ValueError:
                continue
        context = corpus.get((row["sequence"], smiles))
        if context is None:
            ec_missing += 1
            ec_family = ""
        else:
            parts = context["ec"].split(".")
            ec_family = ".".join(parts[:3]) if len(parts) >= 3 else context["ec"]
        seed_residuals = {
            seed: preds[seed][pair] - row["log10_kcat"] for seed in preds
        }
        mean_residual = sum(seed_residuals.values()) / len(seed_residuals)
        records.append({
            "pair_id": pair,
            "smiles": smiles,
            "label": row["log10_kcat"],
            "ec_family": ec_family,
            "features": dict(zip(SUBSTRATE_FEATURE_IDS, cache[smiles])),
            "mean_residual": mean_residual,
            "seed_residuals": seed_residuals,
        })
        joined += 1

    # --- global residual-descriptor associations ---------------------------
    global_assoc = {}
    for name in SUBSTRATE_FEATURE_IDS:
        xs = [r["features"][name] for r in records]
        ys = [r["mean_residual"] for r in records]
        global_assoc[name] = {
            "pearson": pearson(xs, ys),
            "spearman": spearman(xs, ys),
        }

    # --- per-family analysis ------------------------------------------------
    families: dict[str, list[dict]] = {}
    for record in records:
        if record["ec_family"]:
            families.setdefault(record["ec_family"], []).append(record)

    def family_stats(members: list[dict]) -> dict:
        ys = [r["mean_residual"] for r in members]
        chains = [r["features"]["carbon_chain_length"] for r in members]
        design = [
            [
                r["features"]["n_carbons"],
                r["features"]["carbon_chain_length"],
                r["features"]["n_double_bonds"],
                r["features"]["mol_weight"],
                r["features"]["clogp"],
            ]
            for r in members
        ]
        return {
            "n": len(members),
            "mean_residual": sum(ys) / len(ys),
            "residual_sd": (
                math.sqrt(sum((y - sum(ys) / len(ys)) ** 2 for y in ys) / (len(ys) - 1))
                if len(ys) > 1 else None
            ),
            "residual_vs_chain_spearman": spearman(chains, ys),
            "substrate_ols_r2": ols_r2(design, ys),
        }

    family_report = {}
    for ec_family, members in sorted(families.items()):
        if len(members) < MIN_FAMILY_ROWS:
            continue
        family_report[ec_family] = family_stats(members)

    spotlight = {}
    for ec_family in SPOTLIGHT_FAMILIES:
        members = families.get(ec_family, [])
        if members:
            spotlight[ec_family] = family_stats(members)

    # --- chemical-form breakdown -------------------------------------------
    from biocandidate.substrate_context import describe

    form_groups: dict[str, list[float]] = {}
    for record in records:
        form = describe(record["smiles"])["chemical_form"]
        form_groups.setdefault(form, []).append(record["mean_residual"])
    form_report = {
        form: {"n": len(vals), "mean_residual": sum(vals) / len(vals)}
        for form, vals in sorted(form_groups.items())
    }

    output = {
        "analysis": "substrate_residual_analysis",
        "date": "2026-11-28",
        "claim_boundary": (
            "Exploratory diagnostic on the already-observed 2026-09-28 internal "
            "test; no multiple-comparison correction; motivates the specialist "
            "head's substrate-context features; validates nothing and selects "
            "nothing."
        ),
        "question": (
            "Do the prior's residuals depend on substrate features inside an EC "
            "family (the dilution signature), supporting substrate-aware context "
            "in the specialist head?"
        ),
        "inputs": {
            "test_csv": {"path": str(TEST_CSV), "sha256": sha256(TEST_CSV)},
            "predictions": {
                seed: {"path": str(path), "sha256": sha256(path)}
                for seed, path in PREDICTIONS.items()
            },
            "unikp_source": {"path": str(UNIKP_SOURCE), "sha256": sha256(UNIKP_SOURCE)},
            "feature_contract": list(SUBSTRATE_FEATURE_IDS),
        },
        "counts": {
            "test_rows": len(rows),
            "joined": joined,
            "descriptor_failures": len(rows) - joined,
            "ec_family_missing": ec_missing,
            "families_at_threshold": len(family_report),
        },
        "global_residual_descriptor_association": global_assoc,
        "family_report_min30": family_report,
        "spotlight_families": spotlight,
        "chemical_form_residual_bias": form_report,
    }

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output["counts"], indent=1))
    print("-- spotlight --")
    print(json.dumps(spotlight, indent=1))
    print(f"-> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
