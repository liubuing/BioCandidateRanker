"""Synthetic end-to-end smoke of the specialist head over the real domain matrix.

Loads the 10-HDA domain feature matrix, generates SYNTHETIC labels with a
documented generative process that mimics the residual structure measured in
``substrate_residual_analysis.json`` (within-family chain-length dependence,
chemical-form bias, family bias), then runs the full governed path:
family-aware split -> fit -> validation-only calibration -> family-cold
evaluation.

The purpose is to prove the training/calibration/evaluation machinery works
end-to-end on real feature rows. The fitted head is a DEMONSTRATION, not a
model: synthetic labels carry no biological information, and the artifact is
labeled synthetic everywhere.
"""

from __future__ import annotations

import csv
import json
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
# python -I drops the user site-packages where numpy lives; re-add that
# trusted path while keeping the working directory unimportable.
_USER_SITE = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
if _USER_SITE not in sys.path:
    sys.path.insert(0, _USER_SITE)

from biocandidate.specialist import SpecialistHead, SpecialistRow  # noqa: E402
from biocandidate.substrate_context import SUBSTRATE_FEATURE_IDS  # noqa: E402

DOMAIN = ROOT / "artifacts/10hda-small-model/domain/domain_pairs.csv"
OUT = ROOT / "artifacts/10hda-small-model/domain/synthetic_smoke.json"

SEED = 20261128
FAMILY_BIAS = {
    "alcohol_dehydrogenase": 0.20,
    "aldehyde_dehydrogenase": 0.80,
    "cyp_omega_hydroxylase": -0.30,
    "thioesterase": 0.10,
    "acyl_coa_synthetase": 0.05,
    "beta_oxidation": 0.35,
}
HELD_OUT_FAMILIES = ("thioesterase", "acyl_coa_synthetase")
NOISE_SD = 0.5


def generative_delta(row: dict) -> float:
    """Documented synthetic residual structure (mimics measured residual patterns)."""
    chain = float(row["feat_carbon_chain_length"])
    delta = 0.04 * (chain - 10.0)
    delta += 0.30 * float(row["feat_flag_carboxylic_acid"])
    delta -= 0.40 * float(row["feat_flag_aldehyde"])
    delta += FAMILY_BIAS.get(row["family"], 0.0)
    return delta


def main() -> int:
    import random

    rng = random.Random(SEED)
    rows = list(csv.DictReader(DOMAIN.open(encoding="utf-8")))

    # keep only rows in kcat-ranked families with a family assignment
    usable = [r for r in rows if r["family"] in FAMILY_BIAS]

    examples = []
    for r in usable:
        feats = [float(r[f"feat_{f}"]) for f in SUBSTRATE_FEATURE_IDS]
        prior_mean = float(r["prior_mean"])
        prior_sd = float(r["prior_sd"])
        label = prior_mean + generative_delta(r) + rng.gauss(0.0, NOISE_SD)
        examples.append(SpecialistRow(
            prior_mean=prior_mean, prior_sd=prior_sd,
            substrate_features=feats, family=r["family"], label=label,
        ))

    train_pool = [e for e in examples if e.family not in HELD_OUT_FAMILIES]
    test = [e for e in examples if e.family in HELD_OUT_FAMILIES]
    rng.shuffle(train_pool)
    cut = int(len(train_pool) * 0.8)
    train, val = train_pool[:cut], train_pool[cut:]

    head = SpecialistHead(SUBSTRATE_FEATURE_IDS, list(FAMILY_BIAS), alpha=1.0)
    fit_info = head.fit(train, prior_identity="synthetic-smoke-prior-identity")

    pre = head.evaluate(val)
    cal = head.calibrate(val, target_coverage=0.95)
    post = head.evaluate(val)
    cold = head.evaluate(test)

    output = {
        "smoke": "specialist_head_synthetic_end_to_end",
        "date": str(date.today()),
        "SYNTHETIC": True,
        "claim_boundary": (
            "Synthetic labels from a documented generative process; proves the "
            "fit/calibrate/evaluate machinery on real feature rows only. The "
            "fitted head carries no biological information and must never be "
            "used for ranking, reporting, or selection."
        ),
        "generative_process": {
            "label": "prior_mean + 0.04*(chain-10) + 0.30*acid - 0.40*aldehyde "
                     "+ family_bias + N(0, 0.5)",
            "family_bias": FAMILY_BIAS,
            "noise_sd": NOISE_SD,
            "seed": SEED,
            "motivation": "mimics within-family substrate dependence and form "
                          "bias measured in substrate_residual_analysis.json",
        },
        "split": {
            "train": len(train), "validation": len(val),
            "family_cold_test": len(test),
            "held_out_families": list(HELD_OUT_FAMILIES),
        },
        "fit": fit_info,
        "validation_in_domain": {"before_calibration": pre, "after_calibration": post},
        "calibration": cal,
        "family_cold_test": cold,
    }
    OUT.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "rows": {"train": len(train), "val": len(val), "cold_test": len(test)},
        "in_domain_rmse": {"prior": round(pre["rmse_prior"], 4),
                           "corrected": round(post["rmse_corrected"], 4)},
        "coverage_2sigma": {"before": round(pre["coverage_2sigma"], 3),
                            "after": round(post["coverage_2sigma"], 3)},
        "family_cold_rmse": {"prior": round(cold["rmse_prior"], 4),
                             "corrected": round(cold["rmse_corrected"], 4)},
    }, indent=1))
    print(f"-> {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
