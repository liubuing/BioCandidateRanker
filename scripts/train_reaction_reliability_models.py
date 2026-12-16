"""Train calibrated reaction-reliability models with OOD abstention.

Runs the two substantive benchmark tasks from the Yeast-MetaTwin reaction
benchmark:

* known_crossref -- external-cross-reference vs model-only among known reactions;
* underground_rule_quality -- high vs lower RXNdb rule similarity among
  underground candidates with selected provenance.

Outer folds are grouped by exact metabolite set. Calibration is cross-fitted
inside each outer training partition. OOD distance is measured in a separate
median-imputed standardized blind-feature space; rows above the training 95th
percentile are abstained.

Outputs under artifacts/reaction-reliability/models:
  cv_predictions.csv          out-of-fold calibrated probabilities and OOD flags
  metrics.json                Brier/log-loss/ECE/AUC/AP and selective metrics
  prequential_batches.jsonl   frozen prequential scoring record per fold
  candidate_extension_scored.csv
  rxnu_stress_test.json
  {task}.joblib               final model fit on all rows of that task
  manifest.json               identities and claim boundary
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
_USER_SITE = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
if _USER_SITE not in sys.path:
    sys.path.insert(0, _USER_SITE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import (  # noqa: E402
    accuracy_score, average_precision_score, brier_score_loss,
    log_loss, roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold  # noqa: E402

from biocandidate.reaction_reliability import BLIND_FEATURES  # noqa: E402
from biocandidate.reaction_reliability_model import (  # noqa: E402
    PrequentialReliabilityLedger,
    ReactionReliabilityModel,
    expected_calibration_error,
)

BENCHMARK = ROOT / "artifacts/reaction-reliability/benchmark.csv"
EXTENSION = ROOT / "artifacts/reaction-reliability/candidate_extension_10h2da.csv"
OUT_DIR = ROOT / "artifacts/reaction-reliability/models"
SEED = 20261216

TASKS = [
    {
        "task": "known_crossref",
        "mask": lambda frame: frame["is_underground"] == 0,
        "label_column": "evidence_tier",
        "positive_label": "external_crossref",
        "negative_label": "model_only",
    },
    {
        "task": "underground_rule_quality",
        "mask": lambda frame: frame["evidence_tier"] == "prediction_provenance",
        "label_column": "rule_quality",
        "positive_label": "high_similarity",
        "negative_label": "lower_similarity",
    },
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metrics_from_predictions(y: np.ndarray, p: np.ndarray, p0: np.ndarray,
                             abstain: np.ndarray) -> dict:
    pred = (p >= 0.5).astype(int)
    accepted = ~abstain
    return {
        "rows": int(len(y)),
        "positive_rows": int(y.sum()),
        "negative_rows": int(len(y) - y.sum()),
        "roc_auc": float(roc_auc_score(y, p)),
        "average_precision": float(average_precision_score(y, p)),
        "brier": float(brier_score_loss(y, p)),
        "brier_uncalibrated": float(brier_score_loss(y, p0)),
        "log_loss": float(log_loss(y, p, labels=[0, 1])),
        "ece": expected_calibration_error(y, p),
        "accuracy": float(accuracy_score(y, pred)),
        "abstention_rate": float(abstain.mean()),
        "coverage": float(accepted.mean()),
        "selective_accuracy": float(accuracy_score(y[accepted], pred[accepted])) if accepted.any() else None,
        "selective_brier": float(brier_score_loss(y[accepted], p[accepted])) if accepted.any() else None,
        "accepted_error_rate": float((pred[accepted] != y[accepted]).mean()) if accepted.any() else None,
    }


def run_task(frame: pd.DataFrame, spec: dict, out_dir: Path) -> dict:
    subset = frame.loc[spec["mask"](frame)].copy()
    if spec["task"] == "underground_rule_quality":
        subset["rule_quality"] = np.where(
            subset["rxndb_similarity"] >= 0.95, "high_similarity", "lower_similarity"
        )
    y = (subset[spec["label_column"]] == spec["positive_label"]).astype(int).to_numpy()
    groups = subset["reaction_group"].astype(str)

    splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    oof = np.zeros(len(subset), dtype=float)
    oof0 = np.zeros(len(subset), dtype=float)
    ood = np.zeros(len(subset), dtype=float)
    abstain = np.zeros(len(subset), dtype=bool)
    fold_ids = np.zeros(len(subset), dtype=int)
    ledger_path = out_dir / f"prequential_{spec['task']}.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()
    ledger = PrequentialReliabilityLedger(ledger_path)

    for fold, (train_idx, test_idx) in enumerate(splitter.split(subset, y, groups), start=1):
        train = subset.iloc[train_idx]
        test = subset.iloc[test_idx]
        model = ReactionReliabilityModel(
            BLIND_FEATURES, task=spec["task"],
            positive_label=spec["positive_label"],
            negative_label=spec["negative_label"],
            random_state=SEED + fold,
        )
        model.fit(train, spec["label_column"])
        predictions = model.predict(test)
        oof[test_idx] = [item.probability for item in predictions]
        oof0[test_idx] = [item.base_probability for item in predictions]
        ood[test_idx] = [item.ood_distance for item in predictions]
        abstain[test_idx] = [item.abstain for item in predictions]
        fold_ids[test_idx] = fold
        ledger.record(
            model, test, spec["label_column"],
            model_version=f"{spec['task']}-fold{fold}",
            metadata={"fold": fold, "outer_split": "grouped_by_metabolite_set"},
        )
        print(f"{spec['task']} fold {fold}: train={len(train)} test={len(test)}")

    metrics = metrics_from_predictions(y, oof, oof0, abstain)
    metrics["task"] = spec["task"]
    metrics["positive_label"] = spec["positive_label"]
    metrics["negative_label"] = spec["negative_label"]
    metrics["split"] = "outer StratifiedGroupKFold(5); inner grouped cross-fitted Platt calibration"

    prediction_columns = list(dict.fromkeys([
        "reaction_id", "reaction_name", "evidence_tier", "rxndb_similarity",
        "reaction_group", spec["label_column"],
    ]))
    prediction_frame = subset[prediction_columns].copy()
    prediction_frame["task"] = spec["task"]
    prediction_frame["fold"] = fold_ids
    prediction_frame["label_binary"] = y
    prediction_frame["probability"] = oof
    prediction_frame["base_probability"] = oof0
    prediction_frame["ood_distance"] = ood
    prediction_frame["abstain_ood"] = abstain

    final_model = ReactionReliabilityModel(
        BLIND_FEATURES, task=spec["task"],
        positive_label=spec["positive_label"],
        negative_label=spec["negative_label"],
        random_state=SEED,
    )
    final_model.fit(subset, spec["label_column"])
    model_path = out_dir / f"{spec['task']}.joblib"
    final_model.save(model_path)
    return {
        "metrics": metrics,
        "predictions": prediction_frame,
        "model_path": model_path,
        "model": final_model,
        "subset": subset,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default=str(OUT_DIR))
    args = parser.parse_args()
    out_dir = ROOT / args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    frame = pd.read_csv(BENCHMARK)
    extension = pd.read_csv(EXTENSION)
    results = {}
    all_predictions = []
    metrics = {}

    for spec in TASKS:
        print(f"=== {spec['task']} ===")
        result = run_task(frame, spec, out_dir)
        results[spec["task"]] = result
        all_predictions.append(result["predictions"])
        metrics[spec["task"]] = result["metrics"]

    pd.concat([df.reset_index(drop=True) for df in all_predictions], ignore_index=True).to_csv(
        out_dir / "cv_predictions.csv", index=False
    )

    # OOD stress test: rxnu/review_required rows were not used to fit the
    # underground rule-quality model. This is a stress test, not an OOD label.
    stress = results["underground_rule_quality"]["model"].predict_frame(
        frame.loc[frame["evidence_tier"] == "review_required"].copy()
    )
    stress_summary = {
        "task": "underground_rule_quality",
        "stress_set": "review_required (rxnu; excluded from training)",
        "rows": int(len(stress)),
        "abstention_rate": float(stress["abstain_ood"].mean()),
        "median_ood_distance": float(stress["ood_distance"].median()),
        "ood_threshold": float(stress["ood_threshold"].iloc[0]),
        "median_probability": float(stress["reliability_probability"].median()),
        "claim_boundary": "stress test only; review_required is not an OOD ground-truth label",
    }
    (out_dir / "rxnu_stress_test.json").write_text(
        json.dumps(stress_summary, indent=2) + "\n", encoding="utf-8"
    )

    # Score the four 10H2DA candidate-extension reactions with the underground
    # reliability model. No labels are implied.
    scored_extension = results["underground_rule_quality"]["model"].predict_frame(extension)
    scored_extension.to_csv(out_dir / "candidate_extension_scored.csv", index=False)

    (out_dir / "metrics.json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )

    manifest = {
        "build": "calibrated_reaction_reliability_models",
        "date": str(date.today()),
        "inputs": {
            "benchmark": {"path": str(BENCHMARK), "sha256": sha256(BENCHMARK)},
            "candidate_extension": {"path": str(EXTENSION), "sha256": sha256(EXTENSION)},
        },
        "feature_contract": list(BLIND_FEATURES),
        "calibration": "inner grouped cross-fitted Platt scaling; outer grouped CV",
        "ood": "kNN distance; abstain above training 95th percentile",
        "prequential": "one frozen scoring record per outer fold; predictions hashed before any update",
        "models": {
            task: {"path": str(result["model_path"]), "sha256": sha256(result["model_path"])}
            for task, result in results.items()
        },
        "outputs": {
            path.name: {"sha256": sha256(path), "size_bytes": path.stat().st_size}
            for path in sorted(out_dir.iterdir())
            if path.is_file() and path.name != "manifest.json"
        },
        "claim_boundary": (
            "Calibrated evidence-stratification models with OOD abstention. They do not "
            "validate underground reactions, do not predict pathway yield, and do not "
            "turn evidence tiers into biochemical truth."
        ),
    }
    (out_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    print(json.dumps(metrics, indent=1)[:5000])
    print("rxnu stress:", json.dumps(stress_summary, indent=1))
    print("10H2DA candidate scores:")
    print(scored_extension[[
        "reaction_id", "reliability_probability", "base_probability",
        "ood_distance", "abstain_ood",
    ]].to_string(index=False))
    print(f"-> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
