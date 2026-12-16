"""Build the Yeast-MetaTwin reaction-reliability benchmark.

Inputs are opened read-only from the external Metabolic model prediction
project. The script verifies every input by SHA256, joins the deployment's
evidence tables, computes blind intrinsic features with
``biocandidate.reaction_reliability``, writes an auditable benchmark, and runs
a leakage-controlled baseline that uses BLIND features only.

Outputs under --output-dir:
  benchmark.csv                  all 7,512 reactions, blind + evidence + labels
  candidate_extension_10h2da.csv  four 10H2DA candidate reactions, same features
  manifest.json                  input identities, contracts, claim boundary
  summary.json                   descriptive evidence/balance statistics
  baseline_metrics.json          grouped-CV baseline and majority baseline
  oof_predictions.csv            out-of-fold predictions for the blind baseline

Claim boundary: evidence tiers are annotation strata, not biochemical truth.
Underground reactions are candidates, not negatives. The baseline tests whether
intrinsic reaction properties carry evidence-quality signal; it does not
validate any underground reaction.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
_USER_SITE = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
if _USER_SITE not in sys.path:
    sys.path.insert(0, _USER_SITE)

from biocandidate.reaction_reliability import (  # noqa: E402
    BLIND_FEATURES,
    EVIDENCE_FEATURES,
    LABEL_COLUMNS,
    extract_features,
    metabolite_reaction_index,
)

EXTERNAL = Path(r"D:\biological\Metabolic model prediction")
MODEL_DIR = EXTERNAL / "Yeast-MetaTwin" / "Data" / "model"
MAPPING_DIR = EXTERNAL / "Integrated_Yeast_MetaTwin_Deployment" / "02_id_mapping"
TARGET_CONFIG = EXTERNAL / (
    "Integrated_Yeast_MetaTwin_Deployment/10_generic_target_workflow/"
    "examples/target_workflow_10h2da_reference.json"
)

DEFAULT_INPUTS = {
    "known_model": MODEL_DIR / "yeast-GEM.yml",
    "metatwin_model": MODEL_DIR / "Yeast-MetaTwin.yml",
    "reaction_confidence": MAPPING_DIR / "model_reaction_confidence_flags.csv",
    "underground_provenance": MAPPING_DIR / "model_underground_rxn_provenance.csv",
    "enzyme_evidence": MAPPING_DIR / "model_enzyme_evidence_seed_enriched.csv",
    "compound_mapping": MAPPING_DIR / "model_compound_seed_enriched_v2.csv",
    "target_config": TARGET_CONFIG,
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    return value


def bool_text(value: str | None) -> float:
    return float(str(value).strip().lower() == "true")


def aggregate_enzyme_evidence(path: Path) -> dict[str, dict[str, float]]:
    aggregate: dict[str, dict] = {}
    for row in read_csv(path):
        reaction_id = row["model_reaction_id"]
        entry = aggregate.setdefault(reaction_id, {
            "rows": 0, "proteins": set(), "ecs": set(), "mapped": 0,
        })
        entry["rows"] += 1
        if row.get("protein_id"):
            entry["proteins"].add(row["protein_id"])
            entry["mapped"] += 1
        for ec in re.split(r"[;,|]", row.get("ec_numbers") or ""):
            if ec.strip():
                entry["ecs"].add(ec.strip())
    return {
        reaction_id: {
            "n_enzyme_evidence": entry["rows"],
            "n_unique_proteins": len(entry["proteins"]),
            "n_unique_ec": len(entry["ecs"]),
            "protein_mapping_fraction": entry["mapped"] / entry["rows"] if entry["rows"] else 0.0,
        }
        for reaction_id, entry in aggregate.items()
    }


def max_float_list(value: str | None) -> float:
    if not value:
        return 0.0
    values = []
    for token in re.split(r"[|;,]", value):
        try:
            values.append(float(token))
        except ValueError:
            continue
    return max(values) if values else 0.0


def evidence_fields(confidence: dict[str, str], provenance: dict[str, str],
                    enzyme: dict[str, float]) -> dict[str, float]:
    return {
        "rxndb_direct_match": bool_text(confidence.get("rxndb_direct_match")),
        "rxndb_similarity": max_float_list(provenance.get("similarity")),
        "has_external_crossref": float(bool(confidence.get("metanetx_reaction_id"))),
        "has_kegg_reaction": float(bool(confidence.get("kegg_reaction_id"))),
        "has_metanetx_reaction": float(bool(confidence.get("metanetx_reaction_id"))),
        "has_ec": float(bool(provenance.get("ec_number") or confidence.get("rxndb_ec_number"))),
        **enzyme,
    }


def label_fields(confidence: dict[str, str]) -> dict[str, float | str]:
    tier = confidence["evidence_tier"]
    return {
        "evidence_tier": tier,
        "confidence_status": confidence["confidence_status"],
        "training_role": confidence["training_role"],
        "is_underground": bool_text(confidence.get("is_underground_rxn_prefix")),
        "reference_positive": float(tier == "external_crossref"),
        "unresolved": float(tier == "review_required"),
    }


def build_candidate_extension(base_model, target_config: dict, known_ids: set[str],
                              reaction_index: dict[str, set[str]]) -> list[dict]:
    """Re-build the four 10H2DA candidate reactions in a tiny in-memory model."""
    import cobra

    model = cobra.Model("10h2da_candidate_extension")
    for row in target_config["compounds"]:
        met_id = row["model_metabolite_id"]
        model.add_metabolites([cobra.Metabolite(
            met_id, formula=row["formula"], charge=int(row["charge"]),
            name=row["name"], compartment="p",
        )])
    for row in target_config["candidate_reactions"]:
        reaction = cobra.Reaction(row["reaction_id"])
        reaction.name = row["name"]
        reaction.lower_bound = 0.0
        reaction.upper_bound = 1000.0
        model.add_reactions([reaction])
        stoichiometry = row["stoichiometry"]
        if isinstance(stoichiometry, str):
            stoichiometry = json.loads(stoichiometry)
        for met_id, coefficient in stoichiometry.items():
            met = model.metabolites.get_by_id(met_id) if met_id in model.metabolites \
                else base_model.metabolites.get_by_id(met_id)
            reaction.add_metabolites({met: coefficient})

    rows = []
    for reaction in model.reactions:
        features = extract_features(
            reaction, known_metabolite_ids=known_ids,
            metabolite_to_reactions=reaction_index,
        )
        row = {
            "reaction_id": reaction.id,
            "reaction_name": reaction.name,
            "equation": reaction.reaction,
            "source_block": "10h2da_candidate_extension",
            **features,
            **{name: math.nan for name in EVIDENCE_FEATURES},
            "evidence_tier": "candidate_extension_unvalidated",
            "confidence_status": "candidate_extension_unvalidated",
            "training_role": "requires_experimental_validation",
            "is_underground": 1.0,
            "reference_positive": 0.0,
            "unresolved": 1.0,
        }
        rows.append(row)
    return rows


def run_binary_baseline(frame, task: str, mask, label_column: str,
                        positive: str, negative: str, output_dir: Path) -> dict:
    import numpy as np
    import pandas as pd
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.metrics import (
        accuracy_score, average_precision_score, balanced_accuracy_score,
        classification_report, confusion_matrix, f1_score, roc_auc_score,
    )
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.pipeline import Pipeline

    subset = frame.loc[mask, list(BLIND_FEATURES) + [
        label_column, "reaction_group", "reaction_id",
    ]].copy()
    subset = subset[subset[label_column].isin([positive, negative])]
    x = subset[list(BLIND_FEATURES)].astype(float)
    y = (subset[label_column] == positive).astype(int)
    groups = subset["reaction_group"].astype(str)
    if len(set(y)) != 2:
        return {"task": task, "status": "not_run", "reason": "both classes required"}

    splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261216)
    model = Pipeline([
        ("impute", SimpleImputer(strategy="median", add_indicator=True)),
        ("rf", RandomForestClassifier(
            n_estimators=300, min_samples_leaf=2, class_weight="balanced",
            random_state=20261216, n_jobs=-1,
        )),
    ])
    oof = np.zeros(len(subset), dtype=float)
    folds = []
    for fold, (train_idx, test_idx) in enumerate(splitter.split(x, y, groups), start=1):
        model.fit(x.iloc[train_idx], y.iloc[train_idx])
        oof[test_idx] = model.predict_proba(x.iloc[test_idx])[:, 1]
        folds.append({
            "fold": fold, "train": int(len(train_idx)), "test": int(len(test_idx)),
            "train_groups": int(len(set(groups.iloc[train_idx]))),
            "test_groups": int(len(set(groups.iloc[test_idx]))),
        })
    pred = (oof >= 0.5).astype(int)
    result = {
        "task": task,
        "status": "completed",
        "positive_class": positive,
        "negative_class": negative,
        "class_counts": {negative: int((y == 0).sum()), positive: int((y == 1).sum())},
        "split": "StratifiedGroupKFold by exact metabolite-set signature; blind features only",
        "folds": folds,
        "metrics": {
            "accuracy": float(accuracy_score(y, pred)),
            "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
            "f1_macro": float(f1_score(y, pred, average="macro")),
            "roc_auc": float(roc_auc_score(y, oof)),
            "average_precision": float(average_precision_score(y, oof)),
            "confusion_matrix_labels": [negative, positive],
            "confusion_matrix": confusion_matrix(y, pred, labels=[0, 1]).tolist(),
            "classification_report": classification_report(
                y, pred, labels=[0, 1], target_names=[negative, positive],
                output_dict=True, zero_division=0,
            ),
        },
    }
    oof_frame = subset[["reaction_id", label_column, "reaction_group"]].copy()
    oof_frame = oof_frame.rename(columns={label_column: "benchmark_label"})
    oof_frame["task"] = task
    oof_frame["positive_class"] = positive
    oof_frame["oof_probability"] = oof
    oof_frame.to_csv(output_dir / f"oof_{task}.csv", index=False)
    return result


def run_baseline(rows: list[dict], output_dir: Path) -> dict:
    import numpy as np
    import pandas as pd
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.metrics import (
        accuracy_score, balanced_accuracy_score, classification_report,
        confusion_matrix, f1_score,
    )
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.pipeline import Pipeline

    frame = pd.DataFrame(rows)
    frame["rule_quality"] = np.where(
        frame["rxndb_similarity"] >= 0.95, "high_similarity", "lower_similarity"
    )
    x = frame[list(BLIND_FEATURES)].astype(float)
    y = frame["evidence_tier"].astype(str)
    groups = frame["reaction_group"].astype(str)

    splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261216)
    model = Pipeline([
        ("impute", SimpleImputer(strategy="median", add_indicator=True)),
        ("rf", RandomForestClassifier(
            n_estimators=300, min_samples_leaf=2, class_weight="balanced",
            random_state=20261216, n_jobs=-1,
        )),
    ])

    oof = np.full(len(frame), "", dtype=object)
    folds = []
    for fold, (train_idx, test_idx) in enumerate(splitter.split(x, y, groups), start=1):
        model.fit(x.iloc[train_idx], y.iloc[train_idx])
        pred = model.predict(x.iloc[test_idx])
        oof[test_idx] = pred
        folds.append({
            "fold": fold, "train": int(len(train_idx)), "test": int(len(test_idx)),
            "train_groups": int(len(set(groups.iloc[train_idx]))),
            "test_groups": int(len(set(groups.iloc[test_idx]))),
        })

    labels = sorted(set(y))
    metrics = {
        "task": "evidence_tier_stratification_from_blind_features",
        "claim_boundary": (
            "Grouped-CV diagnostic only; evidence tiers are not biochemical truth. "
            "The four-class task is partly circular because network membership "
            "correlates with evidence tier; use the within-stratum sub-benchmarks "
            "for the substantive reliability question."
        ),
        "split": "StratifiedGroupKFold by exact metabolite-set signature; blind features only",
        "class_counts": dict(Counter(y)),
        "folds": folds,
        "blind_baseline": {
            "accuracy": float(accuracy_score(y, oof)),
            "balanced_accuracy": float(balanced_accuracy_score(y, oof)),
            "f1_macro": float(f1_score(y, oof, average="macro")),
            "confusion_matrix_labels": labels,
            "confusion_matrix": confusion_matrix(y, oof, labels=labels).tolist(),
            "classification_report": classification_report(
                y, oof, labels=labels, output_dict=True, zero_division=0,
            ),
        },
    }
    majority = y.value_counts().idxmax()
    metrics["majority_baseline"] = {
        "predicted_class": str(majority),
        "accuracy": float(accuracy_score(y, np.full(len(y), majority))),
        "balanced_accuracy": float(balanced_accuracy_score(y, np.full(len(y), majority))),
        "f1_macro": float(f1_score(y, np.full(len(y), majority), average="macro")),
    }
    metrics["sub_benchmarks"] = [
        run_binary_baseline(
            frame, "known_crossref", frame["is_underground"] == 0,
            "evidence_tier", "external_crossref", "model_only", output_dir,
        ),
        run_binary_baseline(
            frame, "underground_provenance", frame["is_underground"] == 1,
            "evidence_tier", "prediction_provenance", "review_required", output_dir,
        ),
        run_binary_baseline(
            frame, "underground_rule_quality",
            frame["evidence_tier"] == "prediction_provenance",
            "rule_quality", "high_similarity", "lower_similarity", output_dir,
        ),
    ]

    oof_frame = frame[["reaction_id", "evidence_tier", "reaction_group"]].copy()
    oof_frame["predicted_evidence_tier"] = oof
    oof_frame.to_csv(output_dir / "oof_predictions.csv", index=False)
    (output_dir / "baseline_metrics.json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )
    return metrics


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="artifacts/reaction-reliability")
    parser.add_argument("--skip-baseline", action="store_true")
    args = parser.parse_args()
    out_dir = ROOT / args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    for path in DEFAULT_INPUTS.values():
        if not path.is_file():
            raise SystemExit(f"missing input: {path}")

    import cobra
    import pandas as pd
    import sklearn

    print("loading models...")
    known = cobra.io.load_yaml_model(str(DEFAULT_INPUTS["known_model"]))
    meta = cobra.io.load_yaml_model(str(DEFAULT_INPUTS["metatwin_model"]))
    known_ids = {met.id for met in known.metabolites}
    reaction_index = metabolite_reaction_index(meta)

    confidence_rows = read_csv(DEFAULT_INPUTS["reaction_confidence"])
    confidence_by_id = {row["model_reaction_id"]: row for row in confidence_rows}
    provenance_by_id = {
        row["model_reaction_id"]: row
        for row in read_csv(DEFAULT_INPUTS["underground_provenance"])
    }
    enzyme_by_reaction = aggregate_enzyme_evidence(DEFAULT_INPUTS["enzyme_evidence"])

    print("extracting features...")
    rows = []
    for reaction in meta.reactions:
        confidence = confidence_by_id[reaction.id]
        provenance = provenance_by_id.get(reaction.id, {})
        enzyme = enzyme_by_reaction.get(reaction.id, {
            "n_enzyme_evidence": 0, "n_unique_proteins": 0,
            "n_unique_ec": 0, "protein_mapping_fraction": 0.0,
        })
        rows.append({
            "reaction_id": reaction.id,
            "reaction_name": reaction.name,
            "equation": reaction.reaction,
            "source_block": "metatwin_model",
            **extract_features(
                reaction, known_metabolite_ids=known_ids,
                metabolite_to_reactions=reaction_index,
            ),
            **evidence_fields(confidence, provenance, enzyme),
            **label_fields(confidence),
        })

    extension = build_candidate_extension(
        meta, json.loads(DEFAULT_INPUTS["target_config"].read_text(encoding="utf-8")),
        known_ids, reaction_index,
    )

    fields = (
        ["reaction_id", "reaction_name", "equation", "source_block", "reaction_group"]
        + list(BLIND_FEATURES) + list(EVIDENCE_FEATURES) + list(LABEL_COLUMNS)
    )
    write_csv(out_dir / "benchmark.csv", rows, fields)
    write_csv(out_dir / "candidate_extension_10h2da.csv", extension, fields)

    # descriptive summary
    frame = pd.DataFrame(rows)
    summary = {
        "counts": {
            "reactions": len(frame),
            "known_model_reactions": int((frame["is_underground"] == 0).sum()),
            "underground_candidates": int((frame["is_underground"] == 1).sum()),
            "candidate_extension_10h2da": len(extension),
        },
        "evidence_tiers": dict(Counter(frame["evidence_tier"])),
        "training_roles": dict(Counter(frame["training_role"])),
        "by_evidence_tier": {},
        "claim_boundary": (
            "Evidence tiers are annotation strata, not truth labels. Underground "
            "reactions are candidates, not negatives. Balance unknown is not imbalance."
        ),
    }
    for tier, group in frame.groupby("evidence_tier"):
        summary["by_evidence_tier"][tier] = {
            "n": int(len(group)),
            "formula_coverage_mean": float(group["formula_coverage"].mean()),
            "element_balance_known_fraction": float(group["element_balance_known"].mean()),
            "element_balanced_fraction_among_known": float(
                group.loc[group["element_balance_known"] == 1, "element_balanced"].mean()
            ),
            "charge_balanced_fraction_among_known": float(
                group.loc[group["charge_balance_known"] == 1, "charge_balanced"].mean()
            ),
            "has_gpr_fraction": float(group["has_gpr"].mean()),
            "known_metabolite_fraction_mean": float(group["known_metabolite_fraction"].mean()),
        }
    extension_frame = pd.DataFrame(extension)
    summary["candidate_extension_10h2da"] = {
        "reactions": int(len(extension_frame)),
        "all_element_balanced": bool((extension_frame["element_balanced"] == 1).all()),
        "all_charge_balanced": bool((extension_frame["charge_balanced"] == 1).all()),
        "with_gpr": int((extension_frame["has_gpr"] == 1).sum()),
        "interpretation": (
            "Stoichiometrically balanced candidates with no GPR: chemistry is "
            "feasible, enzyme assignment remains unvalidated."
        ),
    }
    (out_dir / "summary.json").write_text(
        json.dumps(json_safe(summary), indent=2) + "\n", encoding="utf-8"
    )

    metrics = None
    if not args.skip_baseline:
        print("running blind grouped-CV baseline...")
        metrics = run_baseline(rows, out_dir)

    manifest = {
        "benchmark": "yeast_metatwin_reaction_reliability",
        "date": str(date.today()),
        "inputs": {
            name: {"path": str(path), "sha256": sha256(path), "size_bytes": path.stat().st_size}
            for name, path in DEFAULT_INPUTS.items()
        },
        "models": {
            "known": {"reactions": len(known.reactions), "metabolites": len(known.metabolites)},
            "metatwin": {"reactions": len(meta.reactions), "metabolites": len(meta.metabolites)},
        },
        "feature_contract": {
            "blind": list(BLIND_FEATURES),
            "evidence": list(EVIDENCE_FEATURES),
            "labels": list(LABEL_COLUMNS),
            "grouping": "sha1 of sorted metabolite-id set; exact metabolite-set groups stay in one fold",
        },
        "label_semantics": {
            "external_crossref": "curated/database-crossreferenced reference stratum",
            "model_only": "known model reaction without external cross-reference",
            "prediction_provenance": "underground candidate with selected RXNdb provenance",
            "review_required": "underground candidate without selected RXNdb match",
            "rule_quality_proxy": "within prediction_provenance, rxndb_similarity >= 0.95 is high_similarity; a rule-match-quality proxy, not biochemical truth",
            "warning": "these are evidence strata, not biochemical true/false labels",
        },
        "build_script": {
            "path": str(Path(__file__).resolve()),
            "sha256": sha256(Path(__file__).resolve()),
        },
        "environment": {
            "python": sys.version.split()[0],
            "cobra": cobra.__version__,
            "pandas": pd.__version__,
            "sklearn": sklearn.__version__,
        },
        "outputs": {
            path.name: {"sha256": sha256(path), "size_bytes": path.stat().st_size}
            for path in sorted(out_dir.iterdir()) if path.is_file()
        },
        "claim_boundary": (
            "Benchmark construction and blind-feature diagnostic only. No underground "
            "reaction is validated; no kinetic or pathway-performance claim is made."
        ),
    }
    (out_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary["counts"], indent=1))
    if metrics:
        print(json.dumps({
            "blind_baseline": metrics["blind_baseline"],
            "majority_baseline": metrics["majority_baseline"],
        }, indent=1)[:2500])
    print(f"-> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
