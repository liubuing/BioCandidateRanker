"""Propagate reaction reliability to the two 10H2DA candidate pathways.

Combines the calibrated/OOD-aware reaction scores with the frozen prior's
log10(kcat) distributions and the fusion pilot's flux/enzyme-cost ledger.
Outputs evidence support, kinetic feasibility, a combined success proxy, and
the next most informative experiment for each route and enzyme-budget scenario.

Claim boundary: all outputs are decision-support proxies under explicit
independence and enzyme-budget assumptions. Both routes contain OOD reactions,
so their evidence support is unresolved; the proxy must not be quoted as a
validated pathway success probability or yield.
"""

from __future__ import annotations

import csv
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

import pandas as pd  # noqa: E402

from biocandidate.pathway_reliability import (  # noqa: E402
    PathwayReaction,
    PathwayReliabilityPropagator,
)

SCORED = ROOT / "artifacts/reaction-reliability/models/candidate_extension_scored.csv"
PREDICTIONS = ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json"
PILOT = ROOT / "artifacts/fusion-yeast-pilot/pilot_results.json"
METRICS = ROOT / "artifacts/reaction-reliability/models/metrics.json"
SEQUENCES = ROOT / "artifacts/10h2da-yeast-prediction/sequences"
OUT_DIR = ROOT / "artifacts/reaction-reliability/pathways"

REACTION_TO_CANDIDATE = {
    "CAND_T2DEC_THIOESTERASE_P": "TES1_P41903_dec2enoylCoA",
    "CAND_T2DEC_OMEGA_HYDROXYLASE_P": "CYP52M1_B8QHP1_dec2enoicAcid_routeA",
    "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P": "CYP52M1_B8QHP1_dec2enoylCoA_routeB",
    "CAND_10H2DA_COA_THIOESTERASE_P": "TES1_P41903_10HOdec2enoylCoA",
}
PATHWAYS = {
    "route_A_free_acid": [
        "CAND_T2DEC_THIOESTERASE_P",
        "CAND_T2DEC_OMEGA_HYDROXYLASE_P",
    ],
    "route_B_coa_bound": [
        "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P",
        "CAND_10H2DA_COA_THIOESTERASE_P",
    ],
}
ENZYME_BUDGETS_MG_GDW = (0.5, 1.0, 2.0, 5.0, 10.0)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sequence_length(uniprot: str) -> int:
    lines = (SEQUENCES / f"{uniprot}.fasta").read_text().splitlines()
    return sum(len(line.strip()) for line in lines if not line.startswith(">"))


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    scored = pd.read_csv(SCORED).set_index("reaction_id")
    predictions_payload = json.loads(PREDICTIONS.read_text(encoding="utf-8"))
    predictions = {
        row["candidate_id"]: row["tasks"]["log10_kcat"]
        for row in predictions_payload["predictions"]
    }
    pilot = json.loads(PILOT.read_text(encoding="utf-8"))
    metrics = json.loads(METRICS.read_text(encoding="utf-8"))
    flux = float(pilot["unconstrained_anchor"]["target_flux"])
    prior_mean = (
        metrics["underground_rule_quality"]["positive_rows"]
        / metrics["underground_rule_quality"]["rows"]
    )

    reports = []
    flat_rows = []
    for pathway_id, reaction_ids in PATHWAYS.items():
        for budget in ENZYME_BUDGETS_MG_GDW:
            reactions = []
            for reaction_id in reaction_ids:
                score = scored.loc[reaction_id]
                candidate_id = REACTION_TO_CANDIDATE[reaction_id]
                kinetic = predictions[candidate_id]
                cost = pilot["enzyme_cost_to_sustain_anchor"][reaction_id]
                reactions.append(PathwayReaction(
                    reaction_id=reaction_id,
                    enzyme=cost["enzyme"],
                    evidence_probability=float(score["reliability_probability"]),
                    evidence_abstain=bool(score["abstain_ood"]),
                    ood_distance=float(score["ood_distance"]),
                    ood_threshold=float(score["ood_threshold"]),
                    log10_kcat_mean=float(kinetic["mean"]),
                    log10_kcat_sd=float(kinetic["standard_deviation"]),
                    sequence_length=sequence_length(cost["uniprot"]),
                    flux_requirement_mmol_gdw_h=flux,
                    enzyme_budget_mg_gdw=budget,
                    min_enzyme_mg_gdw=float(cost["min_enzyme_mg_gdw"]),
                ))
            propagator = PathwayReliabilityPropagator(
                ood_prior_mean=prior_mean, seed=20261216,
            )
            report = propagator.report(
                f"{pathway_id}__enzyme_budget_{budget:g}mg_gdw", reactions
            )
            reports.append(report)
            flat_rows.append({
                "pathway_id": pathway_id,
                "enzyme_budget_mg_gdw": budget,
                "evidence_support_mean": report.evidence_support["mean"],
                "evidence_support_p05": report.evidence_support["p05"],
                "evidence_support_p95": report.evidence_support["p95"],
                "kinetic_feasibility_mean": report.kinetic_feasibility["mean"],
                "kinetic_feasibility_p05": report.kinetic_feasibility["p05"],
                "kinetic_feasibility_p95": report.kinetic_feasibility["p95"],
                "combined_success_proxy_mean": report.combined_success_proxy["mean"],
                "combined_success_proxy_p05": report.combined_success_proxy["p05"],
                "combined_success_proxy_p95": report.combined_success_proxy["p95"],
                "unresolved_due_to_ood": report.unresolved_due_to_ood,
                "next_experiment_reaction": report.next_experiment["reaction_id"],
                "next_experiment_enzyme": report.next_experiment["enzyme"],
                "next_experiment_score": report.next_experiment["priority_score"],
            })

    payload = {
        "build": "10h2da_pathway_reliability_propagation",
        "date": str(date.today()),
        "inputs": {
            "scored_candidates": {"path": str(SCORED), "sha256": sha256(SCORED)},
            "kcat_predictions": {"path": str(PREDICTIONS), "sha256": sha256(PREDICTIONS)},
            "pilot": {"path": str(PILOT), "sha256": sha256(PILOT)},
            "reliability_metrics": {"path": str(METRICS), "sha256": sha256(METRICS)},
        },
        "flux_requirement_mmol_gdw_h": flux,
        "ood_prior_mean": prior_mean,
        "enzyme_budgets_mg_gdw": list(ENZYME_BUDGETS_MG_GDW),
        "reports": [report.__dict__ for report in reports],
        "claim_boundary": (
            "Decision-support proxy under independence and assumed enzyme budgets. "
            "Both pathways contain OOD reactions and are unresolved; no biochemical "
            "validation, titer, yield, or industrial-performance claim is made."
        ),
    }
    (OUT_DIR / "10h2da_pathway_reliability.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    pd.DataFrame(flat_rows).to_csv(OUT_DIR / "10h2da_pathway_reliability.csv", index=False)

    manifest = {
        "build": "10h2da_pathway_reliability_propagation",
        "date": str(date.today()),
        "inputs": payload["inputs"],
        "outputs": {
            path.name: {"sha256": sha256(path), "size_bytes": path.stat().st_size}
            for path in sorted(OUT_DIR.iterdir()) if path.is_file()
        },
        "claim_boundary": payload["claim_boundary"],
    }
    (OUT_DIR / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    print(pd.DataFrame(flat_rows)[[
        "pathway_id", "enzyme_budget_mg_gdw", "evidence_support_mean",
        "kinetic_feasibility_mean", "combined_success_proxy_mean",
        "unresolved_due_to_ood", "next_experiment_reaction",
    ]].to_string(index=False))
    print(f"-> {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
