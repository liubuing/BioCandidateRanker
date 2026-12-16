"""Demonstrate the full 10H2DA closed loop with explicitly synthetic F2b data.

The demo is intentionally end-to-end: pathway report -> two CYP52M1
exact-substrate requests -> strict result validation -> prequential scoring by
the frozen prior -> kinetic/evidence update -> pathway re-report.

All measurements below are SYNTHETIC. They exist only to prove the machinery
and must never be cited as biological evidence or used to activate a real model.
"""

from __future__ import annotations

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

from biocandidate.closed_loop import (  # noqa: E402
    ExperimentRequest,
    ExperimentResult,
    run_cycle,
)
from biocandidate.pathway_reliability import (  # noqa: E402
    PathwayReaction,
    PathwayReliabilityPropagator,
)

SCORED = ROOT / "artifacts/reaction-reliability/models/candidate_extension_scored.csv"
PREDICTIONS = ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json"
CANDIDATES = ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway.json"
PILOT = ROOT / "artifacts/fusion-yeast-pilot/pilot_results.json"
METRICS = ROOT / "artifacts/reaction-reliability/models/metrics.json"
SEQUENCES = ROOT / "artifacts/10h2da-yeast-prediction/sequences"
OUT_DIR = ROOT / "artifacts/reaction-reliability/closed-loop"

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
BUDGET_MG_GDW = 2.0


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
    candidate_payload = json.loads(CANDIDATES.read_text(encoding="utf-8"))
    candidates = {row["candidate_id"]: row for row in candidate_payload["candidates"]}
    pilot = json.loads(PILOT.read_text(encoding="utf-8"))
    metrics = json.loads(METRICS.read_text(encoding="utf-8"))
    flux = float(pilot["unconstrained_anchor"]["target_flux"])
    prior_mean = (
        metrics["underground_rule_quality"]["positive_rows"]
        / metrics["underground_rule_quality"]["rows"]
    )

    before_reactions = {}
    for pathway_id, reaction_ids in PATHWAYS.items():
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
                enzyme_budget_mg_gdw=BUDGET_MG_GDW,
                min_enzyme_mg_gdw=float(cost["min_enzyme_mg_gdw"]),
            ))
        before_reactions[pathway_id] = reactions

    requests = []
    results = []
    demo_specs = [
        (
            "route_A_free_acid", "CAND_T2DEC_OMEGA_HYDROXYLASE_P",
            "CYP52M1_B8QHP1_dec2enoicAcid_routeA", (1.3, 1.5, 1.7), 0.20,
        ),
        (
            "route_B_coa_bound", "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P",
            "CYP52M1_B8QHP1_dec2enoylCoA_routeB", (4.2, 4.8, 5.4), 0.05,
        ),
    ]
    for pathway_id, reaction_id, candidate_id, kcat_replicates, km in demo_specs:
        candidate = candidates[candidate_id]
        cost = pilot["enzyme_cost_to_sustain_anchor"][reaction_id]
        request = ExperimentRequest(
            request_id=f"demo:{pathway_id}:{reaction_id}",
            pathway_id=pathway_id,
            reaction_id=reaction_id,
            enzyme=cost["enzyme"],
            uniprot=cost["uniprot"],
            substrate_name=candidate["substrate_name"],
            substrate_smiles=candidate["substrate_smiles"],
            construct_sequence=candidate["sequence"],
            assay_type="exact_substrate_enzymology",
            primary_readout="kcat/Km plus omega-product confirmation",
            reason="closed-loop demo: highest-priority pathway reaction",
        )
        requests.append(request)
        results.append(ExperimentResult(
            request_id=request.request_id,
            reaction_id=reaction_id,
            kcat_replicates_s_inv=kcat_replicates,
            km_m=km,
            product_confirmed=True,
            construct_sequence=request.construct_sequence,
            substrate_smiles=request.substrate_smiles,
            conditions={
                "ph": 7.0,
                "temperature_C": 30.0,
                "buffer": "50 mM potassium phosphate",
                "enzyme_concentration": "0.1 uM",
            },
            provenance={
                "source": "synthetic_demo",
                "date": "2026-12-16",
                "operator_or_lab": "closed-loop-demo",
            },
            synthetic=True,
        ))

    propagator = PathwayReliabilityPropagator(
        ood_prior_mean=prior_mean, n_samples=20000, seed=20261216,
    )
    cycle = run_cycle(
        cycle_id="10h2da_closed_loop_synthetic_demo",
        before_reactions=before_reactions,
        requests=requests,
        results=results,
        propagator=propagator,
        synthetic=True,
    )

    payload = {
        "cycle": cycle.__dict__,
        "synthetic": True,
        "warning": "ALL MEASUREMENTS ARE SYNTHETIC; demonstration only, not biological evidence.",
        "inputs": {
            "scored_candidates": {"path": str(SCORED), "sha256": sha256(SCORED)},
            "kcat_predictions": {"path": str(PREDICTIONS), "sha256": sha256(PREDICTIONS)},
            "candidate_inputs": {"path": str(CANDIDATES), "sha256": sha256(CANDIDATES)},
            "pilot": {"path": str(PILOT), "sha256": sha256(PILOT)},
            "reliability_metrics": {"path": str(METRICS), "sha256": sha256(METRICS)},
        },
    }
    (OUT_DIR / "closed_loop_demo.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    pd.DataFrame(cycle.decision_changes).to_csv(
        OUT_DIR / "decision_changes.csv", index=False
    )
    pd.DataFrame(cycle.requests).to_csv(
        OUT_DIR / "experiment_requests.csv", index=False
    )
    pd.DataFrame(cycle.prequential_records).to_csv(
        OUT_DIR / "prequential_records.csv", index=False
    )

    manifest = {
        "build": "10h2da_closed_loop_synthetic_demo",
        "date": str(date.today()),
        "synthetic": True,
        "inputs": payload["inputs"],
        "outputs": {
            path.name: {"sha256": sha256(path), "size_bytes": path.stat().st_size}
            for path in sorted(OUT_DIR.iterdir()) if path.is_file()
        },
        "claim_boundary": payload["warning"],
    }
    (OUT_DIR / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    print(pd.DataFrame(cycle.decision_changes).to_string(index=False))
    print("\nnext experiments after update:")
    for report in cycle.after:
        print(report["pathway_id"], "->", report["next_experiment"]["reaction_id"])
    print(f"-> {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
