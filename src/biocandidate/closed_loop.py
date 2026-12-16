"""Closed-loop orchestration for pathway decision experiments.

The loop is deliberately small and strict:

    pathway report -> experiment request -> validated result -> prequential
    score -> kinetic/evidence update -> pathway re-report

A result is scored by the frozen prior *before* it can update the pathway
state. Direct experimental confirmation overrides the model's evidence score
for that reaction; measured kcat replicates replace the prior's kinetic
distribution. Synthetic results are allowed only for an explicit demo and can
never activate a real model state.

Claim boundary: this module orchestrates decision support. It does not claim
that a synthetic result is biological evidence, and it does not auto-retrain
the global reaction-reliability classifier.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from dataclasses import asdict, dataclass, field
from datetime import date
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .pathway_reliability import PathwayReaction, PathwayReliabilityPropagator

AMINO_ACIDS = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZJUO]+$")


@dataclass(frozen=True)
class ExperimentRequest:
    request_id: str
    pathway_id: str
    reaction_id: str
    enzyme: str
    uniprot: str
    substrate_name: str
    substrate_smiles: str
    construct_sequence: str
    assay_type: str
    primary_readout: str
    reason: str
    required_fields: tuple[str, ...] = (
        "kcat_replicates_s_inv", "km_m", "product_confirmed",
        "construct_sequence", "substrate_smiles", "conditions", "provenance",
    )


@dataclass(frozen=True)
class ExperimentResult:
    request_id: str
    reaction_id: str
    kcat_replicates_s_inv: tuple[float, ...]
    km_m: float
    product_confirmed: bool
    construct_sequence: str
    substrate_smiles: str
    conditions: dict[str, Any]
    provenance: dict[str, Any]
    synthetic: bool = False

    def __post_init__(self):
        if not self.kcat_replicates_s_inv:
            raise ValueError("at least one kcat replicate is required")
        if any(not math.isfinite(value) or value <= 0 for value in self.kcat_replicates_s_inv):
            raise ValueError("kcat replicates must be finite and positive")
        if not math.isfinite(self.km_m) or self.km_m <= 0:
            raise ValueError("Km must be finite and positive")
        if not AMINO_ACIDS.fullmatch(self.construct_sequence.upper()):
            raise ValueError("construct sequence contains invalid residues")
        if not self.substrate_smiles:
            raise ValueError("substrate SMILES is required")
        if not self.conditions:
            raise ValueError("assay conditions are required")
        if not self.provenance:
            raise ValueError("provenance is required")


@dataclass
class KineticUpdate:
    reaction_id: str
    log10_kcat_mean: float
    log10_kcat_sd: float
    n_replicates: int
    km_m: float
    product_confirmed: bool
    source: str
    synthetic: bool


@dataclass
class ClosedLoopCycle:
    cycle_id: str
    synthetic: bool
    before: list[dict[str, Any]]
    requests: list[dict[str, Any]]
    prequential_records: list[dict[str, Any]]
    updates: list[dict[str, Any]]
    after: list[dict[str, Any]]
    decision_changes: list[dict[str, Any]]
    metadata: dict[str, Any] = field(default_factory=dict)


def _hash_payload(payload: Any) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, ensure_ascii=False).encode("utf-8")
    ).hexdigest()


def validate_result(result: ExperimentResult, request: ExperimentRequest) -> None:
    """Fail closed on identity, structure, condition, or provenance gaps."""
    if result.request_id != request.request_id or result.reaction_id != request.reaction_id:
        raise ValueError("result does not match the experiment request")
    if result.construct_sequence.upper() != request.construct_sequence.upper():
        raise ValueError("construct sequence differs from the request")
    if result.substrate_smiles != request.substrate_smiles:
        raise ValueError("substrate SMILES differs from the request")
    try:
        from rdkit import Chem
        if Chem.MolFromSmiles(result.substrate_smiles) is None:
            raise ValueError("substrate SMILES failed RDKit parsing")
    except ImportError:
        pass
    required_conditions = {"ph", "temperature_C", "buffer", "enzyme_concentration"}
    missing = required_conditions - set(result.conditions)
    if missing:
        raise ValueError(f"missing assay conditions: {sorted(missing)}")
    required_provenance = {"source", "date", "operator_or_lab"}
    missing = required_provenance - set(result.provenance)
    if missing:
        raise ValueError(f"missing provenance fields: {sorted(missing)}")


def prequential_kinetic_record(result: ExperimentResult,
                               prior_mean: float,
                               prior_sd: float) -> dict[str, Any]:
    """Freeze the prior prediction and residual before the result is learned."""
    observed = float(np.mean(np.log10(result.kcat_replicates_s_inv)))
    residual = observed - prior_mean
    return {
        "reaction_id": result.reaction_id,
        "request_id": result.request_id,
        "prior_log10_kcat_mean": float(prior_mean),
        "prior_log10_kcat_sd": float(prior_sd),
        "observed_log10_kcat_mean": observed,
        "residual": float(residual),
        "z_score": float(residual / prior_sd),
        "result_sha256": _hash_payload(asdict(result)),
        "synthetic": result.synthetic,
        "scored_before_learning": True,
    }


def kinetic_update_from_result(result: ExperimentResult,
                               prior_sd: float) -> KineticUpdate:
    values = np.log10(np.asarray(result.kcat_replicates_s_inv, dtype=float))
    n = len(values)
    sd = float(np.std(values, ddof=1)) if n > 1 else float(prior_sd)
    sd = max(sd, 0.10)
    return KineticUpdate(
        reaction_id=result.reaction_id,
        log10_kcat_mean=float(np.mean(values)),
        log10_kcat_sd=sd,
        n_replicates=n,
        km_m=float(result.km_m),
        product_confirmed=bool(result.product_confirmed),
        source="direct_experiment" if not result.synthetic else "synthetic_demo",
        synthetic=result.synthetic,
    )


def apply_update(reaction: PathwayReaction, update: KineticUpdate) -> PathwayReaction:
    """Direct evidence overrides model evidence; measured kinetics replace prior."""
    if update.reaction_id != reaction.reaction_id:
        raise ValueError("update reaction id mismatch")
    evidence_probability = 1.0 if update.product_confirmed else reaction.evidence_probability
    evidence_abstain = False if update.product_confirmed else reaction.evidence_abstain
    return PathwayReaction(
        reaction_id=reaction.reaction_id,
        enzyme=reaction.enzyme,
        evidence_probability=evidence_probability,
        evidence_abstain=evidence_abstain,
        ood_distance=reaction.ood_distance,
        ood_threshold=reaction.ood_threshold,
        log10_kcat_mean=update.log10_kcat_mean,
        log10_kcat_sd=update.log10_kcat_sd,
        sequence_length=reaction.sequence_length,
        flux_requirement_mmol_gdw_h=reaction.flux_requirement_mmol_gdw_h,
        enzyme_budget_mg_gdw=reaction.enzyme_budget_mg_gdw,
        min_enzyme_mg_gdw=reaction.min_enzyme_mg_gdw,
    )


def request_from_report(report, request_prefix: str) -> ExperimentRequest:
    next_experiment = report.next_experiment
    reaction = next(
        row for row in report.reactions
        if row["reaction_id"] == next_experiment["reaction_id"]
    )
    return ExperimentRequest(
        request_id=f"{request_prefix}:{reaction['reaction_id']}",
        pathway_id=report.pathway_id,
        reaction_id=reaction["reaction_id"],
        enzyme=reaction["enzyme"],
        uniprot="",
        substrate_name="",
        substrate_smiles="",
        construct_sequence="",
        assay_type="exact_substrate_enzymology",
        primary_readout="kcat/Km plus product confirmation",
        reason=next_experiment["reason"],
    )


def run_cycle(
    *,
    cycle_id: str,
    before_reactions: dict[str, list[PathwayReaction]],
    requests: Sequence[ExperimentRequest],
    results: Sequence[ExperimentResult],
    propagator: PathwayReliabilityPropagator,
    synthetic: bool,
) -> ClosedLoopCycle:
    """Run one complete plan -> ingest -> score -> update -> re-report cycle."""
    if any(result.synthetic != synthetic for result in results):
        raise ValueError("all results in a cycle must share the same synthetic flag")
    request_by_id = {request.request_id: request for request in requests}
    updates: dict[str, KineticUpdate] = {}
    prequential = []
    reaction_lookup = {
        reaction.reaction_id: reaction
        for reactions in before_reactions.values() for reaction in reactions
    }
    for result in results:
        request = request_by_id.get(result.request_id)
        if request is None:
            raise ValueError(f"no request for result {result.request_id}")
        validate_result(result, request)
        prior = reaction_lookup[result.reaction_id]
        prequential.append(prequential_kinetic_record(
            result, prior.log10_kcat_mean, prior.log10_kcat_sd
        ))
        updates[result.reaction_id] = kinetic_update_from_result(result, prior.log10_kcat_sd)

    after_reactions = {
        pathway_id: [
            apply_update(reaction, updates[reaction.reaction_id])
            if reaction.reaction_id in updates else reaction
            for reaction in reactions
        ]
        for pathway_id, reactions in before_reactions.items()
    }
    before = [
        propagator.report(pathway_id, reactions).__dict__
        for pathway_id, reactions in before_reactions.items()
    ]
    after = [
        propagator.report(pathway_id, reactions).__dict__
        for pathway_id, reactions in after_reactions.items()
    ]
    before_by_id = {report["pathway_id"]: report for report in before}
    changes = []
    for report in after:
        old = before_by_id[report["pathway_id"]]
        changes.append({
            "pathway_id": report["pathway_id"],
            "evidence_support_before": old["evidence_support"]["mean"],
            "evidence_support_after": report["evidence_support"]["mean"],
            "kinetic_feasibility_before": old["kinetic_feasibility"]["mean"],
            "kinetic_feasibility_after": report["kinetic_feasibility"]["mean"],
            "combined_proxy_before": old["combined_success_proxy"]["mean"],
            "combined_proxy_after": report["combined_success_proxy"]["mean"],
            "next_experiment_before": old["next_experiment"]["reaction_id"],
            "next_experiment_after": report["next_experiment"]["reaction_id"],
        })
    return ClosedLoopCycle(
        cycle_id=cycle_id,
        synthetic=synthetic,
        before=before,
        requests=[asdict(request) for request in requests],
        prequential_records=prequential,
        updates=[asdict(update) for update in updates.values()],
        after=after,
        decision_changes=changes,
        metadata={
            "date": str(date.today()),
            "claim_boundary": (
                "Synthetic demo of the closed-loop machinery; not biological evidence."
                if synthetic else
                "Closed-loop decision support under declared assumptions; no yield claim."
            ),
        },
    )
