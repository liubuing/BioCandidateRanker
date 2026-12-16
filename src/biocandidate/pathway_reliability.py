"""Propagate reaction reliability to pathway-level decision support.

The propagator combines two deliberately separate layers:

1. **Evidence support** -- calibrated reaction-reliability probabilities. An
   OOD/abstained reaction is assigned a weak Beta prior instead of its
   out-of-distribution point score, and the pathway is marked ``unresolved``.
2. **Kinetic feasibility** -- the probability that each reaction's kcat can
   sustain the required flux at an assumed enzyme budget, using the prior's
   log10(kcat) mean/sd.

The product is reported as a **combined success proxy**, not a validated
biological success probability. Independence between reactions, enzyme levels,
and evidence/kinetics is an explicit simplifying assumption. The module also
identifies the bottleneck and the most informative next experiment.

Claim boundary: decision support under declared assumptions; no pathway is
validated and no titer/yield is predicted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
from scipy.stats import norm

AVERAGE_RESIDUE_MASS_DA = 110.0
SECONDS_PER_HOUR = 3600.0


@dataclass(frozen=True)
class PathwayReaction:
    reaction_id: str
    enzyme: str
    evidence_probability: float
    evidence_abstain: bool
    ood_distance: float
    ood_threshold: float
    log10_kcat_mean: float
    log10_kcat_sd: float
    sequence_length: int
    flux_requirement_mmol_gdw_h: float
    enzyme_budget_mg_gdw: float
    min_enzyme_mg_gdw: float | None = None

    def __post_init__(self):
        if self.log10_kcat_sd <= 0:
            raise ValueError("log10_kcat_sd must be positive")
        if self.enzyme_budget_mg_gdw <= 0:
            raise ValueError("enzyme_budget_mg_gdw must be positive")
        if self.flux_requirement_mmol_gdw_h < 0:
            raise ValueError("flux requirement must be non-negative")
        if self.sequence_length <= 0:
            raise ValueError("sequence_length must be positive")


@dataclass(frozen=True)
class PathwayReport:
    pathway_id: str
    evidence_support: dict[str, Any]
    kinetic_feasibility: dict[str, Any]
    combined_success_proxy: dict[str, Any]
    reactions: list[dict[str, Any]]
    next_experiment: dict[str, Any]
    unresolved_due_to_ood: bool
    assumptions: dict[str, Any]


def _beta_parameters(mean: float, strength: float) -> tuple[float, float]:
    mean = float(np.clip(mean, 1e-4, 1.0 - 1e-4))
    return mean * strength, (1.0 - mean) * strength


def _summary(samples: np.ndarray) -> dict[str, float]:
    return {
        "mean": float(samples.mean()),
        "p05": float(np.quantile(samples, 0.05)),
        "p50": float(np.quantile(samples, 0.50)),
        "p95": float(np.quantile(samples, 0.95)),
    }


class PathwayReliabilityPropagator:
    """Monte-Carlo propagation of evidence and kinetic uncertainty."""

    def __init__(
        self,
        *,
        ood_prior_mean: float,
        ood_prior_strength: float = 2.0,
        in_distribution_strength: float = 10.0,
        n_samples: int = 20000,
        seed: int = 20261216,
    ):
        if not 0 < ood_prior_mean < 1:
            raise ValueError("ood_prior_mean must be in (0, 1)")
        if ood_prior_strength <= 0 or in_distribution_strength <= 0:
            raise ValueError("prior strengths must be positive")
        self.ood_prior_mean = float(ood_prior_mean)
        self.ood_prior_strength = float(ood_prior_strength)
        self.in_distribution_strength = float(in_distribution_strength)
        self.n_samples = int(n_samples)
        self.seed = int(seed)

    def _evidence_samples(self, reactions: Sequence[PathwayReaction],
                          rng: np.random.Generator) -> tuple[np.ndarray, list[dict]]:
        product = np.ones(self.n_samples, dtype=float)
        details = []
        for reaction in reactions:
            if reaction.evidence_abstain:
                mean = self.ood_prior_mean
                strength = self.ood_prior_strength
                source = "weak_ood_prior"
            else:
                mean = reaction.evidence_probability
                strength = self.in_distribution_strength
                source = "calibrated_probability"
            alpha, beta = _beta_parameters(mean, strength)
            samples = rng.beta(alpha, beta, size=self.n_samples)
            product *= samples
            details.append({
                "reaction_id": reaction.reaction_id,
                "evidence_mean_used": mean,
                "prior_strength": strength,
                "source": source,
                "reported_probability": reaction.evidence_probability,
                "abstain_ood": reaction.evidence_abstain,
            })
        return product, details

    def _kinetic_samples(self, reactions: Sequence[PathwayReaction],
                         rng: np.random.Generator) -> tuple[np.ndarray, list[dict]]:
        success = np.ones(self.n_samples, dtype=bool)
        details = []
        for reaction in reactions:
            molecular_weight_g_mol = reaction.sequence_length * AVERAGE_RESIDUE_MASS_DA
            enzyme_mmol_gdw = reaction.enzyme_budget_mg_gdw / molecular_weight_g_mol
            required_kcat = (
                reaction.flux_requirement_mmol_gdw_h
                / (enzyme_mmol_gdw * SECONDS_PER_HOUR)
            )
            log10_required = math.log10(max(required_kcat, 1e-12))
            sampled_log10_kcat = rng.normal(
                reaction.log10_kcat_mean, reaction.log10_kcat_sd, size=self.n_samples
            )
            reaction_success = sampled_log10_kcat >= log10_required
            success &= reaction_success
            probability = float(norm.sf(
                (log10_required - reaction.log10_kcat_mean) / reaction.log10_kcat_sd
            ))
            details.append({
                "reaction_id": reaction.reaction_id,
                "enzyme_mmol_gdw": enzyme_mmol_gdw,
                "required_kcat_s_inv": required_kcat,
                "log10_required_kcat": log10_required,
                "kinetic_success_probability": probability,
                "min_enzyme_mg_gdw_point_estimate": reaction.min_enzyme_mg_gdw,
            })
        return success.astype(float), details

    def _next_experiment(self, reactions: Sequence[PathwayReaction],
                         kinetic_details: list[dict]) -> dict[str, Any]:
        kinetic_by_id = {row["reaction_id"]: row for row in kinetic_details}
        ranked = []
        for reaction in reactions:
            evidence_mean = (
                self.ood_prior_mean if reaction.evidence_abstain
                else reaction.evidence_probability
            )
            ood_excess = max(
                0.0, (reaction.ood_distance - reaction.ood_threshold) / max(reaction.ood_threshold, 1e-9)
            )
            kinetic_risk = 1.0 - kinetic_by_id[reaction.reaction_id]["kinetic_success_probability"]
            score = (1.0 - evidence_mean) + ood_excess + kinetic_risk
            ranked.append({
                "reaction_id": reaction.reaction_id,
                "enzyme": reaction.enzyme,
                "priority_score": float(score),
                "evidence_gap": float(1.0 - evidence_mean),
                "ood_excess": float(ood_excess),
                "kinetic_risk": float(kinetic_risk),
                "reason": (
                    "OOD evidence and/or kinetic feasibility is the dominant "
                    "pathway decision risk"
                ),
            })
        ranked.sort(key=lambda row: -row["priority_score"])
        return ranked[0]

    def report(self, pathway_id: str,
               reactions: Sequence[PathwayReaction]) -> PathwayReport:
        if not reactions:
            raise ValueError("at least one reaction is required")
        rng = np.random.default_rng(self.seed)
        evidence_samples, evidence_details = self._evidence_samples(reactions, rng)
        kinetic_samples, kinetic_details = self._kinetic_samples(reactions, rng)
        combined_samples = evidence_samples * kinetic_samples
        unresolved = any(reaction.evidence_abstain for reaction in reactions)
        return PathwayReport(
            pathway_id=pathway_id,
            evidence_support={**_summary(evidence_samples), "reactions": evidence_details},
            kinetic_feasibility={**_summary(kinetic_samples), "reactions": kinetic_details},
            combined_success_proxy={
                **_summary(combined_samples),
                "warning": "proxy under independence and assumed enzyme budgets; not validated success probability",
            },
            reactions=[{
                "reaction_id": reaction.reaction_id,
                "enzyme": reaction.enzyme,
                "evidence_probability": reaction.evidence_probability,
                "evidence_abstain": reaction.evidence_abstain,
                "ood_distance": reaction.ood_distance,
                "ood_threshold": reaction.ood_threshold,
                "enzyme_budget_mg_gdw": reaction.enzyme_budget_mg_gdw,
            } for reaction in reactions],
            next_experiment=self._next_experiment(reactions, kinetic_details),
            unresolved_due_to_ood=unresolved,
            assumptions={
                "evidence_model": "calibrated reaction-reliability probability; weak Beta prior for OOD",
                "kinetic_model": "normal distribution on log10(kcat) from the frozen prior",
                "enzyme_budget": "user-specified mg/gDW per enzyme; not measured abundance",
                "independence": "reactions and evidence/kinetic layers are sampled independently",
                "stoichiometry": "one unit of required flux through every listed reaction",
                "claim_boundary": "decision-support proxy; no biochemical validation or yield claim",
            },
        )
