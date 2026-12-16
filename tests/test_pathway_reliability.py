"""Tests for pathway-level reliability propagation."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.pathway_reliability import (  # noqa: E402
    PathwayReaction,
    PathwayReliabilityPropagator,
)


def reaction(
    reaction_id: str = "r1",
    *,
    evidence_probability: float = 0.8,
    evidence_abstain: bool = False,
    ood_distance: float = 1.0,
    ood_threshold: float = 2.0,
    log10_kcat_mean: float = math.log10(2.0),
    log10_kcat_sd: float = 0.5,
    sequence_length: int = 500,
    flux: float = 0.274011,
    budget: float = 2.0,
) -> PathwayReaction:
    return PathwayReaction(
        reaction_id=reaction_id,
        enzyme=reaction_id,
        evidence_probability=evidence_probability,
        evidence_abstain=evidence_abstain,
        ood_distance=ood_distance,
        ood_threshold=ood_threshold,
        log10_kcat_mean=log10_kcat_mean,
        log10_kcat_sd=log10_kcat_sd,
        sequence_length=sequence_length,
        flux_requirement_mmol_gdw_h=flux,
        enzyme_budget_mg_gdw=budget,
    )


def propagator() -> PathwayReliabilityPropagator:
    return PathwayReliabilityPropagator(
        ood_prior_mean=0.7, n_samples=5000, seed=7,
    )


def test_ood_reaction_uses_prior_and_marks_pathway_unresolved():
    report = propagator().report("p", [reaction(evidence_abstain=True, ood_distance=9.0)])
    assert report.unresolved_due_to_ood
    detail = report.evidence_support["reactions"][0]
    assert detail["source"] == "weak_ood_prior"
    assert detail["evidence_mean_used"] == pytest.approx(0.7)


def test_kinetic_feasibility_increases_with_enzyme_budget():
    low = propagator().report("low", [reaction(budget=0.5)])
    high = propagator().report("high", [reaction(budget=5.0)])
    assert high.kinetic_feasibility["mean"] > low.kinetic_feasibility["mean"]


def test_point_estimate_minimum_enzyme_gives_half_kinetic_probability():
    kcat = 2.0
    flux = 0.274011
    length = 500
    molecular_weight = length * 110.0
    enzyme_mmol = flux / (kcat * 3600.0)
    budget = enzyme_mmol * molecular_weight
    report = propagator().report("p", [reaction(budget=budget)])
    detail = report.kinetic_feasibility["reactions"][0]
    assert detail["required_kcat_s_inv"] == pytest.approx(kcat, rel=1e-6)
    assert detail["kinetic_success_probability"] == pytest.approx(0.5, abs=1e-9)


def test_next_experiment_prefers_ood_bottleneck():
    in_dist = reaction("in_dist", evidence_probability=0.8, ood_distance=1.0)
    ood = reaction("ood", evidence_probability=0.7, evidence_abstain=True, ood_distance=10.0)
    report = propagator().report("p", [in_dist, ood])
    assert report.next_experiment["reaction_id"] == "ood"


def test_combined_proxy_is_bounded_by_both_layers():
    report = propagator().report("p", [reaction(), reaction("r2", budget=3.0)])
    assert report.combined_success_proxy["mean"] <= report.evidence_support["mean"] + 1e-12
    assert report.combined_success_proxy["mean"] <= report.kinetic_feasibility["mean"] + 1e-12
