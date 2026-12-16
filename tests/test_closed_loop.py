"""Tests for the pathway experiment closed loop."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.closed_loop import (  # noqa: E402
    ExperimentRequest,
    ExperimentResult,
    apply_update,
    kinetic_update_from_result,
    prequential_kinetic_record,
    run_cycle,
    validate_result,
)
from biocandidate.pathway_reliability import (  # noqa: E402
    PathwayReaction,
    PathwayReliabilityPropagator,
)


def request() -> ExperimentRequest:
    return ExperimentRequest(
        request_id="req1",
        pathway_id="p1",
        reaction_id="r1",
        enzyme="CYP",
        uniprot="P1",
        substrate_name="substrate",
        substrate_smiles="CCCCCCCCCC(=O)O",
        construct_sequence="MST",
        assay_type="exact_substrate_enzymology",
        primary_readout="kcat/Km",
        reason="demo",
    )


def result() -> ExperimentResult:
    return ExperimentResult(
        request_id="req1",
        reaction_id="r1",
        kcat_replicates_s_inv=(1.0, 1.2, 1.4),
        km_m=0.1,
        product_confirmed=True,
        construct_sequence="MST",
        substrate_smiles="CCCCCCCCCC(=O)O",
        conditions={
            "ph": 7.0, "temperature_C": 30.0,
            "buffer": "phosphate", "enzyme_concentration": "0.1 uM",
        },
        provenance={
            "source": "synthetic_demo", "date": "2026-12-16",
            "operator_or_lab": "demo",
        },
        synthetic=True,
    )


def reaction(reaction_id: str = "r1", *, mean: float = 0.3) -> PathwayReaction:
    return PathwayReaction(
        reaction_id=reaction_id,
        enzyme=reaction_id,
        evidence_probability=0.7,
        evidence_abstain=True,
        ood_distance=9.0,
        ood_threshold=2.0,
        log10_kcat_mean=mean,
        log10_kcat_sd=0.5,
        sequence_length=500,
        flux_requirement_mmol_gdw_h=0.274,
        enzyme_budget_mg_gdw=2.0,
    )


def test_result_validation_rejects_missing_conditions_and_provenance():
    req = request()
    good = result()
    validate_result(good, req)
    bad_conditions = ExperimentResult(
        request_id=good.request_id, reaction_id=good.reaction_id,
        kcat_replicates_s_inv=good.kcat_replicates_s_inv, km_m=good.km_m,
        product_confirmed=True, construct_sequence=good.construct_sequence,
        substrate_smiles=good.substrate_smiles, conditions={"ph": 7.0},
        provenance=good.provenance, synthetic=True,
    )
    with pytest.raises(ValueError, match="missing assay conditions"):
        validate_result(bad_conditions, req)
    bad_provenance = ExperimentResult(
        request_id=good.request_id, reaction_id=good.reaction_id,
        kcat_replicates_s_inv=good.kcat_replicates_s_inv, km_m=good.km_m,
        product_confirmed=True, construct_sequence=good.construct_sequence,
        substrate_smiles=good.substrate_smiles, conditions=good.conditions,
        provenance={"source": "synthetic_demo"}, synthetic=True,
    )
    with pytest.raises(ValueError, match="missing provenance"):
        validate_result(bad_provenance, req)


def test_prequential_record_uses_frozen_prior_and_hashes_result():
    record = prequential_kinetic_record(result(), prior_mean=0.0, prior_sd=0.5)
    observed = sum(math.log10(v) for v in (1.0, 1.2, 1.4)) / 3
    assert record["observed_log10_kcat_mean"] == pytest.approx(observed)
    assert record["residual"] == pytest.approx(observed)
    assert record["scored_before_learning"]
    assert len(record["result_sha256"]) == 64


def test_update_replaces_kinetics_and_confirmed_evidence():
    update = kinetic_update_from_result(result(), prior_sd=0.5)
    updated = apply_update(reaction(), update)
    assert updated.evidence_probability == 1.0
    assert not updated.evidence_abstain
    assert updated.log10_kcat_mean == pytest.approx(update.log10_kcat_mean)
    assert updated.log10_kcat_sd == pytest.approx(update.log10_kcat_sd)


def test_run_cycle_changes_pathway_decision():
    before = {"p1": [reaction("r1"), reaction("r2", mean=0.8)]}
    req = request()
    res = result()
    cycle = run_cycle(
        cycle_id="demo", before_reactions=before, requests=[req], results=[res],
        propagator=PathwayReliabilityPropagator(
            ood_prior_mean=0.7, n_samples=3000, seed=7,
        ),
        synthetic=True,
    )
    assert cycle.synthetic
    assert len(cycle.prequential_records) == 1
    assert cycle.after[0]["evidence_support"]["mean"] > cycle.before[0]["evidence_support"]["mean"]
    assert len(cycle.decision_changes) == 1
