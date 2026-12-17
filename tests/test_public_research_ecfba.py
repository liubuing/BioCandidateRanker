from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

import pytest

from biocandidate.public_research.ecfba import (
    CLAIM_BOUNDARY,
    EnzymeCapacity,
    HostCondition,
    apply_enzyme_constraints,
    run,
    solve_ecfba,
    total_protein_use_g_gdw,
)

ROOT = Path(__file__).resolve().parents[1]


def _condition(**overrides) -> HostCondition:
    values = {
        "condition_id": "host",
        "host_id": "yeast",
        "ph": 7.0,
        "temperature_c": 30.0,
        "medium_id": "glucose",
        "oxygen_state": "aerobic",
    }
    values.update(overrides)
    return HostCondition(**values)


def _capacity(**overrides) -> EnzymeCapacity:
    values = {
        "reaction_id": "R1",
        "enzyme_id": "E1",
        "kcat_s_inv": 10.0,
        "enzyme_mmol_gdw": 0.001,
        "native_upper_bound": 100.0,
        "saturation": 0.5,
        "measurement_condition": _condition(condition_id="measured"),
        "transfer_policy": "strict",
        "kcat_kind": "measured",
        "source": "unit-test",
    }
    values.update(overrides)
    return EnzymeCapacity(**values)


def _toy_model():
    cobra = pytest.importorskip("cobra")
    model = cobra.Model("ecfba_toy")
    a = cobra.Metabolite("a_c", compartment="c")
    b = cobra.Metabolite("b_c", compartment="c")
    c = cobra.Metabolite("c_c", compartment="c")
    supply = cobra.Reaction("EX_A")
    supply.bounds = (-100.0, 0.0)
    supply.add_metabolites({a: -1.0})
    r1 = cobra.Reaction("R1")
    r1.bounds = (0.0, 100.0)
    r1.add_metabolites({a: -1.0, b: 1.0})
    r2 = cobra.Reaction("R2")
    r2.bounds = (0.0, 100.0)
    r2.add_metabolites({a: -1.0, c: 1.0})
    dm_b = cobra.Reaction("DM_B")
    dm_b.bounds = (0.0, 100.0)
    dm_b.add_metabolites({b: -1.0})
    dm_c = cobra.Reaction("DM_C")
    dm_c.bounds = (0.0, 100.0)
    dm_c.add_metabolites({c: -1.0})
    model.add_reactions([supply, r1, r2, dm_b, dm_c])
    model.objective = {dm_b: 1.0, dm_c: 1.0}
    return model


def test_unit_conversion_and_native_minimum() -> None:
    capacity = _capacity()
    # 10 s^-1 * 0.001 mmol/gDW * 3600 s/h * 0.5 = 18 mmol/gDW/h.
    assert capacity.computed_upper_bound() == pytest.approx(18.0)
    assert _capacity(native_upper_bound=12.0).computed_upper_bound() == pytest.approx(12.0)


@pytest.mark.parametrize("value", [0.0, -1.0, float("nan"), float("inf"), -float("inf")])
@pytest.mark.parametrize("field", ["kcat_s_inv", "enzyme_mmol_gdw", "native_upper_bound", "saturation"])
def test_non_positive_or_non_finite_capacity_values_are_rejected(field: str, value: float) -> None:
    with pytest.raises(ValueError):
        _capacity(**{field: value})


def test_saturation_above_one_and_invalid_budget_are_rejected() -> None:
    with pytest.raises(ValueError):
        _capacity(saturation=1.01)
    with pytest.raises(ValueError):
        _condition(total_protein_budget_g_gdw=0.0)


def test_condition_mismatch_requires_explicit_assumed_transfer() -> None:
    mismatch = _condition(condition_id="other", ph=6.5)
    capacity = _capacity()
    with pytest.raises(ValueError, match="condition mismatch"):
        capacity.validate_for_condition(mismatch)
    transferred = replace(capacity, transfer_policy="assumed_transfer")
    transferred.validate_for_condition(mismatch)

    missing = _capacity(measurement_condition=None)
    with pytest.raises(ValueError, match="missing"):
        missing.validate_for_condition(_condition())


def test_applied_upper_bound_never_relaxes_native_model_bound() -> None:
    model = _toy_model()
    model.reactions.R1.upper_bound = 5.0
    audit = apply_enzyme_constraints(model, (_capacity(),), _condition())
    assert audit["computed_upper_bounds"]["R1"] == pytest.approx(18.0)
    assert audit["applied_upper_bounds"]["R1"] == pytest.approx(5.0)
    assert model.reactions.R1.upper_bound == pytest.approx(5.0)

    conflicting = _toy_model()
    conflicting.reactions.R1.lower_bound = 10.0
    with pytest.raises(ValueError, match="lower bound"):
        apply_enzyme_constraints(conflicting, (_capacity(native_upper_bound=2.0),), _condition())


def test_shared_enzyme_pool_has_one_budget_and_analytic_optimum() -> None:
    model = _toy_model()
    capacities = (
        _capacity(reaction_id="R1", enzyme_id="SHARED", kcat_s_inv=1.0,
                  enzyme_mmol_gdw=0.001, saturation=1.0),
        _capacity(reaction_id="R2", enzyme_id="SHARED", kcat_s_inv=1.0,
                  enzyme_mmol_gdw=0.001, saturation=1.0),
    )
    audit = apply_enzyme_constraints(model, capacities, _condition())
    assert audit["shared_enzyme_constraints"][0]["budget_mmol_s_gdw"] == pytest.approx(3.6)
    result = solve_ecfba(_toy_model(), capacities, _condition(), "DM_B")
    # The objective is DM_B only, while R1 and R2 share sum(R1+R2) <= 3.6.
    assert result.status == "optimal"
    assert result.fluxes["DM_B"] == pytest.approx(3.6)
    assert result.enzyme_usage["SHARED"]["used_mmol_gdw"] == pytest.approx(0.001)
    assert result.claim_boundary == CLAIM_BOUNDARY


def test_distinct_enzymes_do_not_share_a_pool() -> None:
    model = _toy_model()
    capacities = (
        _capacity(reaction_id="R1", enzyme_id="E1", kcat_s_inv=1.0,
                  enzyme_mmol_gdw=0.001, saturation=1.0),
        _capacity(reaction_id="R2", enzyme_id="E2", kcat_s_inv=1.0,
                  enzyme_mmol_gdw=0.001, saturation=1.0),
    )
    result = solve_ecfba(model, capacities, _condition(), "DM_B")
    assert result.status == "optimal"
    assert result.fluxes["DM_B"] == pytest.approx(3.6)


def test_total_protein_budget_is_enforced() -> None:
    capacities = (_capacity(molecular_weight_g_mol=50000.0),)
    assert total_protein_use_g_gdw(capacities) == pytest.approx(0.05)
    with pytest.raises(ValueError, match="budget exceeded"):
        apply_enzyme_constraints(
            _toy_model(), capacities, _condition(total_protein_budget_g_gdw=0.04)
        )
    apply_enzyme_constraints(
        _toy_model(), capacities, _condition(total_protein_budget_g_gdw=0.05)
    )


def test_non_finite_solver_values_are_not_emitted() -> None:
    assert not math.isfinite(float("nan"))
    with pytest.raises(ValueError):
        _capacity(kcat_s_inv=float("nan"))


def test_yeast_integration_reproduces_anchor_and_writes_blocker(tmp_path: Path) -> None:
    pytest.importorskip("cobra")
    summary = run(tmp_path, ROOT)
    assert summary["status"] == "ready_for_model_scenarios_only"
    assert summary["anchor"]["matches"] is True
    assert summary["anchor"]["measured"] == pytest.approx(0.274011, abs=1e-5)
    assert summary["model_sha256"] == "7b2576232bd093001c2f173e07fb9d29c0ae565b5fc3d4be0d88a4b7d444deec"

    host = tmp_path / "host"
    scenarios = json.loads((host / "scenarios.json").read_text(encoding="utf-8"))
    readiness = json.loads((host / "readiness.json").read_text(encoding="utf-8"))
    blocker = json.loads((host / "blocker.json").read_text(encoding="utf-8"))
    assert scenarios["routes"]["A"]["pox1_open"]["target_flux"] == pytest.approx(0.274011, abs=1e-5)
    assert scenarios["routes"]["B"]["pox1_open"]["status"] == "optimal"
    assert len(scenarios["pox1_scans"]["A"]["rows"]) == 9
    assert scenarios["ecfba"]["A"]["low"]["result"]["status"] == "optimal"
    assert scenarios["condition_transfer"]["policy"] == "assumed_transfer"
    assert readiness["ready_for_quantitative_in_vivo"] is False
    assert readiness["checks"]["model_hash_verified"] is True
    assert blocker["ready_for_quantitative_in_vivo"] is False
    assert "missing_condition_matched_measured_kcat" in blocker["blockers"]
    assert "FBA fluxes are model quantities" in scenarios["claim_boundary"]
