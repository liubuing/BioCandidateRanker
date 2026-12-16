"""Tests for reaction-reliability features and balance semantics."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

pytest.importorskip("cobra")

import cobra  # noqa: E402

from biocandidate.reaction_reliability import (  # noqa: E402
    extract_features,
    parse_formula,
    reaction_balance,
    reaction_group_id,
)


def test_parse_formula_handles_counts_parentheses_and_hydrates():
    assert parse_formula("C6H10O5") == {"C": 6.0, "H": 10.0, "O": 5.0}
    assert parse_formula("Ca(OH)2") == {"Ca": 1.0, "O": 2.0, "H": 2.0}
    assert parse_formula("CuSO4.5H2O") == {
        "Cu": 1.0, "S": 1.0, "O": 9.0, "H": 10.0,
    }


def test_parse_formula_returns_unknown_not_zero():
    assert parse_formula(None) is None
    assert parse_formula("") is None
    assert parse_formula("C6H10O5?") is None


def _reaction(reaction_id: str, formula_a: str, formula_b: str,
              charge_a: int = 0, charge_b: int = 0) -> cobra.Reaction:
    model = cobra.Model("test")
    a = cobra.Metabolite("a", formula=formula_a, charge=charge_a, compartment="c")
    b = cobra.Metabolite("b", formula=formula_b, charge=charge_b, compartment="c")
    reaction = cobra.Reaction(reaction_id)
    reaction.add_metabolites({a: -1, b: 1})
    model.add_reactions([reaction])
    return reaction


def test_balanced_reaction_is_detected():
    report = reaction_balance(_reaction("r_1", "C2H6O", "C2H6O"))
    assert report.element_balance_known
    assert report.element_balanced
    assert report.max_element_imbalance == 0.0
    assert report.charge_balanced
    assert report.carbon_delta == 0.0


def test_imbalanced_reaction_is_detected():
    report = reaction_balance(_reaction("r_2", "C2H6O", "C2H4O"))
    assert report.element_balanced is False
    assert report.max_element_imbalance == 2.0
    assert report.carbon_delta == 0.0


def test_missing_formula_is_unknown_not_imbalanced():
    report = reaction_balance(_reaction("r_3", "", "C2H6O"))
    assert report.formula_coverage == 0.5
    assert not report.element_balance_known
    assert report.element_balanced is None
    assert report.max_element_imbalance is None


def test_charge_imbalance_is_detected():
    report = reaction_balance(_reaction("r_4", "C2H6O", "C2H6O", 0, -1))
    assert report.element_balanced
    assert not report.charge_balanced
    assert report.charge_imbalance == -1.0


def test_extract_features_separates_known_and_underground():
    model = cobra.Model("features")
    known = cobra.Metabolite("s_1", formula="C2H6O", charge=0, compartment="c")
    underground = cobra.Metabolite("sn_1", formula="C3H6O", charge=0, compartment="p")
    reaction = cobra.Reaction("rxn1")
    reaction.add_metabolites({known: -1, underground: 1})
    reaction.gene_reaction_rule = "GENE1 or GENE2"
    model.add_reactions([reaction])

    features = extract_features(
        reaction,
        known_metabolite_ids={"s_1"},
        metabolite_to_reactions={"s_1": {"rxn1", "r_9"}, "sn_1": {"rxn1"}},
    )
    assert features["n_known_metabolites"] == 1
    assert features["n_underground_metabolites"] == 1
    assert features["connects_known_and_underground"] == 1.0
    assert features["known_neighbor_count"] == 1
    assert features["has_peroxisome"] == 1.0
    assert features["is_transport"] == 1.0
    assert features["n_genes"] == 2
    assert features["gpr_or_count"] == 1


def test_reaction_group_is_stable_for_same_metabolite_set():
    model = cobra.Model("groups")
    a = cobra.Metabolite("a", formula="C", charge=0, compartment="c")
    b = cobra.Metabolite("b", formula="C", charge=0, compartment="c")
    c = cobra.Metabolite("c", formula="C", charge=0, compartment="c")
    r1 = cobra.Reaction("r_1")
    r1.add_metabolites({a: -1, b: 1})
    r2 = cobra.Reaction("r_2")
    r2.add_metabolites({b: 1, a: -1})
    r3 = cobra.Reaction("r_3")
    r3.add_metabolites({a: -1, c: 1})
    model.add_reactions([r1, r2, r3])
    assert reaction_group_id(r1) == reaction_group_id(r2)
    assert reaction_group_id(r1) != reaction_group_id(r3)
