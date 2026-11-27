"""Tests for the deterministic substrate descriptor contract."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

pytest.importorskip("rdkit")

from biocandidate.substrate_context import (  # noqa: E402
    SUBSTRATE_FEATURE_IDS,
    describe,
    descriptor_vector,
)

DECANOIC = "CCCCCCCCCC(=O)O"
TEN_HDA = "OCCCCCCC/C=C/C(=O)O"  # (E)-10-hydroxydec-2-enoic acid
TEN_OXO = "O=CCCCCCCCCC(=O)O"  # 10-oxodecanoic acid
SEBACIC = "OC(=O)CCCCCCCCC(=O)O"
DECANOYL_COA = (
    "CC(C)(COP(=O)(O)OP(=O)(O)OCC1C(C(C(O1)N2C=NC3=C2N=CN=C3N)O)O)"
    "C(=O)NC(CCC(=O)O)C(=O)NCCSC(=O)CCCCCCCCC"
)
DECANOL = "CCCCCCCCCCO"


def test_contract_ordering_is_stable():
    vector = descriptor_vector(DECANOIC)
    assert len(vector) == len(SUBSTRATE_FEATURE_IDS)
    assert len(set(SUBSTRATE_FEATURE_IDS)) == len(SUBSTRATE_FEATURE_IDS)


def test_decanoic_acid_is_a_c10_fatty_acid():
    d = describe(DECANOIC)
    assert d["n_carbons"] == 10
    assert d["carbon_chain_length"] == 10
    assert d["chemical_form"] == "acid"
    assert d["flag_carboxylic_acid"] == 1.0
    assert d["flag_omega_hydroxy_acid"] == 0.0


def test_10hda_is_an_omega_hydroxy_acid_with_one_double_bond():
    d = describe(TEN_HDA)
    assert d["n_carbons"] == 10
    assert d["carbon_chain_length"] == 10
    assert d["n_double_bonds"] == 1
    assert d["chemical_form"] == "omega_hydroxy_acid"
    assert d["flag_omega_hydroxy_acid"] == 1.0


def test_10_oxodecanoic_acid_carries_the_aldehyde_flag():
    d = describe(TEN_OXO)
    assert d["n_carbons"] == 10
    assert d["flag_aldehyde"] == 1.0
    # the ladder vocabulary classifies by the acid first
    assert d["chemical_form"] == "acid"


def test_sebacic_acid_is_a_diacid():
    d = describe(SEBACIC)
    assert d["flag_diacid"] == 1.0
    assert d["chemical_form"] == "dicarboxylic_acid"
    assert d["n_carbons"] == 10


def test_decanoyl_coa_is_detected_as_coa_thioester():
    d = describe(DECANOYL_COA)
    assert d["flag_thioester"] == 1.0
    assert d["flag_coa"] == 1.0
    assert d["flag_phosphate"] == 1.0
    assert d["chemical_form"] == "thioester"


def test_decanol_is_an_alcohol():
    d = describe(DECANOL)
    assert d["chemical_form"] == "alcohol"
    assert d["flag_alcohol"] == 1.0
    assert d["n_carbons"] == 10


def test_multicomponent_and_invalid_smiles_fail_closed():
    with pytest.raises(ValueError, match="multi-component"):
        describe("CCO.OCC")
    with pytest.raises(ValueError, match="parse"):
        describe("not-a-smiles")


def test_descriptor_vector_matches_describe():
    d = describe(TEN_HDA)
    vector = descriptor_vector(TEN_HDA)
    assert vector == [float(d[name]) for name in SUBSTRATE_FEATURE_IDS]
