from __future__ import annotations

import json
from pathlib import Path

import pytest

from biocandidate.public_research.hda import build_matrix, run

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def matrix() -> dict:
    return build_matrix(ROOT)


def test_matrix_merges_all_workflow_four_sources(matrix: dict) -> None:
    counts = matrix["counts"]
    assert counts["curated_task_rows"] == 18
    assert counts["synbiofoodb_enzyme_rows"] == 146
    assert counts["synbiofoodb_exact_c10_rows"] == 33
    assert counts["review_files"] == 10
    assert counts["total_rows"] == 164
    assert counts["formal_labels"] == 0
    assert counts["admitted_kinetic_rows"] == 0
    assert len(matrix["sources"]) == 19
    assert matrix["routes"]["route_A_free_acid"]["steps"] == [
        "CAND_T2DEC_THIOESTERASE_P", "CAND_T2DEC_OMEGA_HYDROXYLASE_P"
    ]
    assert matrix["routes"]["route_B_coa_thioester"]["steps"] == [
        "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P", "CAND_10H2DA_COA_THIOESTERASE_P"
    ]


def test_identity_mappings_are_sourced_or_null(matrix: dict) -> None:
    for row in matrix["candidates"]:
        if row["uniprot"]:
            assert row["uniprot_source"]
        else:
            assert row["uniprot_source"] is None
        # No consumed source gives a direct Rhea/AlphaFold mapping for these rows.
        assert row["rhea"] is None and row["rhea_source"] is None
        assert row["pdb"] is None and row["pdb_source"] is None
        assert row["alphafold"] is None and row["alphafold_source"] is None
        assert row["actual_assayed_chain"] is None
        assert row["actual_assayed_chain_source"] is None
        assert row["sequence_role"] == "database_or_representative_sequence_not_assayed_chain"
        assert row["formal_label"] is False
        assert row["gate_status"] == "open"
        assert row["open_gates"]


def test_curated_rows_keep_route_roles_and_domain_inference_separate(matrix: dict) -> None:
    rows = {row["row_id"]: row for row in matrix["candidates"]}
    route_a = rows["CYP52M1_B8QHP1_dec2enoicAcid_routeA"]
    assert route_a["route"] == "route_A_free_acid"
    assert route_a["role"] == "omega_hydroxylation"
    assert route_a["substrate_form"] == "unsaturated_fatty_acid"
    assert route_a["model_reaction_id"] == "CAND_T2DEC_OMEGA_HYDROXYLASE_P"
    assert route_a["evidence_grade"] == "E1_sequence_reaction_hypothesis"
    assert route_a["domain"]["prior_status"] == "uncalibrated_inference_not_a_rank"

    route_b = rows["CYP52M1_B8QHP1_dec2enoylCoA_routeB"]
    assert route_b["route"] == "route_B_coa_thioester"
    assert route_b["substrate_form"] == "coa_thioester"
    assert route_b["model_reaction_id"] == "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P"

    terminal = rows["SFA1_P32771_10HDA"]
    assert terminal["route"] == "terminal_oxidation"
    assert terminal["role"] == "terminal_alcohol_oxidation"
    assert terminal["model_reaction_id"] is None


def test_synbiofoodb_rows_are_engineering_leads_not_kinetics(matrix: dict) -> None:
    synbio = [row for row in matrix["candidates"] if row["row_id"].startswith("synbio:")]
    assert len(synbio) == 146
    assert sum(row["n_carbon"] == 10 for row in synbio) == 33
    assert all(row["evidence_grade"] == "E0_database_engineering_annotation" for row in synbio)
    assert all(row["reaction"] is None and row["model_reaction_id"] is None for row in synbio)
    assert all(row["formal_label"] is False for row in synbio)
    assert matrix["synbiofoodb_screen"]["claim_boundary"]
    assert "no kcat/km" in matrix["synbiofoodb_screen"]["claim_boundary"].lower()


def test_structure_leads_are_not_assigned_to_candidate_chains(matrix: dict) -> None:
    leads = matrix["structure_leads_not_candidate_mappings"]
    assert leads
    assert all("not" in lead["scope"] for lead in leads)
    assert any("Macs" in lead["scope"] for lead in leads)


def test_run_writes_required_hda_outputs(tmp_path: Path, matrix: dict) -> None:
    summary = run(tmp_path, ROOT)
    assert summary["status"] == "completed"
    matrix_path = tmp_path / "hda" / "candidate_matrix.json"
    mechanism_path = tmp_path / "hda" / "mechanism_map.md"
    assert matrix_path.is_file() and mechanism_path.is_file()
    written = json.loads(matrix_path.read_text(encoding="utf-8"))
    assert written["counts"] == matrix["counts"]
    text = mechanism_path.read_text(encoding="utf-8")
    assert "Route A" in text and "Route B" in text
    assert "No formal label" in text
    assert "UniProt representative sequences" in text
