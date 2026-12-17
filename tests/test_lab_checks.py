"""Tests for the executable acceptance gates.

Each test names a gate that until now existed only in prose and pins which
purpose it blocks: a wrong label (total-protein denominator, unsaturated
assay, consumed substrate) must never reach the working model, while a gap in
evidence volume (one batch, missing licence) must only block the formal
protocol.

中文：验收门槛测试：会让数值变成错标签的门槛必须阻断工作模型，
证据数量类的缺口只阻断正式协议。
"""

from __future__ import annotations

import json

import pytest

from biocandidate.lab import checks, ingest

SEQUENCE = "MSTAGKVIKCKAAVLWELKKP"
GOOD = {
    "measurement_id": "m1", "program": "temporal_pool", "campaign_id": "c1",
    "construct_id": "SCADH-01", "organism": "Saccharomyces cerevisiae",
    "sequence": SEQUENCE, "substrate_name": "1-butanol", "substrate_smiles": "CCCCCO",
    "ph": 7.5, "temperature_c": 30, "buffer": "50 mM Tris", "readout": "NADH 340 nm",
    "active_enzyme_conc": 100, "active_enzyme_unit": "nM",
    "denominator_method": "active_site_titration", "purity_percent": 95,
    "chain_confirmation_method": "intact mass LC-MS", "chain_confirmation_status": "confirmed",
    "kcat": 5.0, "kcat_unit": "s^-1", "km": 120, "s_max": 1200,
    "n_nonzero_points": 10, "consumption_percent": 4, "timepoints_in_window": 6,
    "technical_cv_percent": 5,
    "source_file": "plate-01.xlsx", "source_locator": "初速!A12",
    "measurement_article_doi": "10.1000/example", "publication_date": "2026-01-01",
    "dataset_url": "https://doi.org/10.1000/example", "license": "CC-BY-4.0",
}
CLEAN_CONTEXT = {
    "duplicate": False, "batches_in_condition": 3, "batch_cv_percent": 8.0,
    "campaign_reference": None, "homology": {"status": "no_hit", "hits": []},
}


def _evaluate(overrides=None, context=None, program=None):
    record = {**GOOD, **(overrides or {})}
    if program is not None:
        record["program"] = program
    for key, value in list(record.items()):
        if value is REMOVE:
            del record[key]
    document = {"records": [record]}
    bundle = ingest.build_bundles(
        ingest.parse_upload([{"name": "m.json", "text": json.dumps(document)}], mode="fitted"),
        mode="fitted")[0]
    result = checks.evaluate(bundle["record"], bundle, {**CLEAN_CONTEXT, **(context or {})})
    return result, {check["id"]: check for check in result["checks"]}


REMOVE = object()


def _blocked(result, purpose):
    return [check["reason_code"] for check in result["checks"]
            if check["gates"].get(purpose) and check["level"] in ("fail", "not_run")]


def test_a_complete_record_is_accepted_for_both_purposes():
    result, by_id = _evaluate()
    assert result["status"] == "accepted"
    assert result["working_ready"] and result["protocol_ready"]
    assert result["label_log10_kcat"] == pytest.approx(0.699, abs=1e-3)
    assert by_id["value.denominator"]["level"] == "pass"
    assert by_id["saturation.range"]["details"]["s_max_over_km"] == pytest.approx(10.0)


# --- gates that protect the label -------------------------------------------


@pytest.mark.parametrize("overrides,reason,check_id", [
    ({"denominator_method": "Bradford total protein"}, "denominator_missing", "value.denominator"),
    ({"denominator_method": REMOVE}, "denominator_missing", "value.denominator"),
    ({"denominator_method": "estimated from yield"}, "denominator_missing", "value.denominator"),
    ({"s_max": 300}, "saturation_missing", "saturation.range"),
    ({"km": REMOVE, "s_max": REMOVE}, "saturation_missing", "saturation.range"),
    ({"consumption_percent": 15}, "consumption_exceeded", "initial_rate.consumption"),
    ({"timepoints_in_window": 2}, "value_invalid", "initial_rate.multipoint"),
    ({"sequence": SEQUENCE[:-1] + "X"}, "construct_unresolved", "sequence.exact"),
    ({"substrate_smiles": "CCCCCO.CCO"}, "substrate_undefined", "substrate.defined"),
    ({"substrate_smiles": "not a molecule"}, "substrate_undefined", "substrate.defined"),
    ({"ph": REMOVE}, "condition_missing", "assay.ph"),
    ({"ph": 15}, "condition_missing", "assay.ph"),
    ({"kcat": "abc"}, "intake_error", "intake.errors"),
    ({"kcat": REMOVE, "status": "made_up_status"}, "value_invalid", "status.known"),
])
def test_a_wrong_value_never_reaches_the_working_model(overrides, reason, check_id):
    result, by_id = _evaluate(overrides)
    assert not result["working_ready"] and result["status"] == "rejected"
    assert by_id[check_id]["level"] == "fail"
    assert reason in result["reason_codes"]
    assert result["label_log10_kcat"] is None


def test_an_unconfirmed_chain_blocks_the_protocol_but_is_flagged_for_the_working_model():
    result, by_id = _evaluate({"chain_confirmation_status": REMOVE,
                               "chain_confirmation_method": REMOVE})
    assert result["working_ready"] and not result["protocol_ready"]
    assert by_id["chain.confirmed"]["level"] == "warn"
    result, by_id = _evaluate({"chain_confirmation_status": "unresolved"})
    assert not result["working_ready"]
    assert "chain_unconfirmed" in result["reason_codes"]


def test_a_duplicate_measurement_is_rejected():
    result, by_id = _evaluate(context={"duplicate": True})
    assert not result["working_ready"]
    assert by_id["identity.unique"]["level"] == "fail"


# --- gaps in evidence volume block only the formal protocol -------------------


def test_one_batch_blocks_the_protocol_but_not_the_working_model():
    result, by_id = _evaluate(context={"batches_in_condition": 1, "batch_cv_percent": None})
    assert result["working_ready"] and not result["protocol_ready"]
    assert by_id["batches.count"]["level"] == "warn"
    assert by_id["batches.cv"]["level"] == "not_run"
    assert _blocked(result, "working") == []


@pytest.mark.parametrize("overrides,context,check_id", [
    ({"purity_percent": 80}, {}, "batch.purity"),
    ({"technical_cv_percent": 30}, {}, "replicates.technical_cv"),
    ({}, {"batch_cv_percent": 40.0}, "batches.cv"),
    ({"n_nonzero_points": 5}, {}, "fit.points"),
    ({"buffer": REMOVE, "readout": REMOVE}, {}, "assay.details"),
])
def test_quality_doubts_block_the_protocol_only(overrides, context, check_id):
    result, by_id = _evaluate(overrides, context)
    assert result["working_ready"], _blocked(result, "working")
    assert not result["protocol_ready"]
    assert by_id[check_id]["gates"] == {"protocol": True}


def test_evidence_that_was_not_supplied_is_reported_as_not_run():
    result, by_id = _evaluate({"consumption_percent": REMOVE, "timepoints_in_window": REMOVE,
                               "technical_cv_percent": REMOVE})
    assert result["working_ready"]
    assert by_id["initial_rate.consumption"]["level"] == "not_run"
    assert by_id["initial_rate.multipoint"]["level"] == "not_run"
    assert not result["protocol_ready"]


# --- program-specific gates --------------------------------------------------


def test_the_temporal_pool_requires_an_outlet_a_date_and_an_open_licence():
    result, by_id = _evaluate({"measurement_article_doi": REMOVE, "dataset_url": REMOVE},
                              program="temporal_pool")
    assert result["working_ready"] and not result["protocol_ready"]
    assert "outlet_missing" in result["reason_codes"]
    result, by_id = _evaluate({"publication_date": "2019-05-01"}, program="temporal_pool")
    assert by_id["outlet.temporal"]["level"] == "fail"
    result, by_id = _evaluate({"license": "CC BY-NC 4.0"}, program="temporal_pool")
    assert by_id["license.measurement_table"]["level"] == "fail"
    assert "license" in result["reason_codes"]
    result, by_id = _evaluate({"license": "cc by 4.0"}, program="temporal_pool")
    assert by_id["license.measurement_table"]["level"] == "pass"


def test_the_specialist_line_does_not_ask_for_an_outlet_but_for_a_reaction():
    result, by_id = _evaluate({"measurement_article_doi": REMOVE, "publication_date": REMOVE,
                               "license": REMOVE, "reaction": "butanol + NAD+ -> butanal + NADH"},
                              program="hda_specialist")
    assert result["protocol_ready"], _blocked(result, "protocol")
    result, by_id = _evaluate({"reaction": REMOVE}, program="hda_specialist")
    assert result["working_ready"] and not result["protocol_ready"]
    assert by_id["assay.reaction"]["gates"] == {"protocol": True}


def test_homology_to_the_development_set_excludes_from_the_pool_but_not_the_specialist_line():
    hit = {"homology": {"status": "hit", "hits": ["seq-1"]}}
    result, by_id = _evaluate(context=hit, program="temporal_pool")
    assert result["working_ready"] and not result["protocol_ready"]
    assert by_id["leakage.mmseqs"]["reason_code"] == "homology_hit"
    reaction = {"reaction": "butanol + NAD+ -> butanal + NADH"}
    result, by_id = _evaluate(reaction, context=hit, program="hda_specialist")
    assert result["protocol_ready"], _blocked(result, "protocol")
    assert by_id["leakage.mmseqs"]["level"] == "warn"
    result, by_id = _evaluate(reaction, context={"homology": {"status": "not_run"}},
                              program="temporal_pool")
    assert by_id["leakage.mmseqs"]["level"] == "not_run"
    assert result["working_ready"] and not result["protocol_ready"]


def test_a_campaign_may_not_mix_conditions():
    reference = ["CCCCCO", 7.5, 30.0, "NADH 340 nm", "50 mM Tris", ""]
    same = _evaluate(context={"campaign_reference": reference})[0]
    assert same["protocol_ready"]
    other = _evaluate(context={"campaign_reference": ["CCCCCCO", 7.5, 30.0, "NADH 340 nm",
                                                       "50 mM Tris", ""]})[0]
    assert other["working_ready"] and not other["protocol_ready"]
    assert "campaign_mixed" in other["reason_codes"]


# --- negative attempts -------------------------------------------------------


def test_negative_attempts_are_kept_and_only_need_their_reason():
    result, by_id = _evaluate({"status": "not_detected", "reason": "无可检出的醇氧化活性",
                               "detection_limit": 0.05, "kcat": REMOVE})
    assert result["status"] == "attempt"
    assert not result["working_ready"] and result["label_log10_kcat"] is None
    assert by_id["attempt.reason"]["level"] == "pass"
    result, by_id = _evaluate({"status": "censored", "kcat": REMOVE})
    assert result["status"] == "attempt"
    assert by_id["attempt.detection_limit"]["level"] == "warn"
    assert by_id["attempt.reason"]["level"] == "warn"


# --- raw uploads take their evidence from the computation --------------------


def test_a_raw_upload_takes_its_evidence_from_its_own_time_series():
    import test_lab_ingest as fixtures
    document = {"records": [{
        "measurement_id": "m1", "program": "hda_specialist", "campaign_id": "ADH-C6-OH",
        "sequence": SEQUENCE, "substrate_name": "butanol", "substrate_smiles": "CCCCCO",
        "reaction": "butanol + NAD+ -> butanal + NADH", "active_enzyme_conc": 10,
        "denominator_method": "active_site_titration", "purity_percent": 96,
        "chain_confirmation_status": "confirmed", "chain_confirmation_method": "LC-MS",
        "source_file": "plate.xlsx", "source_locator": "A1",
    }]}
    defaults, _records, plate_map, series = fixtures._raw_files()
    files = [defaults, plate_map, series, {"name": "record.json", "text": json.dumps(document)}]
    bundle = ingest.build_bundles(ingest.parse_upload(files, mode="raw"), mode="raw")[0]
    result = checks.evaluate(bundle["record"], bundle, CLEAN_CONTEXT)
    by_id = {check["id"]: check for check in result["checks"]}
    assert bundle["errors"] == []
    # consumption and the linear window are measured, not declared
    assert by_id["initial_rate.consumption"]["level"] == "pass"
    assert by_id["initial_rate.multipoint"]["details"]["n"] == 10
    # the plate stops at twice the fitted Km, so the saturation gate refuses it
    assert by_id["saturation.range"]["details"]["s_max_over_km"] == pytest.approx(2.0)
    assert by_id["saturation.range"]["level"] == "fail"
    assert result["status"] == "rejected" and "saturation_missing" in result["reason_codes"]


def test_program_registry_defaults_match_the_frozen_protocols():
    assert checks.PROGRAMS["temporal_pool"].default_lane == "locked"
    assert checks.PROGRAMS["temporal_pool"].temporal_cutoff == "2023-01-01"
    assert checks.PROGRAMS["hda_specialist"].default_lane == "learning"
    assert checks.PROGRAMS["hda_specialist"].protocol_status == "draft_unfrozen"
    assert checks.PROGRAMS["hda_specialist"].min_batches == 3
    with pytest.raises(ValueError, match="unknown program"):
        _evaluate(program="nonsense")
    assert "homology_hit" in checks.REASON_CODES and "saturation_missing" in checks.REASON_CODES


def test_denominator_classification_reads_free_text():
    assert checks.classify_denominator("E-64 活性位点滴定") == "active"
    assert checks.classify_denominator("Active-site titration") == "active"
    assert checks.classify_denominator("Bradford") == "total_protein"
    assert checks.classify_denominator("A280 with extinction coefficient") == "total_protein"
    assert checks.classify_denominator("from the purification yield") == "unknown"
