"""Fixture tests for the read-only NEXT_ACTIONS decision layer."""

from __future__ import annotations

import inspect
import json
import shutil
import socket
from pathlib import Path

import pytest

from biocandidate.closed_loop import ExperimentRequest, ExperimentResult
from biocandidate.public_research import decision


def _write_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _write_jsonl(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join(json.dumps(row, ensure_ascii=False) + "\n" for row in rows),
        encoding="utf-8",
    )


def _report() -> dict:
    return {
        "pathway_id": "route_A_free_acid__enzyme_budget_2mg_gdw",
        "evidence_support": {"mean": 0.55},
        "kinetic_feasibility": {"mean": 0.33},
        "combined_success_proxy": {"mean": 0.18},
        "reactions": [{
            "reaction_id": "r1",
            "enzyme": "CYP52M1",
            "evidence_probability": 0.69,
            "evidence_abstain": True,
            "ood_distance": 9.0,
            "ood_threshold": 2.0,
            "enzyme_budget_mg_gdw": 2.0,
        }],
        "next_experiment": {
            "reaction_id": "r1",
            "enzyme": "CYP52M1",
            "reason": "OOD evidence and kinetic feasibility dominate the decision risk.",
        },
        "unresolved_due_to_ood": True,
        "assumptions": {"claim_boundary": "decision support only"},
    }


@pytest.fixture
def workspace(tmp_path):
    repo = tmp_path / "repo"
    output = repo / "artifacts" / "public-research-20261216"
    _write_json(
        repo / "artifacts" / "reaction-reliability" / "pathways"
        / "10h2da_pathway_reliability.json",
        {
            "reports": [_report()],
            "ood_prior_mean": 0.747,
            "flux_requirement_mmol_gdw_h": 0.274,
            "claim_boundary": "Proxy only; both routes are OOD and unresolved.",
        },
    )
    _write_json(output / "hda" / "candidate_matrix.json", {
        "candidates": [{
            "model_reaction_id": "r1",
            "enzyme": "CYP52M1",
            "uniprot": "P12345",
            "substrate_name": "(E)-dec-2-enoic acid",
            "substrate_smiles": "CCCCCCC/C=C/C(=O)O",
            "actual_assayed_chain": None,
            "domain": {"pair": {"smiles": "CCCCCCC/C=C/C(=O)O"}},
        }],
    })
    _write_json(output / "literature" / "bias_report.json", {
        "counts": {
            "annotation_dispositions": 408,
            "measurement_reviews": 85,
            "passed_measurement_reviews": 36,
            "pending_measurement_reviews": 49,
            "new_admissions": 0,
        },
        "actual_chain": {"exact_assayed_sequence": 44, "denominator": 85},
        "route3": {"status": "planned_not_executed", "measurements_created": 0},
    })
    _write_jsonl(output / "sequence_resolution" / "resolved.jsonl", [{
        "reaction_id": "r1",
        "uniprot": "P12345",
        "substrate_name": "(E)-dec-2-enoic acid",
        "substrate_smiles": "CCCCCCC/C=C/C(=O)O",
        "construct_sequence": "MSTVWY",
        "construct_sequence_role": "actual_assayed_chain",
        "reference_sequence": "MSTVWYREFERENCE",
    }])
    _write_jsonl(output / "recovery" / "actions.jsonl", [
        {
            "action_id": "online:r1",
            "channel": "online_recovery",
            "title": "Recover public source evidence",
            "reason": "A public repository may resolve the held evidence.",
            "priority": 2,
            "coverage_delta": {"value": 1, "unit": "measurement_review"},
            "expected_information_gain": 0.4,
            "relative_cost": 1.0,
        },
        {
            "action_id": "author:r1",
            "channel": "author_request",
            "title": "Request exact construct and raw curves",
            "reason": "The public source does not resolve the assayed construct.",
            "priority": 3,
            "coverage_delta": {"value": 2, "unit": "measurement_review"},
            "expected_information_gain": 0.6,
            "relative_cost": 2.0,
            "required_owner_decisions": ["Approve the author-email draft manually"],
        },
    ])
    _write_json(output / "panel" / "selected.json", {
        "selected_reactions": [{
            "pathway_id": "route_A_free_acid__enzyme_budget_2mg_gdw",
            "reaction_id": "r1",
            "enzyme": "CYP52M1",
            "reason": "Measure exact-substrate kcat/Km for the OOD bottleneck.",
            "priority": 1,
            "coverage_delta": {"value": 3, "unit": "prospective_measurements"},
            "expected_information_gain": 0.8,
            "relative_cost": 4.0,
            "alternatives": ["Resolve public evidence first", "Defer pending owner budget"],
            "stop_rule": "Stop if exact chain or substrate identity is not confirmed.",
        }],
    })
    return repo, output


def test_run_schema_actions_and_result_channel(workspace):
    repo, output = workspace
    result = decision.run(output, repo)

    assert result["status"] == decision.READY_STATUS
    assert result["schema_version"] == "public-research-next-actions/1"
    assert list(result["action_lines"]) == list(decision.CHANNEL_ORDER)
    assert {line["action_count"] for line in result["action_lines"].values()} == {1}
    assert [action["priority"] for action in result["actions"]] == [1, 2, 3]
    assert {action["channel"] for action in result["actions"]} == set(decision.CHANNEL_ORDER)

    required_action_fields = {
        "action_id", "channel", "priority", "rationale", "coverage_delta",
        "expected_information_gain", "cost_effectiveness", "ood", "unresolved",
        "alternatives", "stop_rule", "required_owner_decisions", "claim_boundary",
    }
    assert all(required_action_fields <= set(action) for action in result["actions"])
    wet = next(action for action in result["actions"] if action["channel"] == "wet_lab")
    assert wet["coverage_delta"]["value"] == 3
    assert wet["expected_information_gain"]["value"] == 0.8
    assert wet["cost_effectiveness"]["value"] == pytest.approx(0.2)
    assert wet["ood"]["status"] == "ood"
    assert wet["unresolved"]["status"] is True

    assert result["result_channel"]["type"] == "biocandidate.closed_loop.ExperimentResult"
    assert result["result_channel"]["results_generated_by_this_module"] == 0
    assert result["result_channel"]["synthetic_results_allowed_for_real_run"] is False
    assert set(result["result_channel"]["fields"]) == set(ExperimentResult.__dataclass_fields__)
    assert set(result["result_channel"]["required_fields"]) == set(ExperimentResult.__dataclass_fields__) - {
        "synthetic"
    }
    assert "results" not in result
    assert (output / "next" / "next_actions.json").is_file()
    assert (output / "next" / "NEXT_ACTIONS_CN.md").is_file()
    assert json.loads((output / "next" / "next_actions.json").read_text(encoding="utf-8")) == result


def test_panel_request_uses_closed_loop_factory_and_exact_identity(workspace, monkeypatch):
    repo, output = workspace
    original = decision.request_from_report
    calls = []

    def tracked(report, request_prefix):
        calls.append((report, request_prefix))
        request = original(report, request_prefix)
        assert isinstance(request, ExperimentRequest)
        return request

    monkeypatch.setattr(decision, "request_from_report", tracked)
    result = decision.run(output, repo)

    assert len(calls) == 1
    assert len(result["experiment_requests"]) == 1
    request = result["experiment_requests"][0]
    assert set(request) == set(ExperimentRequest.__dataclass_fields__)
    assert request["reaction_id"] == "r1"
    assert request["uniprot"] == "P12345"
    assert request["substrate_smiles"] == "CCCCCCC/C=C/C(=O)O"
    assert request["construct_sequence"] == "MSTVWY"
    assert request["required_fields"] == list(ExperimentRequest.__dataclass_fields__["required_fields"].default)
    assert result["request_readiness"][0]["identity_complete"] is True
    assert result["request_readiness"][0]["execution_authorized"] is False


def test_reference_sequence_is_not_promoted_to_assayed_construct(workspace):
    repo, output = workspace
    _write_jsonl(output / "sequence_resolution" / "resolved.jsonl", [{
        "reaction_id": "r1",
        "uniprot": "P12345",
        "substrate_name": "(E)-dec-2-enoic acid",
        "substrate_smiles": "CCCCCCC/C=C/C(=O)O",
        "reference_sequence": "MSTVWYREFERENCE",
        "construct_sequence": "MSTVWYREFERENCE",
        "construct_sequence_role": "database_or_representative_sequence_not_assayed_chain",
    }])
    result = decision.run(output, repo)

    request = result["experiment_requests"][0]
    assert request["construct_sequence"] == ""
    assert result["request_readiness"][0]["identity_complete"] is False
    assert "construct_sequence" in result["request_readiness"][0]["missing_identity_fields"]
    assert any(
        item["decision_id"] == "owner-wet-lab-identity" for item in result["owner_decisions"]
    )


def test_owner_decisions_remain_pending_and_claim_boundaries_are_explicit(workspace):
    repo, output = workspace
    result = decision.run(output, repo)

    assert result["owner_decisions"]
    assert all(item["status"] == "pending_owner" for item in result["owner_decisions"])
    assert any(item["decision_id"] == "owner-author-request-approval"
               for item in result["owner_decisions"])
    assert any("Approve the author-email draft manually" in item["question"]
               for item in result["owner_decisions"])
    assert "不发送作者请求" in result["claim_boundary"]
    assert "不执行湿实验" in result["claim_boundary"]
    assert "不写正式准入账本" in result["claim_boundary"]
    assert "不构成活性" in result["claim_boundary"]
    for action in result["actions"]:
        assert action["claim_boundary"]
        assert action["required_owner_decisions"]


@pytest.mark.parametrize(
    ("relative_path", "label"),
    [
        ("artifacts/public-research-20261216/panel", "panel"),
        ("artifacts/public-research-20261216/recovery", "recovery"),
        ("artifacts/public-research-20261216/sequence_resolution", "sequence_resolution"),
        ("artifacts/reaction-reliability/pathways/10h2da_pathway_reliability.json",
         "pathway_reliability"),
        ("artifacts/public-research-20261216/hda/candidate_matrix.json", "hda_candidate_matrix"),
        ("artifacts/public-research-20261216/literature/bias_report.json", "literature_bias_report"),
    ],
)
def test_missing_required_input_is_blocked_without_fabrication(workspace, relative_path, label):
    repo, output = workspace
    target = repo / relative_path
    if target.is_dir():
        shutil.rmtree(target)
    else:
        target.unlink()

    result = decision.run(output, repo)

    assert result["status"] == decision.BLOCKED_STATUS
    assert label in result["missing_inputs"]
    assert result["actions"] == []
    assert result["experiment_requests"] == []
    assert result["request_readiness"] == []
    assert result["governance"]["author_requests_sent"] == 0
    assert result["governance"]["wet_experiments_performed"] == 0
    assert (output / "next" / "next_actions.json").is_file()
    assert (output / "next" / "NEXT_ACTIONS_CN.md").is_file()


def test_empty_panel_selection_keeps_recovery_actions_but_blocks_wet_lab(workspace):
    repo, output = workspace
    _write_json(output / "panel" / "selected.json", {"selected_reactions": []})
    result = decision.run(output, repo)
    assert result["status"] == "partial"
    assert result["panel_status"]["status"] == "blocked"
    assert result["experiment_requests"] == []
    assert {action["channel"] for action in result["actions"]} == {"online_recovery", "author_request"}
    assert result["action_lines"]["wet_lab"]["status"] == "no_actions_provided"


def test_malformed_input_is_blocked(workspace):
    repo, output = workspace
    (output / "panel" / "selected.json").write_text("{not json\n", encoding="utf-8")
    result = decision.run(output, repo)
    assert result["status"] == decision.BLOCKED_STATUS
    assert result["invalid_inputs"]
    assert result["experiment_requests"] == []


def test_run_never_sends_author_requests_or_uses_network(workspace, monkeypatch):
    repo, output = workspace

    def forbidden(*args, **kwargs):
        raise AssertionError("decision.run must not use the network")

    monkeypatch.setattr(socket, "create_connection", forbidden)
    monkeypatch.setattr(socket.socket, "connect", forbidden)
    result = decision.run(output, repo)

    author = next(action for action in result["actions"] if action["channel"] == "author_request")
    assert author["status"] == "draft_not_sent"
    assert author["delivery"] == {
        "status": "draft_only_not_sent",
        "sent": False,
        "send_count": 0,
        "requires_owner_approval": True,
    }
    assert result["governance"]["network_requests"] == 0
    assert result["governance"]["author_requests_sent"] == 0


def test_run_writes_only_the_two_next_artifacts(workspace):
    repo, output = workspace
    before = {path.relative_to(repo) for path in repo.rglob("*") if path.is_file()}
    decision.run(output, repo)
    after = {path.relative_to(repo) for path in repo.rglob("*") if path.is_file()}
    assert after - before == {
        Path("artifacts/public-research-20261216/next/next_actions.json"),
        Path("artifacts/public-research-20261216/next/NEXT_ACTIONS_CN.md"),
    }


def test_panel_jsonl_selection_is_supported(workspace):
    repo, output = workspace
    selected_path = output / "panel" / "selected.json"
    row = json.loads(selected_path.read_text(encoding="utf-8"))["selected_reactions"][0]
    selected_path.unlink()
    _write_jsonl(output / "panel" / "selected.jsonl", [row])

    result = decision.run(output, repo)

    assert result["status"] == decision.READY_STATUS, result["reason"]
    assert len(result["experiment_requests"]) == 1
    assert result["experiment_requests"][0]["reaction_id"] == "r1"


def test_public_run_signature_is_exact():
    assert list(inspect.signature(decision.run).parameters) == ["output_root", "repo_root"]
