from __future__ import annotations

import hashlib
import json

from biocandidate.public_research import panel


def make_candidate(
    index: int,
    *,
    family: str | None = None,
    substrate: str | None = None,
    form: str | None = None,
    chain: int | None = None,
    construct: str | None = None,
) -> dict:
    forms = ("fatty_acid", "alcohol", "aldehyde", "coa_thioester")
    return {
        "candidate_id": f"candidate-{index:03d}",
        "panel": "10HDA",
        "source": "test://candidate",
        "source_locator": f"candidate-{index:03d}",
        "source_refs": ["test://candidate"],
        "family": family or f"family-{index:02d}",
        "substrate_id": substrate or f"substrate-{index % 3}",
        "substrate_name": substrate or f"substrate-{index % 3}",
        "chemical_form": form or forms[index % len(forms)],
        "chain_carbons": chain if chain is not None else 4 + index % 5,
        "construct_id": construct or f"construct-{index % 3}",
        "actual_assayed_chain": "ACDEFGHIKLMNPQRSTVWY" * 3,
        "actual_assayed_chain_source": "test://assayed-chain",
        "sequence_role": "actual_assayed_construct_chain",
        "evidence_grade": "E2_primary_exact_pair_not_admitted",
        "protocol_qualified": True,
        "protocol_id": "qualified-protocol",
        "protocol_sha256": "a" * 64,
        "conditions": {
            "ph": 7.4,
            "temperature_C": 25,
            "buffer": "test-buffer",
            "enzyme_concentration": "0.1 mg/mL",
        },
        "cost_model": "both",
        "cost_currency": "USD",
        "shared_cost_usd": 10.0,
        "single_condition_cost_usd": 1.0,
        "materials_known": True,
        "materials_available": True,
        "materials": ["enzyme", "substrate", "cofactor"],
        "locked_lane": False,
        "lane": "flex",
        "formal_benchmark": False,
        "model_reaction_id": None,
        "prior_log10_kcat_mean": 1.0 + (index % 7) * 0.1,
        "prior_log10_kcat_sd": 0.5 + (index % 4) * 0.1,
        "features": [float(index), float(index % 3), float(index % 5)],
        "reliability_probability": 0.7,
        "ood": False,
        "ood_distance": 1.0,
        "ood_threshold": 2.0,
    }


def empty_baseline() -> dict:
    return {"families": [], "substrates": [], "chemical_forms": [], "chain_lengths": []}


def relaxed_constraints(**overrides) -> dict:
    values = {
        "family_cap": 20,
        "top5_max_share": 1.0,
        "min_families": 1,
        "min_substrates": 0,
        "min_chemical_forms": 0,
        "min_chain_lengths": 0,
        "max_constructs_per_campaign": 20,
        "max_panel_size": 20,
        "max_shared_cost_usd": None,
        "max_single_condition_cost_usd": None,
        "max_total_cost_usd": None,
        "locked_lanes": [],
        "alternate_limit": 20,
        "exact_search_limit": 18,
        "exact_combination_limit": 200000,
    }
    values.update(overrides)
    return values


def test_hard_filters_are_fail_closed_and_ood_is_not_a_gate() -> None:
    valid = make_candidate(0)
    assert panel.hard_filter_reasons(valid) == []

    cases = [
        ("locked_lane", {**valid, "locked_lane": True}),
        ("formal_benchmark_candidate", {**valid, "formal_benchmark": True}),
        ("insufficient_evidence", {**valid, "evidence_grade": "E1_sequence_reaction_hypothesis"}),
        ("actual_chain_missing", {**valid, "actual_assayed_chain": None}),
        ("actual_chain_missing", {**valid, "sequence_role": "database_or_representative_sequence_not_assayed_chain"}),
        ("protocol_unqualified", {**valid, "protocol_qualified": False}),
        ("protocol_unqualified", {**valid, "protocol_sha256": None}),
        ("cost_unknown", {**valid, "cost_model": "unknown"}),
        ("materials_unknown", {**valid, "materials_known": None}),
    ]
    for expected, candidate in cases:
        assert expected in panel.hard_filter_reasons(candidate)

    assert "formal_benchmark_candidate" in panel.hard_filter_reasons(
        {**valid, "model_reaction_id": "r_benchmark"}, benchmark_ids={"r_benchmark"}
    )
    ood = {**valid, "ood": True, "reliability_probability": 0.01}
    assert panel.hard_filter_reasons(ood) == []


def test_locked_and_formal_benchmark_rows_are_excluded_from_output() -> None:
    candidates = [
        make_candidate(0),
        {**make_candidate(1), "locked_lane": True},
        {**make_candidate(2), "formal_benchmark": True},
    ]
    summary, records = panel.build_panel(
        candidates,
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(),
    )
    assert summary["status"] == "ready"
    assert summary["selected_ids"] == ["candidate-000"]
    by_id = {record["candidate_id"]: record for record in records}
    assert by_id["candidate-001"]["status"] == "excluded"
    assert by_id["candidate-001"]["exclusion_reasons"] == ["locked_lane"]
    assert by_id["candidate-002"]["status"] == "excluded"
    assert by_id["candidate-002"]["exclusion_reasons"] == ["formal_benchmark_candidate"]


def test_constraints_coverage_top5_constructs_and_shared_costs() -> None:
    candidates = [make_candidate(index) for index in range(15)]
    constraints = relaxed_constraints(
        family_cap=1,
        top5_max_share=0.35,
        min_families=15,
        min_substrates=3,
        min_chemical_forms=4,
        min_chain_lengths=5,
        max_constructs_per_campaign=3,
        max_panel_size=15,
        max_shared_cost_usd=30.0,
        max_single_condition_cost_usd=15.0,
        max_total_cost_usd=45.0,
        exact_search_limit=15,
    )
    summary, records = panel.build_panel(
        candidates, empty_baseline(), panel="10HDA", constraints=constraints
    )
    assert summary["status"] == "ready"
    assert summary["counts"]["selected"] == 15
    assert summary["costs"]["constructs"] == 3
    assert summary["costs"]["shared_cost_usd"] == 30.0
    assert summary["costs"]["single_condition_cost_usd"] == 15.0
    assert summary["costs"]["total_cost_usd"] == 45.0
    assert summary["coverage"]["after"]["families"]["count"] == 15
    assert summary["coverage"]["after"]["substrates"]["count"] == 3
    assert summary["coverage"]["after"]["chemical_forms"]["count"] == 4
    assert summary["coverage"]["after"]["chain_lengths"]["count"] == 5
    assert summary["minimality"] == "exact"
    assert summary["minimality_certificate"]["minimum_size"] == 15
    assert all(record["status"] == "selected" for record in records)


def test_temporal_is_metadata_only_and_never_invokes_model_scoring(monkeypatch) -> None:
    def forbidden(*args, **kwargs):
        raise AssertionError("Temporal must not invoke model/EI code")

    monkeypatch.setattr(panel, "_normal_cdf", forbidden)
    monkeypatch.setattr(panel.active_learning, "select_batch", forbidden)
    candidates = [make_candidate(index) for index in range(3)]
    summary, records = panel.build_panel(
        candidates,
        empty_baseline(),
        panel="Temporal",
        constraints=relaxed_constraints(min_families=3, exact_search_limit=3),
    )
    assert summary["status"] == "ready"
    assert summary["model_policy"] == "metadata_only_no_model_calls"
    assert all(record["acquisition"]["model_called"] is False for record in records)
    assert all(record["acquisition"]["uncertainty"] is None for record in records)
    assert all(record["acquisition"]["expected_improvement"] is None for record in records)


def test_ood_is_information_need_not_a_negative_truth_label() -> None:
    ood_candidate = {**make_candidate(0), "ood": True, "reliability_probability": 0.01}
    summary, records = panel.build_panel(
        [ood_candidate],
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(exact_search_limit=1),
    )
    assert summary["status"] == "ready"
    record = records[0]
    assert record["status"] == "selected"
    assert record["ood"] is True
    assert record["ood_treatment"] == "information_need_only"
    assert record["negative_sample"] is False
    assert record["truth_label"] is None
    assert record["acquisition"]["ood_information_need"] == 1.0
    assert record["acquisition"]["model_called"] is True

    in_distribution, in_distribution_records = panel.build_panel(
        [{**ood_candidate, "ood": False}],
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(exact_search_limit=1),
    )
    assert in_distribution["status"] == "ready"
    assert record["acquisition"]["acquisition_score"] > in_distribution_records[0]["acquisition"]["acquisition_score"]


def test_exact_minimality_and_heuristic_fallback_are_reported() -> None:
    candidates = [make_candidate(index) for index in range(4)]
    exact, _ = panel.build_panel(
        candidates,
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(min_families=2, family_cap=1, exact_search_limit=4),
    )
    assert exact["status"] == "ready"
    assert exact["minimality"] == "exact"
    assert exact["minimality_certificate"]["minimum_size"] == 2

    heuristic, _ = panel.build_panel(
        candidates,
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(min_families=4, family_cap=1, exact_search_limit=2),
    )
    assert heuristic["status"] == "ready"
    assert heuristic["minimality"] == "heuristic"
    assert heuristic["minimality_certificate"]["global_minimum_proved"] is False


def test_infeasible_panel_is_blocked_with_concrete_gaps() -> None:
    summary, records = panel.build_panel(
        [make_candidate(0), make_candidate(1)],
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(min_families=3, exact_search_limit=2),
    )
    assert summary["status"] == "blocked"
    assert summary["selected_ids"] == []
    assert summary["minimality"] == "not_certified"
    assert any(gap["code"] == "infeasible_panel" and gap["constraint"] == "min_families"
               for gap in summary["gaps"])
    assert all(record["status"] == "alternate" for record in records)


def test_top5_share_can_make_an_otherwise_covered_panel_infeasible() -> None:
    summary, _ = panel.build_panel(
        [make_candidate(index) for index in range(10)],
        empty_baseline(),
        panel="10HDA",
        constraints=relaxed_constraints(
            min_families=10, top5_max_share=0.35, exact_search_limit=10
        ),
    )
    assert summary["status"] == "blocked"
    assert any(gap.get("constraint") == "top5_max_share" for gap in summary["gaps"])


def test_build_panel_is_deterministic() -> None:
    candidates = [make_candidate(index) for index in range(6)]
    constraints = relaxed_constraints(min_families=6, exact_search_limit=6)
    first_summary, first_records = panel.build_panel(
        candidates, empty_baseline(), panel="10HDA", constraints=constraints
    )
    second_summary, second_records = panel.build_panel(
        list(reversed(candidates)), empty_baseline(), panel="10HDA", constraints=constraints
    )
    assert first_summary == second_summary
    assert first_records == second_records
    assert json.dumps(first_summary, sort_keys=True) == json.dumps(second_summary, sort_keys=True)


def test_run_writes_only_the_two_auditable_outputs_deterministically(tmp_path, monkeypatch) -> None:
    candidate = make_candidate(0)
    loaded = {
        "repo_root": tmp_path,
        "bindings": [{"path": "test://source", "role": "test", "roles": ["test"],
                      "sha256": "b" * 64, "size_bytes": 1}],
        "missing_sources": [],
        "manifest_checks": [],
        "benchmark_ids": set(),
        "hda_candidates": [candidate],
        "temporal_baseline": empty_baseline(),
        "hda_baseline": empty_baseline(),
        "route3": {},
        "synthetic_closed_loop": {"measurements_used_as_evidence": False},
    }
    monkeypatch.setattr(panel, "_load_sources", lambda repo_root: loaded)
    first_root = tmp_path / "first"
    second_root = tmp_path / "second"
    first = panel.run(first_root, tmp_path)
    second = panel.run(second_root, tmp_path)
    assert first["status"] == second["status"] == "blocked"
    assert first["fabricated_results"] is False
    assert sorted(path.name for path in (first_root / "next").iterdir()) == [
        "panel_candidates.jsonl", "panel_plan.json"
    ]
    for name in ("panel_plan.json", "panel_candidates.jsonl"):
        assert (first_root / "next" / name).read_bytes() == (second_root / "next" / name).read_bytes()
    plan = json.loads((first_root / "next" / "panel_plan.json").read_text(encoding="utf-8"))
    assert plan["status"] == "blocked"
    assert plan["panels"]["Temporal"]["counts"]["input"] == 0
    assert plan["panels"]["10HDA"]["counts"]["excluded"] == 0
    assert plan["panels"]["10HDA"]["counts"]["alternates"] == 1


def test_bind_file_uses_content_sha256(tmp_path) -> None:
    path = tmp_path / "source.bin"
    path.write_bytes(b"source-bound panel input")
    binding = panel._bind_file(tmp_path, "source.bin", "test")
    assert binding is not None
    assert binding["sha256"] == hashlib.sha256(b"source-bound panel input").hexdigest()
    assert binding["size_bytes"] == len(b"source-bound panel input")
