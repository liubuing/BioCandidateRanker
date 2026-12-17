"""Tests for label-safe, deterministic, budgeted active-learning acquisition."""

from __future__ import annotations

import math
import random

import pytest

from biocandidate.public_research import identity
from biocandidate.public_research.active_learning import (
    STRATEGIES,
    AcquisitionRow,
    JsonlLabelProvider,
    load_label_free_rows,
    select_batch,
    simulate_active_learning,
    summarize_simulation,
)
from biocandidate.public_research.calibration import PredictionRow


def _row(index: int, *, role: str = "active_learning_pool") -> AcquisitionRow:
    return AcquisitionRow(
        row_id=f"row-{index}",
        mean=float(index % 7) / 3.0,
        sd=0.5 + float(index % 4) / 5.0,
        features=(float(index), float(index % 3), math.sin(index)),
        sequence_cluster=f"cluster-{index % 5}",
        substrate_scaffold_cluster=f"scaffold-{index % 4}",
        split="validation",
        role=role,
    )


def test_acquisition_rows_have_no_label_attribute_and_reject_test_rows():
    row = _row(1)
    assert not hasattr(row, "label")
    with pytest.raises(ValueError, match="may not consume"):
        AcquisitionRow(
            row_id="test", mean=0.0, sd=1.0, features=(1.0,),
            sequence_cluster="x", substrate_scaffold_cluster="y", split="test",
            role="test",
        )


def test_label_free_loader_rejects_label_fields(tmp_path):
    path = tmp_path / "rows.jsonl"
    identity.write_jsonl(path, [{"row_id": "x", "label": 1.0}])
    with pytest.raises(ValueError, match="label leakage"):
        load_label_free_rows(path)


@pytest.mark.parametrize("strategy", STRATEGIES)
def test_each_strategy_meets_exact_batch_budget_without_duplicates(strategy):
    candidates = [_row(index) for index in range(12)]
    selected = select_batch(
        candidates,
        strategy,
        5,
        list(range(12)),
        history=[_row(100, role="calibration")],
        revealed_labels={"row-100": 2.0},
        rng=random.Random(7),
    )
    assert len(selected) == 5
    assert len(set(selected)) == 5
    assert all(0 <= index < len(candidates) for index in selected)


def test_random_and_all_other_strategies_are_deterministic():
    candidates = [_row(index) for index in range(12)]
    for strategy in STRATEGIES:
        first = select_batch(
            candidates, strategy, 4, list(range(12)),
            revealed_labels={"row-100": 2.0}, rng=random.Random(11),
        )
        second = select_batch(
            candidates, strategy, 4, list(range(12)),
            revealed_labels={"row-100": 2.0}, rng=random.Random(11),
        )
        assert first == second


def test_candidate_labels_cannot_influence_acquisition():
    candidates = [_row(index) for index in range(12)]
    baseline = select_batch(
        candidates, "greedy", 4, list(range(12)), rng=random.Random(1)
    )
    relabeled_predictions = [
        PredictionRow(
            row_id=row.row_id, source_row=index, mean=row.mean, sd=row.sd,
            label=float(1000 - index), sequence_cluster=row.sequence_cluster,
            substrate_scaffold="", substrate_scaffold_cluster=row.substrate_scaffold_cluster,
            split="validation", role=row.role, features=row.features,
        )
        for index, row in enumerate(candidates)
    ]
    relabeled_view = [AcquisitionRow.from_prediction_row(row) for row in relabeled_predictions]
    repeated = select_batch(
        relabeled_view, "greedy", 4, list(range(12)), rng=random.Random(1)
    )
    assert repeated == baseline


def test_expected_improvement_uses_revealed_history_not_candidate_labels():
    candidates = [_row(index) for index in range(10)]
    low_best = select_batch(
        candidates, "expected_improvement", 3, list(range(10)),
        revealed_labels={"row-100": -100.0}, rng=random.Random(1),
    )
    high_best = select_batch(
        candidates, "expected_improvement", 3, list(range(10)),
        revealed_labels={"row-100": 100.0}, rng=random.Random(1),
    )
    assert low_best != high_best


def test_batch_budget_validation():
    candidates = [_row(index) for index in range(4)]
    with pytest.raises(ValueError, match="positive integer"):
        select_batch(candidates, "random", 0, [0, 1], rng=random.Random(1))
    with pytest.raises(ValueError, match="unique"):
        select_batch(candidates, "greedy", 2, [1, 1])
    assert set(select_batch(candidates, "greedy", 10, [0, 1, 2, 3])) == {0, 1, 2, 3}


def _simulation_inputs():
    initial = [_row(index, role="calibration") for index in range(100, 108)]
    candidates = [_row(index) for index in range(200, 212)]
    evaluation = [_row(index, role="active_learning_evaluation") for index in range(300, 306)]
    labels = {
        row.row_id: row.mean + 0.2 * math.cos(index)
        for index, row in enumerate([*initial, *candidates])
    }
    evaluation_labels = {
        row.row_id: row.mean + 0.2 * math.sin(index)
        for index, row in enumerate(evaluation)
    }
    return initial, candidates, evaluation, labels, evaluation_labels


def test_simulation_reveals_one_batch_at_a_time_and_respects_total_budget():
    initial, candidates, evaluation, labels, evaluation_labels = _simulation_inputs()
    calls = []

    def reveal(row_ids):
        calls.append(tuple(row_ids))
        return {row_id: labels[row_id] for row_id in row_ids}

    result = simulate_active_learning(
        candidates,
        initial,
        evaluation,
        reveal_labels=reveal,
        evaluation_labels=evaluation_labels,
        n_batches=3,
        batch_size=4,
        repetitions=2,
        initial_limit=4,
        seed=9,
    )
    assert calls and all(len(call) == 4 for call in calls)
    for strategy in STRATEGIES:
        for repetition in range(2):
            points = [point for point in result["curve"]
                      if point["strategy"] == strategy and point["repetition"] == repetition]
            assert [point["n_labeled"] for point in points] == [4, 8, 12, 16]
            assert all(point["n_labeled"] <= 4 + 3 * 4 for point in points)
            batches = [batch for batch in result["batches"]
                       if batch["strategy"] == strategy and batch["repetition"] == repetition]
            revealed = [row_id for batch in batches for row_id in batch["selected_row_ids"]]
            assert len(revealed) == len(set(revealed)) == 12


def test_simulation_is_deterministic():
    initial, candidates, evaluation, labels, evaluation_labels = _simulation_inputs()

    def reveal(row_ids):
        return {row_id: labels[row_id] for row_id in row_ids}

    kwargs = dict(
        candidates=candidates, initial_rows=initial, evaluation_rows=evaluation,
        reveal_labels=reveal, evaluation_labels=evaluation_labels,
        n_batches=2, batch_size=3, repetitions=2, initial_limit=4, seed=13,
    )
    first = simulate_active_learning(**kwargs)
    second = simulate_active_learning(**kwargs)
    assert first["curve"] == second["curve"]
    assert first["batches"] == second["batches"]


def test_jsonl_provider_returns_only_requested_labels(tmp_path):
    path = tmp_path / "labels.jsonl"
    identity.write_jsonl(path, [{"row_id": "a", "label": 1.0},
                                {"row_id": "b", "label": 2.0}])
    index_path = tmp_path / "label-index.json"
    identity.write_json(index_path, {"a": 0, "b": 1})
    provider = JsonlLabelProvider(path, index_path)
    assert provider.reveal(["b"]) == {"b": 2.0}
    assert provider.calls == [("b",)]


def test_jsonl_provider_does_not_parse_unrequested_label_lines(tmp_path):
    path = tmp_path / "labels.jsonl"
    path.write_text('not-json\n{"row_id":"b","label":2.0}\n', encoding="utf-8")
    index_path = tmp_path / "label-index.json"
    identity.write_json(index_path, {"a": 0, "b": 1})
    provider = JsonlLabelProvider(path, index_path)
    assert provider.reveal(["b"]) == {"b": 2.0}


def test_summary_contains_honest_random_comparison():
    initial, candidates, evaluation, labels, evaluation_labels = _simulation_inputs()

    def reveal(row_ids):
        return {row_id: labels[row_id] for row_id in row_ids}

    simulation = simulate_active_learning(
        candidates, initial, evaluation, reveal_labels=reveal,
        evaluation_labels=evaluation_labels, n_batches=2, batch_size=3,
        repetitions=2, initial_limit=4, seed=17,
    )
    summary = summarize_simulation(simulation, seed=17)
    assert summary["primary_metric"].startswith("final evaluation RMSE")
    assert set(summary["final_metrics"]) == set(STRATEGIES)
    assert "random" in summary["final_metrics"]
    assert summary["conclusion"]
    assert summary["claim_boundary"].startswith("Retrospective simulation")
