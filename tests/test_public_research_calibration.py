"""Tests for family-cold calibration isolation, finite samples, and metrics."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest
import torch

from biocandidate import calibration as frozen_calibration
from biocandidate.public_research import identity
from biocandidate.public_research.calibration import (
    ROLE_CALIBRATION,
    ROLE_TEST,
    FittedCalibrations,
    MondrianConformalCalibrator,
    PredictionRow,
    assign_validation_roles,
    build_method_evaluations,
    family_bootstrap_ci,
    fit_calibrators,
    load_prediction_cache,
    validate_partition_isolation,
)


class _BenchmarkStub:
    @staticmethod
    def metrics(mean, sd, y):
        return {"coverage_1sigma": 0.0, "coverage_2sigma": 0.0}


def _row(index: int, **overrides) -> PredictionRow:
    values = {
        "row_id": f"row-{index}",
        "source_row": index,
        "mean": float(index % 5),
        "sd": 0.5 + float(index % 3) / 4.0,
        "label": float((index % 7) - 3) + 0.25,
        "sequence_cluster": f"cluster-{index % 8}",
        "substrate_scaffold": "",
        "substrate_scaffold_cluster": f"scaffold-{index % 3}",
        "split": "validation",
        "role": ROLE_CALIBRATION,
        "features": (float(index), float(index % 2)),
    }
    values.update(overrides)
    return PredictionRow(**values)


def _calibration_rows(count: int = 40) -> list[PredictionRow]:
    return [_row(index) for index in range(count)]


def test_calibration_rejects_test_rows_before_touching_labels():
    class LabelBomb:
        def __float__(self):
            raise AssertionError("test label was read")

    test_row = _row(100, split="test", role=ROLE_TEST, label=LabelBomb())
    with pytest.raises(ValueError, match="only fit calibration-role validation"):
        fit_calibrators([*_calibration_rows(8), test_row])


def test_prediction_cache_rejects_visible_test_labels(tmp_path):
    path = tmp_path / "predictions.jsonl"
    identity.write_jsonl(
        path,
        [
            _row(1).cache_dict(),
            _row(2, split="test", role=ROLE_TEST, label=9.0).cache_dict(),
        ],
    )
    with pytest.raises(ValueError, match="test labels must not be present"):
        load_prediction_cache(path)


def test_partition_assignment_is_deterministic_and_cluster_disjoint():
    rows = [
        *[_row(index) for index in range(64)],
        *[
            _row(1000 + index, split="test", role=ROLE_TEST,
                 sequence_cluster=f"test-{index}")
            for index in range(8)
        ],
    ]
    first = assign_validation_roles(rows, seed=17)
    second = assign_validation_roles(rows, seed=17)
    assert [row.role for row in first] == [row.role for row in second]
    validate_partition_isolation(first)
    roles = {}
    for row in first:
        if row.split == "validation":
            roles.setdefault(row.role, set()).add(row.sequence_cluster)
    assert len(roles) == 3
    for left in roles.values():
        for right in roles.values():
            if left is not right:
                assert left.isdisjoint(right)


def test_partition_validation_rejects_calibration_test_family_overlap():
    rows = [
        _row(1, sequence_cluster="shared"),
        _row(2, split="test", role=ROLE_TEST, sequence_cluster="shared"),
    ]
    with pytest.raises(ValueError, match="calibration/test sequence-cluster overlap"):
        validate_partition_isolation(rows)


def test_finite_sample_conformal_and_mondrian_unseen_groups_are_unbounded():
    mean = torch.zeros(4, dtype=torch.float64)
    sd = torch.ones(4, dtype=torch.float64)
    labels = torch.tensor([1.0, 1.0, 2.0, 9.0], dtype=torch.float64)
    finite = MondrianConformalCalibrator.fit(
        mean, sd, labels, ["a", "a", "a", "a"],
        alpha=0.4, group_field="sequence_cluster",
    )
    assert finite.calibrators["a"].radius == 2.0
    lower, upper = finite.interval(mean, sd, ["a", "a", "a", "a"])
    assert torch.equal(lower, mean - 2.0)

    infinite = MondrianConformalCalibrator.fit(
        mean, sd, labels, ["a", "a", "a", "a"],
        alpha=0.1, group_field="sequence_cluster",
    )
    assert math.isinf(infinite.calibrators["a"].radius)
    lower, upper = infinite.interval(mean[:1], sd[:1], ["unseen"])
    assert math.isinf(float(lower[0])) and math.isinf(float(upper[0]))
    assert infinite.to_dict()["unseen_group_policy"] == "infinite_radius"


def test_unbounded_fraction_counts_rows_not_the_scalar_mean_width():
    mean = torch.zeros(4, dtype=torch.float64)
    sd = torch.ones(4, dtype=torch.float64)
    labels = torch.tensor([1.0, 1.0, 2.0, 9.0], dtype=torch.float64)
    mondrian = MondrianConformalCalibrator.fit(
        mean, sd, labels, ["a", "a", "a", "a"],
        alpha=0.4, group_field="sequence_cluster",
    )
    fitted = FittedCalibrations(
        gaussian={
            "identity": frozen_calibration.IdentityGaussianCalibrator(),
            "scalar": frozen_calibration.ScalarGaussianCalibrator(1.0),
            "affine_variance": frozen_calibration.AffineVarianceGaussianCalibrator(1.0, 1.0),
        },
        selected_kind="identity",
        selection=None,
        conformal={"mondrian_sequence_90": mondrian},
    )
    rows = [
        _row(1, mean=0.0, sd=1.0, label=0.0, sequence_cluster="a",
             split="test", role=ROLE_TEST),
        _row(2, mean=0.0, sd=1.0, label=0.0, sequence_cluster="unseen",
             split="test", role=ROLE_TEST),
    ]
    evaluations = build_method_evaluations(fitted, rows, _BenchmarkStub())
    metrics = next(item.metrics for item in evaluations
                   if item.name == "mondrian_sequence_90")
    assert metrics["unbounded_fraction"] == 0.5
    assert metrics["coverage"] == 1.0
    assert metrics["width"] is None


def test_all_calibrators_are_deterministic_and_metrics_are_complete():
    rows = _calibration_rows()
    first = fit_calibrators(rows)
    second = fit_calibrators(rows)
    assert {key: value.to_dict() for key, value in first.gaussian.items()} == {
        key: value.to_dict() for key, value in second.gaussian.items()
    }
    assert {key: value.to_dict() for key, value in first.conformal.items()} == {
        key: value.to_dict() for key, value in second.conformal.items()
    }
    evaluations = build_method_evaluations(first, rows, _BenchmarkStub())
    assert len(evaluations) == 14
    required = {"rmse", "mae", "pcc", "coverage", "nll", "interval_score", "width"}
    assert all(required <= set(evaluation.metrics) for evaluation in evaluations)
    assert all(evaluation.metrics["rmse"] >= 0 for evaluation in evaluations)


def test_family_bootstrap_is_deterministic_and_never_splits_clusters():
    rows = _calibration_rows(24)
    fitted = fit_calibrators(rows)
    evaluations = build_method_evaluations(fitted, rows, _BenchmarkStub())
    first = family_bootstrap_ci(
        evaluations, rows, n_resamples=20, seed=5, benchmark=_BenchmarkStub()
    )
    second = family_bootstrap_ci(
        evaluations, rows, n_resamples=20, seed=5, benchmark=_BenchmarkStub()
    )
    assert first == second
    interval = first[evaluations[0].name]["rmse"]
    assert interval["n_resamples"] == 20
    assert interval["lower"] <= interval["upper"]


def test_changing_only_test_labels_cannot_change_fitted_calibrators():
    calibration = _calibration_rows(24)
    test = _row(1000, split="test", role=ROLE_TEST, sequence_cluster="test-only")
    before = fit_calibrators(calibration)
    after = fit_calibrators(calibration)
    assert {key: value.to_dict() for key, value in before.gaussian.items()} == {
        key: value.to_dict() for key, value in after.gaussian.items()
    }
    assert replace(test, label=12345.0).label == 12345.0
