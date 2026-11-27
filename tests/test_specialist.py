"""Tests for the specialist re-ranking head (governance + recovery)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.specialist import (  # noqa: E402
    MAX_CORRECTION_LOG10,
    SpecialistHead,
    SpecialistRow,
)

FEATURES = ["a", "b", "c"]
FAMILIES = ["f1", "f2"]
PRIOR_ID = "sha256:test-prior-identity"


def make_rows(n: int, seed: int = 0, families=("f1", "f2")):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        feats = rng.normal(size=len(FEATURES)).tolist()
        prior_mean = float(rng.normal(0.0, 0.5))
        family = families[i % len(families)]
        # synthetic residual: substrate- and family-dependent
        label = prior_mean + 0.5 * feats[0] + (0.3 if family == "f1" else -0.3) \
            + float(rng.normal(0.0, 0.2))
        rows.append(SpecialistRow(
            prior_mean=prior_mean, prior_sd=1.3,
            substrate_features=feats, family=family, label=label,
        ))
    return rows


def test_fit_refuses_too_few_rows():
    head = SpecialistHead(FEATURES, FAMILIES)
    with pytest.raises(ValueError, match="refusing to fit"):
        head.fit(make_rows(10), prior_identity=PRIOR_ID)


def test_fit_requires_prior_identity():
    head = SpecialistHead(FEATURES, FAMILIES)
    with pytest.raises(ValueError, match="prior_identity"):
        head.fit(make_rows(50), prior_identity="")


def test_correction_recovers_synthetic_residual():
    rows = make_rows(400, seed=1)
    head = SpecialistHead(FEATURES, FAMILIES)
    head.fit(rows, prior_identity=PRIOR_ID)
    result = head.evaluate(rows)
    assert result["rmse_corrected"] < result["rmse_prior"]
    # recovery should be substantial: the synthetic residual is mostly linear
    assert result["rmse_corrected"] < 0.6 * result["rmse_prior"]


def test_correction_is_bounded():
    rows = make_rows(200, seed=2)
    head = SpecialistHead(FEATURES, FAMILIES)
    head.fit(rows, prior_identity=PRIOR_ID)
    extreme = SpecialistRow(
        prior_mean=0.0, prior_sd=1.3,
        substrate_features=[100.0, -100.0, 100.0], family="f1", label=None,
    )
    (pred,) = head.predict([extreme])
    assert abs(pred["correction"]) <= MAX_CORRECTION_LOG10


def test_calibration_moves_coverage_toward_nominal():
    train = make_rows(300, seed=3)
    rows = make_rows(150, seed=31)
    head = SpecialistHead(FEATURES, FAMILIES)
    head.fit(train, prior_identity=PRIOR_ID)
    before = head.evaluate(rows)["coverage_2sigma"]
    result = head.calibrate(rows, target_coverage=0.95)
    assert head.calibrate(rows, target_coverage=0.95) == result
    after = head.evaluate(rows)["coverage_2sigma"]
    # before calibration intervals are intentionally wide; after, near 0.95
    assert after <= before + 1e-9
    assert 0.90 <= after <= 1.0


def test_sequence_features_can_change_same_family_same_substrate_ranking():
    train = [SpecialistRow(0, 1, [2, 0, 0], "f1", observed, sequence)
             for _ in range(20)
             for observed, sequence in [(-0.5, "AELG"), (0.5, "FWRG")]]
    evaluation = [SpecialistRow(0, 1, [2, 0, 0], "f1", observed, sequence, "comparison")
                  for observed, sequence in [(-0.5, "AELP"), (0.5, "FWKP")]]
    head = SpecialistHead(FEATURES, FAMILIES, sequence_context=True)
    head.fit(train, PRIOR_ID)
    metrics = head.evaluate_campaigns(evaluation)["macro_average"]
    assert metrics["prior"]["pairwise_accuracy"] == 0.5
    assert metrics["specialist"]["pairwise_accuracy"] == 1.0


def test_unknown_family_is_handled():
    rows = make_rows(100, seed=4)
    head = SpecialistHead(FEATURES, FAMILIES)
    head.fit(rows, prior_identity=PRIOR_ID)
    stranger = SpecialistRow(
        prior_mean=0.5, prior_sd=1.3,
        substrate_features=[0.1, 0.2, 0.3], family="never_seen", label=None,
    )
    (pred,) = head.predict([stranger])
    assert pred["corrected_mean"] == pred["corrected_mean"]  # finite


def test_save_load_roundtrip_and_identity_guard(tmp_path):
    rows = make_rows(100, seed=5)
    head = SpecialistHead(FEATURES, FAMILIES)
    head.fit(rows, prior_identity=PRIOR_ID)
    path = tmp_path / "head.json"
    head.save(path)
    loaded = SpecialistHead.load(path, prior_identity=PRIOR_ID)
    preds_a = head.predict(rows[:5])
    preds_b = loaded.predict(rows[:5])
    for a, b in zip(preds_a, preds_b):
        assert a["corrected_mean"] == pytest.approx(b["corrected_mean"])
        assert a["corrected_sd"] == pytest.approx(b["corrected_sd"])
    with pytest.raises(ValueError, match="prior identity mismatch"):
        SpecialistHead.load(path, prior_identity="sha256:other")
