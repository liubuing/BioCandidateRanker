"""Tests for calibrated reaction-reliability models and prequential ledger."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.reaction_reliability_model import (  # noqa: E402
    PrequentialReliabilityLedger,
    ReactionReliabilityModel,
)


def synthetic_frame(n: int = 240, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x0 = rng.normal(size=n)
    x1 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(1.8 * x0 - 0.8 * x1)))
    y = (rng.random(n) < probability).astype(int)
    return pd.DataFrame({
        "reaction_id": [f"r_{i}" for i in range(n)],
        "reaction_group": [f"g_{i // 3}" for i in range(n)],
        "x0": x0,
        "x1": x1,
        "label": np.where(y == 1, "positive", "negative"),
    })


def fit_model(frame: pd.DataFrame | None = None):
    frame = synthetic_frame() if frame is None else frame
    model = ReactionReliabilityModel(
        ["x0", "x1"], task="synthetic", positive_label="positive",
        negative_label="negative", n_estimators=60, calibration_folds=3,
        random_state=7,
    )
    model.fit(frame, "label")
    return model, frame


def test_calibrated_model_learns_signal_and_reports_metrics():
    model, frame = fit_model()
    metrics = model.evaluate(frame, "label")
    assert metrics["roc_auc"] > 0.85
    assert 0.0 <= metrics["brier"] <= 1.0
    assert 0.0 <= metrics["ece"] <= 1.0
    assert 0.0 <= metrics["coverage"] <= 1.0


def test_far_ood_sample_is_abstained():
    model, _ = fit_model()
    far = pd.DataFrame({
        "reaction_id": ["far"], "reaction_group": ["far_group"],
        "x0": [50.0], "x1": [-50.0], "label": ["positive"],
    })
    (prediction,) = model.predict(far)
    assert prediction.abstain
    assert prediction.ood_distance > prediction.ood_threshold


def test_save_load_roundtrip(tmp_path):
    model, frame = fit_model()
    path = tmp_path / "model.joblib"
    model.save(path)
    loaded = ReactionReliabilityModel.load(path)
    before = model.predict(frame.head(10))
    after = loaded.predict(frame.head(10))
    for a, b in zip(before, after):
        assert a.probability == pytest.approx(b.probability)
        assert a.ood_distance == pytest.approx(b.ood_distance)
        assert a.abstain == b.abstain


def test_prequential_ledger_freezes_a_batch(tmp_path):
    model, frame = fit_model()
    path = tmp_path / "ledger.jsonl"
    ledger = PrequentialReliabilityLedger(path)
    batch = ledger.record(model, frame.head(30), "label", model_version="v1")
    assert batch.rows == 30
    assert batch.input_sha256 and batch.prediction_sha256
    assert path.exists()
    assert len(ledger.batches) == 1


def test_candidate_gate_rejects_material_calibration_regression():
    current = {"brier": 0.10, "ece": 0.02}
    good = {"brier": 0.11, "ece": 0.03}
    bad = {"brier": 0.20, "ece": 0.05}
    assert PrequentialReliabilityLedger.candidate_gate(current, good)["accepted"]
    assert not PrequentialReliabilityLedger.candidate_gate(current, bad)["accepted"]
