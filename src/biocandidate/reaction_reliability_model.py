"""Calibrated reaction-reliability model with OOD abstention.

This is the second layer of the reliability-gated retrobiosynthesis framework:
it learns evidence quality from *blind* reaction features, calibrates the
probability on grouped held-out data, and abstains when a reaction is far from
the training distribution.

The model does not decide whether an underground reaction is biochemically
true. It estimates whether a reaction belongs to a reference/evidence stratum
under the benchmark's declared label semantics.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np


def _logit(values: np.ndarray) -> np.ndarray:
    clipped = np.clip(np.asarray(values, dtype=float), 1e-6, 1.0 - 1e-6)
    return np.log(clipped / (1.0 - clipped))


def _expit(values: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.asarray(values, dtype=float)))


def expected_calibration_error(labels: np.ndarray, probabilities: np.ndarray,
                               n_bins: int = 10) -> float:
    labels = np.asarray(labels, dtype=float)
    probabilities = np.asarray(probabilities, dtype=float)
    if len(labels) == 0:
        return float("nan")
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    total = 0.0
    for lower, upper in zip(bins[:-1], bins[1:]):
        mask = (probabilities >= lower) & (probabilities < upper if upper < 1 else probabilities <= upper)
        if mask.any():
            total += float(mask.mean()) * abs(
                float(labels[mask].mean()) - float(probabilities[mask].mean())
            )
    return total


@dataclass
class ReliabilityPrediction:
    probability: float
    base_probability: float
    ood_distance: float
    ood_threshold: float
    abstain: bool


@dataclass
class PrequentialBatch:
    model_version: str
    rows: int
    brier: float
    log_loss: float
    ece: float
    mean_residual: float
    input_sha256: str
    prediction_sha256: str
    metadata: dict[str, Any] = field(default_factory=dict)


class ReactionReliabilityModel:
    """Random-forest reliability model + grouped Platt calibration + kNN OOD."""

    def __init__(
        self,
        feature_names: Sequence[str],
        *,
        task: str,
        positive_label: str,
        negative_label: str,
        random_state: int = 20261216,
        n_estimators: int = 300,
        min_samples_leaf: int = 2,
        calibration_folds: int = 3,
        ood_quantile: float = 0.95,
        ood_neighbors: int = 5,
    ):
        if not feature_names:
            raise ValueError("feature_names must be non-empty")
        self.feature_names = list(feature_names)
        self.task = task
        self.positive_label = positive_label
        self.negative_label = negative_label
        self.random_state = int(random_state)
        self.n_estimators = int(n_estimators)
        self.min_samples_leaf = int(min_samples_leaf)
        self.calibration_folds = int(calibration_folds)
        self.ood_quantile = float(ood_quantile)
        self.ood_neighbors = int(ood_neighbors)
        self.base = None
        self.calibrator = None
        self.ood_imputer = None
        self.ood_scaler = None
        self.ood_index = None
        self.ood_threshold: float | None = None
        self.metadata: dict[str, Any] = {}

    # --- fitting ---------------------------------------------------------------

    def _labels(self, frame, label_column: str) -> np.ndarray:
        values = frame[label_column].astype(str)
        unknown = set(values.unique()) - {self.positive_label, self.negative_label}
        if unknown:
            raise ValueError(f"unexpected labels for {self.task}: {sorted(unknown)}")
        return (values == self.positive_label).astype(int).to_numpy()

    def _new_base(self):
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.impute import SimpleImputer
        from sklearn.pipeline import Pipeline

        return Pipeline([
            ("impute", SimpleImputer(strategy="median", add_indicator=True)),
            ("rf", RandomForestClassifier(
                n_estimators=self.n_estimators,
                min_samples_leaf=self.min_samples_leaf,
                class_weight="balanced",
                random_state=self.random_state,
                n_jobs=-1,
            )),
        ])

    def fit(self, frame, label_column: str, group_column: str = "reaction_group"):
        import pandas as pd
        from sklearn.linear_model import LogisticRegression
        from sklearn.model_selection import StratifiedGroupKFold

        if len(frame) < 30:
            raise ValueError("at least 30 labeled rows are required")
        x = frame[self.feature_names].astype(float)
        y = self._labels(frame, label_column)
        groups = frame[group_column].astype(str)
        if len(set(y)) != 2:
            raise ValueError("both classes are required")

        # Cross-fitted probabilities: the calibrator never sees in-sample
        # probabilities from the model that produced them.
        splitter = StratifiedGroupKFold(
            n_splits=self.calibration_folds, shuffle=True,
            random_state=self.random_state,
        )
        oof = np.zeros(len(frame), dtype=float)
        for train_idx, cal_idx in splitter.split(x, y, groups):
            base = self._new_base()
            base.fit(x.iloc[train_idx], y[train_idx])
            oof[cal_idx] = base.predict_proba(x.iloc[cal_idx])[:, 1]

        self.calibrator = LogisticRegression(C=1e6, solver="lbfgs")
        self.calibrator.fit(_logit(oof).reshape(-1, 1), y)
        self.base = self._new_base()
        self.base.fit(x, y)
        self._fit_ood(x)
        self.metadata = {
            "task": self.task,
            "positive_label": self.positive_label,
            "negative_label": self.negative_label,
            "rows": int(len(frame)),
            "feature_names": self.feature_names,
            "calibration": "grouped cross-fitted Platt scaling",
            "ood": "kNN distance in median-imputed standardized blind-feature space",
            "ood_quantile": self.ood_quantile,
            "ood_threshold": self.ood_threshold,
        }
        return self

    def _fit_ood(self, x):
        from sklearn.impute import SimpleImputer
        from sklearn.neighbors import NearestNeighbors
        from sklearn.preprocessing import StandardScaler

        self.ood_imputer = SimpleImputer(strategy="median", add_indicator=True)
        z = self.ood_imputer.fit_transform(x)
        self.ood_scaler = StandardScaler()
        z = self.ood_scaler.fit_transform(z)
        k = min(self.ood_neighbors + 1, len(z))
        self.ood_index = NearestNeighbors(n_neighbors=k, n_jobs=-1)
        self.ood_index.fit(z)
        distances, _ = self.ood_index.kneighbors(z)
        train_distance = distances[:, 1:].mean(axis=1) if distances.shape[1] > 1 else distances.mean(axis=1)
        self.ood_threshold = float(np.quantile(train_distance, self.ood_quantile))

    # --- inference --------------------------------------------------------------

    def predict(self, frame) -> list[ReliabilityPrediction]:
        if self.base is None or self.calibrator is None or self.ood_index is None:
            raise RuntimeError("model is not fitted")
        x = frame[self.feature_names].astype(float)
        base_probability = self.base.predict_proba(x)[:, 1]
        probability = _expit(
            self.calibrator.decision_function(_logit(base_probability).reshape(-1, 1))
        )
        z = self.ood_scaler.transform(self.ood_imputer.transform(x))
        distances, _ = self.ood_index.kneighbors(z)
        distance = distances.mean(axis=1)
        return [
            ReliabilityPrediction(
                probability=float(p),
                base_probability=float(p0),
                ood_distance=float(d),
                ood_threshold=float(self.ood_threshold),
                abstain=bool(d > self.ood_threshold),
            )
            for p, p0, d in zip(probability, base_probability, distance)
        ]

    def predict_frame(self, frame):
        import pandas as pd

        predictions = self.predict(frame)
        out = frame.copy()
        out["reliability_probability"] = [p.probability for p in predictions]
        out["base_probability"] = [p.base_probability for p in predictions]
        out["ood_distance"] = [p.ood_distance for p in predictions]
        out["ood_threshold"] = [p.ood_threshold for p in predictions]
        out["abstain_ood"] = [p.abstain for p in predictions]
        return out

    # --- evaluation -------------------------------------------------------------

    def evaluate(self, frame, label_column: str) -> dict[str, Any]:
        from sklearn.metrics import (
            accuracy_score, average_precision_score, brier_score_loss,
            log_loss, roc_auc_score,
        )

        predictions = self.predict(frame)
        y = self._labels(frame, label_column)
        p = np.array([item.probability for item in predictions])
        p0 = np.array([item.base_probability for item in predictions])
        abstain = np.array([item.abstain for item in predictions])
        accepted = ~abstain
        pred = (p >= 0.5).astype(int)
        result = {
            "rows": int(len(frame)),
            "positive_rows": int(y.sum()),
            "negative_rows": int(len(y) - y.sum()),
            "roc_auc": float(roc_auc_score(y, p)),
            "average_precision": float(average_precision_score(y, p)),
            "brier": float(brier_score_loss(y, p)),
            "brier_uncalibrated": float(brier_score_loss(y, p0)),
            "log_loss": float(log_loss(y, p, labels=[0, 1])),
            "ece": expected_calibration_error(y, p),
            "accuracy": float(accuracy_score(y, pred)),
            "abstention_rate": float(abstain.mean()),
            "coverage": float(accepted.mean()),
            "selective_accuracy": float(accuracy_score(y[accepted], pred[accepted])) if accepted.any() else None,
            "selective_brier": float(brier_score_loss(y[accepted], p[accepted])) if accepted.any() else None,
            "accepted_error_rate": float((pred[accepted] != y[accepted]).mean()) if accepted.any() else None,
            "calibration_bins": [],
        }
        bins = np.linspace(0.0, 1.0, 11)
        for lower, upper in zip(bins[:-1], bins[1:]):
            mask = (p >= lower) & (p < upper if upper < 1 else p <= upper)
            if mask.any():
                result["calibration_bins"].append({
                    "lower": float(lower), "upper": float(upper),
                    "n": int(mask.sum()),
                    "mean_probability": float(p[mask].mean()),
                    "observed_frequency": float(y[mask].mean()),
                })
        return result

    # --- persistence ------------------------------------------------------------

    def save(self, path: Path | str) -> None:
        if self.base is None:
            raise RuntimeError("model is not fitted")
        import joblib

        payload = {
            "feature_names": self.feature_names,
            "task": self.task,
            "positive_label": self.positive_label,
            "negative_label": self.negative_label,
            "random_state": self.random_state,
            "n_estimators": self.n_estimators,
            "min_samples_leaf": self.min_samples_leaf,
            "calibration_folds": self.calibration_folds,
            "ood_quantile": self.ood_quantile,
            "ood_neighbors": self.ood_neighbors,
            "base": self.base,
            "calibrator": self.calibrator,
            "ood_imputer": self.ood_imputer,
            "ood_scaler": self.ood_scaler,
            "ood_index": self.ood_index,
            "ood_threshold": self.ood_threshold,
            "metadata": self.metadata,
        }
        joblib.dump(payload, path)

    @classmethod
    def load(cls, path: Path | str) -> "ReactionReliabilityModel":
        import joblib

        payload = joblib.load(path)
        model = cls(
            payload["feature_names"], task=payload["task"],
            positive_label=payload["positive_label"],
            negative_label=payload["negative_label"],
            random_state=payload["random_state"],
            n_estimators=payload["n_estimators"],
            min_samples_leaf=payload["min_samples_leaf"],
            calibration_folds=payload["calibration_folds"],
            ood_quantile=payload["ood_quantile"],
            ood_neighbors=payload["ood_neighbors"],
        )
        for name in ("base", "calibrator", "ood_imputer", "ood_scaler",
                     "ood_index", "ood_threshold", "metadata"):
            setattr(model, name, payload[name])
        return model


class PrequentialReliabilityLedger:
    """Frozen prequential scoring ledger for reliability-model updates.

    A batch is scored by the model version that was active *before* the batch
    was admitted. Predictions and residuals are hashed and never recomputed.
    Candidate updates must improve Brier/ECE on a separate validation batch;
    this class records the evidence but does not auto-activate a model.
    """

    def __init__(self, path: Path | str | None = None):
        self.path = Path(path) if path else None
        self.batches: list[PrequentialBatch] = []

    def record(self, model: ReactionReliabilityModel, frame, label_column: str,
               model_version: str, metadata: dict[str, Any] | None = None) -> PrequentialBatch:
        from sklearn.metrics import brier_score_loss, log_loss

        predictions = model.predict(frame)
        y = model._labels(frame, label_column)
        p = np.array([item.probability for item in predictions])
        input_hash = hashlib.sha256(
            frame[["reaction_id", "reaction_group"]].to_csv(index=False).encode("utf-8")
        ).hexdigest()
        prediction_hash = hashlib.sha256(p.tobytes()).hexdigest()
        batch = PrequentialBatch(
            model_version=model_version,
            rows=int(len(frame)),
            brier=float(brier_score_loss(y, p)),
            log_loss=float(log_loss(y, p, labels=[0, 1])),
            ece=expected_calibration_error(y, p),
            mean_residual=float((y - p).mean()),
            input_sha256=input_hash,
            prediction_sha256=prediction_hash,
            metadata=metadata or {},
        )
        self.batches.append(batch)
        if self.path:
            with self.path.open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(batch.__dict__, ensure_ascii=False) + "\n")
        return batch

    @staticmethod
    def candidate_gate(current: dict[str, float], candidate: dict[str, float],
                       max_brier_increase: float = 0.02,
                       max_ece_increase: float = 0.02) -> dict[str, Any]:
        accepted = (
            candidate["brier"] <= current["brier"] + max_brier_increase
            and candidate["ece"] <= current["ece"] + max_ece_increase
        )
        return {
            "accepted": bool(accepted),
            "brier_delta": float(candidate["brier"] - current["brier"]),
            "ece_delta": float(candidate["ece"] - current["ece"]),
            "rule": "candidate must not materially worsen Brier or ECE on the frozen validation batch",
        }
