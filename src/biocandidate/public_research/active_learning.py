"""Retrospective, label-safe active-learning simulation on family-cold validation.

Acquisition receives only label-free feature rows plus predictions.  Candidate
labels are revealed through a callback one batch at a time.  A small ridge
residual model is refitted after each reveal so the learning curve measures the
value of acquisition rather than the fixed checkpoint predictions alone.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import random
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from biocandidate.public_research import identity
from biocandidate.public_research.calibration import (
    ROLE_AL_EVALUATION,
    ROLE_AL_POOL,
    ROLE_CALIBRATION,
    PredictionRow,
    ensure_prediction_cache,
    write_active_learning_views,
)


STRATEGIES = ("random", "greedy", "uncertainty", "diversity", "expected_improvement")


@dataclass(frozen=True, slots=True)
class AcquisitionRow:
    """Label-free candidate view; deliberately has no ``label`` attribute."""

    row_id: str
    mean: float
    sd: float
    features: tuple[float, ...]
    sequence_cluster: str
    substrate_scaffold_cluster: str
    split: str
    role: str

    @classmethod
    def from_prediction_row(cls, row: PredictionRow) -> AcquisitionRow:
        return cls(
            row_id=row.row_id,
            mean=row.mean,
            sd=row.sd,
            features=row.features,
            sequence_cluster=row.sequence_cluster,
            substrate_scaffold_cluster=row.substrate_scaffold_cluster,
            split=row.split,
            role=row.role,
        )

    def __post_init__(self) -> None:
        if not self.row_id or not self.sequence_cluster:
            raise ValueError("row_id and sequence_cluster must be non-empty")
        if not math.isfinite(self.mean) or not math.isfinite(self.sd) or self.sd <= 0:
            raise ValueError("mean must be finite and sd must be finite and positive")
        if self.split != "validation":
            raise ValueError("active learning may not consume family-cold test rows")
        if not self.features or not all(math.isfinite(value) for value in self.features):
            raise ValueError("features must be non-empty and finite")


def load_label_free_rows(path: str | Path) -> list[AcquisitionRow]:
    rows = []
    for payload in identity.read_jsonl(path):
        if "label" in payload:
            raise ValueError(f"label leakage: {path} contains a label field")
        rows.append(
            AcquisitionRow(
                row_id=str(payload["row_id"]),
                mean=float(payload["mean"]),
                sd=float(payload["sd"]),
                features=tuple(float(value) for value in payload["features"]),
                sequence_cluster=str(payload["sequence_cluster"]),
                substrate_scaffold_cluster=str(payload["substrate_scaffold_cluster"]),
                split=str(payload["split"]),
                role=str(payload["role"]),
            )
        )
    if not rows:
        raise ValueError(f"no rows in {path}")
    if len({row.row_id for row in rows}) != len(rows):
        raise ValueError(f"duplicate row_id in {path}")
    return rows


def _normal_cdf(value: np.ndarray | float) -> np.ndarray | float:
    return 0.5 * (1.0 + np.vectorize(math.erf)(np.asarray(value) / math.sqrt(2.0)))


def _diversity_order(
    candidates: Sequence[AcquisitionRow],
    available: Sequence[int],
    history: Sequence[AcquisitionRow],
    batch_size: int,
) -> list[int]:
    if not available:
        return []
    all_rows = list(history) + [candidates[index] for index in available]
    features = np.asarray([row.features for row in all_rows], dtype=np.float64)
    center = features.mean(axis=0)
    scale = features.std(axis=0)
    scale[scale < 1e-12] = 1.0
    normalized = (features - center) / scale
    history_features = normalized[:len(history)]
    candidate_features = normalized[len(history):]
    remaining = list(range(len(available)))
    selected: list[int] = []
    selected_features: list[np.ndarray] = []
    for _ in range(min(batch_size, len(available))):
        if not selected_features and not len(history_features):
            local = max(
                remaining,
                key=lambda position: (
                    float(np.dot(candidate_features[position], candidate_features[position])),
                    candidates[available[position]].row_id,
                ),
            )
        else:
            references = candidate_features[selected_features]
            if len(history_features):
                references = np.concatenate((history_features, references), axis=0)

            def distance(position: int) -> float:
                return float(np.min(np.sum((references - candidate_features[position]) ** 2,
                                           axis=1)))

            local = max(
                remaining,
                key=lambda position: (distance(position), candidates[available[position]].row_id),
            )
        selected.append(available[local])
        selected_features.append(local)
        remaining.remove(local)
    return selected


def select_batch(
    candidates: Sequence[AcquisitionRow],
    strategy: str,
    batch_size: int,
    available: Sequence[int],
    *,
    history: Sequence[AcquisitionRow] = (),
    revealed_labels: Mapping[str, float] | None = None,
    rng: random.Random | None = None,
) -> list[int]:
    """Select exact-budget candidate indices without accessing candidate labels."""
    if strategy not in STRATEGIES:
        raise ValueError(f"unsupported acquisition strategy: {strategy}")
    if isinstance(batch_size, bool) or not isinstance(batch_size, int) or batch_size < 1:
        raise ValueError("batch_size must be a positive integer")
    if len(set(available)) != len(available):
        raise ValueError("available indices must be unique")
    if any(index < 0 or index >= len(candidates) for index in available):
        raise IndexError("available index out of range")
    ordered = sorted(available, key=lambda index: candidates[index].row_id)
    if not ordered:
        return []
    if strategy == "random":
        if rng is None:
            raise ValueError("random acquisition requires an explicit RNG")
        return sorted(rng.sample(ordered, min(batch_size, len(ordered))))
    if strategy == "greedy":
        return sorted(ordered, key=lambda index: (-candidates[index].mean,
                                                  candidates[index].row_id))[:batch_size]
    if strategy == "uncertainty":
        return sorted(ordered, key=lambda index: (-candidates[index].sd,
                                                  candidates[index].row_id))[:batch_size]
    if strategy == "diversity":
        return sorted(_diversity_order(candidates, ordered, history, batch_size))

    labels = revealed_labels or {}
    if not labels:
        return sorted(ordered, key=lambda index: (-candidates[index].sd,
                                                  candidates[index].row_id))[:batch_size]
    best = max(labels.values())
    means = np.asarray([candidates[index].mean for index in ordered], dtype=np.float64)
    deviations = np.asarray([candidates[index].sd for index in ordered], dtype=np.float64)
    improvement = means - best
    z = improvement / deviations
    cdf = _normal_cdf(z)
    pdf = np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    expected_improvement = improvement * cdf + deviations * pdf
    ranked = sorted(
        zip(ordered, expected_improvement, strict=True),
        key=lambda item: (-float(item[1]), candidates[item[0]].row_id),
    )
    return sorted(index for index, _ in ranked[:batch_size])


class JsonlLabelProvider:
    """Reveal only requested labels by reading only their indexed JSONL lines."""

    def __init__(self, path: str | Path, index_path: str | Path):
        self.path = Path(path)
        self.index_path = Path(index_path)
        self._index = {
            str(row_id): int(line_number)
            for row_id, line_number in identity.read_json(self.index_path).items()
        }
        self.calls: list[tuple[str, ...]] = []

    def reveal(self, row_ids: Sequence[str]) -> dict[str, float]:
        requested = tuple(row_ids)
        self.calls.append(requested)
        if len(set(requested)) != len(requested):
            raise ValueError("a label reveal call contains duplicate row ids")
        missing = [row_id for row_id in requested if row_id not in self._index]
        if missing:
            raise KeyError(f"labels not found for: {missing}")
        if not requested:
            return {}
        needed = {self._index[row_id]: row_id for row_id in requested}
        revealed: dict[str, float] = {}
        with self.path.open("r", encoding="utf-8") as handle:
            for line_number, line in enumerate(handle):
                if line_number not in needed:
                    continue
                payload = json.loads(line)
                row_id = needed[line_number]
                if payload.get("row_id") != row_id:
                    raise ValueError("active-learning label index/file mismatch")
                revealed[row_id] = float(payload["label"])
                if len(revealed) == len(requested):
                    break
        if set(revealed) != set(requested):
            raise ValueError("active-learning label index points outside the label file")
        return revealed


def _design_matrix(rows: Sequence[AcquisitionRow]) -> np.ndarray:
    return np.asarray(
        [[row.mean, math.log(row.sd), *row.features] for row in rows], dtype=np.float64
    )


@dataclass(frozen=True)
class _ResidualModel:
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray
    deviation_scale: float


def _fit_residual(
    labeled_rows: Sequence[AcquisitionRow], labels: Mapping[str, float]
) -> _ResidualModel:
    if not labeled_rows:
        raise ValueError("at least one initial labeled row is required")
    x = _design_matrix(labeled_rows)
    y = np.asarray([labels[row.row_id] for row in labeled_rows], dtype=np.float64)
    base_mean = np.asarray([row.mean for row in labeled_rows], dtype=np.float64)
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    scale[scale < 1e-12] = 1.0
    normalized = (x - center) / scale
    residual = y - base_mean
    penalty = np.eye(normalized.shape[1], dtype=np.float64)
    penalty[0, 0] = 0.0
    coefficients = np.linalg.solve(
        normalized.T @ normalized + penalty, normalized.T @ residual
    )
    training_residual = residual - normalized @ coefficients
    deviation_scale = float(np.sqrt(np.mean(training_residual ** 2)))
    deviation_scale = min(4.0, max(0.25, deviation_scale))
    return _ResidualModel(center, scale, coefficients, deviation_scale)


def _evaluate_residual_model(
    model: _ResidualModel,
    evaluation_rows: Sequence[AcquisitionRow],
    evaluation_labels: Mapping[str, float],
) -> dict[str, float | None]:
    x = (_design_matrix(evaluation_rows) - model.center) / model.scale
    base_mean = np.asarray([row.mean for row in evaluation_rows], dtype=np.float64)
    base_sd = np.asarray([row.sd for row in evaluation_rows], dtype=np.float64)
    labels = np.asarray([evaluation_labels[row.row_id] for row in evaluation_rows],
                        dtype=np.float64)
    mean = base_mean + x @ model.coefficients
    sd = base_sd * model.deviation_scale
    residual = mean - labels
    rmse = float(np.sqrt(np.mean(residual ** 2)))
    mae = float(np.mean(np.abs(residual)))
    pcc = float(np.corrcoef(mean, labels)[0, 1]) if np.std(mean) > 0 and np.std(labels) > 0 else None
    nll = float(np.mean(0.5 * ((labels - mean) / sd) ** 2 + np.log(sd)
                        + 0.5 * math.log(2.0 * math.pi)))
    z90 = NormalDist().inv_cdf(0.95)
    coverage90 = float(np.mean(np.abs(labels - mean) <= z90 * sd))
    return {"rmse": rmse, "mae": mae, "pcc": pcc, "nll": nll,
            "coverage_90": coverage90, "deviation_scale": model.deviation_scale}


def _strategy_seed(seed: int, strategy: str, repetition: int) -> int:
    digest = hashlib.sha256(f"{seed}:{strategy}:{repetition}".encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "big")


def simulate_active_learning(
    candidates: Sequence[AcquisitionRow],
    initial_rows: Sequence[AcquisitionRow],
    evaluation_rows: Sequence[AcquisitionRow],
    *,
    reveal_labels: Callable[[Sequence[str]], Mapping[str, float]],
    evaluation_labels: Mapping[str, float],
    strategies: Sequence[str] = STRATEGIES,
    n_batches: int = 8,
    batch_size: int = 64,
    repetitions: int = 5,
    initial_limit: int = 128,
    seed: int = 20261216,
) -> dict[str, Any]:
    """Reveal labels batch-by-batch and return per-repetition learning curves."""
    if not candidates or not initial_rows or not evaluation_rows:
        raise ValueError("candidate, initial, and evaluation sets must be non-empty")
    if len(strategies) != len(set(strategies)) or any(
        strategy not in STRATEGIES for strategy in strategies
    ):
        raise ValueError("strategies must be unique supported names")
    for name, value in (("n_batches", n_batches), ("batch_size", batch_size),
                        ("repetitions", repetitions), ("initial_limit", initial_limit)):
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    all_rows = list(initial_rows) + list(candidates) + list(evaluation_rows)
    if len({row.row_id for row in all_rows}) != len(all_rows):
        raise ValueError("initial, candidate, and evaluation row ids must be disjoint")
    if set(evaluation_labels) != {row.row_id for row in evaluation_rows}:
        raise ValueError("evaluation labels must exactly match evaluation rows")

    initial_order = sorted(initial_rows, key=lambda row: row.row_id)
    initial_rng = random.Random(seed)
    initial_selected = initial_rng.sample(initial_order, min(initial_limit, len(initial_order)))
    curve: list[dict[str, Any]] = []
    batches: list[dict[str, Any]] = []
    for repetition in range(repetitions):
        for strategy in strategies:
            rng = random.Random(_strategy_seed(seed, strategy, repetition))
            labeled_rows = list(initial_selected)
            labels = dict(reveal_labels([row.row_id for row in labeled_rows]))
            if set(labels) != {row.row_id for row in labeled_rows}:
                raise ValueError("initial label reveal returned the wrong row ids")
            available = list(range(len(candidates)))
            model = _fit_residual(labeled_rows, labels)
            point = {
                "strategy": strategy,
                "repetition": repetition,
                "batch": 0,
                "n_labeled": len(labeled_rows),
                **_evaluate_residual_model(model, evaluation_rows, evaluation_labels),
            }
            curve.append(point)
            for batch_number in range(1, n_batches + 1):
                if not available:
                    break
                selected = select_batch(
                    candidates,
                    strategy,
                    min(batch_size, len(available)),
                    available,
                    history=labeled_rows,
                    revealed_labels=labels,
                    rng=rng,
                )
                if not selected or len(selected) != min(batch_size, len(available)):
                    raise RuntimeError("acquisition did not meet the batch budget")
                selected_rows = [candidates[index] for index in selected]
                selected_ids = [row.row_id for row in selected_rows]
                revealed = reveal_labels(selected_ids)
                if set(revealed) != set(selected_ids):
                    raise ValueError("batch label reveal returned the wrong row ids")
                if not all(math.isfinite(float(value)) for value in revealed.values()):
                    raise ValueError("revealed labels must be finite")
                labels.update(revealed)
                labeled_rows.extend(selected_rows)
                selected_set = set(selected)
                available = [index for index in available if index not in selected_set]
                if len(labeled_rows) > len(initial_selected) + n_batches * batch_size:
                    raise RuntimeError("active-learning label budget exceeded")
                model = _fit_residual(labeled_rows, labels)
                point = {
                    "strategy": strategy,
                    "repetition": repetition,
                    "batch": batch_number,
                    "n_labeled": len(labeled_rows),
                    **_evaluate_residual_model(model, evaluation_rows, evaluation_labels),
                }
                curve.append(point)
                batches.append(
                    {
                        "strategy": strategy,
                        "repetition": repetition,
                        "batch": batch_number,
                        "n_labeled": len(labeled_rows),
                        "selected_row_ids": selected_ids,
                        "selected_mean": float(np.mean([row.mean for row in selected_rows])),
                        "selected_sd": float(np.mean([row.sd for row in selected_rows])),
                    }
                )
    return {"curve": curve, "batches": batches}


def summarize_simulation(simulation: Mapping[str, Any], *, seed: int = 20261216) -> dict[str, Any]:
    curve = list(simulation["curve"])
    grouped: dict[tuple[str, int], list[dict[str, Any]]] = {}
    for point in curve:
        grouped.setdefault((point["strategy"], point["batch"]), []).append(point)
    aggregate = []
    for (strategy, batch), points in sorted(grouped.items()):
        row: dict[str, Any] = {
            "strategy": strategy,
            "batch": batch,
            "n_labeled": int(np.mean([point["n_labeled"] for point in points])),
            "repetitions": len(points),
        }
        for metric in ("rmse", "mae", "pcc", "nll", "coverage_90"):
            values = [point[metric] for point in points if point[metric] is not None]
            row[f"{metric}_mean"] = float(np.mean(values)) if values else None
            row[f"{metric}_sd"] = float(np.std(values, ddof=1)) if len(values) > 1 else None
        aggregate.append(row)
    final: dict[str, dict[str, float]] = {}
    for strategy in STRATEGIES:
        points = [point for point in curve if point["strategy"] == strategy
                  and point["batch"] == max(
                      item["batch"] for item in curve if item["strategy"] == strategy)]
        if not points:
            continue
        final[strategy] = {
            metric: float(np.mean([point[metric] for point in points]))
            for metric in ("rmse", "mae", "pcc", "nll", "coverage_90")
            if all(point[metric] is not None for point in points)
        }
    if "random" not in final:
        raise ValueError("random baseline is required for an honest comparison")
    rng = np.random.default_rng(seed)
    comparisons = {}
    random_final = sorted(
        (point for point in curve if point["strategy"] == "random"),
        key=lambda point: (point["repetition"], point["batch"]),
    )
    random_by_repetition = {}
    for point in random_final:
        random_by_repetition[point["repetition"]] = point
    for strategy, values in final.items():
        if strategy == "random":
            continue
        strategy_points = {
            point["repetition"]: point for point in curve if point["strategy"] == strategy
        }
        paired = [
            strategy_points[repetition]["rmse"] - random_by_repetition[repetition]["rmse"]
            for repetition in sorted(random_by_repetition)
            if repetition in strategy_points
        ]
        if not paired:
            continue
        draws = rng.choice(paired, size=(2000, len(paired)), replace=True).mean(axis=1)
        delta = float(np.mean(paired))
        lower, upper = np.percentile(draws, [2.5, 97.5])
        comparisons[strategy] = {
            "final_rmse": values["rmse"],
            "random_final_rmse": final["random"]["rmse"],
            "paired_rmse_delta": delta,
            "paired_rmse_delta_ci95": [float(lower), float(upper)],
            "beats_random": bool(delta < 0 and upper < 0),
        }
    demonstrated = [strategy for strategy, value in comparisons.items() if value["beats_random"]]
    conclusion = (
        "No acquisition strategy demonstrated a statistically credible final-RMSE improvement "
        "over random under the paired repetition bootstrap."
        if not demonstrated else
        "Final-RMSE improvement over random was demonstrated for: " + ", ".join(demonstrated) + "."
    )
    return {
        "primary_metric": "final evaluation RMSE (lower is better)",
        "aggregate_learning_curve": aggregate,
        "final_metrics": final,
        "comparisons_vs_random": comparisons,
        "strategies_demonstrably_better_than_random": demonstrated,
        "conclusion": conclusion,
        "claim_boundary": (
            "Retrospective simulation on family-cold validation only; fixed checkpoint predictions "
            "plus a ridge residual refit. This is not a prospective wet-lab active-learning claim."
        ),
    }


def _write_learning_curve_csv(path: Path, summary: Mapping[str, Any]) -> None:
    fields = ["strategy", "batch", "n_labeled", "repetitions", "rmse_mean", "rmse_sd",
              "mae_mean", "pcc_mean", "nll_mean", "coverage_90_mean"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in summary["aggregate_learning_curve"]:
            writer.writerow({field: row.get(field) for field in fields})


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Run workflow 3 active learning and write ``output_root/active_learning``."""
    output_root = Path(output_root)
    repo_root = Path(repo_root).resolve()
    output_dir = output_root / "active_learning"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        calibration_dir = output_root / "calibration"
        rows = ensure_prediction_cache(repo_root, calibration_dir)
        views = write_active_learning_views(rows, calibration_dir)
        initial = load_label_free_rows(calibration_dir / views["initial"])
        candidates = load_label_free_rows(calibration_dir / views["candidates"])
        evaluation = load_label_free_rows(calibration_dir / views["evaluation"])
        expected_roles = ((initial, ROLE_CALIBRATION), (candidates, ROLE_AL_POOL),
                          (evaluation, ROLE_AL_EVALUATION))
        for loaded, role in expected_roles:
            if any(row.role != role for row in loaded):
                raise ValueError(f"active-learning role mismatch: expected {role}")
        provider = JsonlLabelProvider(
            calibration_dir / views["labels"], calibration_dir / views["label_index"]
        )
        evaluation_labels = provider.reveal([row.row_id for row in evaluation])
        simulation = simulate_active_learning(
            candidates,
            initial,
            evaluation,
            reveal_labels=provider.reveal,
            evaluation_labels=evaluation_labels,
        )
        summary = summarize_simulation(simulation)
        identity.write_jsonl(output_dir / "learning_curve.jsonl", simulation["curve"])
        identity.write_jsonl(output_dir / "acquisition_batches.jsonl", simulation["batches"])
        identity.write_json(output_dir / "conclusion.json", summary)
        _write_learning_curve_csv(output_dir / "learning_curve.csv", summary)
        result = {
            "status": "ok",
            "workflow": 3,
            "initial_rows": len(initial),
            "candidate_rows": len(candidates),
            "evaluation_rows": len(evaluation),
            "initial_labeled_limit": 128,
            "batch_size": 64,
            "batches_per_strategy": 8,
            "repetitions": 5,
            "maximum_labels_per_strategy": 128 + 8 * 64,
            "strategies": list(STRATEGIES),
            "final_metrics": summary["final_metrics"],
            "comparisons_vs_random": summary["comparisons_vs_random"],
            "strategies_demonstrably_better_than_random": summary[
                "strategies_demonstrably_better_than_random"
            ],
            "conclusion": summary["conclusion"],
            "claim_boundary": summary["claim_boundary"],
            "learning_curve_file": "learning_curve.csv",
        }
        identity.write_json(output_dir / "summary.json", result)
        (output_dir / "blocker.json").unlink(missing_ok=True)
        return result
    except Exception as exc:
        blocker = {
            "status": "blocked",
            "workflow": 3,
            "blocker": f"{type(exc).__name__}: {exc}",
            "fabricated_results": False,
        }
        identity.write_json(output_dir / "blocker.json", blocker)
        return blocker
