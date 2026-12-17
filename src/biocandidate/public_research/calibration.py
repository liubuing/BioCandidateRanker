"""Family-cold uncertainty calibration with strict calibration/test isolation.

The frozen :mod:`biocandidate.calibration` classes own all Gaussian and
split-conformal estimators.  This module only supplies the public-research
partitioning, prediction cache, Mondrian wrappers, metrics, and audit artifacts.
Test labels are loaded once, after every calibrator has been fitted.
"""

from __future__ import annotations

import csv
import importlib.util
import math
import random
from dataclasses import dataclass, replace
from pathlib import Path
from statistics import NormalDist
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import torch

from biocandidate import calibration as frozen
from biocandidate.public_research import identity


COVERAGE_LEVELS = (0.90, 0.95)
GAUSSIAN_KINDS = ("identity", "scalar", "affine_variance")
ROLE_CALIBRATION = "calibration"
ROLE_AL_POOL = "active_learning_pool"
ROLE_AL_EVALUATION = "active_learning_evaluation"
ROLE_TEST = "test"
CACHE_NAME = "predictions.jsonl"
CACHE_MANIFEST_NAME = "predictions.manifest.json"


@dataclass(frozen=True)
class PredictionRow:
    """One cached ensemble prediction and its label-free grouping metadata."""

    row_id: str
    source_row: int
    mean: float
    sd: float
    label: float | None
    sequence_cluster: str
    substrate_scaffold: str
    substrate_scaffold_cluster: str
    split: str
    role: str
    features: tuple[float, ...]

    def __post_init__(self) -> None:
        if not self.row_id or not self.sequence_cluster:
            raise ValueError("row_id and sequence_cluster must be non-empty")
        if not math.isfinite(self.mean) or not math.isfinite(self.sd) or self.sd <= 0:
            raise ValueError("mean must be finite and sd must be finite and positive")
        if self.split not in {"validation", "test"}:
            raise ValueError("split must be validation or test")
        if not self.features or not all(math.isfinite(value) for value in self.features):
            raise ValueError("features must be a non-empty finite sequence")

    def cache_dict(self) -> dict[str, Any]:
        return {
            "row_id": self.row_id,
            "source_row": self.source_row,
            "mean": self.mean,
            "sd": self.sd,
            "label": self.label,
            "sequence_cluster": self.sequence_cluster,
            "substrate_scaffold": self.substrate_scaffold,
            "substrate_scaffold_cluster": self.substrate_scaffold_cluster,
            "split": self.split,
            "role": self.role,
            "features": list(self.features),
        }

    def label_free_dict(self) -> dict[str, Any]:
        payload = self.cache_dict()
        payload.pop("label")
        return payload


@dataclass(frozen=True)
class MondrianConformalCalibrator:
    """Normalized split-conformal intervals fitted separately in each stratum."""

    group_field: str
    alpha: float
    calibrators: Mapping[str, frozen.SplitConformalCalibrator]
    group_counts: Mapping[str, int]

    @classmethod
    def fit(
        cls,
        mean: torch.Tensor,
        standard_deviation: torch.Tensor,
        labels: torch.Tensor,
        groups: Sequence[str],
        *,
        alpha: float,
        group_field: str,
    ) -> MondrianConformalCalibrator:
        if len(groups) != labels.numel():
            raise ValueError("groups must have one identifier per observation")
        if not groups or any(not isinstance(group, str) or not group for group in groups):
            raise ValueError("Mondrian groups must be non-empty strings")
        calibrators: dict[str, frozen.SplitConformalCalibrator] = {}
        counts: dict[str, int] = {}
        for group in sorted(set(groups)):
            indices = torch.tensor(
                [index for index, value in enumerate(groups) if value == group],
                dtype=torch.long,
                device=mean.device,
            )
            calibrators[group] = frozen.SplitConformalCalibrator.fit(
                mean[indices],
                labels[indices],
                alpha=alpha,
                standard_deviation=standard_deviation[indices],
                normalized=True,
            )
            counts[group] = len(indices)
        return cls(group_field=group_field, alpha=alpha, calibrators=calibrators,
                   group_counts=counts)

    def interval(
        self,
        mean: torch.Tensor,
        standard_deviation: torch.Tensor,
        groups: Sequence[str],
    ) -> tuple[torch.Tensor, torch.Tensor]:
        if len(groups) != mean.numel():
            raise ValueError("groups must have one identifier per prediction")
        lower = torch.empty_like(mean)
        upper = torch.empty_like(mean)
        for group in sorted(set(groups)):
            indices = torch.tensor(
                [index for index, value in enumerate(groups) if value == group],
                dtype=torch.long,
                device=mean.device,
            )
            calibrator = self.calibrators.get(group)
            if calibrator is None:
                calibrator = frozen.SplitConformalCalibrator(
                    radius=math.inf, alpha=self.alpha, normalized=True
                )
            group_lower, group_upper = calibrator.interval(
                mean[indices], standard_deviation[indices]
            )
            lower[indices] = group_lower
            upper[indices] = group_upper
        return lower, upper

    def to_dict(self) -> dict[str, Any]:
        finite = [entry for entry in self.calibrators.values() if math.isfinite(entry.radius)]
        return {
            "alpha": self.alpha,
            "group_field": self.group_field,
            "group_counts": dict(sorted(self.group_counts.items())),
            "groups": len(self.group_counts),
            "finite_radius_groups": len(finite),
            "infinite_radius_groups": len(self.calibrators) - len(finite),
            "normalized": True,
            "strata": {
                group: calibrator.to_dict()
                for group, calibrator in sorted(self.calibrators.items())
            },
            "unseen_group_policy": "infinite_radius",
        }


@dataclass(frozen=True)
class FittedCalibrations:
    gaussian: Mapping[str, frozen.GaussianCalibrator]
    selected_kind: str
    selection: dict[str, Any] | None
    conformal: Mapping[str, frozen.SplitConformalCalibrator | MondrianConformalCalibrator]


@dataclass(frozen=True)
class MethodEvaluation:
    name: str
    mean: torch.Tensor
    sd: torch.Tensor
    lower: torch.Tensor
    upper: torch.Tensor
    alpha: float
    metrics: dict[str, Any]


def _load_benchmark_module(repo_root: Path) -> Any:
    path = repo_root / "scripts" / "familycold_benchmark.py"
    if not path.is_file():
        raise FileNotFoundError(path)
    spec = importlib.util.spec_from_file_location("_public_research_familycold", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_familycold_order(
    repo_root: Path, *, parse_test_labels: bool
) -> list[tuple[dict[str, Any], float | None, int, str]]:
    """Rebuild benchmark row order without parsing family-cold test labels.

    The official CSV files are concatenated in benchmark order, while the
    family-cold manifest assigns each concatenated source row to a new split.
    The test CSV may therefore supply validation-role features; labels are
    parsed only when the manifest assigns the row outside the test partition.
    """
    manifest_path = repo_root / "artifacts/catpred-baseline/kcat-split-familycold.json"
    manifest = identity.read_json(manifest_path)
    assignments = {int(row["source_row"]): row["split"] for row in manifest["rows"]}
    csv_root = repo_root / "artifacts/external/catpred-db/kcat"
    ordered: list[tuple[dict[str, Any], float | None, int, str]] = []
    for csv_name in ("train", "val", "test"):
        path = csv_root / f"kcat_{csv_name}.csv"
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            for raw in csv.DictReader(handle):
                source_row = len(ordered)
                if source_row not in assignments:
                    raise ValueError(f"family-cold manifest is missing source row {source_row}")
                assigned_split = assignments[source_row]
                if assigned_split not in {"train", "validation", "test"}:
                    raise ValueError(f"invalid family-cold split at source row {source_row}")
                parse_label = assigned_split != "test" or parse_test_labels
                label = None
                if parse_label:
                    try:
                        label = float(raw["log10_value"])
                    except (TypeError, ValueError):
                        continue
                if not (raw.get("sequence") or "").strip():
                    continue
                if not (raw.get("reactant_smiles") or "").strip():
                    continue
                ordered.append((raw, label, source_row, assigned_split))
    return ordered


def load_familycold_validation(repo_root: Path) -> list[tuple[dict[str, Any], float, int]]:
    """Load manifest-validation rows without parsing manifest-test labels."""
    ordered = _read_familycold_order(repo_root, parse_test_labels=False)
    result = []
    for raw, label, source_row, split in ordered:
        if split == "validation":
            if label is None:
                raise ValueError("validation label missing")
            result.append((raw, label, source_row))
    return result


def load_familycold_test_unlabeled(
    repo_root: Path,
) -> list[tuple[dict[str, Any], int]]:
    """Load manifest-test features with labels left as ``None``."""
    ordered = _read_familycold_order(repo_root, parse_test_labels=False)
    return [(raw, source_row) for raw, _, source_row, split in ordered if split == "test"]


def assign_validation_roles(
    rows: Iterable[PredictionRow], *, seed: int = 20261216
) -> list[PredictionRow]:
    """Assign whole sequence clusters to calibration, AL pool, or AL evaluation."""
    result = list(rows)
    validation_indices = [index for index, row in enumerate(result) if row.split == "validation"]
    groups = [result[index].sequence_cluster for index in validation_indices]
    if not groups:
        raise ValueError("at least one validation row is required")
    folds = frozen.deterministic_group_folds(groups, n_splits=4, seed=seed)
    output = list(result)
    for index, fold in zip(validation_indices, folds, strict=True):
        role = ROLE_CALIBRATION if fold == 0 else ROLE_AL_EVALUATION if fold == 3 else ROLE_AL_POOL
        output[index] = replace(output[index], role=role)
    for row in output:
        if row.split == "test" and row.role != ROLE_TEST:
            raise ValueError("test rows must have the test role")
    validate_partition_isolation(output)
    return output


def validate_partition_isolation(rows: Sequence[PredictionRow]) -> None:
    calibration = [row for row in rows if row.role == ROLE_CALIBRATION]
    test = [row for row in rows if row.split == "test"]
    if not calibration or not test:
        raise ValueError("calibration and test partitions must both be non-empty")
    calibration_clusters = {row.sequence_cluster for row in calibration}
    test_clusters = {row.sequence_cluster for row in test}
    if calibration_clusters & test_clusters:
        raise ValueError("calibration/test sequence-cluster overlap")
    if {row.source_row for row in calibration} & {row.source_row for row in test}:
        raise ValueError("calibration/test source-row overlap")
    role_groups: dict[str, set[str]] = {}
    for row in rows:
        if row.split == "validation":
            role_groups.setdefault(row.role, set()).add(row.sequence_cluster)
    roles = sorted(role_groups)
    for offset, left in enumerate(roles):
        for right in roles[offset + 1:]:
            if role_groups[left] & role_groups[right]:
                raise ValueError(f"sequence-cluster overlap between {left} and {right}")


def load_prediction_cache(
    path: str | Path, *, require_test_labels_hidden: bool = True
) -> list[PredictionRow]:
    rows = []
    for payload in identity.read_jsonl(path):
        label = payload.get("label")
        if label is not None:
            label = float(label)
            if not math.isfinite(label):
                raise ValueError("cached labels must be finite")
        if require_test_labels_hidden and payload.get("split") == "test" and label is not None:
            raise ValueError("test labels must not be present in the prediction cache")
        rows.append(
            PredictionRow(
                row_id=str(payload["row_id"]),
                source_row=int(payload["source_row"]),
                mean=float(payload["mean"]),
                sd=float(payload["sd"]),
                label=label,
                sequence_cluster=str(payload["sequence_cluster"]),
                substrate_scaffold=str(payload.get("substrate_scaffold", "")),
                substrate_scaffold_cluster=str(payload.get("substrate_scaffold_cluster", "")),
                split=str(payload["split"]),
                role=str(payload["role"]),
                features=tuple(float(value) for value in payload["features"]),
            )
        )
    if not rows:
        raise ValueError("prediction cache must not be empty")
    if len({row.row_id for row in rows}) != len(rows):
        raise ValueError("prediction cache row_id values must be unique")
    return rows


def _row_features(raw: Mapping[str, Any]) -> tuple[float, ...]:
    def optional_number(name: str) -> float | None:
        value = raw.get(name)
        if value in (None, "", "NaN", "nan"):
            return None
        try:
            return float(value)
        except (TypeError, ValueError):
            return None

    temperature = optional_number("temperature")
    ph = optional_number("ph")
    return (
        math.log1p(len((raw.get("sequence") or "").strip())),
        math.log1p(len((raw.get("reactant_smiles") or "").strip())),
        (temperature - 33.44691305363223) / 11.944200741775447
        if temperature is not None else 0.0,
        (ph - 7.303818417090699) / 1.0551920387528029 if ph is not None else 0.0,
        float(temperature is not None),
        float(ph is not None),
    )


def _substrate_scaffold(smiles: str) -> str:
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.warning")
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid substrate SMILES: {smiles!r}")
    scaffold = MurckoScaffold.GetScaffoldForMol(molecule)
    return Chem.MolToSmiles(scaffold, canonical=True) if scaffold.GetNumAtoms() else ""


def _condition_tensor(rows: Sequence[Mapping[str, Any]], stats: Mapping[str, float]) -> torch.Tensor:
    values = []
    for raw in rows:
        temperature = raw.get("temperature")
        ph = raw.get("ph")
        temperature_missing = temperature in ("", "NaN", "nan", None)
        ph_missing = ph in ("", "NaN", "nan", None)
        values.append(
            [
                (float(temperature) - stats["t_mean"]) / stats["t_std"]
                if not temperature_missing else 0.0,
                (float(ph) - stats["p_mean"]) / stats["p_std"] if not ph_missing else 0.0,
                0.0 if temperature_missing and ph_missing else 1.0,
            ]
        )
    return torch.tensor(values, dtype=torch.float32)


def _predict_conditional(
    checkpoint: Path,
    rows: Sequence[Mapping[str, Any]],
    records: Sequence[Any],
    device: torch.device,
    train_conditional: Any,
) -> tuple[torch.Tensor, torch.Tensor]:
    from biocandidate import BioCandidateRanker
    from biocandidate.data.collate import EnzymeSubstrateCollator

    train_conditional.assert_checkpoint_allowed(checkpoint)
    payload = torch.load(checkpoint, map_location=device, weights_only=False)
    config = train_conditional.ModelConfig(**payload["config"])
    model = BioCandidateRanker(config).to(device)
    model.context = train_conditional.ConditionedContextEncoder(
        model.context, config.d_model
    ).to(device)
    model.load_state_dict(payload["model_state"])
    conditions = _condition_tensor(rows, payload["condition_stats"])
    collator = EnzymeSubstrateCollator(
        context_buckets=4096, fba_context_dim=8, task_names=("log10_kcat",)
    )
    model.eval()
    means, deviations = [], []
    with torch.no_grad():
        for start in range(0, len(records), 64):
            batch = collator(records[start:start + 64])
            batch["conditions"] = conditions[start:start + 64].to(device)
            model.context._conditions = batch["conditions"]
            try:
                for key in list(batch):
                    if key != "conditions":
                        batch[key] = batch[key].to(device)
                output = model(batch)
            finally:
                model.context._conditions = None
            means.append(output["mean"][:, 0].cpu())
            deviations.append(output["standard_deviation"][:, 0].cpu())
    return torch.cat(means), torch.cat(deviations)


def _cache_identities(repo_root: Path) -> dict[str, Any]:
    checkpoint_root = repo_root / "artifacts/catpred-baseline/familycold"
    paths = [
        repo_root / "scripts/familycold_benchmark.py",
        repo_root / "artifacts/catpred-baseline/kcat-split-familycold.json",
        repo_root / "artifacts/external/catpred-db/kcat/kcat_train.csv",
        repo_root / "artifacts/external/catpred-db/kcat/kcat_val.csv",
        repo_root / "artifacts/external/catpred-db/kcat/kcat_test.csv",
        checkpoint_root / "chunk-seed42/best.pt",
        checkpoint_root / "esm2-t12-frozen-seed42/best.pt",
        checkpoint_root / "conditional-seed42/best.pt",
    ]
    return {path.relative_to(repo_root).as_posix(): identity.file_identity(path) for path in paths}


def ensure_prediction_cache(repo_root: str | Path, output_dir: str | Path) -> list[PredictionRow]:
    """Reuse a verified cache, or generate the row-level ensemble predictions once."""
    repo_root = Path(repo_root).resolve()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    cache_path = output_dir / CACHE_NAME
    manifest_path = output_dir / CACHE_MANIFEST_NAME
    if cache_path.exists() or manifest_path.exists():
        if not cache_path.is_file() or not manifest_path.is_file():
            raise FileNotFoundError("incomplete prediction cache; both cache and manifest are required")
        manifest = identity.read_json(manifest_path)
        identity.verify_identity(manifest["cache"], root=output_dir)
        for shown, recorded in manifest["inputs"].items():
            identity.verify_identity(recorded, root=repo_root)
        return load_prediction_cache(cache_path)

    benchmark = _load_benchmark_module(repo_root)
    validation = load_familycold_validation(repo_root)
    test_unlabeled = load_familycold_test_unlabeled(repo_root)
    raw_rows = [entry[0] for entry in validation] + [entry[0] for entry in test_unlabeled]
    source_rows = [entry[2] for entry in validation] + [entry[1] for entry in test_unlabeled]
    labels: list[float | None] = [entry[1] for entry in validation] + [None] * len(test_unlabeled)
    splits = ["validation"] * len(validation) + ["test"] * len(test_unlabeled)
    row_ids = [f"fc-val-{entry[2]}" for entry in validation] + [
        f"fc-test-{index}" for index in range(len(test_unlabeled))
    ]
    records = [
        benchmark.make_record(raw, index)
        for raw, index in zip(raw_rows, source_rows, strict=True)
    ]
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(42)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(42)
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True

    member_predictions: dict[str, tuple[torch.Tensor, torch.Tensor]] = {}
    checkpoint_root = repo_root / "artifacts/catpred-baseline/familycold"
    for name in ("chunk-seed42", "esm2-t12-frozen-seed42"):
        model, _ = benchmark.load_checkpoint(checkpoint_root / name / "best.pt", device)
        member_predictions[name] = benchmark.predict_cli(model, records, device)
        del model
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    train_conditional = importlib.import_module("train_conditional_kcat")
    member_predictions["conditional-seed42"] = _predict_conditional(
        checkpoint_root / "conditional-seed42/best.pt",
        raw_rows,
        records,
        device,
        train_conditional,
    )
    means = torch.stack([value[0] for value in member_predictions.values()]).double().mean(0)
    variances = torch.stack([value[1].double().square() for value in member_predictions.values()])
    deviations = variances.sum(0).sqrt().div(math.sqrt(len(member_predictions)))

    provisional = []
    for index, raw in enumerate(raw_rows):
        provisional.append(
            PredictionRow(
                row_id=row_ids[index],
                source_row=source_rows[index],
                mean=float(means[index]),
                sd=float(deviations[index]),
                label=labels[index],
                sequence_cluster=str(raw["sequence_20cluster"]),
                substrate_scaffold=_substrate_scaffold(raw["reactant_smiles"]),
                substrate_scaffold_cluster=str(raw["reactant_smiles_20cluster"]),
                split=splits[index],
                role=ROLE_TEST if splits[index] == "test" else "",
                features=_row_features(raw),
            )
        )
    rows = assign_validation_roles(provisional)
    identity.write_jsonl(cache_path, (row.cache_dict() for row in rows))
    manifest = {
        "format_version": 1,
        "generated_at": identity.utc_now(),
        "cache": identity.file_identity(cache_path, root=output_dir),
        "inputs": _cache_identities(repo_root),
        "model": "mean of three member means; independence-approximated ensemble sd",
        "members": list(member_predictions),
        "row_count": len(rows),
        "role_counts": {
            role: sum(row.role == role for row in rows)
            for role in (ROLE_CALIBRATION, ROLE_AL_POOL, ROLE_AL_EVALUATION, ROLE_TEST)
        },
        "test_label_policy": "test labels are absent from predictions.jsonl",
    }
    identity.write_json(manifest_path, manifest)
    return rows


def write_active_learning_views(rows: Sequence[PredictionRow], output_dir: str | Path) -> dict[str, str]:
    """Write label-free acquisition/evaluation rows and a separate reveal-only label file."""
    output_dir = Path(output_dir)
    selected = [row for row in rows if row.split == "validation"]
    if not selected:
        raise ValueError("no validation rows available for active learning")
    paths = {
        "initial": output_dir / "active_learning_initial.jsonl",
        "candidates": output_dir / "active_learning_candidates.jsonl",
        "evaluation": output_dir / "active_learning_evaluation.jsonl",
        "labels": output_dir / "active_learning_labels.jsonl",
        "label_index": output_dir / "active_learning_label_index.json",
    }
    identity.write_jsonl(
        paths["initial"],
        (row.label_free_dict() for row in selected if row.role == ROLE_CALIBRATION),
    )
    identity.write_jsonl(
        paths["candidates"],
        (row.label_free_dict() for row in selected if row.role == ROLE_AL_POOL),
    )
    identity.write_jsonl(
        paths["evaluation"],
        (row.label_free_dict() for row in selected if row.role == ROLE_AL_EVALUATION),
    )
    label_rows = [
        {"row_id": row.row_id, "label": row.label}
        for row in selected
    ]
    identity.write_jsonl(paths["labels"], label_rows)
    identity.write_json(
        paths["label_index"],
        {row["row_id"]: line_number for line_number, row in enumerate(label_rows)},
    )
    return {key: path.name for key, path in paths.items()}


def _tensors(rows: Sequence[PredictionRow]) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    mean = torch.tensor([row.mean for row in rows], dtype=torch.float64)
    deviation = torch.tensor([row.sd for row in rows], dtype=torch.float64)
    if any(row.label is None for row in rows):
        raise ValueError("labels are required for calibration fitting")
    labels = torch.tensor([float(row.label) for row in rows], dtype=torch.float64)
    return mean, deviation, labels


def fit_calibrators(rows: Sequence[PredictionRow]) -> FittedCalibrations:
    """Fit every calibrator from calibration-role validation rows only."""
    if not rows:
        raise ValueError("calibration set must not be empty")
    if any(row.split != "validation" or row.role != ROLE_CALIBRATION for row in rows):
        raise ValueError("calibrators may only fit calibration-role validation rows")
    mean, deviation, labels = _tensors(rows)
    gaussian = {
        "identity": frozen.IdentityGaussianCalibrator.fit(mean, deviation, labels),
        "scalar": frozen.ScalarGaussianCalibrator.fit(mean, deviation, labels),
        "affine_variance": frozen.AffineVarianceGaussianCalibrator.fit(mean, deviation, labels),
    }
    groups = [row.sequence_cluster for row in rows]
    n_splits = min(5, len(set(groups)))
    if n_splits >= 2:
        selection = frozen.select_grouped_gaussian_calibrator(
            mean, deviation, labels, groups, n_splits=n_splits, seed=20261216
        )
        selected_kind = selection.selected_kind
        selected = gaussian[selected_kind]
        selection_payload = selection.to_dict()
    else:
        selected_kind = "identity"
        selected = gaussian[selected_kind]
        selection_payload = None
    _, selected_deviation = selected.calibrate(mean, deviation)
    conformal: dict[str, frozen.SplitConformalCalibrator | MondrianConformalCalibrator] = {}
    for coverage in COVERAGE_LEVELS:
        alpha = 1.0 - coverage
        conformal[f"split_conformal_{int(coverage * 100)}"] = frozen.SplitConformalCalibrator.fit(
            mean, labels, alpha=alpha
        )
        conformal[f"normalized_split_conformal_{int(coverage * 100)}"] = (
            frozen.SplitConformalCalibrator.fit(
                mean,
                labels,
                alpha=alpha,
                standard_deviation=selected_deviation,
                normalized=True,
            )
        )
        conformal[f"mondrian_sequence_{int(coverage * 100)}"] = MondrianConformalCalibrator.fit(
            mean,
            selected_deviation,
            labels,
            groups,
            alpha=alpha,
            group_field="sequence_cluster",
        )
        conformal[f"mondrian_scaffold_{int(coverage * 100)}"] = MondrianConformalCalibrator.fit(
            mean,
            selected_deviation,
            labels,
            [row.substrate_scaffold_cluster for row in rows],
            alpha=alpha,
            group_field="substrate_scaffold_cluster",
        )
    return FittedCalibrations(
        gaussian=gaussian,
        selected_kind=selected_kind,
        selection=selection_payload,
        conformal=conformal,
    )


def _finite_or_none(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


def _metric_values(
    mean: torch.Tensor,
    sd: torch.Tensor,
    lower: torch.Tensor,
    upper: torch.Tensor,
    labels: torch.Tensor,
    *,
    alpha: float,
    benchmark: Any,
) -> dict[str, Any]:
    residual = mean - labels
    rmse = torch.sqrt(torch.mean(residual.square()))
    mae = torch.mean(residual.abs())
    if mean.numel() > 1 and torch.std(mean) > 0 and torch.std(labels) > 0:
        pcc = torch.corrcoef(torch.stack((mean, labels)))[0, 1]
    else:
        pcc = torch.tensor(float("nan"), dtype=mean.dtype)
    coverage = torch.mean(((labels >= lower) & (labels <= upper)).double())
    nll = frozen.gaussian_nll(mean, sd, labels)
    if torch.isfinite(lower).all() and torch.isfinite(upper).all():
        score = frozen.interval_score(lower, upper, labels, alpha=alpha)
    else:
        score = torch.tensor(float("inf"), dtype=mean.dtype)
    row_width = upper - lower
    width = torch.mean(row_width)
    baseline = benchmark.metrics(mean.float(), sd.float(), labels.float())
    return {
        "rmse": float(rmse),
        "mae": float(mae),
        "pcc": _finite_or_none(float(pcc)),
        "coverage": float(coverage),
        "nll": float(nll),
        "interval_score": _finite_or_none(float(score)),
        "width": _finite_or_none(float(width)),
        "unbounded_fraction": float(torch.mean((~torch.isfinite(row_width)).double())),
        "coverage_1sigma": baseline["coverage_1sigma"],
        "coverage_2sigma": baseline["coverage_2sigma"],
    }


def _normal_interval(mean: torch.Tensor, sd: torch.Tensor, coverage: float) -> tuple[torch.Tensor, torch.Tensor]:
    z = NormalDist().inv_cdf(0.5 + coverage / 2.0)
    return mean - z * sd, mean + z * sd


def build_method_evaluations(
    fitted: FittedCalibrations, rows: Sequence[PredictionRow], benchmark: Any
) -> list[MethodEvaluation]:
    mean, raw_deviation, labels = _tensors(rows)
    evaluations = []
    for kind in GAUSSIAN_KINDS:
        calibrated_mean, calibrated_sd = fitted.gaussian[kind].calibrate(mean, raw_deviation)
        for coverage in COVERAGE_LEVELS:
            lower, upper = _normal_interval(calibrated_mean, calibrated_sd, coverage)
            name = f"{kind}_gaussian_{int(coverage * 100)}"
            metrics = _metric_values(
                calibrated_mean, calibrated_sd, lower, upper, labels,
                alpha=1.0 - coverage, benchmark=benchmark,
            )
            evaluations.append(
                MethodEvaluation(name, calibrated_mean, calibrated_sd, lower, upper,
                                 1.0 - coverage, metrics)
            )
    for name, calibrator in fitted.conformal.items():
        if isinstance(calibrator, MondrianConformalCalibrator):
            groups = [
                row.sequence_cluster if calibrator.group_field == "sequence_cluster"
                else row.substrate_scaffold_cluster
                for row in rows
            ]
            base_mean, base_sd = fitted.gaussian[fitted.selected_kind].calibrate(mean, raw_deviation)
            lower, upper = calibrator.interval(base_mean, base_sd, groups)
        else:
            base_mean, base_sd = mean, raw_deviation
            if calibrator.normalized:
                base_mean, base_sd = fitted.gaussian[fitted.selected_kind].calibrate(
                    mean, raw_deviation
                )
            lower, upper = calibrator.interval(
                base_mean, base_sd if calibrator.normalized else None
            )
        metrics = _metric_values(
            base_mean, base_sd, lower, upper, labels,
            alpha=calibrator.alpha, benchmark=benchmark,
        )
        evaluations.append(
            MethodEvaluation(name, base_mean, base_sd, lower, upper, calibrator.alpha, metrics)
        )
    return evaluations


def family_bootstrap_ci(
    evaluations: Sequence[MethodEvaluation],
    rows: Sequence[PredictionRow],
    *,
    n_resamples: int = 1000,
    seed: int = 20261216,
    benchmark: Any,
) -> dict[str, Any]:
    """Percentile bootstrap CI with whole sequence clusters as resampling units."""
    if n_resamples < 1:
        raise ValueError("n_resamples must be positive")
    groups = [row.sequence_cluster for row in rows]
    group_indices: dict[str, list[int]] = {}
    for index, group in enumerate(groups):
        group_indices.setdefault(group, []).append(index)
    ordered_groups = sorted(group_indices)
    rng = random.Random(seed)
    samples: dict[str, dict[str, list[float]]] = {
        evaluation.name: {} for evaluation in evaluations
    }
    labels = torch.tensor([float(row.label) for row in rows], dtype=torch.float64)
    for _ in range(n_resamples):
        chosen = [ordered_groups[rng.randrange(len(ordered_groups))] for _ in ordered_groups]
        indices = torch.tensor(
            [index for group in chosen for index in group_indices[group]], dtype=torch.long
        )
        for evaluation in evaluations:
            values = _metric_values(
                evaluation.mean[indices], evaluation.sd[indices],
                evaluation.lower[indices], evaluation.upper[indices], labels[indices],
                alpha=evaluation.alpha, benchmark=benchmark,
            )
            for metric, value in values.items():
                if value is not None and math.isfinite(value):
                    samples[evaluation.name].setdefault(metric, []).append(float(value))
    result = {}
    for name, metrics in samples.items():
        result[name] = {
            metric: {
                "lower": float(np.percentile(values, 2.5)),
                "upper": float(np.percentile(values, 97.5)),
                "confidence": 0.95,
                "n_resamples": len(values),
            }
            for metric, values in sorted(metrics.items())
        }
    return result


def _calibrator_payload(fitted: FittedCalibrations) -> dict[str, Any]:
    return {
        "fit_partition": "familycold validation / calibration role",
        "gaussian": {kind: value.to_dict() for kind, value in fitted.gaussian.items()},
        "selected_kind": fitted.selected_kind,
        "selection": fitted.selection,
        "conformal": {name: value.to_dict() for name, value in fitted.conformal.items()},
        "test_labels_used": False,
    }


def evaluate_fitted_calibrators(
    fitted: FittedCalibrations,
    test_rows: Sequence[PredictionRow],
    test_data: Sequence[tuple[dict[str, Any], float]],
    *,
    benchmark: Any,
    bootstrap_resamples: int = 1000,
) -> dict[str, Any]:
    """Perform the one-and-only test-label evaluation after fitting is complete."""
    if len(test_rows) != len(test_data):
        raise ValueError("test prediction/label row count mismatch")
    if any(row.split != "test" or row.role != ROLE_TEST for row in test_rows):
        raise ValueError("evaluation rows must all be test rows")
    labeled_rows = [
        replace(row, label=float(value))
        for row, (_, value) in zip(test_rows, test_data, strict=True)
    ]
    evaluations = build_method_evaluations(fitted, labeled_rows, benchmark)
    bootstrap = family_bootstrap_ci(
        evaluations, labeled_rows, n_resamples=bootstrap_resamples, benchmark=benchmark
    )
    return {
        "test_rows": len(test_rows),
        "test_families": len({row.sequence_cluster for row in test_rows}),
        "bootstrap": {
            "unit": "sequence_cluster",
            "seed": 20261216,
            "n_resamples": bootstrap_resamples,
            "intervals": bootstrap,
        },
        "methods": {evaluation.name: evaluation.metrics for evaluation in evaluations},
        "claim_boundary": (
            "Calibration used only family-cold validation calibration-role rows. "
            "Test labels were loaded only by this final evaluation function."
        ),
    }


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Run workflow 3 calibration and write ``output_root/calibration`` artifacts."""
    output_root = Path(output_root)
    repo_root = Path(repo_root).resolve()
    output_dir = output_root / "calibration"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        rows = ensure_prediction_cache(repo_root, output_dir)
        views = write_active_learning_views(rows, output_dir)
        calibration_rows = [row for row in rows if row.role == ROLE_CALIBRATION]
        fitted = fit_calibrators(calibration_rows)
        identity.write_json(output_dir / "calibrators.json", _calibrator_payload(fitted))
        test_rows = [row for row in rows if row.split == "test"]
        benchmark = _load_benchmark_module(repo_root)
        # This is deliberately the first and only test-label read in the run.
        test_data = benchmark.load_rows_familycold_test()
        results = evaluate_fitted_calibrators(
            fitted, test_rows, test_data, benchmark=benchmark, bootstrap_resamples=1000
        )
        identity.write_json(output_dir / "metrics.json", results)
        evaluated = []
        for row, (_, label) in zip(test_rows, test_data, strict=True):
            payload = row.cache_dict()
            payload["label"] = float(label)
            evaluated.append(payload)
        identity.write_jsonl(output_dir / "test_predictions_evaluated.jsonl", evaluated)
        summary = {
            "status": "ok",
            "workflow": 3,
            "prediction_cache": CACHE_NAME,
            "prediction_cache_reused_or_generated_once": True,
            "row_count": len(rows),
            "role_counts": {
                role: sum(row.role == role for row in rows)
                for role in (ROLE_CALIBRATION, ROLE_AL_POOL, ROLE_AL_EVALUATION, ROLE_TEST)
            },
            "selected_gaussian_kind": fitted.selected_kind,
            "methods": list(results["methods"]),
            "test_label_access": "final evaluation only",
            "active_learning_views": views,
            "metrics_file": "metrics.json",
            "calibrators_file": "calibrators.json",
        }
        identity.write_json(output_dir / "summary.json", summary)
        (output_dir / "blocker.json").unlink(missing_ok=True)
        return summary
    except Exception as exc:
        blocker = {
            "status": "blocked",
            "workflow": 3,
            "blocker": f"{type(exc).__name__}: {exc}",
            "fabricated_results": False,
        }
        identity.write_json(output_dir / "blocker.json", blocker)
        return blocker
