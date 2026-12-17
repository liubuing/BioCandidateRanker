"""Registry and unified contracts for frontier kinetics teachers.

The registry is intentionally metadata-only: it records identity, license,
input/output contracts, readiness, and artifact roots. Inference adapters live
in scripts so that importing this module never loads GPU models or external
code. A teacher prediction is a model output, never an experimental label.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Sequence


@dataclass(frozen=True)
class TeacherSpec:
    name: str
    version: str
    license: str
    tasks: tuple[str, ...]
    input_contract: tuple[str, ...]
    output_contract: tuple[str, ...]
    status: str
    artifact_root: str | None = None
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class TeacherPrediction:
    candidate_id: str
    teacher: str
    seed: int
    log10_kcat: float
    log10_km: float | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


TEACHER_SPECS: dict[str, TeacherSpec] = {
    "biocandidate_prior": TeacherSpec(
        name="biocandidate_prior",
        version="full-homology-baseline",
        license="project-internal",
        tasks=("log10_kcat",),
        input_contract=("sequence", "substrate_smiles", "organism", "ec", "reaction"),
        output_contract=("log10_kcat", "standard_deviation"),
        status="ready",
        artifact_root="artifacts/full-homology-baseline/best.pt",
        notes="Frozen project prior; predictions are uncalibrated.",
    ),
    "unikp_mode_b": TeacherSpec(
        name="unikp_mode_b",
        version="sota-homology-cold-comparison-v1",
        license="upstream UniKP; local retrained ExtraTrees artifacts",
        tasks=("log10_kcat",),
        input_contract=("sequence", "substrate_smiles"),
        output_contract=("log10_kcat",),
        status="ready",
        artifact_root="artifacts/external/sota-homology-cold/unikp-mode-b",
        notes="Three frozen seeds; SMILES transformer + ProtT5 features.",
    ),
    "catapro_mode_b": TeacherSpec(
        name="catapro_mode_b",
        version="catapro-mode-b-protocol-v1",
        license="MIT (upstream CataPro)",
        tasks=("log10_kcat",),
        input_contract=("sequence", "substrate_smiles"),
        output_contract=("log10_kcat",),
        status="ready",
        artifact_root="artifacts/catapro-mode-b/full",
        notes="Three frozen seeds; ProtT5 + MolT5 + MACCS features.",
    ),
    "catpred_mode_b": TeacherSpec(
        name="catpred_mode_b",
        version="catpred-internal-test-protocol-v1",
        license="MIT (upstream CatPred)",
        tasks=("log10_kcat",),
        input_contract=("sequence", "substrate_smiles", "pdbpath"),
        output_contract=("log10_kcat",),
        status="blocked_missing_candidate_pdb",
        artifact_root="artifacts/catpred-mode-b/full-recoverable",
        notes="Checkpoints exist, but the 10-HDA roster has no matched PDB structures; no structure is fabricated.",
    ),
}


class TeacherRegistry:
    def __init__(self, specs: Sequence[TeacherSpec] | None = None):
        self._specs = {spec.name: spec for spec in (specs or TEACHER_SPECS.values())}

    def register(self, spec: TeacherSpec) -> None:
        if spec.name in self._specs:
            raise ValueError(f"teacher already registered: {spec.name}")
        self._specs[spec.name] = spec

    def get(self, name: str) -> TeacherSpec:
        if name not in self._specs:
            raise KeyError(f"unknown teacher: {name}")
        return self._specs[name]

    def list(self) -> list[TeacherSpec]:
        return [self._specs[name] for name in sorted(self._specs)]

    def to_dict(self) -> dict[str, Any]:
        return {name: spec.to_dict() for name, spec in sorted(self._specs.items())}

    def save(self, path: Path | str) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2) + "\n", encoding="utf-8")


def prediction_frame(predictions: Sequence[TeacherPrediction]):
    """Long-format dataframe with one row per candidate/teacher/seed."""
    import pandas as pd

    return pd.DataFrame([prediction.to_dict() for prediction in predictions])


def prediction_matrix(predictions: Sequence[TeacherPrediction]):
    """Wide matrix: candidate_id x teacher, averaged across seeds."""
    frame = prediction_frame(predictions)
    if frame.empty:
        return frame
    return frame.pivot_table(
        index="candidate_id", columns="teacher", values="log10_kcat", aggfunc="mean"
    ).sort_index()


def file_sha256(path: Path | str) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
