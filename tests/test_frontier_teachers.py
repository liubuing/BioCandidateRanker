"""Tests for the frontier teacher registry and prediction contracts."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate.frontier_teachers import (  # noqa: E402
    TeacherPrediction,
    TeacherRegistry,
    TeacherSpec,
    prediction_matrix,
)


def test_default_registry_has_expected_teachers_and_statuses():
    registry = TeacherRegistry()
    specs = {spec.name: spec for spec in registry.list()}
    assert set(specs) == {
        "biocandidate_prior", "unikp_mode_b", "catapro_mode_b", "catpred_mode_b",
    }
    assert specs["unikp_mode_b"].status == "ready"
    assert specs["catapro_mode_b"].status == "ready"
    assert specs["catpred_mode_b"].status == "blocked_missing_candidate_pdb"


def test_duplicate_registration_is_rejected():
    registry = TeacherRegistry()
    spec = registry.get("unikp_mode_b")
    with pytest.raises(ValueError, match="already registered"):
        registry.register(spec)


def test_unknown_teacher_is_rejected():
    registry = TeacherRegistry()
    with pytest.raises(KeyError, match="unknown teacher"):
        registry.get("not_a_teacher")


def test_prediction_matrix_averages_seeds():
    predictions = [
        TeacherPrediction("c1", "teacher_a", 7, 1.0),
        TeacherPrediction("c1", "teacher_a", 42, 3.0),
        TeacherPrediction("c1", "teacher_b", 7, 2.0),
    ]
    matrix = prediction_matrix(predictions)
    assert matrix.loc["c1", "teacher_a"] == pytest.approx(2.0)
    assert matrix.loc["c1", "teacher_b"] == pytest.approx(2.0)


def test_registry_serialization_roundtrip(tmp_path):
    registry = TeacherRegistry()
    path = tmp_path / "registry.json"
    registry.save(path)
    assert path.exists()
    assert "catapro_mode_b" in path.read_text(encoding="utf-8")
