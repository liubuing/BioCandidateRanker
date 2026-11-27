"""Specialist re-ranking head over the frozen prior (10-HDA domain).

Stage-2 skeleton of the fatty-acid-derivative design infrastructure: a small,
fully deterministic residual-corrector that sits on top of the frozen
BioCandidateRanker prior. Inputs per row: the prior's own (mean, sd), the
substrate descriptors, a family assignment and, optionally, compact sequence
descriptors and their interactions with substrate features. The head predicts a
bounded correction and an interval scale.

Governance is part of the contract:

* the prior is never re-trained or fine-tuned; the head only learns a
  correction, clipped to ``MAX_CORRECTION_LOG10`` (default 1.5) so no single
  row can be moved by more than a factor of ~32;
* ``fit`` refuses to run without a ``prior_identity`` string and below
  ``min_rows`` (default 40) -- it cannot be silently trained on toy data;
* standardization statistics come from the fit partition only; calibration
  fits a single scalar on a separate validation partition (mirroring the
  project's scalar-calibration semantics);
* save/load round-trips the contract version, feature ids, family vocabulary,
  and prior identity, and refuses to load anything that does not match.

``fit`` is the numerical primitive used by the synthetic smoke run. For
formal fitting, use ``specialist_intake.fit_kcat`` to check the data and splits.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np

SPECIALIST_CONTRACT_VERSION = 2
MAX_CORRECTION_LOG10 = 1.5
DEFAULT_MIN_ROWS = 40
UNKNOWN_FAMILY = "__unknown__"
_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_RESIDUE_GROUPS = ("AILMV", "FWY", "KRH", "DE", "NQST", "CGP")
_INTERACTION_DESCRIPTORS = {"carbon_chain_length", "flag_carboxylic_acid", "flag_aldehyde"}


def _sequence_features(sequence: str) -> list[float]:
    sequence = sequence.upper()
    if not sequence or set(sequence) - _AMINO_ACIDS:
        raise ValueError("sequence context requires an exact canonical protein sequence")
    length = len(sequence)
    return [math.log10(length), *[sum(sequence.count(aa) for aa in group) / length
                                 for group in _RESIDUE_GROUPS]]


@dataclass
class SpecialistRow:
    """One head input row (labels only exist for governed training rows)."""

    prior_mean: float
    prior_sd: float
    substrate_features: Sequence[float]
    family: str
    label: float | None = None
    protein_sequence: str = ""
    campaign_id: str = ""


@dataclass
class _FitState:
    substrate_feature_ids: list[str]
    family_vocabulary: list[str]
    prior_identity: str
    mu: np.ndarray
    sigma: np.ndarray
    beta: np.ndarray
    intercept: float
    residual_sd: float
    substrate_dim: int
    family_dim: int
    calibration_scale: float = 1.0


class SpecialistHead:
    """Ridge residual-corrector with family one-hot and bounded output."""

    def __init__(self, substrate_feature_ids: Sequence[str],
                 family_vocabulary: Sequence[str], alpha: float = 1.0, *,
                 sequence_context: bool = False):
        if not substrate_feature_ids:
            raise ValueError("substrate_feature_ids must be non-empty")
        self.substrate_feature_ids = list(substrate_feature_ids)
        # idempotent vocabulary construction: safe for both fresh vocabularies
        # and vocabularies round-tripped through save/load (already prefixed)
        known = sorted(set(family_vocabulary) - {UNKNOWN_FAMILY})
        self.family_vocabulary = [UNKNOWN_FAMILY] + known
        self.alpha = float(alpha)
        if not math.isfinite(self.alpha) or self.alpha <= 0:
            raise ValueError("alpha must be finite and positive")
        self.sequence_context = sequence_context
        self.state: _FitState | None = None

    # --- design matrix ------------------------------------------------------

    def _design(self, rows: Sequence[SpecialistRow]) -> np.ndarray:
        substrate = np.array(
            [list(r.substrate_features) for r in rows], dtype=float
        )
        if substrate.ndim != 2 or substrate.shape[1] != len(self.substrate_feature_ids):
            raise ValueError(
                f"substrate feature shape {substrate.shape} does not match "
                f"contract width {len(self.substrate_feature_ids)}"
            )
        index = {f: i for i, f in enumerate(self.family_vocabulary)}
        family = np.zeros((len(rows), len(self.family_vocabulary)), dtype=float)
        for i, row in enumerate(rows):
            family[i, index.get(row.family, 0)] = 1.0
        prior_sd = np.array([[r.prior_sd] for r in rows], dtype=float)
        priors = np.array([r.prior_mean for r in rows], dtype=float)
        if not np.isfinite(priors).all() or (prior_sd <= 0).any():
            raise ValueError("prior means and positive standard deviations must be finite")
        parts = [substrate, family, prior_sd]
        if self.sequence_context:
            protein = np.array([_sequence_features(row.protein_sequence) for row in rows])
            parts.append(protein)
            for j, descriptor in enumerate(self.substrate_feature_ids):
                if descriptor in _INTERACTION_DESCRIPTORS:
                    parts.append(protein * substrate[:, j:j+1])
        design = np.column_stack(parts)
        if not np.isfinite(design).all():
            raise ValueError("specialist features and standard deviations must be finite")
        return design

    # --- fitting ------------------------------------------------------------

    def fit(self, rows: Sequence[SpecialistRow], prior_identity: str,
            min_rows: int = DEFAULT_MIN_ROWS) -> dict[str, Any]:
        """Fit the residual corrector on labeled rows. Fails closed."""
        if not prior_identity or not isinstance(prior_identity, str):
            raise ValueError("prior_identity (checkpoint sha256) is required")
        labeled = [r for r in rows if r.label is not None]
        if len(labeled) < min_rows:
            raise ValueError(
                f"refusing to fit on {len(labeled)} rows (min_rows={min_rows}); "
                "see docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md gates"
            )
        x = self._design(labeled)
        residual = np.array([r.label - r.prior_mean for r in labeled], dtype=float)
        if not np.isfinite(residual).all():
            raise ValueError("specialist labels must be finite")

        mu = x.mean(axis=0)
        sigma = x.std(axis=0)
        sigma[sigma == 0.0] = 1.0
        z = (x - mu) / sigma

        design = np.column_stack([np.ones(len(z)), z])
        gram = design.T @ design + self.alpha * np.eye(design.shape[1])
        gram[0, 0] -= self.alpha  # do not penalize the intercept
        beta = np.linalg.solve(gram, design.T @ residual)

        fitted = design @ beta
        self.state = _FitState(
            substrate_feature_ids=list(self.substrate_feature_ids),
            family_vocabulary=list(self.family_vocabulary),
            prior_identity=prior_identity,
            mu=mu, sigma=sigma, beta=beta, intercept=float(beta[0]),
            residual_sd=float(np.std(residual - fitted, ddof=1)) if len(z) > 1 else 0.0,
            substrate_dim=len(self.substrate_feature_ids),
            family_dim=len(self.family_vocabulary),
        )
        return {"rows": len(labeled), "residual_sd": self.state.residual_sd}

    # --- inference ------------------------------------------------------------

    def _delta(self, rows: Sequence[SpecialistRow]) -> np.ndarray:
        if self.state is None:
            raise RuntimeError("head is not fitted")
        z = (self._design(rows) - self.state.mu) / self.state.sigma
        design = np.column_stack([np.ones(len(z)), z])
        return design @ self.state.beta

    def predict(self, rows: Sequence[SpecialistRow]) -> list[dict[str, float]]:
        if self.state is None:
            raise RuntimeError("head is not fitted")
        if not len(rows):
            return []
        delta = np.clip(self._delta(rows), -MAX_CORRECTION_LOG10, MAX_CORRECTION_LOG10)
        out = []
        for row, d in zip(rows, delta):
            corrected_sd = float(
                np.sqrt(row.prior_sd ** 2 + self.state.residual_sd ** 2)
                * self.state.calibration_scale
            )
            out.append({
                "prior_mean": float(row.prior_mean),
                "corrected_mean": float(row.prior_mean + d),
                "correction": float(d),
                "corrected_sd": corrected_sd,
            })
        return out

    # --- calibration ----------------------------------------------------------

    def calibrate(self, rows: Sequence[SpecialistRow],
                  target_coverage: float = 0.95) -> dict[str, float]:
        """Fit a validation quantile on the unscaled residuals.

        The finite-sample rank is defined for exchangeable calibration and test
        rows. Correlated campaigns need separate held-out coverage evidence.
        Repeating calibration on the same rows produces the same scale.
        """
        if self.state is None:
            raise RuntimeError("head is not fitted")
        labeled = [r for r in rows if r.label is not None]
        if not labeled:
            raise ValueError("calibration requires labeled rows")
        if not 0 < target_coverage < 1:
            raise ValueError("target coverage must be between zero and one")
        rank = math.ceil((len(labeled) + 1) * target_coverage)
        if rank > len(labeled):
            raise ValueError("too few calibration rows for a finite target interval")
        preds = self.predict(labeled)
        z = np.array([
            abs(p["corrected_mean"] - r.label)
            / math.hypot(r.prior_sd, self.state.residual_sd)
            for p, r in zip(preds, labeled)
        ])
        if not np.isfinite(z).all():
            raise ValueError("calibration scores must be finite")
        k = float(np.partition(z, rank - 1)[rank - 1]) / 2.0
        self.state.calibration_scale = max(float(k), 1e-3)
        covered = float(np.mean(z <= 2.0))
        return {
            "calibration_scale": self.state.calibration_scale,
            "pre_calibration_2sigma_coverage": covered,
            "validation_rows": len(labeled),
            "target_coverage": target_coverage,
        }

    # --- evaluation ------------------------------------------------------------

    def evaluate(self, rows: Sequence[SpecialistRow]) -> dict[str, float]:
        labeled = [r for r in rows if r.label is not None]
        if not labeled:
            raise ValueError("evaluation requires labeled rows")
        preds = self.predict(labeled)
        labels = np.array([r.label for r in labeled], dtype=float)
        if not np.isfinite(labels).all():
            raise ValueError("evaluation labels must be finite")
        prior = np.array([p["prior_mean"] for p in preds], dtype=float)
        corrected = np.array([p["corrected_mean"] for p in preds], dtype=float)
        sds = np.array([p["corrected_sd"] for p in preds], dtype=float)

        def rmse(a: np.ndarray) -> float:
            return float(np.sqrt(np.mean((a - labels) ** 2)))

        return {
            "rows": float(len(labeled)),
            "rmse_prior": rmse(prior),
            "rmse_corrected": rmse(corrected),
            "coverage_2sigma": float(np.mean(np.abs(corrected - labels) <= 2 * sds)),
            "median_interval_width_log10": float(np.median(4 * sds)),
        }

    def evaluate_campaigns(self, rows: Sequence[SpecialistRow]) -> dict:
        """Compare prior and head within campaigns, then weight campaigns equally."""
        from .evaluation import campaign_ranking_metrics

        groups: dict[str, list[SpecialistRow]] = {}
        for row in rows:
            if not row.campaign_id or row.label is None or not math.isfinite(row.label):
                raise ValueError("ranking evaluation requires campaign IDs and finite labels")
            groups.setdefault(row.campaign_id, []).append(row)
        if not groups or any(len(group) < 2 for group in groups.values()):
            raise ValueError("ranking evaluation needs at least two candidates per campaign")
        campaigns = {}
        for campaign, group in sorted(groups.items()):
            predictions = self.predict(group)
            labels = [float(row.label) for row in group]
            campaigns[campaign] = {
                method: campaign_ranking_metrics([p[key] for p in predictions], labels)
                for method, key in (("prior", "prior_mean"), ("specialist", "corrected_mean"))
            }
        macro = {}
        for method in ("prior", "specialist"):
            macro[method] = {}
            for metric in ("spearman", "pairwise_accuracy", "top_10pct_enrichment"):
                values = [result[method][metric] for result in campaigns.values()
                          if result[method][metric] is not None]
                macro[method][metric] = sum(values) / len(values) if values else None
        return {"campaigns": campaigns, "macro_average": macro}

    # --- persistence -----------------------------------------------------------

    def save(self, path: Path | str) -> None:
        if self.state is None:
            raise RuntimeError("head is not fitted")
        payload = {
            "contract_version": SPECIALIST_CONTRACT_VERSION,
            "substrate_feature_ids": self.state.substrate_feature_ids,
            "family_vocabulary": self.state.family_vocabulary,
            "prior_identity": self.state.prior_identity,
            "alpha": self.alpha,
            "sequence_context": self.sequence_context,
            "mu": self.state.mu.tolist(),
            "sigma": self.state.sigma.tolist(),
            "beta": self.state.beta.tolist(),
            "residual_sd": self.state.residual_sd,
            "calibration_scale": self.state.calibration_scale,
        }
        Path(path).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    @classmethod
    def load(cls, path: Path | str, prior_identity: str) -> "SpecialistHead":
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
        if payload.get("contract_version") not in (1, SPECIALIST_CONTRACT_VERSION):
            raise ValueError("specialist contract version mismatch")
        if payload.get("prior_identity") != prior_identity:
            raise ValueError("prior identity mismatch: refusing to load")
        head = cls(payload["substrate_feature_ids"], payload["family_vocabulary"],
                   alpha=payload.get("alpha", 1.0),
                   sequence_context=bool(payload.get("sequence_context", False)))
        state = _FitState(
            substrate_feature_ids=payload["substrate_feature_ids"],
            family_vocabulary=payload["family_vocabulary"],
            prior_identity=payload["prior_identity"],
            mu=np.array(payload["mu"], dtype=float),
            sigma=np.array(payload["sigma"], dtype=float),
            beta=np.array(payload["beta"], dtype=float),
            intercept=float(payload["beta"][0]),
            residual_sd=float(payload["residual_sd"]),
            substrate_dim=len(payload["substrate_feature_ids"]),
            family_dim=len(payload["family_vocabulary"]),
            calibration_scale=float(payload.get("calibration_scale", 1.0)),
        )
        head.state = state
        return head
