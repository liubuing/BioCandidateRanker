"""Deterministic, fail-closed research panels for Temporal and 10-HDA.

Temporal is metadata-only: the route-3 back-calculation is an aggregate planning
estimate and is never converted into fabricated candidate rows or model calls.
10-HDA consumes the source-bound HDA matrix, domain pairs and frozen reliability
artifacts.  OOD is an information need, never a biochemical negative label.
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import re
from collections import Counter
from pathlib import Path
from statistics import NormalDist
from typing import Any, Iterable, Mapping, Sequence

from biocandidate import closed_loop, pathway_reliability, reaction_reliability
from biocandidate.public_research import active_learning, hda

PANEL_ORDER = ("Temporal", "10HDA")
DOMAIN_PAIRS = "artifacts/10hda-small-model/domain/domain_pairs.csv"
ROUTE3 = (
    "artifacts/external/public-database-pilot-20261118/"
    "route3-execution-package-20261202/route3-yield-backcalc.json"
)
RELIABILITY_DIR = "artifacts/reaction-reliability"
SCORED_CANDIDATES = f"{RELIABILITY_DIR}/models/candidate_extension_scored.csv"
PATHWAY_CSV = f"{RELIABILITY_DIR}/pathways/10h2da_pathway_reliability.csv"
PATHWAY_JSON = f"{RELIABILITY_DIR}/pathways/10h2da_pathway_reliability.json"
CLOSED_LOOP_DEMO = f"{RELIABILITY_DIR}/closed-loop/closed_loop_demo.json"
CODE_FILES = (
    "src/biocandidate/public_research/panel.py",
    "src/biocandidate/public_research/hda.py",
    "src/biocandidate/public_research/active_learning.py",
    "src/biocandidate/reaction_reliability.py",
    "src/biocandidate/reaction_reliability_model.py",
    "src/biocandidate/pathway_reliability.py",
    "src/biocandidate/closed_loop.py",
)
ADMISSIBLE_PLANNING_EVIDENCE = {
    "E2_primary_exact_pair_not_admitted",
    "E3_condition_matched_admitted_kinetics",
}
COVERAGE_DIMENSIONS = ("families", "substrates", "chemical_forms", "chain_lengths")
CLAIM_BOUNDARY = (
    "Research-panel decision support only. No formal label, admitted kinetic row, "
    "biochemical truth label, pathway validation, titer or yield claim is created. "
    "OOD/abstention is an information need only; synthetic closed-loop measurements "
    "are excluded from evidence."
)

DEFAULT_CONSTRAINTS: dict[str, dict[str, Any]] = {
    "Temporal": {
        "family_cap": 20,
        "top5_max_share": 0.35,
        "min_families": 30,
        "min_substrates": 0,
        "min_chemical_forms": 0,
        "min_chain_lengths": 0,
        "max_constructs_per_campaign": 15,
        "max_panel_size": 200,
        "max_shared_cost_usd": None,
        "max_single_condition_cost_usd": None,
        "max_total_cost_usd": None,
        "locked_lanes": [],
        "alternate_limit": 20,
        "exact_search_limit": 18,
        "exact_combination_limit": 200000,
    },
    "10HDA": {
        "family_cap": 20,
        "top5_max_share": 0.35,
        "min_families": 6,
        "min_substrates": 4,
        "min_chemical_forms": 4,
        "min_chain_lengths": 4,
        "max_constructs_per_campaign": 15,
        "max_panel_size": 200,
        "max_shared_cost_usd": None,
        "max_single_condition_cost_usd": None,
        "max_total_cost_usd": None,
        "locked_lanes": [],
        "alternate_limit": 20,
        "exact_search_limit": 18,
        "exact_combination_limit": 200000,
    },
}


class PanelBlocked(RuntimeError):
    """A source-integrity failure that must produce a blocked, auditable plan."""

    def __init__(self, code: str, detail: str, *, details: Any = None):
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail
        self.details = details


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _finite_number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _bool(value: Any) -> bool | None:
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"true", "1", "yes"}:
        return True
    if text in {"false", "0", "no"}:
        return False
    return None


def _clean_text(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _normalise_rel(path: str | Path) -> str:
    return Path(str(path).replace("\\", "/")).as_posix()


def _bind_file(repo_root: Path, rel: str, role: str) -> dict[str, Any] | None:
    path = repo_root / rel
    if not path.is_file():
        return None
    return {
        "path": _normalise_rel(rel),
        "role": role,
        "sha256": _sha256(path),
        "size_bytes": path.stat().st_size,
    }


def _required_sources() -> list[tuple[str, str]]:
    specs = [
        (hda.TASK1, "hda_task1"),
        (hda.TASK2, "hda_task2"),
        (f"{hda.DOMAIN_DIR}/manifest.json", "domain_manifest"),
        (f"{hda.DOMAIN_DIR}/roster.csv", "domain_roster"),
        (DOMAIN_PAIRS, "domain_pairs"),
        (f"{hda.SYNBIO_DIR}/summary.json", "synbiofoodb_summary"),
        (f"{hda.SYNBIO_DIR}/c10_candidate_enzymes.csv", "synbiofoodb_enzymes"),
        (f"{hda.SYNBIO_DIR}/c10_compounds.csv", "synbiofoodb_compounds"),
        (f"{hda.SYNBIO_DIR}/c10_literature_leads.csv", "synbiofoodb_literature"),
        (ROUTE3, "temporal_route3_planning_estimate"),
        (f"{RELIABILITY_DIR}/manifest.json", "reliability_manifest"),
        (f"{RELIABILITY_DIR}/benchmark.csv", "formal_reaction_benchmark"),
        (f"{RELIABILITY_DIR}/models/manifest.json", "reliability_models_manifest"),
        (SCORED_CANDIDATES, "frozen_reaction_reliability_scores"),
        (f"{RELIABILITY_DIR}/pathways/manifest.json", "pathway_manifest"),
        (PATHWAY_CSV, "frozen_pathway_reliability"),
        (PATHWAY_JSON, "frozen_pathway_reliability_detail"),
        (f"{RELIABILITY_DIR}/closed-loop/manifest.json", "closed_loop_manifest"),
        (CLOSED_LOOP_DEMO, "synthetic_closed_loop_demo_excluded_from_evidence"),
    ]
    specs.extend((f"{hda.EVIDENCE_DIR}/{name}", "public_evidence_review")
                 for name in hda.REVIEW_FILES)
    specs.extend((rel, "executable_source") for rel in CODE_FILES)
    return specs


def _merge_bindings(bindings: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    merged: dict[str, dict[str, Any]] = {}
    for binding in bindings:
        path = binding["path"]
        if path not in merged:
            merged[path] = {**binding, "roles": [binding["role"]]}
        else:
            previous = merged[path]
            if previous["sha256"] != binding["sha256"]:
                raise PanelBlocked("source_hash_conflict", f"conflicting hashes for {path}")
            if binding["role"] not in previous["roles"]:
                previous["roles"].append(binding["role"])
    output = []
    for path in sorted(merged):
        item = merged[path]
        roles = item.pop("roles")
        item["roles"] = sorted(roles)
        output.append(item)
    return output


def _declared_hash(manifest: Mapping[str, Any], rel: str) -> str | None:
    containers = [manifest.get("outputs", {}), manifest.get("models", {})]
    for container in containers:
        if not isinstance(container, Mapping):
            continue
        for key, value in container.items():
            if not isinstance(value, Mapping):
                continue
            declared_path = _normalise_rel(str(value.get("path", "")))
            declared_key = _normalise_rel(str(key))
            if (declared_path.endswith(_normalise_rel(rel))
                    or declared_key.endswith(_normalise_rel(rel))
                    or Path(declared_key).name == Path(_normalise_rel(rel)).name):
                return _clean_text(value.get("sha256"))
    return None


def _verify_manifest_hashes(repo_root: Path, bindings: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_path = {item["path"]: item for item in bindings}
    checks = []
    manifest_paths = (
        f"{RELIABILITY_DIR}/manifest.json",
        f"{RELIABILITY_DIR}/models/manifest.json",
        f"{RELIABILITY_DIR}/pathways/manifest.json",
        f"{RELIABILITY_DIR}/closed-loop/manifest.json",
    )
    consumed = (
        f"{RELIABILITY_DIR}/benchmark.csv",
        SCORED_CANDIDATES,
        PATHWAY_CSV,
        PATHWAY_JSON,
        CLOSED_LOOP_DEMO,
    )
    for manifest_rel in manifest_paths:
        manifest = _read_json(repo_root / manifest_rel)
        for rel in consumed:
            declared = _declared_hash(manifest, rel)
            if declared is None:
                continue
            actual = by_path[rel]["sha256"]
            checks.append({
                "manifest": manifest_rel,
                "path": rel,
                "declared_sha256": declared,
                "actual_sha256": actual,
                "matches": declared == actual,
            })
            if declared != actual:
                raise PanelBlocked(
                    "source_integrity_mismatch",
                    f"{rel} does not match {manifest_rel}",
                    details=checks[-1],
                )
    return checks


def _chemical_form(name: str, provided: Any = None) -> str:
    lowered_name = name.lower()
    lowered = str(provided or "").strip().lower()
    if "coa" in lowered_name or lowered in {"coa_thioester", "coa thioester"}:
        return "coa_thioester"
    if "thioester" in lowered:
        return "thioester"
    if ("hydroxy" in lowered_name or "hydroxy" in lowered) and "acid" in lowered_name:
        return "hydroxy_acid"
    if "oxo" in lowered_name and ("alde" in lowered_name or "acid" in lowered_name):
        return "oxo_acid_or_aldehyde"
    if "acid_aldehyde" in lowered:
        return "oxo_acid_or_aldehyde"
    if "alde" in lowered_name or "alde" in lowered:
        return "aldehyde"
    if "alcohol" in lowered or "hydroxy" in lowered_name:
        return "alcohol"
    if "acid" in lowered_name or lowered in {"acid", "fatty_acid"}:
        return "fatty_acid"
    return lowered or "unresolved"


def _chain_length(pair: Mapping[str, str], name: str, fallback: Any = None) -> int | None:
    for key in ("chain_carbons", "feat_carbon_chain_length"):
        number = _finite_number(pair.get(key))
        if number is not None and number > 0:
            return int(number)
    number = _finite_number(fallback)
    if number is not None and number > 0:
        return int(number)
    prefixes = {
        "tetradec": 14, "pentadec": 15, "hexadec": 16, "heptadec": 17,
        "octadec": 18, "tridec": 13, "hept": 7, "hex": 6, "non": 9,
        "dec": 10, "oct": 8, "pent": 5, "but": 4,
    }
    match = re.search(r"\b(" + "|".join(prefixes) + r")", name.lower())
    return prefixes[match.group(1)] if match else None


def _pathway_id(route: str | None) -> str | None:
    if route == "route_A_free_acid":
        return "route_A_free_acid"
    if route == "route_B_coa_thioester":
        return "route_B_coa_bound"
    return None


def _base_candidate(candidate_id: str, panel: str, source: str, locator: str) -> dict[str, Any]:
    return {
        "candidate_id": candidate_id,
        "panel": panel,
        "source": source,
        "source_locator": locator,
        "source_refs": [source],
        "family": None,
        "substrate_id": None,
        "substrate_name": None,
        "chemical_form": None,
        "chain_carbons": None,
        "construct_id": None,
        "actual_assayed_chain": None,
        "actual_assayed_chain_source": None,
        "sequence_role": "unknown",
        "evidence_grade": None,
        "protocol_qualified": None,
        "protocol_id": None,
        "protocol_sha256": None,
        "conditions": {},
        "cost_model": "unknown",
        "cost_currency": None,
        "shared_cost_usd": None,
        "single_condition_cost_usd": None,
        "materials_known": None,
        "materials_available": None,
        "materials": [],
        "locked_lane": False,
        "lane": None,
        "formal_benchmark": False,
        "model_reaction_id": None,
        "prior_log10_kcat_mean": None,
        "prior_log10_kcat_sd": None,
        "features": [],
        "reliability_probability": None,
        "ood_distance": None,
        "ood_threshold": None,
        "ood": None,
        "pathway_unresolved_due_to_ood": None,
    }


def _candidate_from_hda(
    row: Mapping[str, Any],
    pair: Mapping[str, str] | None,
    scored: Mapping[str, Mapping[str, str]],
    pathways: Mapping[str, Mapping[str, str]],
    benchmark_ids: set[str],
) -> dict[str, Any]:
    candidate = _base_candidate(str(row["row_id"]), "10HDA", str(row["evidence_source"]),
                                str(row.get("source_locator", "")))
    domain = row.get("domain") or {}
    families = domain.get("families") or []
    candidate.update({
        "family": (pair or {}).get("family") or (families[0] if families else "unassigned"),
        "substrate_id": (pair or {}).get("substrate_id") or str(row["row_id"]),
        "substrate_name": row.get("substrate_name"),
        "chemical_form": _chemical_form(str(row.get("substrate_name", "")),
                                         (pair or {}).get("chemical_form") or row.get("substrate_form")),
        "chain_carbons": _chain_length(pair or {}, str(row.get("substrate_name", "")), row.get("n_carbon")),
        "sequence_role": row.get("sequence_role"),
        "actual_assayed_chain": row.get("actual_assayed_chain"),
        "actual_assayed_chain_source": row.get("actual_assayed_chain_source"),
        "evidence_grade": row.get("evidence_grade"),
        "model_reaction_id": row.get("model_reaction_id"),
        "prior_log10_kcat_mean": _finite_number((pair or {}).get("prior_mean")),
        "prior_log10_kcat_sd": _finite_number((pair or {}).get("prior_sd")),
        "features": [_finite_number(value) for key, value in (pair or {}).items()
                     if key.startswith("feat_") and _finite_number(value) is not None],
        "pathway_unresolved_due_to_ood": None,
    })
    if pair:
        candidate["source_refs"].append(DOMAIN_PAIRS)
    reaction_id = candidate["model_reaction_id"]
    candidate["formal_benchmark"] = bool(reaction_id and reaction_id in benchmark_ids)
    if reaction_id in scored:
        score = scored[reaction_id]
        candidate.update({
            "reliability_probability": _finite_number(score.get("reliability_probability")),
            "ood_distance": _finite_number(score.get("ood_distance")),
            "ood_threshold": _finite_number(score.get("ood_threshold")),
            "ood": _bool(score.get("abstain_ood")),
        })
        candidate["source_refs"].append(SCORED_CANDIDATES)
    pathway_id = _pathway_id(row.get("route"))
    if pathway_id in pathways:
        candidate["pathway_unresolved_due_to_ood"] = _bool(
            pathways[pathway_id].get("unresolved_due_to_ood")
        )
        candidate["source_refs"].append(PATHWAY_CSV)
    if candidate["actual_assayed_chain"]:
        chain = str(candidate["actual_assayed_chain"]).upper()
        candidate["construct_id"] = "chain_sha256:" + hashlib.sha256(chain.encode("ascii")).hexdigest()
    return candidate


def _candidate_from_pair(pair: Mapping[str, str], source_sha256: str) -> dict[str, Any]:
    candidate = _base_candidate(pair["pair_id"], "10HDA", DOMAIN_PAIRS,
                                f"row:{pair.get('_row_number', '')}")
    name = pair.get("substrate_name", "")
    candidate.update({
        "family": pair.get("family") or "unassigned",
        "substrate_id": pair.get("substrate_id") or pair["pair_id"],
        "substrate_name": name,
        "chemical_form": _chemical_form(name, pair.get("chemical_form")),
        "chain_carbons": _chain_length(pair, name),
        "sequence_role": "database_or_representative_sequence_not_assayed_chain",
        "evidence_grade": "E1_sequence_reaction_hypothesis",
        "prior_log10_kcat_mean": _finite_number(pair.get("prior_mean")),
        "prior_log10_kcat_sd": _finite_number(pair.get("prior_sd")),
        "features": [_finite_number(value) for key, value in pair.items()
                     if key.startswith("feat_") and _finite_number(value) is not None],
        "source_sha256": source_sha256,
    })
    return candidate


def _temporal_baseline(route3: Mapping[str, Any]) -> dict[str, Any]:
    facts = route3.get("frozen_facts") or {}
    assumptions = route3.get("assumptions") or {}
    known_families = sorted(set((route3.get("lift_need_records_by_family") or {}).keys())
                            | set(assumptions.get("backup_small_families_if_lift_targets_fail", [])))
    top5_match = re.search(r"Current\s+top5\s*=\s*(\d+)", str(assumptions.get("top5_headroom", "")))
    return {
        "records": facts.get("current_records"),
        "target_records": facts.get("v1_target"),
        "family_count": None,
        "families": [],
        "target_families": known_families,
        "substrates": [],
        "chemical_forms": [],
        "chain_lengths": [],
        "top5_records": int(top5_match.group(1)) if top5_match else None,
        "source_status": route3.get("status"),
        "no_predictions": route3.get("no_predictions"),
        "protocol_sha256_asserted_by_source": facts.get("v1_protocol_sha256_asserted_unchanged"),
        "publication_precondition": assumptions.get("publication_vehicle_precondition"),
        "claim": "Aggregate planning metadata only; known families are targets, not admitted records.",
    }


def _hda_baseline(pairs: Sequence[Mapping[str, str]]) -> dict[str, Any]:
    return {
        "records": len(pairs),
        "families": sorted({row.get("family") for row in pairs if row.get("family")}),
        "substrates": sorted({row.get("substrate_id") or row.get("substrate_name")
                              for row in pairs if row.get("substrate_id") or row.get("substrate_name")}),
        "chemical_forms": sorted({_chemical_form(row.get("substrate_name", ""), row.get("chemical_form"))
                                  for row in pairs}),
        "chain_lengths": sorted({length for row in pairs
                                 if (length := _chain_length(row, row.get("substrate_name", ""))) is not None}),
        "claim": "Available domain-pair metadata coverage; not assayed or admitted coverage.",
    }


def _load_sources(repo_root: Path) -> dict[str, Any]:
    root = Path(repo_root).resolve()
    bindings: list[dict[str, Any]] = []
    missing = []
    for rel, role in _required_sources():
        binding = _bind_file(root, rel, role)
        if binding is None:
            missing.append({"path": _normalise_rel(rel), "role": role})
        else:
            bindings.append(binding)
    if missing:
        return {
            "repo_root": root,
            "bindings": _merge_bindings(bindings),
            "missing_sources": missing,
            "manifest_checks": [],
            "benchmark_ids": set(),
            "hda_candidates": [],
            "temporal_baseline": _temporal_baseline({}),
            "hda_baseline": _hda_baseline([]),
            "route3": {},
            "synthetic_closed_loop": None,
        }

    matrix = hda.build_matrix(root)
    bindings.extend(matrix["sources"])
    pairs = _read_csv(root / DOMAIN_PAIRS)
    for index, pair in enumerate(pairs, 2):
        pair["_row_number"] = str(index)
    route3 = _read_json(root / ROUTE3)
    reliability_manifest = _read_json(root / f"{RELIABILITY_DIR}/manifest.json")
    pathway_manifest = _read_json(root / f"{RELIABILITY_DIR}/pathways/manifest.json")
    closed_manifest = _read_json(root / f"{RELIABILITY_DIR}/closed-loop/manifest.json")
    closed_demo = _read_json(root / CLOSED_LOOP_DEMO)
    scored_rows = _read_csv(root / SCORED_CANDIDATES)
    pathway_rows = _read_csv(root / PATHWAY_CSV)
    if not set(reaction_reliability.BLIND_FEATURES).issubset(scored_rows[0] if scored_rows else {}):
        raise PanelBlocked("feature_contract_mismatch", "scored reliability rows lack blind features")

    benchmark_ids: set[str] = set()
    with (root / f"{RELIABILITY_DIR}/benchmark.csv").open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            reaction_id = _clean_text(row.get("reaction_id"))
            if reaction_id:
                benchmark_ids.add(reaction_id)

    merged = _merge_bindings(bindings)
    checks = _verify_manifest_hashes(root, merged)
    binding_by_path = {item["path"]: item for item in merged}
    pair_sha = binding_by_path[DOMAIN_PAIRS]["sha256"]
    pair_by_candidate = {
        row["pair_id"].removeprefix("A_"): row for row in pairs if row["block"] == "A_curated"
    }
    scored = {row["reaction_id"]: row for row in scored_rows}
    pathways = {row["pathway_id"]: row for row in pathway_rows}
    candidates = [
        _candidate_from_hda(row, pair_by_candidate.get(row["row_id"]), scored, pathways, benchmark_ids)
        for row in matrix["candidates"]
    ]
    candidates.extend(_candidate_from_pair(row, pair_sha) for row in pairs if row["block"] != "A_curated")
    for candidate in candidates:
        candidate["source_sha256"] = [
            binding_by_path[ref]["sha256"] for ref in candidate["source_refs"] if ref in binding_by_path
        ]
    candidates.sort(key=lambda item: item["candidate_id"])
    return {
        "repo_root": root,
        "bindings": merged,
        "missing_sources": [],
        "manifest_checks": checks,
        "benchmark_ids": benchmark_ids,
        "hda_candidates": candidates,
        "temporal_baseline": _temporal_baseline(route3),
        "hda_baseline": _hda_baseline(pairs),
        "route3": route3,
        "synthetic_closed_loop": {
            "manifest_synthetic": closed_manifest.get("synthetic"),
            "demo_synthetic": closed_demo.get("synthetic"),
            "measurements_used_as_evidence": False,
            "manifest_claim_boundary": closed_manifest.get("claim_boundary"),
        },
        "reliability_claim_boundary": reliability_manifest.get("claim_boundary"),
        "pathway_claim_boundary": pathway_manifest.get("claim_boundary"),
        "pathway_average_residue_mass_da": pathway_reliability.AVERAGE_RESIDUE_MASS_DA,
    }


def _merge_constraints(panel: str, overrides: Mapping[str, Any] | None = None) -> dict[str, Any]:
    if panel not in DEFAULT_CONSTRAINTS:
        raise ValueError(f"unknown panel: {panel}")
    constraints = dict(DEFAULT_CONSTRAINTS[panel])
    if overrides:
        unknown = set(overrides) - set(constraints)
        if unknown:
            raise ValueError(f"unknown constraints for {panel}: {sorted(unknown)}")
        constraints.update(overrides)
    for key in ("family_cap", "min_families", "min_substrates", "min_chemical_forms",
                "min_chain_lengths", "max_constructs_per_campaign", "max_panel_size",
                "alternate_limit", "exact_search_limit", "exact_combination_limit"):
        value = constraints[key]
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError(f"{key} must be a non-negative integer")
    for key in ("family_cap", "max_constructs_per_campaign", "max_panel_size", "alternate_limit"):
        if constraints[key] < 1:
            raise ValueError(f"{key} must be positive")
    share = constraints["top5_max_share"]
    if isinstance(share, bool) or not isinstance(share, (int, float)) or not 0 < share <= 1:
        raise ValueError("top5_max_share must be in (0, 1]")
    for key in ("max_shared_cost_usd", "max_single_condition_cost_usd", "max_total_cost_usd"):
        value = constraints[key]
        if value is not None and (not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0):
            raise ValueError(f"{key} must be null or a finite non-negative number")
    lanes = constraints["locked_lanes"]
    if not isinstance(lanes, list) or not all(isinstance(lane, str) for lane in lanes):
        raise ValueError("locked_lanes must be a list of strings")
    constraints["top5_max_share"] = float(share)
    return constraints


def _valid_chain(candidate: Mapping[str, Any]) -> bool:
    chain = _clean_text(candidate.get("actual_assayed_chain"))
    source = _clean_text(candidate.get("actual_assayed_chain_source"))
    role = str(candidate.get("sequence_role", "")).lower()
    if not chain or not source:
        return False
    if "not_assayed" in role or "representative" in role or "database" in role:
        return False
    return bool(closed_loop.AMINO_ACIDS.fullmatch(chain.upper()))


def _protocol_qualified(candidate: Mapping[str, Any]) -> bool:
    if _bool(candidate.get("protocol_qualified")) is not True:
        return False
    protocol_id = _clean_text(candidate.get("protocol_id"))
    protocol_sha = _clean_text(candidate.get("protocol_sha256"))
    if not protocol_id or not protocol_sha or not re.fullmatch(r"[0-9a-fA-F]{64}", protocol_sha):
        return False
    conditions = candidate.get("conditions") or {}
    required = {"ph", "temperature_C", "buffer", "enzyme_concentration"}
    return isinstance(conditions, Mapping) and all(conditions.get(key) not in (None, "") for key in required)


def _cost_known(candidate: Mapping[str, Any]) -> bool:
    model = candidate.get("cost_model")
    if model not in {"shared", "single_condition", "both"}:
        return False
    if str(candidate.get("cost_currency", "")).upper() != "USD":
        return False
    shared = _finite_number(candidate.get("shared_cost_usd"))
    single = _finite_number(candidate.get("single_condition_cost_usd"))
    if model in {"shared", "both"} and (shared is None or shared < 0):
        return False
    if model in {"single_condition", "both"} and (single is None or single < 0):
        return False
    return True


def hard_filter_reasons(
    candidate: Mapping[str, Any],
    *,
    benchmark_ids: set[str] | None = None,
    locked_lanes: Sequence[str] = (),
) -> list[str]:
    """Return every failed hard gate; OOD is deliberately not a gate."""
    reasons = []
    if _bool(candidate.get("locked_lane")) is True or candidate.get("lane") in locked_lanes:
        reasons.append("locked_lane")
    reaction_id = _clean_text(candidate.get("model_reaction_id"))
    if _bool(candidate.get("formal_benchmark")) is True or (
        reaction_id and benchmark_ids and reaction_id in benchmark_ids
    ):
        reasons.append("formal_benchmark_candidate")
    if candidate.get("evidence_grade") not in ADMISSIBLE_PLANNING_EVIDENCE:
        reasons.append("insufficient_evidence")
    if not _valid_chain(candidate):
        reasons.append("actual_chain_missing")
    if not _protocol_qualified(candidate):
        reasons.append("protocol_unqualified")
    if not _cost_known(candidate):
        reasons.append("cost_unknown")
    if _bool(candidate.get("materials_known")) is not True:
        reasons.append("materials_unknown")
    elif _bool(candidate.get("materials_available")) is not True:
        reasons.append("materials_unavailable")
    elif not candidate.get("materials"):
        reasons.append("materials_unknown")
    return reasons


def _coverage_values(candidates: Iterable[Mapping[str, Any]]) -> dict[str, set[Any]]:
    values: dict[str, set[Any]] = {dimension: set() for dimension in COVERAGE_DIMENSIONS}
    for candidate in candidates:
        values["families"].add(candidate.get("family"))
        values["substrates"].add(candidate.get("substrate_id") or candidate.get("substrate_name"))
        values["chemical_forms"].add(candidate.get("chemical_form"))
        values["chain_lengths"].add(candidate.get("chain_carbons"))
    return {key: {value for value in items if value not in (None, "")} for key, items in values.items()}


def _coverage_summary(values: Mapping[str, set[Any]]) -> dict[str, Any]:
    return {
        "families": {"count": len(values["families"]), "values": sorted(values["families"])},
        "substrates": {"count": len(values["substrates"]), "values": sorted(values["substrates"])},
        "chemical_forms": {"count": len(values["chemical_forms"]), "values": sorted(values["chemical_forms"])},
        "chain_lengths": {"count": len(values["chain_lengths"]), "values": sorted(values["chain_lengths"])},
    }


def _cost_totals(selected: Sequence[Mapping[str, Any]]) -> dict[str, float]:
    # A shared construct cost is charged once per construct, not once per condition.
    shared_by_construct: dict[Any, float] = {}
    for candidate in sorted(selected, key=lambda item: item["candidate_id"]):
        construct_id = candidate.get("construct_id")
        shared = _finite_number(candidate.get("shared_cost_usd"))
        if shared is not None and construct_id not in shared_by_construct:
            shared_by_construct[construct_id] = shared
    shared = sum(shared_by_construct.values())
    single = sum(float(candidate.get("single_condition_cost_usd") or 0.0) for candidate in selected)
    constructs = len({candidate.get("construct_id") for candidate in selected})
    return {
        "shared_cost_usd": shared,
        "single_condition_cost_usd": single,
        "total_cost_usd": shared + single,
        "constructs": constructs,
    }


def _family_counts(selected: Sequence[Mapping[str, Any]]) -> Counter:
    return Counter(candidate.get("family") for candidate in selected)


def _constraint_gaps(
    selected: Sequence[Mapping[str, Any]],
    constraints: Mapping[str, Any],
) -> list[dict[str, Any]]:
    gaps = []
    coverage = _coverage_values(selected)
    for dimension, key in (
        ("families", "min_families"),
        ("substrates", "min_substrates"),
        ("chemical_forms", "min_chemical_forms"),
        ("chain_lengths", "min_chain_lengths"),
    ):
        if len(coverage[dimension]) < constraints[key]:
            gaps.append({"constraint": key, "required": constraints[key],
                         "observed": len(coverage[dimension])})
    counts = _family_counts(selected)
    for family, count in sorted(counts.items(), key=lambda item: str(item[0])):
        if count > constraints["family_cap"]:
            gaps.append({"constraint": "family_cap", "family": family,
                         "required": constraints["family_cap"], "observed": count})
    if selected:
        top5 = sum(count for _, count in counts.most_common(5))
        share = top5 / len(selected)
        if share > constraints["top5_max_share"] + 1e-12:
            gaps.append({"constraint": "top5_max_share", "required": constraints["top5_max_share"],
                         "observed": share, "top5_records": top5, "records": len(selected)})
    totals = _cost_totals(selected)
    if totals["constructs"] > constraints["max_constructs_per_campaign"]:
        gaps.append({"constraint": "max_constructs_per_campaign",
                     "required": constraints["max_constructs_per_campaign"],
                     "observed": totals["constructs"]})
    for key, observed in (
        ("max_shared_cost_usd", totals["shared_cost_usd"]),
        ("max_single_condition_cost_usd", totals["single_condition_cost_usd"]),
        ("max_total_cost_usd", totals["total_cost_usd"]),
    ):
        if constraints[key] is not None and observed > constraints[key] + 1e-9:
            gaps.append({"constraint": key, "required": constraints[key], "observed": observed})
    if len(selected) > constraints["max_panel_size"]:
        gaps.append({"constraint": "max_panel_size", "required": constraints["max_panel_size"],
                     "observed": len(selected)})
    return gaps


def _normal_cdf(value: float) -> float:
    return NormalDist().cdf(value)


def _score_candidates(
    candidates: Sequence[Mapping[str, Any]],
    baseline: Mapping[str, set[Any]],
    panel: str,
) -> dict[str, dict[str, Any]]:
    means = [candidate.get("prior_log10_kcat_mean") for candidate in candidates]
    deviations = [candidate.get("prior_log10_kcat_sd") for candidate in candidates]
    valid_means = [float(value) for value in means if value is not None]
    valid_sds = [float(value) for value in deviations if value is not None and value > 0]
    best = max(valid_means) if valid_means else None
    max_sd = max(valid_sds) if valid_sds else None
    raw = {}
    for candidate in candidates:
        mean = candidate.get("prior_log10_kcat_mean")
        sd = candidate.get("prior_log10_kcat_sd")
        ood = _bool(candidate.get("ood"))
        information_need = 1.0 if ood is True else (0.25 if ood is None else 0.0)
        coverage_gain = 0
        for dimension in COVERAGE_DIMENSIONS:
            value = candidate.get({"families": "family", "substrates": "substrate_id",
                                   "chemical_forms": "chemical_form", "chain_lengths": "chain_carbons"}[dimension])
            if value not in baseline[dimension]:
                coverage_gain += 2 if dimension == "families" else 1
        uncertainty = None
        improvement = None
        if panel == "10HDA" and mean is not None and sd is not None and sd > 0 and best is not None:
            mean = float(mean)
            sd = float(sd)
            delta = mean - best
            z = delta / sd
            improvement = delta * _normal_cdf(z) + sd * math.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)
            uncertainty = min(1.0, sd / max_sd) if max_sd else 0.0
        raw[candidate["candidate_id"]] = {
            "coverage_gain": float(coverage_gain),
            "diversity": 1.0,
            "uncertainty": uncertainty,
            "expected_improvement": improvement,
            "ood_information_need": information_need,
            "model_called": panel == "10HDA" and improvement is not None,
            "model_semantics": "frozen_prior_uncertainty_and_reliability_metadata_not_truth",
        }
    max_gain = max((item["coverage_gain"] for item in raw.values()), default=1.0) or 1.0
    max_ei = max((item["expected_improvement"] or 0.0 for item in raw.values()), default=0.0)
    for item in raw.values():
        gain = item["coverage_gain"] / max_gain
        diversity = item["diversity"]
        uncertainty = item["uncertainty"] or 0.0
        improvement = (item["expected_improvement"] or 0.0) / max_ei if max_ei else 0.0
        if panel == "Temporal":
            item["acquisition_score"] = 0.7 * gain + 0.3 * diversity
            item["uncertainty"] = None
            item["expected_improvement"] = None
            item["model_called"] = False
            item["model_semantics"] = "metadata_only_no_model_calls"
        else:
            item["acquisition_score"] = (
                0.45 * gain + 0.25 * diversity + 0.15 * uncertainty + 0.10 * improvement
                + 0.05 * item["ood_information_need"]
            )
    return raw


def _diversity(candidate: Mapping[str, Any], selected: Sequence[Mapping[str, Any]]) -> float:
    if not selected:
        return 1.0
    tags = {str(candidate.get(key)) for key in ("family", "substrate_id", "chemical_form", "chain_carbons")}
    similarities = []
    for other in selected:
        other_tags = {str(other.get(key)) for key in ("family", "substrate_id", "chemical_form", "chain_carbons")}
        union = tags | other_tags
        similarities.append(len(tags & other_tags) / len(union) if union else 0.0)
    return 1.0 - max(similarities)


def _partial_allowed(candidate: Mapping[str, Any], selected: Sequence[Mapping[str, Any]],
                     constraints: Mapping[str, Any]) -> bool:
    counts = _family_counts(selected)
    if counts[candidate.get("family")] >= constraints["family_cap"]:
        return False
    if len(selected) >= constraints["max_panel_size"]:
        return False
    construct_id = candidate.get("construct_id")
    if construct_id not in {item.get("construct_id") for item in selected}:
        if len({item.get("construct_id") for item in selected}) >= constraints["max_constructs_per_campaign"]:
            return False
    trial = list(selected) + [candidate]
    totals = _cost_totals(trial)
    for key, observed in (
        ("max_shared_cost_usd", totals["shared_cost_usd"]),
        ("max_single_condition_cost_usd", totals["single_condition_cost_usd"]),
        ("max_total_cost_usd", totals["total_cost_usd"]),
    ):
        if constraints[key] is not None and observed > constraints[key] + 1e-9:
            return False
    return True


def _greedy_select(
    candidates: Sequence[Mapping[str, Any]],
    constraints: Mapping[str, Any],
    scores: Mapping[str, Mapping[str, Any]],
) -> list[dict[str, Any]]:
    remaining = sorted(candidates, key=lambda item: (-scores[item["candidate_id"]]["acquisition_score"],
                                                     item["candidate_id"]))
    selected: list[dict[str, Any]] = []
    while remaining and len(selected) < constraints["max_panel_size"]:
        allowed = [candidate for candidate in remaining if _partial_allowed(candidate, selected, constraints)]
        if not allowed:
            break
        def dynamic_key(candidate: Mapping[str, Any]) -> tuple[float, str]:
            base = scores[candidate["candidate_id"]]
            diversity = _diversity(candidate, selected)
            score = base["acquisition_score"] + 0.20 * diversity
            return (-score, candidate["candidate_id"])
        chosen = min(allowed, key=dynamic_key)
        selected.append(chosen)
        remaining.remove(chosen)
        if not _constraint_gaps(selected, constraints):
            break
    changed = True
    while changed and selected:
        changed = False
        for candidate in sorted(list(selected), key=lambda item: item["candidate_id"]):
            trial = [item for item in selected if item["candidate_id"] != candidate["candidate_id"]]
            if trial and not _constraint_gaps(trial, constraints):
                selected = trial
                changed = True
                break
    return selected


def _set_objective(selected: Sequence[Mapping[str, Any]], scores: Mapping[str, Mapping[str, Any]]) -> float:
    base = sum(scores[item["candidate_id"]]["acquisition_score"] for item in selected)
    diversity = sum(_diversity(item, list(selected[:index])) for index, item in enumerate(selected))
    return base + diversity / max(1, len(selected))


def _exact_minimum(
    candidates: Sequence[Mapping[str, Any]],
    constraints: Mapping[str, Any],
    scores: Mapping[str, Mapping[str, Any]],
) -> tuple[list[dict[str, Any]] | None, dict[str, Any]]:
    ordered = sorted(candidates, key=lambda item: item["candidate_id"])
    limit = min(len(ordered), constraints["max_panel_size"], constraints["exact_search_limit"])
    combinations = sum(math.comb(len(ordered), size) for size in range(1, limit + 1))
    certificate = {
        "attempted": True,
        "exhaustive": combinations <= constraints["exact_combination_limit"],
        "candidate_count": len(ordered),
        "maximum_subset_size_searched": limit,
        "combination_count": combinations,
    }
    if combinations > constraints["exact_combination_limit"]:
        certificate["attempted"] = False
        certificate["reason"] = "combination_limit_exceeded"
        return None, certificate
    for size in range(1, limit + 1):
        feasible = [subset for subset in itertools.combinations(ordered, size)
                    if not _constraint_gaps(subset, constraints)]
        if feasible:
            best = max(feasible, key=lambda subset: (_set_objective(subset, scores),
                                                     tuple(item["candidate_id"] for item in subset)))
            certificate["minimum_size"] = len(best)
            certificate["selected_ids"] = [item["candidate_id"] for item in best]
            return list(best), certificate
    certificate["minimum_size"] = None
    certificate["reason"] = "no_feasible_subset_within_search_limit"
    return None, certificate


def _select_candidates(
    candidates: Sequence[Mapping[str, Any]],
    constraints: Mapping[str, Any],
    scores: Mapping[str, Mapping[str, Any]],
) -> tuple[list[dict[str, Any]], str, dict[str, Any]]:
    if not candidates:
        return [], "not_certified", {"attempted": False, "reason": "no_eligible_candidates"}
    greedy = _greedy_select(candidates, constraints, scores)
    exact, certificate = _exact_minimum(candidates, constraints, scores)
    if exact is not None:
        return exact, "exact", certificate
    if greedy and not _constraint_gaps(greedy, constraints):
        certificate["fallback"] = "deterministic_greedy_plus_single_removal_pruning"
        certificate["global_minimum_proved"] = False
        return greedy, "heuristic", certificate
    if greedy:
        certificate["best_attempt"] = {
            "selected_ids": [item["candidate_id"] for item in greedy],
            "gaps": _constraint_gaps(greedy, constraints),
        }
    return [], "not_certified", certificate


def _record(candidate: Mapping[str, Any], status: str, rank: int | None,
            reasons: Sequence[str], acquisition: Mapping[str, Any] | None) -> dict[str, Any]:
    chain = _clean_text(candidate.get("actual_assayed_chain"))
    return {
        "panel": candidate["panel"],
        "candidate_id": candidate["candidate_id"],
        "status": status,
        "rank": rank,
        "exclusion_reasons": list(reasons),
        "family": candidate.get("family"),
        "substrate_id": candidate.get("substrate_id"),
        "substrate_name": candidate.get("substrate_name"),
        "chemical_form": candidate.get("chemical_form"),
        "chain_carbons": candidate.get("chain_carbons"),
        "construct_id": candidate.get("construct_id"),
        "actual_assayed_chain_present": bool(chain),
        "actual_assayed_chain_sha256": hashlib.sha256(chain.upper().encode("ascii")).hexdigest() if chain else None,
        "actual_assayed_chain_length": len(chain) if chain else None,
        "sequence_role": candidate.get("sequence_role"),
        "evidence_grade": candidate.get("evidence_grade"),
        "protocol_qualified": _bool(candidate.get("protocol_qualified")),
        "protocol_id": candidate.get("protocol_id"),
        "protocol_sha256": candidate.get("protocol_sha256"),
        "cost_model": candidate.get("cost_model"),
        "shared_cost_usd": _finite_number(candidate.get("shared_cost_usd")),
        "single_condition_cost_usd": _finite_number(candidate.get("single_condition_cost_usd")),
        "materials_known": _bool(candidate.get("materials_known")),
        "materials_available": _bool(candidate.get("materials_available")),
        "locked_lane": _bool(candidate.get("locked_lane")),
        "formal_benchmark": _bool(candidate.get("formal_benchmark")),
        "model_reaction_id": candidate.get("model_reaction_id"),
        "reliability_probability": _finite_number(candidate.get("reliability_probability")),
        "ood": _bool(candidate.get("ood")),
        "ood_distance": _finite_number(candidate.get("ood_distance")),
        "ood_threshold": _finite_number(candidate.get("ood_threshold")),
        "ood_treatment": "information_need_only",
        "negative_sample": False,
        "truth_label": None,
        "acquisition": dict(acquisition) if acquisition else None,
        "source": candidate.get("source"),
        "source_locator": candidate.get("source_locator"),
        "source_refs": list(candidate.get("source_refs", [])),
        "source_sha256": list(candidate.get("source_sha256", [])),
    }


def build_panel(
    candidates: Sequence[Mapping[str, Any]],
    baseline: Mapping[str, Any],
    *,
    panel: str,
    constraints: Mapping[str, Any] | None = None,
    benchmark_ids: set[str] | None = None,
    extra_gaps: Sequence[Mapping[str, Any]] = (),
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Build one panel from normalized candidates without writing files."""
    limits = _merge_constraints(panel, constraints)
    ordered = sorted((dict(candidate) for candidate in candidates),
                     key=lambda item: item["candidate_id"])
    for candidate in ordered:
        candidate["panel"] = panel
        if not candidate.get("construct_id") and _valid_chain(candidate):
            chain = str(candidate["actual_assayed_chain"]).upper()
            candidate["construct_id"] = "chain_sha256:" + hashlib.sha256(chain.encode("ascii")).hexdigest()
    excluded = []
    eligible = []
    exclusion_counts: Counter = Counter()
    for candidate in ordered:
        reasons = hard_filter_reasons(candidate, benchmark_ids=benchmark_ids,
                                      locked_lanes=limits["locked_lanes"])
        if reasons:
            excluded.append((candidate, reasons))
            exclusion_counts.update(reasons)
        else:
            eligible.append(candidate)
    baseline_values = {
        "families": set(baseline.get("families", [])),
        "substrates": set(baseline.get("substrates", [])),
        "chemical_forms": set(baseline.get("chemical_forms", [])),
        "chain_lengths": set(baseline.get("chain_lengths", [])),
    }
    scores = _score_candidates(eligible, baseline_values, panel)
    selected, minimality, certificate = _select_candidates(eligible, limits, scores)
    selected_ids = {item["candidate_id"] for item in selected}
    selected_rank = {item["candidate_id"]: index for index, item in enumerate(selected, 1)}
    alternates = sorted((item for item in eligible if item["candidate_id"] not in selected_ids),
                        key=lambda item: (-scores[item["candidate_id"]]["acquisition_score"],
                                          item["candidate_id"]))
    alternate_rank = {item["candidate_id"]: index for index, item in enumerate(alternates, 1)}
    records = []
    for candidate in ordered:
        candidate_id = candidate["candidate_id"]
        if candidate_id in selected_rank:
            records.append(_record(candidate, "selected", selected_rank[candidate_id], [],
                                   scores[candidate_id]))
        elif candidate_id in alternate_rank:
            records.append(_record(candidate, "alternate", alternate_rank[candidate_id], [],
                                   scores[candidate_id]))
        else:
            reasons = next(reasons for item, reasons in excluded if item["candidate_id"] == candidate_id)
            records.append(_record(candidate, "excluded", None, reasons, None))
    before = _coverage_summary(baseline_values)
    selected_values = _coverage_values(selected)
    after_values = {key: baseline_values[key] | selected_values[key] for key in COVERAGE_DIMENSIONS}
    after = _coverage_summary(after_values)
    before["records"] = baseline.get("records")
    before["family_count"] = baseline.get("family_count")
    before["claim"] = baseline.get("claim")
    after["records"] = (baseline.get("records") + len(selected)
                        if isinstance(baseline.get("records"), int) else len(selected))
    after["family_count"] = baseline.get("family_count")
    after["claim"] = "Baseline metadata plus selected panel; not admitted biological coverage."
    if panel == "Temporal" and baseline.get("family_count") is None:
        before["families"]["count"] = None
        before["families"]["status"] = "unknown_current_baseline"
        after["families"]["count"] = None
        after["families"]["status"] = ("selected_only_baseline_unknown" if selected
                                       else "unknown_current_baseline")
        before["target_families"] = list(baseline.get("target_families", []))
        after["target_families"] = list(baseline.get("target_families", []))
    gain = {
        key: {"count": len(selected_values[key] - baseline_values[key]),
              "values": sorted(selected_values[key] - baseline_values[key])}
        for key in COVERAGE_DIMENSIONS
    }
    gaps = list(extra_gaps)
    for reason, count in sorted(exclusion_counts.items()):
        gaps.append({"code": reason, "count": count,
                     "detail": f"{count} candidate(s) failed hard gate {reason}"})
    if not selected:
        if eligible:
            gaps.extend({"code": "infeasible_panel", **gap}
                        for gap in certificate.get("best_attempt", {}).get("gaps", []))
            gaps.append({"code": "no_feasible_subset", "count": len(eligible),
                         "detail": "eligible candidates cannot satisfy all panel constraints"})
        else:
            gaps.extend({"code": "infeasible_panel", **gap}
                        for gap in _constraint_gaps(selected, limits))
    status = "ready" if selected and not _constraint_gaps(selected, limits) else "blocked"
    summary = {
        "status": status,
        "model_policy": "metadata_only_no_model_calls" if panel == "Temporal" else
                        "frozen_prior_and_reliability_metadata; OOD information need only",
        "counts": {
            "input": len(ordered),
            "eligible": len(eligible),
            "selected": len(selected),
            "alternates": len(alternates),
            "excluded": len(excluded),
        },
        "selected_ids": [item["candidate_id"] for item in selected],
        "alternate_ids": [item["candidate_id"] for item in alternates[:limits["alternate_limit"]]],
        "exclusion_counts": dict(sorted(exclusion_counts.items())),
        "constraints": limits,
        "costs": _cost_totals(selected),
        "coverage": {"before": before, "after": after, "gain": gain},
        "minimality": minimality,
        "minimality_certificate": certificate,
        "gaps": gaps,
        "strategy": {
            "name": "coverage_gain_diversity_uncertainty_expected_improvement",
            "supported_active_learning_strategies": list(active_learning.STRATEGIES),
            "weights": {"coverage_gain": 0.45, "diversity": 0.25, "uncertainty": 0.15,
                        "expected_improvement": 0.10, "ood_information_need": 0.05},
            "temporal_weights": {"coverage_gain": 0.7, "metadata_diversity": 0.3},
            "expected_improvement": "normal EI over frozen log10(kcat) priors; planning acquisition only",
        },
    }
    return summary, records


def _panel_overrides(constraints: Mapping[str, Any] | None, panel: str) -> dict[str, Any]:
    if not constraints:
        return {}
    if panel in constraints and isinstance(constraints[panel], Mapping):
        return dict(constraints[panel])
    return {key: value for key, value in constraints.items()
            if key in DEFAULT_CONSTRAINTS[panel]}


def _build_plan_and_records(
    repo_root: Path, constraints: Mapping[str, Any] | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    loaded = _load_sources(Path(repo_root))
    temporal_gaps = [{"code": "metadata_only_source", "count": 0,
                      "detail": "route3 has aggregate planning estimates but no row-level candidates; "
                                "no candidate or measurement was fabricated"}]
    temporal_gaps.extend({"code": "missing_source", **item} for item in loaded["missing_sources"])
    temporal, temporal_records = build_panel(
        [], loaded["temporal_baseline"], panel="Temporal",
        constraints=_panel_overrides(constraints, "Temporal"), extra_gaps=temporal_gaps,
    )
    hda_gaps = [{"code": "missing_source", **item} for item in loaded["missing_sources"]]
    hda, hda_records = build_panel(
        loaded["hda_candidates"], loaded["hda_baseline"], panel="10HDA",
        constraints=_panel_overrides(constraints, "10HDA"),
        benchmark_ids=loaded["benchmark_ids"], extra_gaps=hda_gaps,
    )
    records = temporal_records + hda_records
    status = "ready" if all(panel["status"] == "ready" for panel in (temporal, hda)) else "blocked"
    source_identity = [(item["path"], item["sha256"]) for item in loaded["bindings"]]
    identity_payload = {
        "sources": source_identity,
        "constraints": {"Temporal": temporal["constraints"], "10HDA": hda["constraints"]},
        "records": [(record["panel"], record["candidate_id"], record["status"],
                     record["exclusion_reasons"]) for record in records],
    }
    plan_id = hashlib.sha256(json.dumps(identity_payload, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()
    return {
        "schema_version": "1.0",
        "plan_id": plan_id,
        "status": status,
        "fabricated_results": False,
        "claim_boundary": CLAIM_BOUNDARY,
        "panels": {"Temporal": temporal, "10HDA": hda},
        "sources": loaded["bindings"],
        "source_integrity": {
            "status": "verified" if not loaded["missing_sources"] else "missing_sources",
            "missing_sources": loaded["missing_sources"],
            "manifest_checks": loaded["manifest_checks"],
            "synthetic_closed_loop": loaded["synthetic_closed_loop"],
        },
        "reliability_claim_boundary": loaded.get("reliability_claim_boundary"),
        "pathway_claim_boundary": loaded.get("pathway_claim_boundary"),
        "outputs": {"plan": "panel_plan.json", "candidates": "panel_candidates.jsonl"},
        "record_count": len(records),
    }, records


def build_plan(repo_root: Path, constraints: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Load all permitted sources and return a deterministic, source-bound plan."""
    plan, _ = _build_plan_and_records(Path(repo_root), constraints)
    return plan


def _blocked_plan(exc: PanelBlocked) -> dict[str, Any]:
    panels = {}
    for name in PANEL_ORDER:
        limits = _merge_constraints(name)
        panels[name] = {
            "status": "blocked", "model_policy": "metadata_only_no_model_calls" if name == "Temporal"
            else "not_invoked_due_to_source_integrity_failure",
            "counts": {"input": 0, "eligible": 0, "selected": 0, "alternates": 0, "excluded": 0},
            "selected_ids": [], "alternate_ids": [], "exclusion_counts": {}, "constraints": limits,
            "costs": _cost_totals([]),
            "coverage": {"before": _coverage_summary(_coverage_values([])),
                         "after": _coverage_summary(_coverage_values([])),
                         "gain": {key: {"count": 0, "values": []} for key in COVERAGE_DIMENSIONS}},
            "minimality": "not_certified",
            "minimality_certificate": {"attempted": False, "reason": exc.code},
            "gaps": [{"code": exc.code, "detail": exc.detail, "details": exc.details}],
        }
    return {
        "schema_version": "1.0", "plan_id": None, "status": "blocked", "fabricated_results": False,
        "claim_boundary": CLAIM_BOUNDARY, "panels": panels, "sources": [],
        "source_integrity": {"status": exc.code, "missing_sources": [], "manifest_checks": []},
        "outputs": {"plan": "panel_plan.json", "candidates": "panel_candidates.jsonl"},
        "record_count": 0,
    }


def _write_outputs(output_dir: Path, plan: Mapping[str, Any], records: Sequence[Mapping[str, Any]]) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    plan_path = output_dir / "panel_plan.json"
    candidates_path = output_dir / "panel_candidates.jsonl"
    plan_path.write_text(json.dumps(plan, ensure_ascii=False, sort_keys=True, indent=2,
                                    allow_nan=False) + "\n", encoding="utf-8")
    with candidates_path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(json.dumps(record, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n")


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Write ``output_root/next/panel_plan.json`` and ``panel_candidates.jsonl``."""
    output_root = Path(output_root)
    output_dir = output_root / "next"
    try:
        plan, records = _build_plan_and_records(Path(repo_root))
    except PanelBlocked as exc:
        plan = _blocked_plan(exc)
        records = []
    _write_outputs(output_dir, plan, records)
    return {
        "status": plan["status"],
        "output_dir": str(output_dir.resolve()),
        "outputs": [str((output_dir / "panel_plan.json").resolve()),
                    str((output_dir / "panel_candidates.jsonl").resolve())],
        "counts": {name: plan["panels"][name]["counts"] for name in PANEL_ORDER},
        "minimality": {name: plan["panels"][name]["minimality"] for name in PANEL_ORDER},
        "fabricated_results": False,
    }


__all__ = [
    "CLAIM_BOUNDARY", "DEFAULT_CONSTRAINTS", "PanelBlocked", "build_panel", "build_plan",
    "hard_filter_reasons", "run",
]
