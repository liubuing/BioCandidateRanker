"""Build a multi-axis, leakage-audited benchmark from CatPred-DB.

Endpoints are kept separate.  Exact duplicate source rows are collapsed with
all source pointers retained, then six independent grouping axes are split:
pair, enzyme, substrate scaffold, source-provided sequence family, double-cold
protein/scaffold components, and a documented campaign proxy.  Axes are never
unioned into one giant component; every split is audited against every axis.
"""

from __future__ import annotations

import csv
import hashlib
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Sequence

from .identity import canonical_json, file_identity, read_json, read_jsonl, utc_now
from .identity import write_json, write_jsonl

CATPRED_RELATIVE_PATH = Path("artifacts/external/catpred-db")
FAMILY_SPLIT_RELATIVE_PATH = Path("artifacts/catpred-baseline/kcat-split-familycold.json")
FAMILY_NORMALIZED_RELATIVE_PATH = Path("artifacts/catpred-baseline/kcat-normalized.jsonl")
AXES = ("pair", "enzyme", "substrate_scaffold", "family", "double_cold", "campaign_cold")
AXIS_LABELS = {
    "pair": "pair-cold",
    "enzyme": "enzyme-cold",
    "substrate_scaffold": "substrate-scaffold-cold",
    "family": "family-cold",
    "double_cold": "double-cold",
    "campaign_cold": "campaign-cold (proxy)",
}
SPLIT_NAMES = ("train", "validation", "test")
DEFAULT_RATIOS = (0.8, 0.1, 0.1)
DEFAULT_SEED = 20261216
FAMILY_SEED = 20261112
CAMPAIGN_PROXY_DEFINITION = (
    "CatPred-DB has no literature/campaign identifier. Campaign-cold therefore uses a "
    "declared proxy: endpoint x sequence_source x EC x taxonomy_id x source-provided "
    "substrate_20cluster. It is not a claim of literature-campaign independence."
)


def _digest(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def _group_digest(prefix: str, value: str) -> str:
    return f"{prefix}:{_digest(value)[:24]}"


def _sequence_key(sequence: str) -> str:
    return "".join(sequence.split()).upper()


def _float_or_none(value: Any) -> float | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def _rdkit():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except ImportError as exc:
        raise RuntimeError("RDKit is required for scaffold and double-cold axes") from exc
    RDLogger.DisableLog("rdApp.*")
    return Chem, MurckoScaffold


def _canonical_and_scaffold(smiles: str, cache: dict[str, tuple[str, str]]) -> tuple[str, str]:
    if smiles in cache:
        return cache[smiles]
    Chem, MurckoScaffold = _rdkit()
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit could not parse substrate SMILES: {smiles!r}")
    canonical = Chem.MolToSmiles(molecule, canonical=True)
    scaffold_molecule = MurckoScaffold.GetScaffoldForMol(molecule)
    scaffold = Chem.MolToSmiles(scaffold_molecule, canonical=True) if scaffold_molecule else ""
    scaffold = scaffold or canonical
    cache[smiles] = (canonical, scaffold)
    return canonical, scaffold


def _source_identities(repo_root: Path, acquisition: dict[str, Any]) -> dict[str, dict[str, Any]]:
    identities = {}
    for relative, declared in acquisition["files"].items():
        path = repo_root / CATPRED_RELATIVE_PATH / relative
        identity = file_identity(path, root=repo_root, role="catpred_source_csv")
        if identity["sha256"] != declared["sha256"]:
            raise ValueError(f"CatPred source SHA256 mismatch: {relative}")
        if identity["size_bytes"] != declared["size_bytes"]:
            raise ValueError(f"CatPred source size mismatch: {relative}")
        identities[relative] = identity
    return identities


def load_endpoint_rows(
    endpoint: str,
    repo_root: Path,
    source_identities: dict[str, dict[str, Any]],
    acquisition: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Load and normalize one endpoint in the same row order as the frozen baseline."""
    if endpoint not in {"kcat", "km"}:
        raise ValueError("endpoint must be kcat or km")
    substrate_column = "reactant_smiles" if endpoint == "kcat" else "substrate_smiles"
    substrate_cluster_column = (
        "reactant_smiles_20cluster" if endpoint == "kcat" else "substrate_smiles_20cluster"
    )
    rows: list[dict[str, Any]] = []
    cache: dict[str, tuple[str, str]] = {}
    stats: Counter[str] = Counter()
    source_row = 0
    for stage in ("train", "val", "test"):
        relative = f"{endpoint}/{endpoint}_{stage}.csv"
        path = repo_root / CATPRED_RELATIVE_PATH / relative
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            for csv_row, raw in enumerate(reader, start=2):
                stats["raw_rows"] += 1
                log10_value = _float_or_none(raw.get("log10_value"))
                sequence = _sequence_key(raw.get("sequence") or "")
                substrate_smiles = (raw.get(substrate_column) or "").strip()
                if log10_value is None or not sequence or not substrate_smiles:
                    stats["rejected_rows"] += 1
                    continue
                canonical_smiles, scaffold = _canonical_and_scaffold(substrate_smiles, cache)
                stats["valid_rows"] += 1
                temperature = _float_or_none(raw.get("temperature"))
                ph = _float_or_none(raw.get("ph"))
                ec = (raw.get("ec") or "").strip()
                taxonomy_id = (raw.get("taxonomy_id") or "").strip()
                sequence_source = (raw.get("sequence_source") or "").strip()
                uniprot = (raw.get("uniprot") or "").strip()
                reaction = (raw.get("reaction_smiles") or "").strip()
                substrate_cluster = (raw.get(substrate_cluster_column) or "").strip()
                family_cluster = (raw.get("sequence_20cluster") or "").strip()
                campaign_material = canonical_json([
                    endpoint,
                    sequence_source,
                    ec,
                    taxonomy_id,
                    substrate_cluster,
                ])
                dedup_material = canonical_json([
                    endpoint,
                    sequence,
                    canonical_smiles,
                    log10_value,
                    temperature,
                    ph,
                    ec,
                    uniprot,
                    reaction,
                ])
                provenance = {
                    "source_database": "CatPred-DB",
                    "source_repository": acquisition["source"]["hf_repo"],
                    "source_file": source_identities[relative],
                    "csv_row": csv_row,
                    "upstream_split": stage,
                    "license": {
                        "id": "CC-BY-4.0",
                        "name": "Creative Commons Attribution 4.0 International",
                        "attribution": (
                            "RosettaCommons/CatPred-DB, "
                            "https://huggingface.co/datasets/RosettaCommons/CatPred-DB; "
                            "cite Boorla et al. (2025)"
                        ),
                    },
                }
                row = {
                    "schema_version": 1,
                    "row_id": f"catpred-db:{endpoint}:{source_row}",
                    "record_type": "catpred_db_curated_kinetics_row",
                    "independent_measurement": False,
                    "unikp_measurement_row": False,
                    "endpoint": endpoint,
                    "source_dataset": "catpred-db",
                    "source_row": source_row,
                    "source_rows": [source_row],
                    "upstream_split": stage,
                    "sequence": sequence,
                    "substrate_smiles": substrate_smiles,
                    "canonical_substrate_smiles": canonical_smiles,
                    "substrate_scaffold": scaffold,
                    "reaction_smiles": reaction,
                    "value": _float_or_none(raw.get("value")),
                    "raw_value": raw.get("value"),
                    "log10_value": log10_value,
                    "label_unit": "log10(s^-1)" if endpoint == "kcat" else "log10(M)",
                    "temperature_C": temperature,
                    "ph": ph,
                    "ec": ec,
                    "taxonomy_id": taxonomy_id,
                    "sequence_source": sequence_source,
                    "uniprot": uniprot,
                    "family_cluster_20": family_cluster,
                    "substrate_cluster_20": substrate_cluster,
                    "campaign_proxy_key": _group_digest("campaign", campaign_material),
                    "dedup_key": _digest(dedup_material),
                    "source_occurrences": [{
                        "source_row": source_row,
                        "csv_row": csv_row,
                        "upstream_split": stage,
                        "source_file": source_identities[relative]["path"],
                        "source_sha256": source_identities[relative]["sha256"],
                    }],
                    "provenance": provenance,
                }
                rows.append(row)
                source_row += 1
    stats["unique_substrate_smiles"] = len(cache)
    stats["unique_scaffolds"] = len({scaffold for _, scaffold in cache.values()})
    return rows, dict(sorted(stats.items()))


def deduplicate_rows(rows: Sequence[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Collapse exact normalized duplicates while retaining every source pointer."""
    unique: list[dict[str, Any]] = []
    by_key: dict[str, dict[str, Any]] = {}
    duplicates: list[dict[str, Any]] = []
    duplicate_rows = 0
    for source in rows:
        key = source["dedup_key"]
        if key not in by_key:
            kept = dict(source)
            kept["source_rows"] = list(source["source_rows"])
            kept["source_occurrences"] = list(source["source_occurrences"])
            kept["duplicate_count"] = 0
            by_key[key] = kept
            unique.append(kept)
            continue
        kept = by_key[key]
        kept["source_rows"].extend(source["source_rows"])
        kept["source_occurrences"].extend(source["source_occurrences"])
        kept["duplicate_count"] += 1
        duplicate_rows += 1
        duplicates.append({
            "dedup_key": key,
            "kept_row_id": kept["row_id"],
            "duplicate_row_id": source["row_id"],
            "duplicate_source_row": source["source_row"],
            "kept_source_rows": list(kept["source_rows"]),
        })
    report = {
        "policy": (
            "Exact normalized duplicate = endpoint x sequence x RDKit-canonical substrate x "
            "log10 value x temperature x pH x EC x UniProt x reaction. The first row in "
            "train/val/test source order is kept; all source pointers remain in provenance."
        ),
        "raw_rows": len(rows),
        "unique_rows": len(unique),
        "duplicate_rows_beyond_first": duplicate_rows,
        "duplicate_groups": len({item["dedup_key"] for item in duplicates}),
        "duplicates": duplicates,
    }
    return unique, report


def compute_groups(rows: Sequence[dict[str, Any]]) -> dict[str, list[str]]:
    """Compute six independent group-ID vectors aligned with ``rows``."""
    groups: dict[str, list[str]] = {axis: [] for axis in AXES}
    for row in rows:
        groups["pair"].append(_group_digest(
            "pair", canonical_json([row["sequence"], row["canonical_substrate_smiles"]])
        ))
        groups["enzyme"].append(_group_digest("enzyme", row["sequence"]))
        groups["substrate_scaffold"].append(_group_digest(
            "scaffold", row["substrate_scaffold"]
        ))
        groups["family"].append(_group_digest("family", row["family_cluster_20"]))
        groups["campaign_cold"].append(row["campaign_proxy_key"])

    parent: dict[tuple[str, str], tuple[str, str]] = {}

    def find(node: tuple[str, str]) -> tuple[str, str]:
        parent.setdefault(node, node)
        root = node
        while parent[root] != root:
            root = parent[root]
        while parent[node] != node:
            following = parent[node]
            parent[node] = root
            node = following
        return root

    def union(left: tuple[str, str], right: tuple[str, str]) -> None:
        left_root, right_root = find(left), find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    for row in rows:
        union(("enzyme", row["sequence"]), ("scaffold", row["substrate_scaffold"]))
    components: dict[tuple[str, str], list[int]] = defaultdict(list)
    for index, row in enumerate(rows):
        components[find(("enzyme", row["sequence"]))].append(index)
    double_ids = [""] * len(rows)
    for indices in components.values():
        material = "\n".join(sorted(rows[index]["row_id"] for index in indices))
        identifier = _group_digest("double", material)
        for index in indices:
            double_ids[index] = identifier
    groups["double_cold"] = double_ids
    return groups


def attach_groups(rows: Sequence[dict[str, Any]], groups: dict[str, list[str]]) -> None:
    for index, row in enumerate(rows):
        row["groups"] = {axis: groups[axis][index] for axis in AXES}


def assign_group_splits(
    rows: Sequence[dict[str, Any]],
    group_ids: Sequence[str],
    *,
    ratios: tuple[float, float, float] = DEFAULT_RATIOS,
    seed: int = DEFAULT_SEED,
    weight_by_group: bool = False,
) -> tuple[dict[str, str], dict[str, Any]]:
    """Deterministically assign whole groups using largest-first greedy fill."""
    if len(ratios) != 3 or any(value < 0 for value in ratios) or abs(sum(ratios) - 1) > 1e-9:
        raise ValueError("ratios must contain three non-negative values summing to one")
    if len(rows) != len(group_ids):
        raise ValueError("rows and group_ids must have equal length")
    grouped: dict[str, list[int]] = defaultdict(list)
    for index, identifier in enumerate(group_ids):
        grouped[identifier].append(index)
    ordered = sorted(
        grouped.items(),
        key=lambda item: (
            -(1 if weight_by_group else len(item[1])),
            _digest(f"{seed}:{item[0]}"),
            item[0],
        ),
    )
    total = len(grouped) if weight_by_group else len(rows)
    targets = [ratio * total for ratio in ratios]
    counts = [0, 0, 0]
    assignments = [""] * len(rows)
    for _, indices in ordered:
        candidates = [index for index, ratio in enumerate(ratios) if ratio > 0]
        destination = min(
            candidates,
            key=lambda index: (
                counts[index] / targets[index] if targets[index] else math.inf,
                counts[index],
                index,
            ),
        )
        for index in indices:
            assignments[index] = SPLIT_NAMES[destination]
        counts[destination] += 1 if weight_by_group else len(indices)
    by_row = {rows[index]["row_id"]: assignments[index] for index in range(len(rows))}
    split_rows = Counter(assignments)
    split_groups = {
        split: sum(1 for indices in grouped.values() if assignments[indices[0]] == split)
        for split in SPLIT_NAMES
    }
    return by_row, {
        "ratios": list(ratios),
        "seed": seed,
        "weighting": "group_count" if weight_by_group else "row_count",
        "group_count": len(grouped),
        "split_rows": {split: split_rows[split] for split in SPLIT_NAMES},
        "split_groups": split_groups,
    }


def load_frozen_family_assignments(repo_root: Path) -> tuple[dict[int, str], dict[str, Any]]:
    """Verify and load the existing CatPred kcat family-cold split manifest."""
    path = repo_root / FAMILY_SPLIT_RELATIVE_PATH
    payload = read_json(path)
    if payload.get("format_version") != 1:
        raise ValueError("unsupported family-cold split manifest format")
    normalized_path = repo_root / FAMILY_NORMALIZED_RELATIVE_PATH
    normalized_identity = file_identity(
        normalized_path, root=repo_root, role="catpred_family_split_source"
    )
    normalized_identity["row_count"] = sum(1 for _ in read_jsonl(normalized_path))
    declared = payload["parameters"]["source_identity"]
    for key in ("sha256", "size_bytes", "row_count"):
        if normalized_identity[key] != declared[key]:
            raise ValueError(f"family-cold split source identity mismatch: {key}")
    assignments: dict[int, str] = {}
    for row in payload["rows"]:
        source_row = int(row["source_row"])
        if source_row in assignments:
            raise ValueError(f"duplicate family-cold source_row: {source_row}")
        if row["split"] not in SPLIT_NAMES:
            raise ValueError(f"invalid family-cold split: {row['split']}")
        assignments[source_row] = row["split"]
    expected = set(range(normalized_identity["row_count"]))
    if set(assignments) != expected:
        raise ValueError("family-cold split does not cover exactly the normalized source rows")
    identity = file_identity(path, root=repo_root, role="catpred_family_cold_split")
    return assignments, {
        "manifest": identity,
        "source_identity": normalized_identity,
        "method": payload["parameters"]["method"],
        "cluster_column": payload["parameters"]["cluster_column"],
    }


def apply_frozen_family_split(
    rows: Sequence[dict[str, Any]], assignments: dict[int, str]
) -> dict[str, str]:
    result = {}
    for row in rows:
        splits = {assignments[source_row] for source_row in row["source_rows"]}
        if len(splits) != 1:
            raise ValueError(f"duplicate row crosses frozen family splits: {row['row_id']}")
        result[row["row_id"]] = splits.pop()
    return result


def build_splits(
    rows: Sequence[dict[str, Any]],
    groups: dict[str, list[str]],
    *,
    endpoint: str,
    repo_root: Path,
    frozen_family: tuple[dict[int, str], dict[str, Any]] | None,
) -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    splits: dict[str, dict[str, str]] = {}
    summaries: dict[str, Any] = {}
    for axis in AXES:
        if axis == "family" and endpoint == "kcat":
            if frozen_family is None:
                raise ValueError("kcat family-cold split requires the frozen manifest")
            assignments, frozen_info = frozen_family
            splits[axis] = apply_frozen_family_split(rows, assignments)
            counts = Counter(splits[axis].values())
            group_splits: dict[str, str] = {}
            for index, row in enumerate(rows):
                identifier = groups[axis][index]
                split = splits[axis][row["row_id"]]
                previous = group_splits.setdefault(identifier, split)
                if previous != split:
                    raise ValueError("frozen family split crosses a source family cluster")
            summaries[axis] = {
                "label": AXIS_LABELS[axis],
                "method": "frozen existing family-cold manifest",
                "frozen_manifest": frozen_info,
                "group_count": len(group_splits),
                "split_rows": {split: counts[split] for split in SPLIT_NAMES},
                "split_groups": {
                    split: sum(value == split for value in group_splits.values())
                    for split in SPLIT_NAMES
                },
            }
            continue
        assignment, summary = assign_group_splits(
            rows,
            groups[axis],
            seed=FAMILY_SEED if axis == "family" else DEFAULT_SEED,
            weight_by_group=axis == "family",
        )
        splits[axis] = assignment
        summary["label"] = AXIS_LABELS[axis]
        summary["method"] = (
            "source sequence_20cluster; deterministic 80/10/10 by cluster count"
            if axis == "family" else "deterministic 80/10/10 by row count"
        )
        if axis == "double_cold":
            summary["method"] = (
                "connected components of the bipartite enzyme/scaffold graph; "
                "deterministic 80/10/10 by row count"
            )
        if axis == "campaign_cold":
            summary["method"] = CAMPAIGN_PROXY_DEFINITION
        summaries[axis] = summary
    return splits, {"endpoint": endpoint, "axes": summaries}


def audit_leakage(
    rows: Sequence[dict[str, Any]],
    groups: dict[str, list[str]],
    splits: dict[str, dict[str, str]],
) -> dict[str, Any]:
    """Audit every split against every axis and fail if its declared axis leaks."""
    result: dict[str, Any] = {}
    for declared_axis in AXES:
        if declared_axis not in splits:
            continue
        axis_result: dict[str, Any] = {
            "label": AXIS_LABELS[declared_axis],
            "declared_axis": declared_axis,
            "cross_split_key_overlap": {},
        }
        for audit_axis in AXES:
            split_sets: dict[str, set[str]] = defaultdict(set)
            for index, row in enumerate(rows):
                split_sets[groups[audit_axis][index]].add(splits[declared_axis][row["row_id"]])
            overlapping = sorted(
                identifier for identifier, values in split_sets.items() if len(values) > 1
            )
            exposed_rows = sum(
                len(split_sets[groups[audit_axis][index]]) > 1 for index in range(len(rows))
            )
            axis_result["cross_split_key_overlap"][audit_axis] = {
                "unique_keys": len(split_sets),
                "cross_split_keys": len(overlapping),
                "rows_with_cross_split_key": exposed_rows,
                "examples": overlapping[:10],
            }
        declared_count = axis_result["cross_split_key_overlap"][declared_axis][
            "cross_split_keys"
        ]
        axis_result["declared_axis_cross_split_keys"] = declared_count
        axis_result["declared_axis_zero_leakage"] = declared_count == 0
        if declared_count:
            raise ValueError(f"{declared_axis} split has {declared_count} leaking groups")
        result[declared_axis] = axis_result
    return result


def _metrics(actual: Sequence[float], predicted: Sequence[float]) -> dict[str, Any]:
    if len(actual) != len(predicted):
        raise ValueError("metrics require equal actual and predicted sequences")
    if not actual:
        return {
            "n": 0,
            "mae": None,
            "rmse": None,
            "median_absolute_error": None,
            "mean_error": None,
            "pearson": None,
        }
    errors = [prediction - target for target, prediction in zip(actual, predicted)]
    absolute = [abs(error) for error in errors]
    mae = statistics.fmean(absolute)
    rmse = math.sqrt(statistics.fmean(error * error for error in errors))
    pearson = None
    if len(actual) > 1:
        actual_mean = statistics.fmean(actual)
        predicted_mean = statistics.fmean(predicted)
        numerator = sum(
            (target - actual_mean) * (prediction - predicted_mean)
            for target, prediction in zip(actual, predicted)
        )
        actual_variance = sum((target - actual_mean) ** 2 for target in actual)
        predicted_variance = sum((prediction - predicted_mean) ** 2 for prediction in predicted)
        if actual_variance > 0 and predicted_variance > 0:
            pearson = numerator / math.sqrt(actual_variance * predicted_variance)
    return {
        "n": len(actual),
        "mae": mae,
        "rmse": rmse,
        "median_absolute_error": statistics.median(absolute),
        "mean_error": statistics.fmean(errors),
        "pearson": pearson,
    }


def _target_summary(values: Sequence[float]) -> dict[str, Any]:
    if not values:
        return {"n": 0, "mean": None, "median": None, "min": None, "max": None}
    return {
        "n": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "min": min(values),
        "max": max(values),
    }


def baseline_metrics(
    rows: Sequence[dict[str, Any]],
    groups: dict[str, list[str]],
    splits: dict[str, dict[str, str]],
) -> dict[str, Any]:
    """Compute train-only median/mean and group-median fallback baselines."""
    result: dict[str, Any] = {}
    for axis in AXES:
        by_split: dict[str, list[int]] = {split: [] for split in SPLIT_NAMES}
        for index, row in enumerate(rows):
            by_split[splits[axis][row["row_id"]]].append(index)
        train_indices = by_split["train"]
        if not train_indices:
            raise ValueError(f"no training rows for {axis}")
        train_values = [rows[index]["log10_value"] for index in train_indices]
        global_median = statistics.median(train_values)
        global_mean = statistics.fmean(train_values)
        ec_values: dict[str, list[float]] = defaultdict(list)
        group_values: dict[str, list[float]] = defaultdict(list)
        for index in train_indices:
            ec_values[rows[index]["ec"]].append(rows[index]["log10_value"])
            group_values[groups[axis][index]].append(rows[index]["log10_value"])
        ec_medians = {key: statistics.median(values) for key, values in ec_values.items()}
        group_medians = {key: statistics.median(values) for key, values in group_values.items()}
        axis_result: dict[str, Any] = {
            "train_target": _target_summary(train_values),
            "evaluation": {},
        }
        for split in ("validation", "test"):
            indices = by_split[split]
            actual = [rows[index]["log10_value"] for index in indices]
            ec_predictions = [
                ec_medians.get(rows[index]["ec"], global_median) for index in indices
            ]
            group_predictions = [
                group_medians.get(groups[axis][index], global_median) for index in indices
            ]
            axis_result["evaluation"][split] = {
                "target": _target_summary(actual),
                "global_mean": _metrics(actual, [global_mean] * len(actual)),
                "global_median": _metrics(actual, [global_median] * len(actual)),
                "train_ec_median": {
                    **_metrics(actual, ec_predictions),
                    "train_group_coverage": (
                        sum(rows[index]["ec"] in ec_medians for index in indices) / len(indices)
                        if indices else 0.0
                    ),
                },
                "train_axis_group_median": {
                    **_metrics(actual, group_predictions),
                    "train_group_coverage": (
                        sum(groups[axis][index] in group_medians for index in indices)
                        / len(indices) if indices else 0.0
                    ),
                },
            }
        result[axis] = axis_result
    return result


def _write_split_rows(path: Path, rows: Sequence[dict[str, Any]], splits: dict[str, Any]) -> int:
    def payload():
        for row in rows:
            yield {
                "row_id": row["row_id"],
                "source_rows": row["source_rows"],
                "groups": row["groups"],
                "splits": {axis: splits[axis][row["row_id"]] for axis in AXES},
            }
    return write_jsonl(path, payload())


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Run the CatPred-DB benchmark workflow under ``output_root/benchmark``."""
    output_root = Path(output_root)
    repo_root = Path(repo_root)
    output_dir = output_root / "benchmark"
    output_dir.mkdir(parents=True, exist_ok=True)
    acquisition_path = repo_root / CATPRED_RELATIVE_PATH / "acquisition_manifest.json"
    acquisition = read_json(acquisition_path)
    acquisition_identity = file_identity(
        acquisition_path, root=repo_root, role="catpred_acquisition_manifest"
    )
    source_identities = _source_identities(repo_root, acquisition)
    frozen_family = load_frozen_family_assignments(repo_root)
    dedup_reports: dict[str, Any] = {}
    split_reports: dict[str, Any] = {}
    leakage_reports: dict[str, Any] = {}
    baseline_reports: dict[str, Any] = {}
    load_reports: dict[str, Any] = {}
    summary_counts: dict[str, Any] = {}
    for endpoint in ("kcat", "km"):
        raw_rows, load_stats = load_endpoint_rows(
            endpoint, repo_root, source_identities, acquisition
        )
        rows, dedup_report = deduplicate_rows(raw_rows)
        groups = compute_groups(rows)
        attach_groups(rows, groups)
        splits, split_report = build_splits(
            rows,
            groups,
            endpoint=endpoint,
            repo_root=repo_root,
            frozen_family=frozen_family if endpoint == "kcat" else None,
        )
        leakage = audit_leakage(rows, groups, splits)
        baselines = baseline_metrics(rows, groups, splits)
        write_jsonl(output_dir / f"{endpoint}_research_rows.jsonl", rows)
        _write_split_rows(output_dir / f"{endpoint}_splits.jsonl", rows, splits)
        write_jsonl(output_dir / f"{endpoint}_duplicates.jsonl", dedup_report["duplicates"])
        dedup_reports[endpoint] = dedup_report
        split_reports[endpoint] = split_report
        leakage_reports[endpoint] = leakage
        baseline_reports[endpoint] = baselines
        load_reports[endpoint] = load_stats
        summary_counts[endpoint] = {
            "raw_rows": len(raw_rows),
            "unique_rows": len(rows),
            "duplicate_rows_beyond_first": dedup_report["duplicate_rows_beyond_first"],
            "split_rows": {
                axis: split_report["axes"][axis]["split_rows"] for axis in AXES
            },
            "all_declared_axes_zero_leakage": all(
                leakage[axis]["declared_axis_zero_leakage"] for axis in AXES
            ),
        }
    write_json(output_dir / "deduplication.json", {
        "format_version": 1,
        "endpoints": dedup_reports,
    })
    write_json(output_dir / "splits.json", {
        "format_version": 1,
        "axes": list(AXES),
        "axis_labels": AXIS_LABELS,
        "ratios": list(DEFAULT_RATIOS),
        "default_seed": DEFAULT_SEED,
        "family_seed": FAMILY_SEED,
        "campaign_proxy_definition": CAMPAIGN_PROXY_DEFINITION,
        "family_note": (
            "kcat family-cold reuses artifacts/catpred-baseline/kcat-split-familycold.json "
            "after verifying its normalized-source identity. km family-cold uses the same "
            "source sequence_20cluster definition with deterministic cluster-count assignment."
        ),
        "endpoints": split_reports,
    })
    write_json(output_dir / "leakage_audit.json", {
        "format_version": 1,
        "audit_policy": (
            "For each declared split axis, count unique keys shared across train/validation/test "
            "for all six axes. The declared axis must be zero; other axes are reported, not "
            "silently unioned or asserted cold."
        ),
        "endpoints": leakage_reports,
    })
    write_json(output_dir / "baselines.json", {
        "format_version": 1,
        "method": (
            "Train-only global mean, global median, EC median with global fallback, and "
            "declared-axis group median with global fallback. No large model is trained."
        ),
        "endpoints": baseline_reports,
    })
    write_json(output_dir / "load_audit.json", {
        "format_version": 1,
        "source_manifest": acquisition_identity,
        "sources": list(source_identities.values()),
        "endpoints": load_reports,
    })
    summary = {
        "workflow": "benchmark",
        "generated_at_utc": utc_now(),
        "output_dir": str(output_dir),
        "license": "CC-BY-4.0",
        "axes": list(AXES),
        "counts": summary_counts,
        "campaign_cold_limitation": CAMPAIGN_PROXY_DEFINITION,
        "family_cold_reused_frozen_kcat_split": True,
        "large_models_trained": 0,
        "unikp_measurement_rows_written": 0,
    }
    write_json(output_dir / "summary.json", summary)
    output_files = [
        path for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name != "manifest.json"
    ]
    write_json(output_dir / "manifest.json", {
        "format_version": 1,
        "generated_at_utc": summary["generated_at_utc"],
        "sources": [acquisition_identity, *source_identities.values(), frozen_family[1]["manifest"]],
        "outputs": [file_identity(path, root=repo_root) for path in output_files],
        "claim_boundary": (
            "CatPred-DB benchmark rows are curated database records, not asserted independent "
            "primary measurements. Campaign-cold is a documented proxy. No UniKP rows or model "
            "predictions are written."
        ),
    })
    return summary


__all__ = [
    "AXES",
    "CAMPAIGN_PROXY_DEFINITION",
    "assign_group_splits",
    "audit_leakage",
    "baseline_metrics",
    "build_splits",
    "compute_groups",
    "deduplicate_rows",
    "load_endpoint_rows",
    "load_frozen_family_assignments",
    "run",
]
