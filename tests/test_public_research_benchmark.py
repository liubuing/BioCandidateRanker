import csv
import json
from pathlib import Path

import pytest

from biocandidate.public_research import benchmark
from biocandidate.public_research.identity import file_identity, read_json, read_jsonl, write_jsonl


def _row(index, sequence, scaffold, family, campaign, value=1.0, ec="1.1.1.1"):
    return {
        "row_id": f"row-{index}",
        "source_row": index,
        "source_rows": [index],
        "sequence": sequence,
        "canonical_substrate_smiles": f"C{index}",
        "substrate_scaffold": scaffold,
        "family_cluster_20": family,
        "campaign_proxy_key": campaign,
        "log10_value": value,
        "ec": ec,
        "dedup_key": f"key-{index}",
        "source_occurrences": [{"source_row": index}],
    }


def _groups(rows):
    groups = benchmark.compute_groups(rows)
    benchmark.attach_groups(rows, groups)
    return groups


def test_double_cold_uses_bipartite_components_not_all_axes_union():
    rows = [
        _row(0, "AAAA", "S1", "F1", "C1"),
        _row(1, "AAAA", "S2", "F2", "C2"),
        _row(2, "BBBB", "S2", "F3", "C3"),
        _row(3, "CCCC", "S3", "F4", "C4"),
    ]
    groups = _groups(rows)
    assert len(set(groups["double_cold"][:3])) == 1
    assert groups["double_cold"][3] != groups["double_cold"][0]
    assert len(set(groups["pair"])) == 4
    assert len(set(groups["enzyme"])) == 3
    assert len(set(groups["substrate_scaffold"])) == 3
    assert len(set(groups["family"])) == 4
    assert len(set(groups["campaign_cold"])) == 4


def test_all_axes_split_deterministically_with_zero_declared_leakage():
    rows = [
        _row(index, f"SEQ{index:02d}", f"S{index:02d}", f"F{index:02d}", f"C{index:02d}")
        for index in range(12)
    ]
    groups = _groups(rows)
    for axis in benchmark.AXES:
        first, summary = benchmark.assign_group_splits(
            rows, groups[axis], ratios=(0.6, 0.2, 0.2), seed=9,
            weight_by_group=axis == "family",
        )
        second, _ = benchmark.assign_group_splits(
            rows, groups[axis], ratios=(0.6, 0.2, 0.2), seed=9,
            weight_by_group=axis == "family",
        )
        assert first == second
        assert set(summary["split_rows"]) == {"train", "validation", "test"}
        audit = benchmark.audit_leakage(rows, groups, {axis: first})
        assert audit[axis]["declared_axis_zero_leakage"] is True


def test_cross_axis_leakage_is_reported_not_silently_unioned():
    rows = [
        _row(0, "AAAA", "S1", "F1", "C1"),
        _row(1, "AAAA", "S2", "F1", "C2"),
        _row(2, "BBBB", "S1", "F2", "C1"),
        _row(3, "BBBB", "S2", "F2", "C2"),
    ]
    groups = _groups(rows)
    splits = {"enzyme": {
        "row-0": "train", "row-1": "train", "row-2": "test", "row-3": "test",
    }}
    audit = benchmark.audit_leakage(rows, groups, splits)["enzyme"]
    assert audit["declared_axis_zero_leakage"] is True
    assert audit["cross_split_key_overlap"]["enzyme"]["cross_split_keys"] == 0
    assert audit["cross_split_key_overlap"]["substrate_scaffold"]["cross_split_keys"] == 2
    assert audit["cross_split_key_overlap"]["pair"]["cross_split_keys"] == 0


def test_deduplication_retains_all_source_pointers():
    first = _row(0, "AAAA", "S1", "F1", "C1")
    duplicate = _row(1, "AAAA", "S1", "F1", "C1")
    duplicate["dedup_key"] = first["dedup_key"]
    unique, report = benchmark.deduplicate_rows([first, duplicate])
    assert len(unique) == 1
    assert unique[0]["source_rows"] == [0, 1]
    assert unique[0]["duplicate_count"] == 1
    assert report["duplicate_rows_beyond_first"] == 1
    assert report["duplicates"][0]["kept_row_id"] == "row-0"


def test_frozen_family_manifest_identity_and_coverage(tmp_path, monkeypatch):
    normalized = tmp_path / "normalized.jsonl"
    write_jsonl(normalized, [{"row": 0}, {"row": 1}])
    identity = file_identity(normalized)
    payload = {
        "format_version": 1,
        "parameters": {
            "source_identity": {**identity, "row_count": 2},
            "method": "frozen",
            "cluster_column": "sequence_20cluster",
        },
        "rows": [
            {"source_row": 0, "split": "train"},
            {"source_row": 1, "split": "test"},
        ],
    }
    split_path = tmp_path / "split.json"
    split_path.write_text(json.dumps(payload), encoding="utf-8")
    monkeypatch.setattr(benchmark, "FAMILY_NORMALIZED_RELATIVE_PATH", Path("normalized.jsonl"))
    monkeypatch.setattr(benchmark, "FAMILY_SPLIT_RELATIVE_PATH", Path("split.json"))
    assignments, info = benchmark.load_frozen_family_assignments(tmp_path)
    assert assignments == {0: "train", 1: "test"}
    assert info["source_identity"]["row_count"] == 2
    payload["parameters"]["source_identity"]["sha256"] = "0" * 64
    split_path.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ValueError, match="identity mismatch"):
        benchmark.load_frozen_family_assignments(tmp_path)


def test_simple_baselines_use_train_only_and_report_metrics():
    rows = [
        _row(0, "AAAA", "S1", "F1", "C1", value=0.0),
        _row(1, "BBBB", "S2", "F2", "C2", value=1.0),
        _row(2, "CCCC", "S3", "F3", "C3", value=2.0),
        _row(3, "DDDD", "S4", "F4", "C4", value=3.0),
        _row(4, "EEEE", "S5", "F5", "C5", value=10.0),
        _row(5, "FFFF", "S6", "F6", "C6", value=20.0),
    ]
    groups = _groups(rows)
    split_map = {
        "row-0": "train", "row-1": "train", "row-2": "train", "row-3": "train",
        "row-4": "validation", "row-5": "test",
    }
    splits = {axis: dict(split_map) for axis in benchmark.AXES}
    result = benchmark.baseline_metrics(rows, groups, splits)
    assert result["pair"]["train_target"]["median"] == 1.5
    assert result["pair"]["evaluation"]["test"]["global_median"]["n"] == 1
    assert result["pair"]["evaluation"]["test"]["global_median"]["mae"] == 18.5
    assert result["pair"]["evaluation"]["test"]["train_axis_group_median"][
        "train_group_coverage"
    ] == 0.0


def _write_catpred_fixture(repo):
    catpred = repo / "catpred"
    catpred.mkdir(parents=True)
    files = {}
    endpoints = {}
    for endpoint in ("kcat", "km"):
        folder = catpred / endpoint
        folder.mkdir()
        substrate_column = "reactant_smiles" if endpoint == "kcat" else "substrate_smiles"
        cluster_column = "reactant_smiles_20cluster" if endpoint == "kcat" else "substrate_smiles_20cluster"
        fieldnames = [
            "sequence", "sequence_source", "uniprot", substrate_column, "value",
            "temperature", "ph", "ec", "taxonomy_id", "log10_value", "reaction_smiles",
            cluster_column, "sequence_20cluster",
        ]
        index = 0
        for stage in ("train", "val", "test"):
            path = folder / f"{endpoint}_{stage}.csv"
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fieldnames)
                writer.writeheader()
                for _ in range(2):
                    writer.writerow({
                        "sequence": f"ACDEFG{index}",
                        "sequence_source": "sabio",
                        "uniprot": f"P{index:05d}",
                        substrate_column: "CCO" if index % 2 == 0 else "CCN",
                        "value": 10.0 + index,
                        "temperature": 25,
                        "ph": 7.0,
                        "ec": "1.1.1.1",
                        "taxonomy_id": "9606",
                        "log10_value": 1.0 + index / 10,
                        "reaction_smiles": "CCO>>CCN" if endpoint == "kcat" else "",
                        cluster_column: f"S{index}",
                        "sequence_20cluster": f"F{index}",
                    })
                    index += 1
            identity = file_identity(path)
            files[f"{endpoint}/{endpoint}_{stage}.csv"] = {
                "sha256": identity["sha256"], "size_bytes": identity["size_bytes"],
            }
        endpoints[endpoint] = index
    acquisition = {
        "source": {"hf_repo": "RosettaCommons/CatPred-DB"},
        "files": files,
    }
    (catpred / "acquisition_manifest.json").write_text(json.dumps(acquisition), encoding="utf-8")
    family = repo / "family"
    family.mkdir()
    normalized = family / "normalized.jsonl"
    write_jsonl(normalized, [{"row": index} for index in range(endpoints["kcat"])])
    identity = file_identity(normalized)
    split = {
        "format_version": 1,
        "parameters": {
            "source_identity": {**identity, "row_count": endpoints["kcat"]},
            "method": "fixture frozen family split",
            "cluster_column": "sequence_20cluster",
        },
        "rows": [
            {"source_row": index, "split": "train" if index < 4 else (
                "validation" if index == 4 else "test"
            )}
            for index in range(endpoints["kcat"])
        ],
    }
    (family / "split.json").write_text(json.dumps(split), encoding="utf-8")
    return endpoints


def test_run_interface_writes_multi_axis_benchmark(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    counts = _write_catpred_fixture(repo)
    monkeypatch.setattr(benchmark, "CATPRED_RELATIVE_PATH", Path("catpred"))
    monkeypatch.setattr(benchmark, "FAMILY_NORMALIZED_RELATIVE_PATH", Path("family/normalized.jsonl"))
    monkeypatch.setattr(benchmark, "FAMILY_SPLIT_RELATIVE_PATH", Path("family/split.json"))
    summary = benchmark.run(tmp_path / "output", repo)
    assert summary["counts"]["kcat"]["unique_rows"] == counts["kcat"]
    assert summary["counts"]["km"]["unique_rows"] == counts["km"]
    assert summary["large_models_trained"] == 0
    assert summary["unikp_measurement_rows_written"] == 0
    output = tmp_path / "output" / "benchmark"
    assert read_json(output / "summary.json")["axes"] == list(benchmark.AXES)
    leakage = read_json(output / "leakage_audit.json")
    for endpoint in ("kcat", "km"):
        assert all(
            leakage["endpoints"][endpoint][axis]["declared_axis_zero_leakage"]
            for axis in benchmark.AXES
        )
        rows = list(read_jsonl(output / f"{endpoint}_research_rows.jsonl"))
        assert len(rows) == counts[endpoint]
        assert all(row["unikp_measurement_row"] is False for row in rows)
        assert len(list(read_jsonl(output / f"{endpoint}_splits.jsonl"))) == counts[endpoint]
    assert (output / "baselines.json").is_file()
    assert (output / "manifest.json").is_file()
