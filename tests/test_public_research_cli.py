"""Tests for the public-research CLI orchestration.

中文：公开研究 CLI 编排测试。
"""

from __future__ import annotations

import biocandidate.public_research.cli as cli


def test_all_runs_in_dependency_order_and_writes_manifest(tmp_path, monkeypatch):
    calls = []

    def fake_load(name):
        def run(output_root, repo_root):
            calls.append(name)
            return {"status": "ok", "output_root": str(output_root), "repo_root": str(repo_root)}
        return run

    monkeypatch.setattr(cli, "_load", fake_load)
    output = tmp_path / "out"
    assert cli.main(["all", "--repo-root", str(tmp_path), "--output", str(output)]) == 0
    assert calls == ["brenda", "benchmark", "literature", "calibration", "active-learning", "hda", "ecfba"]
    assert (output / "manifest.json").is_file() and (output / "SUMMARY_CN.md").is_file()


def test_a_blocked_workflow_is_recorded_and_returns_nonzero(tmp_path, monkeypatch):
    def fake_load(name):
        def run(output_root, repo_root):
            raise RuntimeError("missing input")
        return run

    monkeypatch.setattr(cli, "_load", fake_load)
    output = tmp_path / "out"
    assert cli.main(["brenda", "--repo-root", str(tmp_path), "--output", str(output)]) == 1
    import json
    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["workflows"]["brenda"]["status"] == "blocked"
    assert "missing input" in manifest["workflows"]["brenda"]["error"]


def test_a_workflow_that_returns_blocked_is_not_reported_as_completed(tmp_path, monkeypatch):
    def fake_load(name):
        def run(output_root, repo_root):
            return {"status": "blocked", "blocker": "missing cobra"}
        return run

    monkeypatch.setattr(cli, "_load", fake_load)
    output = tmp_path / "out"
    assert cli.main(["ecfba", "--repo-root", str(tmp_path), "--output", str(output)]) == 1
    import json
    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["workflows"]["ecfba"]["status"] == "blocked"
    assert "missing cobra" in manifest["workflows"]["ecfba"]["error"]


def test_next_runs_in_order_and_forwards_offline_only_to_sequence_resolution(tmp_path, monkeypatch):
    calls = []

    def fake_load_module(module_name):
        def run(output_root, repo_root, **kwargs):
            calls.append((module_name, kwargs))
            return {"status": "ok"}
        return run

    monkeypatch.setattr(cli, "_load_module", fake_load_module)
    output = tmp_path / "out"
    assert cli.main(["next", "--offline", "--repo-root", str(tmp_path), "--output", str(output)]) == 0
    assert calls == [
        ("sequence_resolution", {"offline": True}),
        ("recovery", {}),
        ("panel", {}),
        ("decision", {}),
    ]
