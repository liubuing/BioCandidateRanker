"""Tests for the shared public-research identity and JSON helpers.

中文：公开研究共享身份与 JSON 工具测试。
"""

from __future__ import annotations

import json

import pytest

from biocandidate.public_research import identity


def test_file_identity_is_relative_and_detects_drift(tmp_path):
    path = tmp_path / "source.json"
    path.write_text('{"ok": true}\n', encoding="utf-8")
    recorded = identity.file_identity(path, root=tmp_path, role="source", license_id="CC-BY-4.0")
    assert recorded["path"] == "source.json" and recorded["role"] == "source"
    identity.verify_identity(recorded, root=tmp_path)
    path.write_text('{"ok": false}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="identity mismatch"):
        identity.verify_identity(recorded, root=tmp_path)


def test_jsonl_round_trip_is_deterministic_and_rejects_non_objects(tmp_path):
    path = tmp_path / "rows.jsonl"
    rows = [{"b": 2, "a": 1}, {"text": "中文"}]
    assert identity.write_jsonl(path, rows) == 2
    assert list(identity.read_jsonl(path)) == rows
    first = path.read_bytes()
    identity.write_jsonl(path, rows)
    assert path.read_bytes() == first
    path.write_text('[]\n', encoding="utf-8")
    with pytest.raises(ValueError, match="must be an object"):
        list(identity.read_jsonl(path))


def test_write_json_is_atomic_and_disallows_nan(tmp_path):
    path = tmp_path / "manifest.json"
    identity.write_json(path, {"b": 1, "a": 2})
    assert json.loads(path.read_text(encoding="utf-8")) == {"a": 2, "b": 1}
    assert not path.with_name(path.name + ".tmp").exists()
    with pytest.raises(ValueError):
        identity.write_json(path, {"bad": float("nan")})
    assert json.loads(path.read_text(encoding="utf-8")) == {"a": 2, "b": 1}
