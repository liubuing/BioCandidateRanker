"""Regression tests for the conditional kcat loader isolation.

The 2026-11-12 draft runs trained and evaluated on the test split because the
per-split Dataset closed over the loop variable. These tests pin the factory
that replaced it: every loader must own its own pairs and row count.

中文：条件化 kcat 的 loader 隔离回归测试。2026-11-12 的草案运行因 Dataset
闭包捕获循环变量而在 test 分片上训练与评估；这里钉住替代工厂函数，确保每个
loader 持有自己的 pair 列表与行数。
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import torch
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

_SPEC = importlib.util.spec_from_file_location(
    "train_conditional_kcat_under_test", ROOT / "scripts" / "train_conditional_kcat.py")
ck = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(ck)


def _records(count: int, marker: str) -> list[str]:
    return [f"{marker}-{index}" for index in range(count)]


def test_each_loader_keeps_its_own_split():
    records = {
        "train": _records(7, "train"),
        "validation": _records(3, "validation"),
        "test": _records(5, "test"),
    }
    conditions = {
        split: [torch.zeros(3) for _ in rows] for split, rows in records.items()
    }
    loaders = ck.build_split_loaders(
        records, conditions, collator=lambda rows: {"rows": rows}, batch_size=4)

    assert {split: len(loader.dataset) for split, loader in loaders.items()} == {
        "train": 7, "validation": 3, "test": 5}
    assert loaders["train"].dataset.pairs[0][0] == "train-0"
    assert loaders["validation"].dataset.pairs[0][0] == "validation-0"
    assert loaders["test"].dataset.pairs[0][0] == "test-0"


def test_loader_factory_rejects_a_split_row_count_mismatch(monkeypatch):
    records = {"train": _records(2, "train"), "validation": [], "test": []}
    conditions = {"train": [torch.zeros(3), torch.zeros(3)],
                  "validation": [], "test": []}
    original = ck._PairsDataset

    class _Truncated(original):
        def __len__(self):
            return max(1, len(self.pairs) - 1)

    monkeypatch.setattr(ck, "_PairsDataset", _Truncated)
    try:
        ck.build_split_loaders(records, conditions, collator=lambda rows: {"rows": rows})
    except RuntimeError as exc:
        assert "loader isolation failed for train" in str(exc)
    else:  # pragma: no cover - the guard must fire
        raise AssertionError("expected RuntimeError")


def test_retracted_checkpoint_is_refused_by_default(tmp_path, monkeypatch):
    checkpoint = tmp_path / "best.pt"
    checkpoint.write_bytes(b"retracted-weights")
    digest = ck.sha256_file(checkpoint)
    monkeypatch.setattr(ck, "retracted_checkpoint_hashes", lambda: {digest})

    with pytest.raises(SystemExit):
        ck.assert_checkpoint_allowed(checkpoint)
    assert ck.assert_checkpoint_allowed(checkpoint, allow_retracted=True) == digest
