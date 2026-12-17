"""Tests for public-research run summaries and workflow status accounting.

中文：公开研究运行总结与工作流状态记账测试。
"""

from __future__ import annotations

from biocandidate.public_research.report import build_summary, render_markdown, write_summary


def test_summary_separates_completed_blocked_and_not_run(tmp_path):
    (tmp_path / "done.json").write_text('{"ok": true}\n', encoding="utf-8")
    summary = build_summary(tmp_path, {"brenda": {"rows": 3}, "hda": {"status": "blocked"}},
                            {"ecfba": "missing model"})
    assert summary["workflows"]["brenda"]["status"] == "completed"
    assert summary["workflows"]["hda"]["status"] == "blocked"
    assert summary["workflows"]["ecfba"]["status"] == "blocked"
    assert summary["workflows"]["literature"]["status"] == "not_run"
    assert summary["governance"]["calls_finalize"] is False
    assert len(summary["artifacts"]) == 1
    text = render_markdown(summary)
    assert "BRENDA 2026.1 测量审计" in text and "missing model" in text
    assert "不调用 `finalize()`" in text


def test_write_summary_creates_manifest_and_markdown(tmp_path):
    summary = write_summary(tmp_path, {"literature": {"annotations": 408, "measurements": 85}})
    assert summary["workflows"]["literature"]["status"] == "completed"
    assert (tmp_path / "manifest.json").is_file()
    assert (tmp_path / "SUMMARY_CN.md").is_file()
