"""Build a compact, honest summary of a public-research run.

The report intentionally separates ``completed`` work from ``blocked`` work and
keeps the claim boundary next to every workflow. It records artifact identities
rather than copying large tables into the summary.

中文：为公开研究运行生成简明、诚实的总结。报告明确区分已完成与阻塞项，并把声明边界
放在每条工作流旁边；总结只记录工件身份，不复制大表。
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from .identity import file_identity, utc_now, write_json

WORKFLOW_LABELS = {
    "brenda": "BRENDA 2026.1 测量审计",
    "benchmark": "多轴无泄漏外部基准",
    "literature": "公开全文测量偏倚金标准",
    "calibration": "家族移位不确定性校准",
    "active_learning": "主动学习回顾模拟",
    "hda": "10-HDA 结构—反应—底物机制矩阵",
    "ecfba": "宿主酶约束 FBA 情景",
    "sequence_resolution": "BRENDA→UniProt 序列/构建体解析",
    "recovery": "针对性证据回收",
    "panel": "约束多样性实验面板",
    "decision": "NEXT_ACTIONS 决策报告",
}

CLAIM_BOUNDARIES = {
    "brenda": "BRENDA 条目是文献策展注释，不等于去重后的独立测量；本工作流不新增正式准入。",
    "benchmark": "这是独立研究基准，不替代冻结的 v2 前瞻协议，也不使用 locked-lane 记录。",
    "literature": "金标准来自既有人类审核资产的只读转换；pending 是证据缺口，不是科学失败。",
    "calibration": "校准只使用 calibration 分区；test 标签仅用于最终评估，不进入拟合或选择。",
    "active_learning": "回顾模拟只说明公开数据上的信息获取效率，不构成湿实验推荐。",
    "hda": "候选矩阵不是正式 10-HDA 标签，不训练专精头，也不作活性声明。",
    "ecfba": "FBA 是模型情景；预测 kcat、假设酶量和模拟通量都不是实验测量。",
    "sequence_resolution": "UniProt/PDB/AlphaFold 只建立参考映射，不自动证明实际测定构建体。",
    "recovery": "回收票与 gate delta 只是建议，不自动改变 final85 结论或新增准入。",
    "panel": "面板是约束与信息价值下的决策支持，不是活性排名；OOD 不作为真实性负样本。",
    "decision": "NEXT_ACTIONS 汇总可在线回收、作者请求与湿实验行动，不发送请求、不写正式账本。",
}


def artifact_inventory(output_root: Path) -> list[dict[str, Any]]:
    """Return identities for the files a run produced, excluding temporary files.

    中文：返回运行产出文件的身份，不包括临时文件。
    """
    root = Path(output_root)
    files = []
    for current, directories, names in os.walk(root):
        directories[:] = [name for name in directories
                          if name != "homology" and not name.endswith("_tmp")]
        for name in names:
            if name in {"manifest.json", "SUMMARY_CN.md"} or name.endswith(".tmp"):
                continue
            path = Path(current) / name
            if path.is_file():
                files.append(file_identity(path, root=root))
    return sorted(files, key=lambda item: item["path"])


def build_summary(output_root: Path, results: dict[str, dict[str, Any]],
                  errors: dict[str, str] | None = None) -> dict[str, Any]:
    """Assemble the machine-readable run manifest.

    中文：组装机器可读的运行清单。
    """
    errors = errors or {}
    workflows = {}
    for name, label in WORKFLOW_LABELS.items():
        result = results.get(name)
        reported = str((result or {}).get("status") or "").lower()
        blocked = name in errors or reported in {"blocked", "not_ready", "failed"}
        workflows[name] = {
            "label": label,
            "status": "blocked" if blocked else "completed" if result is not None else "not_run",
            "summary": result,
            "error": errors.get(name),
            "claim_boundary": CLAIM_BOUNDARIES[name],
        }
    return {
        "format": "public-research-run/1",
        "generated_at": utc_now(),
        "output_root": str(output_root),
        "workflows": workflows,
        "artifacts": artifact_inventory(output_root),
        "governance": {
            "writes_configs": False,
            "calls_finalize": False,
            "modifies_frozen_files": False,
            "uses_locked_lane_records": False,
            "ships_unikp_measurement_rows": False,
        },
    }


def render_markdown(summary: dict[str, Any]) -> str:
    """Render the Chinese human-readable summary.

    中文：生成中文人读总结。
    """
    lines = [
        "# 公开数据研究运行总结",
        "",
        f"生成时间：{summary['generated_at']}。",
        "",
        "> 本总结只报告研究工件与模型情景，不写正式准入账本，不修改冻结协议，也不把 FBA 通量或模型预测当作实验测量。",
        "",
        "## 工作流状态",
        "",
        "| 工作流 | 状态 | 结果摘要 |",
        "| --- | --- | --- |",
    ]
    for name, item in summary["workflows"].items():
        result = item["summary"] or {}
        pieces = []
        for key in ("status", "records", "rows", "annotations", "measurements", "test_rows",
                    "candidates", "anchor", "coverage_1sigma", "rmse", "mae",
                    "selected_gaussian_kind", "best_method", "conclusion", "note"):
            if key in result and result[key] is not None:
                pieces.append(f"{key}={result[key]}")
        if item["error"]:
            pieces.append(f"error={item['error']}")
        lines.append(f"| {item['label']} | {item['status']} | {'; '.join(pieces) or '—'} |")
    lines += ["", "## 声明边界", ""]
    for item in summary["workflows"].values():
        lines.append(f"- **{item['label']}**：{item['claim_boundary']}")
    lines += [
        "",
        "## 工件",
        "",
        f"共 {len(summary['artifacts'])} 个文件；完整 SHA256 清单见 `manifest.json`。",
        "",
        "## 治理检查",
        "",
        "- 不写 `configs/`。",
        "- 不调用 `finalize()`。",
        "- 不修改 38 个冻结文件。",
        "- 不使用 locked-lane 记录。",
        "- 不把 UniKP 测量行写入公开研究产物。",
        "",
    ]
    return "\n".join(lines)


def write_summary(output_root: Path, results: dict[str, dict[str, Any]],
                  errors: dict[str, str] | None = None) -> dict[str, Any]:
    """Write both the manifest and its Markdown rendering.

    中文：写入清单与 Markdown 总结。
    """
    summary = build_summary(output_root, results, errors)
    write_json(Path(output_root) / "manifest.json", summary)
    (Path(output_root) / "SUMMARY_CN.md").write_text(render_markdown(summary), encoding="utf-8")
    return summary


__all__ = ["artifact_inventory", "build_summary", "render_markdown", "write_summary"]
