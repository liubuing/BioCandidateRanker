"""Command-line entry point for the public-data research workflows.

中文：公开数据研究工作流命令行入口。``all`` 保持离线可复现；``next`` 运行
序列解析、证据回收、实验面板与决策，可用 ``--offline`` 只读缓存。
"""

from __future__ import annotations

import argparse
import importlib
import sys
import traceback
from pathlib import Path
from typing import Any, Callable

from .identity import ensure_output_root
from .report import write_summary

WORKFLOWS: dict[str, tuple[str, str]] = {
    "brenda": ("brenda", "BRENDA 2026.1 测量审计"),
    "benchmark": ("benchmark", "多轴无泄漏外部基准"),
    "literature": ("literature", "公开全文测量偏倚金标准"),
    "calibration": ("calibration", "家族移位不确定性校准"),
    "active-learning": ("active_learning", "主动学习回顾模拟"),
    "hda": ("hda", "10-HDA 机制矩阵"),
    "ecfba": ("ecfba", "宿主酶约束 FBA 情景"),
}

NEXT_STEPS: tuple[tuple[str, str], ...] = (
    ("sequence_resolution", "BRENDA→UniProt 序列/构建体解析"),
    ("recovery", "49+408 针对性证据回收"),
    ("panel", "约束多样性实验面板"),
    ("decision", "NEXT_ACTIONS 决策报告"),
)


def _load_module(module_name: str) -> Callable[..., dict[str, Any]]:
    module = importlib.import_module(f"biocandidate.public_research.{module_name}")
    run = getattr(module, "run", None)
    if not callable(run):
        raise AttributeError(f"{module.__name__}.run is missing")
    return run


def _load(name: str) -> Callable[..., dict[str, Any]]:
    module_name, _ = WORKFLOWS[name]
    return _load_module(module_name)


def main(argv: list[str] | None = None) -> int:
    """Run one workflow, all offline workflows, or the next-step research layer.

    中文：运行单个工作流、全部离线工作流，或下一步研究层。
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workflow", nargs="?", default="all", choices=["all", "next", *WORKFLOWS])
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--output", type=Path, default=Path("artifacts/public-research-20261216"))
    parser.add_argument("--offline", action="store_true", help="next: use cached public data only")
    args = parser.parse_args(argv)

    repo_root = args.repo_root.resolve()
    output_root = ensure_output_root(args.output if args.output.is_absolute() else repo_root / args.output)
    if args.workflow == "next":
        selected = [(module_name, label, None) for module_name, label in NEXT_STEPS]
    elif args.workflow == "all":
        selected = [(module_name, label, name) for name, (module_name, label) in WORKFLOWS.items()]
    else:
        module_name, label = WORKFLOWS[args.workflow]
        selected = [(module_name, label, args.workflow)]

    results: dict[str, dict[str, Any]] = {}
    errors: dict[str, str] = {}
    for module_name, label, workflow_name in selected:
        print(f"[{label}] start", flush=True)
        try:
            run = _load(workflow_name) if workflow_name is not None else _load_module(module_name)
            if module_name == "sequence_resolution":
                result = run(output_root, repo_root, offline=args.offline)
            else:
                result = run(output_root, repo_root)
            results[module_name] = result
            if isinstance(result, dict) and str(result.get("status") or "").lower() == "blocked":
                errors[module_name] = str(result.get("blocker") or result.get("reason") or "blocked")
                print(f"[{label}] blocked: {errors[module_name]}", file=sys.stderr, flush=True)
            else:
                print(f"[{label}] done", flush=True)
        except Exception as error:  # noqa: BLE001 - a blocked workflow must be recorded, not hidden
            errors[module_name] = f"{type(error).__name__}: {error}"
            print(f"[{label}] blocked: {errors[module_name]}", file=sys.stderr, flush=True)
            traceback.print_exc()
    write_summary(output_root, results, errors)
    print(f"manifest: {output_root / 'manifest.json'}")
    print(f"summary:  {output_root / 'SUMMARY_CN.md'}")
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
