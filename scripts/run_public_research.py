"""Run the public-data research workflows.

Examples:
    python scripts/run_public_research.py all
    python scripts/run_public_research.py next
    python scripts/run_public_research.py next --offline
    python scripts/run_public_research.py brenda
    python scripts/run_public_research.py literature --output artifacts/public-research-20261216

中文：运行公开数据研究工作流。用法见上；所有产物默认写入
artifacts/public-research-20261216/，不写 configs/，不调用 finalize()。
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from biocandidate.public_research.cli import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())
