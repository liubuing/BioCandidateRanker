"""Public-data research workflows kept separate from the frozen release.

The modules in this package produce research artifacts only. They never write
``configs/``, call ``finalize()``, modify a frozen source file, or consume a
locked-lane laboratory record. Source identity and provenance are explicit at
every boundary.

中文：独立于冻结发布的公开数据研究工作流。本包只生成研究工件，不写 configs/、
不调用 finalize()、不修改冻结源文件，也不消费基准锁定流的实验记录。每个边界都
显式记录来源身份与出处。
"""

from __future__ import annotations

__all__ = ["active_learning", "benchmark", "brenda", "calibration", "cli", "decision", "ecfba",
           "evidence", "hda", "identity", "literature", "panel", "recovery", "report",
           "sequence_resolution"]
