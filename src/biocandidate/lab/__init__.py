"""Laboratory intake: upload, validate, score, and continuously re-train.

The package is the home of the wet-lab data loop. It is deliberately separate
from the frozen release manifest: nothing here edits a frozen file, writes
``configs/``, or touches the canonical admission ledger. Its three governing
rules live in :mod:`biocandidate.lab.scoring` (predict-then-learn, lane
locking) and :mod:`biocandidate.lab.retrain` (versioned working model).

中文：实验室录入：上传、校验、打分与持续重训。本包独立于冻结发布清单，
不修改冻结文件、不写 configs/、不触碰正式准入账本。三条治理规则分别
在 scoring（先测后学、数据流锁定）与 retrain（版本化工作模型）中实现。
"""

from __future__ import annotations

__all__ = ["api", "auth", "checks", "export", "finetune", "homology", "ingest", "kinetics",
           "ledger", "retrain", "scoring", "store", "template"]
