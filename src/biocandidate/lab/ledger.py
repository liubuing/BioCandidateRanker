"""The error ledger: what the frozen scores say about the working model, on data it had not seen.

Every number here comes from scores that were frozen before anyone looked at
them. A record is scored once, when it is stored, by the working-model version
active at that moment, and that version was trained before the record existed.
So the residuals are *prequential*: each is the error the model made on new
data, at the time that data arrived. Summed by version, they are the live error
of each version since it was activated, next to nothing that could have leaked.

Three things are kept honest on purpose:

* a residual is ``measured - predicted`` in log10 units, so a positive bias
  means the model under-predicts;
* every figure carries its ``n``. With a handful of records the numbers
  move a great deal, and hiding that would make them look firmer than they are;
* a scored record that no longer passes the working gates is left out of the
  statistics and counted, not silently dropped.

中文：误差账本。所有数字来自事先冻结的打分：每条记录入库时由当时生效的工作模型版本
打一次分，而那个版本在记录出现之前就已训练好，因此残差是「前序」的——模型在新数据
到达时犯的错。按版本汇总，就是各版本自激活以来的实际误差。残差定义为
「实测 − 预测」（log10），为正表示模型低估；每个数字都带 n；已打分但现已不满足
工作模型门槛的记录不计入统计，但会单独计数。
"""

from __future__ import annotations

import statistics
from typing import Any, Sequence

from .store import LabStore

#: The groupings the page can break the error down by.
GROUPS = ("version", "program", "campaign", "substrate", "construct", "organism",
          "input_level", "family")
Unnamed = "（未命名底物）"

CLAIM_BOUNDARY = (
    "这里的误差是工作模型在新入库数据上的前序误差，用于工程反馈和决定何时重训；"
    "它不进入任何受冻结协议约束的结论，也不代替协议规定的最终评测。n 小于 5 的分组仅供参考。"
)


def _rmse(values: Sequence[float]) -> float:
    return (sum(value * value for value in values) / len(values)) ** 0.5


def _share(hits: int, total: int) -> float | None:
    return None if not total else round(hits / total, 4)


def _rounded(value: float, digits: int = 4) -> float:
    return round(value, digits)


def summarize(rows: Sequence[dict[str, Any]]) -> dict[str, Any] | None:
    """Error statistics of a set of scored rows; ``None`` when there are none.

    中文：一组打分记录的误差统计；没有记录时为 None。
    """
    if not rows:
        return None
    residuals = [float(row["residual_log10"]) for row in rows]
    z_values = [float(row["z"]) for row in rows if row.get("z") is not None]
    sigmas = [float(row["sigma_log10"]) for row in rows
              if row.get("z") is not None and row.get("sigma_log10")]
    rmse = _rmse(residuals)
    bias = sum(residuals) / len(residuals)
    uncertainty = None
    if z_values:
        absolute = [abs(value) for value in z_values]
        uncertainty = {
            "n": len(z_values),
            "sigma_mean_log10": _rounded(sum(sigmas) / len(sigmas)) if sigmas else None,
            # about 1.0 when the uncertainty the model states matches the error it makes
            "z_rmse": _rounded(_rmse(z_values)),
            "coverage": {
                "68": _share(sum(value <= 1.0 for value in absolute), len(absolute)),
                "95": _share(sum(value <= 1.96 for value in absolute), len(absolute)),
                "99": _share(sum(value <= 2.576 for value in absolute), len(absolute)),
            },
        }
    return {
        "n": len(rows),
        "rmse_log10": _rounded(rmse),
        "mae_log10": _rounded(sum(abs(value) for value in residuals) / len(residuals)),
        "bias_log10": _rounded(bias),
        "median_abs_log10": _rounded(statistics.median(abs(value) for value in residuals)),
        # the same errors as multipliers of kcat, for readers who do not think in log10
        "rmse_factor": _rounded(10.0 ** rmse, 2),
        "bias_factor": _rounded(10.0 ** bias, 2),
        "uncertainty": uncertainty,
    }


def _key(point: dict[str, Any], name: str) -> str:
    return str(point.get(name) or "—")


def grouped(points: Sequence[dict[str, Any]], name: str) -> list[dict[str, Any]]:
    """One summary per distinct value of a grouping, largest group first.

    中文：按一个分组字段汇总，组大的在前。
    """
    buckets: dict[str, list[dict[str, Any]]] = {}
    for point in points:
        buckets.setdefault(_key(point, name), []).append(point)
    rows = [{"key": key, **(summarize(bucket) or {})} for key, bucket in buckets.items()]
    return sorted(rows, key=lambda row: (-row["n"], row["key"]))


def point_of(view: dict[str, Any]) -> dict[str, Any]:
    """One scored record as a flat row the ledger and the page work with.

    中文：把一条已打分的记录摊平成账本和页面使用的行。
    """
    scoring = view["scoring"]
    record = view["record"]
    extra = record.get("extra") or {}
    point = {
        "record_id": view["record_id"],
        "measurement_id": record.get("measurement_id"),
        "campaign_id": view["campaign_id"],
        "scored_at": scoring.get("scored_at"),
        "predicted_log10": scoring["prediction_log10"],
        "measured_log10": scoring["label_log10"],
        "residual_log10": scoring["residual_log10"],
        "z": scoring.get("z"),
        "sigma_log10": scoring.get("sigma_log10"),
        # the groupings, each under the name GROUPS lists it by
        "version": scoring["model"]["version"],
        "program": view["program"],
        "campaign": view["campaign_id"],
        "construct": record.get("construct_id") or "（未编号构建体）",
        "substrate": record.get("substrate_name") or record.get("substrate_smiles") or Unnamed,
        "organism": record.get("organism") or "（未填物种）",
        "input_level": record.get("input_level") or "unknown",
        "family": record.get("family_id") or extra.get("family_id") or "（无家族编号）",
    }
    assert set(GROUPS) <= set(point), "a grouping without a field reads as one empty group"
    return point


def build(store: LabStore) -> dict[str, Any]:
    """The whole ledger of one store, computed from its frozen scores.

    中文：由一个存储中全部冻结的打分算出完整账本。
    """
    scored = store.scored_records()
    # a scored record that no longer passes the working gates is counted, not used
    rows = [view for view in scored if view["evaluation"]["working_ready"]]
    points = [point_of(view) for view in rows]
    return {
        "n": len(points),
        "scored_total": len(scored),
        "excluded_not_ready": len(scored) - len(points),
        "overall": summarize(points),
        "groups": {name: grouped(points, name) for name in GROUPS},
        "points": points,
        "residual_definition": "残差 = 实测 − 预测（log10 kcat）；为正表示模型低估了这个反应。",
        "claim_boundary": CLAIM_BOUNDARY,
    }
