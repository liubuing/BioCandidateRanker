"""Export what the laboratory measured as a staging bundle for the formal ledger.

Nothing here writes to the canonical admission ledger: that stays the
manual, governed process it is, ending in a ``finalize`` this package never
calls. The bundle is what a person hands to that process:

* ``kinetics.jsonl``: the measurements in the frozen normalized-kinetics
  format the project's readers already accept, each row carrying the record
  id and content hash that tie it back to the store;
* ``CHECKLIST_CN.md``: what the application has established, what a person
  still has to establish before any of it may be admitted, and every record
  that was left out with the reason;
* ``manifest.json``: the counts, the excluded records, and where the store's
  event chain stood when the bundle was made.

Only learning-lane records that pass the working gates *now* and carry a
frozen score become rows. A record on the locked lane belongs to a benchmark
and is never handed over as training data; a record that fails its gates is
listed, not quietly dropped. Predictions and residuals are left out on
purpose: they are the working model's bookkeeping, not provenance.

中文：把实验室测得的东西导出成给正式账本流程用的暂存包。本模块不写正式准入账本，也
从不调用 finalize。包里有：kinetics.jsonl（冻结的规范化动力学 JSONL 格式的测量行，每行
带记录编号与内容哈希，可回溯到存储）、CHECKLIST_CN.md（应用已经确认了什么、进正式
账本前还需要人确认什么、每条被排除的记录及原因）、manifest.json（计数、被排除的记录、
导出时事件链的位置）。只有现在通过工作模型门槛且带有冻结打分的学习流记录成为数据行；
基准锁定的记录属于评测，绝不作为训练数据交出；未过门槛的记录被列出而不是悄悄略去。
预测与残差有意不写入：它们是工作模型的簿记，不是出处。
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import zipfile
from datetime import datetime, timezone
from typing import Any

from . import checks

SCHEMA_VERSION = 1
#: The canonical units of the frozen normalized-kinetics reader.
KCAT_UNIT = "log10(s^-1)"
KM_UNIT = "log10(M)"
#: Factors that take a Km in its source unit to molar.
MOLAR = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "µM": 1e-6, "nM": 1e-9}
#: What the temporal pool's provenance gate asks of a measurement before it may be admitted.
SOURCE_FIELDS = ("measurement_article_doi", "publication_date", "dataset_url", "license")
SOURCE_LABELS = {"measurement_article_doi": "首次测量文章的 DOI",
                 "publication_date": "首次测量文章的发表日期",
                 "dataset_url": "数据集或稳定记录链接", "license": "测量表许可"}


def _km_log10_molar(view: dict[str, Any]) -> float | None:
    fit = view.get("fit") or {}
    value = fit.get("km")
    unit = str((view.get("record") or {}).get("km_unit") or fit.get("km_unit") or "uM")
    try:
        amount = float(value)
    except (TypeError, ValueError):
        return None
    factor = MOLAR.get(unit)
    if factor is None or not math.isfinite(amount) or amount <= 0:
        return None
    return math.log10(amount * factor)


def _provenance(view: dict[str, Any], campaign_id: str) -> dict[str, Any]:
    record = view["record"]
    return {
        "lab_store_record_id": view["record_id"],
        "content_sha256": view["content_sha256"],
        "measurement_id": record.get("measurement_id"),
        "campaign_id": campaign_id,
        "construct_id": record.get("construct_id"),
        "batch_id": record.get("batch_id"),
        "uploaded_at": view.get("created_at"),
        "upload_level": record.get("input_level") or "fitted",
        "source_file": record.get("source_file"),
        "source_locator": record.get("source_locator"),
        "operator": record.get("operator"),
        "stored_by": "biocandidate.lab intake; not yet admitted to the canonical ledger",
    }


def _row(view: dict[str, Any], campaign_id: str, index: int) -> dict[str, Any]:
    """One record as the frozen reader wants it.

    中文：按冻结读取器的要求写出一条记录。
    """
    record = view["record"]
    provenance = _provenance(view, campaign_id)
    labels: dict[str, Any] = {
        "log10_kcat": {"value": float(view["scoring"]["label_log10"]), "unit": KCAT_UNIT,
                       "evidence": "direct", "provenance": provenance}}
    km = _km_log10_molar(view)
    if km is not None:
        labels["log10_km"] = {"value": km, "unit": KM_UNIT, "evidence": "direct",
                              "provenance": {**provenance, "km_source_unit": "converted to M"}}
    return {
        "schema_version": SCHEMA_VERSION,
        "candidate_id": view["record_id"],
        "sequence": "".join(str(record.get("sequence") or "").split()).upper(),
        "substrate_smiles": checks.canonical_smiles(str(record.get("substrate_smiles") or "")),
        "substrate_name": str(record.get("substrate_name") or ""),
        "organism": str(record.get("organism") or ""),
        "ec": str(record.get("ec") or ""),
        "enzyme_type": str(record.get("enzyme_type") or "unknown"),
        "reaction": str(record.get("reaction") or ""),
        "source_dataset": f"lab-intake:{campaign_id}",
        "source_row": index,
        "labels": labels,
    }


def collect(store, campaign_id: str | None = None) -> dict[str, Any]:
    """Sort the store's records into the rows of a bundle and the records left out, with why.

    中文：把库中记录分成包里的数据行与被排除的记录（附原因）。
    """
    rows: list[dict[str, Any]] = []
    excluded: list[dict[str, str]] = []
    locked = 0
    screened = 0
    missing_sources: dict[str, int] = {name: 0 for name in SOURCE_FIELDS}
    for view in store.list_records(campaign_id=campaign_id):
        record = view["record"]
        name = str(record.get("measurement_id") or view["record_id"])
        if view["campaign_lane"] == "locked":
            locked += 1
            continue
        if view.get("log10_kcat") is None:
            excluded.append({"measurement_id": name, "campaign_id": view["campaign_id"],
                             "reason": "没有 kcat 标签（无活性、失败或读不出数值）"})
            continue
        if not view["evaluation"]["working_ready"]:
            failed = [check["message"] for check in view["evaluation"]["checks"]
                      if check.get("gates", {}).get("working") and check.get("level") == "fail"]
            excluded.append({"measurement_id": name, "campaign_id": view["campaign_id"],
                             "reason": "未通过工作模型门槛：" + "；".join(failed or ["未知项"])})
            continue
        if view["scoring"].get("status") != "scored":
            excluded.append({"measurement_id": name, "campaign_id": view["campaign_id"],
                             "reason": "合格但尚未打分（工作模型当时不可用）"})
            continue
        rows.append(_row(view, view["campaign_id"], len(rows)))
        screened += any(item["kind"] == "homology" for item in view.get("annotations") or [])
        for field in SOURCE_FIELDS:
            if not str(record.get(field) or "").strip():
                missing_sources[field] += 1
    integrity = store.verify()
    return {"rows": rows, "excluded": excluded, "locked": locked, "screened": screened,
            "missing_sources": missing_sources, "integrity": integrity}


def _checklist(report: dict[str, Any], campaign_id: str | None, stamp: str) -> str:
    rows = report["rows"]
    integrity = report["integrity"]
    lines = [
        "# 实验数据提交包：待办清单",
        "",
        f"生成时间：{stamp}（UTC）；范围：{campaign_id or '全部 campaign'}。",
        "",
        "## 这个包是什么、不是什么",
        "",
        "- 它是交给正式准入流程的**暂存包**：应用已经完成的检查都在这里，任何人都可以复核。",
        "- 它**不是**正式准入，也没有写任何账本。登记、同源审计、`finalize` 仍按现有的人工流程走。",
        "- 工作模型的预测与残差有意不在包里：那是工作模型的簿记，不是测量出处，也不进入任何受冻结协议约束的结论。",
        "",
        "## 应用已经做的",
        "",
        f"- 质控门槛：{len(rows)} 条记录现在通过工作模型门槛（饱和、消耗、技术重复、纯度、活性分母等）。",
        "- 先测后学：每条记录入库时由当时生效的工作模型打过一次分，残差已冻结。",
        f"- 存储完整性：事件哈希链重算{'通过' if integrity['ok'] else '**未通过**'}"
        f"（{integrity['events']} 个事件，链头 `{integrity['head'][:16]}…`）。",
        f"- 同源预筛（MMseqs2 0.3 / 0.8）：{report['screened']} / {len(rows)} 条带有结果"
        + ("" if report["screened"] == len(rows) else "；其余记录的同源检查为「未运行」"),
        "",
        "## 进正式账本前仍需人来做",
        "",
        "- [ ] 逐条核对测量值与原始记录（每个数据行的 `provenance` 里有源文件与位置）。",
        "- [ ] 全局同源审计：按协议对候选序列做同源检索与家族归属（通用池要求零同源）。",
        "- [ ] 发表载体与许可：通用池要求下列四个字段齐备，目前缺失情况——",
    ]
    for field in SOURCE_FIELDS:
        lines.append(f"    - [ ] `{field}`（{SOURCE_LABELS[field]}）：缺 {report['missing_sources'][field]} 条")
    lines += [
        "- [ ] 按来源目录登记，再走现有的 `finalize` 人工流程。",
        "- [ ] 决定哪些记录属于哪条项目线：工作模型的数据流标记（学习流 / 基准锁定）不代替协议归属。",
        "",
        "## 没有进包的记录",
        "",
        f"- 基准锁定（locked）的记录 {report['locked']} 条：属于评测，不作为训练数据交出；需要时按对应协议单独处理。",
        f"- 学习流中被排除的记录 {len(report['excluded'])} 条：",
    ]
    if report["excluded"]:
        lines += [f"    - {item['measurement_id']}（{item['campaign_id']}）：{item['reason']}"
                  for item in report["excluded"]]
    else:
        lines.append("    - 无")
    lines += [
        "",
        "## 怎样复核数据行",
        "",
        "`kinetics.jsonl` 是冻结的规范化动力学 JSONL（schema_version 1），可直接用项目的读取器读回：",
        "",
        "```python",
        "from biocandidate.data import read_normalized_kinetics_jsonl",
        "records = read_normalized_kinetics_jsonl('kinetics.jsonl').records",
        "```",
        "",
        "每个数据行的 `candidate_id` 是实验库里的记录编号，`labels.*.provenance.content_sha256` 是它入库时的内容哈希。",
        "",
    ]
    return "\n".join(lines)


def build(store, campaign_id: str | None = None) -> tuple[bytes, str]:
    """The bundle as ``(zip bytes, file name)``; built in memory, written nowhere.

    中文：把包做成 (zip 字节, 文件名)；在内存里生成，不写到任何地方。
    """
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    report = collect(store, campaign_id)
    jsonl = "".join(json.dumps(row, ensure_ascii=False, sort_keys=True) + "\n" for row in report["rows"])
    manifest = {
        "format": "lab-staging-bundle/1", "generated_at": stamp,
        "campaign_id": campaign_id, "kinetics_schema_version": SCHEMA_VERSION,
        "counts": {"rows": len(report["rows"]), "excluded": len(report["excluded"]),
                   "locked_left_out": report["locked"], "with_homology": report["screened"]},
        "kinetics_sha256": hashlib.sha256(jsonl.encode("utf-8")).hexdigest(),
        "missing_source_fields": report["missing_sources"],
        "excluded": report["excluded"],
        "store": {"events": report["integrity"]["events"], "records": report["integrity"]["records"],
                  "head": report["integrity"]["head"], "verified": report["integrity"]["ok"]},
        "note": "A staging bundle for the governed admission process; nothing here has been admitted.",
    }
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("kinetics.jsonl", jsonl.encode("utf-8"))
        archive.writestr("CHECKLIST_CN.md", _checklist(report, campaign_id, stamp).encode("utf-8"))
        archive.writestr("manifest.json", json.dumps(manifest, indent=2, ensure_ascii=False,
                                                     sort_keys=True).encode("utf-8"))
    scope = "all" if not campaign_id else "".join(
        character if character.isalnum() or character in "-_" else "-" for character in campaign_id)[:60]
    return buffer.getvalue(), f"lab-staging-{scope}-{stamp}.zip"


__all__ = ["KCAT_UNIT", "KM_UNIT", "SOURCE_FIELDS", "SCHEMA_VERSION", "build", "collect"]
