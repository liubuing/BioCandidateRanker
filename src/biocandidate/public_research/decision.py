"""Assemble the next public-research actions without executing them.

This is the read-only decision layer over the sequence-resolution, recovery and
panel workflows.  It never contacts authors, performs a wet experiment, writes a
formal ledger, or changes the frozen release.  Panel-selected reactions are
turned into :class:`biocandidate.closed_loop.ExperimentRequest` objects through
``closed_loop.request_from_report``; real observations must still arrive through
``ExperimentResult`` and ``closed_loop.run_cycle``.

Input contract (JSON or JSONL below each workflow directory):
* ``panel/`` contains a non-empty ``selected_reactions``/``selections`` list.
  Each row needs ``pathway_id`` and ``reaction_id`` and may carry identity,
  priority, coverage, information-gain, cost, OOD and owner-decision fields.
* ``recovery/`` contains action rows with ``channel`` set to one of
  ``online_recovery``, ``author_request`` or ``wet_lab``.
* ``sequence_resolution/`` contains resolved identity rows keyed by reaction id.
  Only an explicitly assayed construct is used as ``construct_sequence``;
  UniProt/reference/predicted sequences are not promoted to assayed chains.

Missing or malformed required inputs produce a persisted ``blocked`` report,
not invented actions.  The only writes are ``output_root/next/next_actions.json``
and ``output_root/next/NEXT_ACTIONS_CN.md``.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from typing import Any, Iterable, Iterator

from biocandidate.closed_loop import ExperimentResult, request_from_report
from biocandidate.public_research.identity import (
    canonical_json,
    file_identity,
    read_json,
    read_jsonl,
    utc_now,
    write_json,
)

SCHEMA_VERSION = "public-research-next-actions/1"
READY_STATUS = "ready_for_owner_review"
BLOCKED_STATUS = "blocked"

CHANNEL_ORDER = ("online_recovery", "author_request", "wet_lab")
CHANNEL_LABELS = {
    "online_recovery": "可在线回收",
    "author_request": "需作者请求",
    "wet_lab": "需湿实验",
}
CHANNEL_ALIASES = {
    "online": "online_recovery",
    "online_recovery": "online_recovery",
    "recover_online": "online_recovery",
    "public_online": "online_recovery",
    "author": "author_request",
    "author_request": "author_request",
    "author_requests": "author_request",
    "contact_author": "author_request",
    "wet": "wet_lab",
    "wet_lab": "wet_lab",
    "wet_experiment": "wet_lab",
    "wet-lab": "wet_lab",
}
CHANNEL_CLAIM_BOUNDARIES = {
    "online_recovery": (
        "在线回收只产生候选与证据票，不自动新增准入、不改变冻结结论；本模块不访问网络。"
    ),
    "author_request": (
        "作者请求仅为草稿，不发送；回复须人工审核，不自动成为测量或正式准入。"
    ),
    "wet_lab": (
        "湿实验请求是决策支持，未执行且未产生 ExperimentResult；不声称活性、通路验证、滴度或产率。"
    ),
}
DEFAULT_ALTERNATIVES = {
    "online_recovery": ["先完成作者请求草稿", "暂缓并保留证据缺口", "仅在在线来源耗尽后考虑湿实验"],
    "author_request": ["先完成可在线回收", "暂缓并保留证据缺口", "仅在作者材料不可得时考虑湿实验"],
    "wet_lab": ["先完成可在线回收", "先取得作者材料", "暂缓并保留 OOD/unresolved 状态"],
}
DEFAULT_STOP_RULES = {
    "online_recovery": (
        "完成本轮限定来源核查即停止；无新证据不重审原有 hold，不自动扩大范围。"
    ),
    "author_request": (
        "本模块只生成一份草稿；是否发送与一次提醒由 owner 决定，无回复不自动升级为湿实验。"
    ),
    "wet_lab": (
        "实际测定链、精确底物或条件未确认，或 QC/预算/时间上限达到时停止；不自动扩样。"
    ),
}
STANDARD_DECISIONS = {
    "online_recovery": {
        "decision_id": "owner-online-recovery-scope",
        "question": "是否批准本轮在线回收的来源范围与停止条件？",
        "options": ["批准限定范围", "缩小范围", "暂缓"],
    },
    "author_request": {
        "decision_id": "owner-author-request-approval",
        "question": "是否人工批准并发送作者请求草稿？",
        "options": ["批准发送", "修改草稿", "不发送"],
    },
    "wet_lab": {
        "decision_id": "owner-wet-lab-authorization",
        "question": "是否批准湿实验的预算、人员、协议与独立数据保管安排？",
        "options": ["批准", "补充材料后批准", "暂缓"],
    },
}
IDENTITY_DECISION = {
    "decision_id": "owner-wet-lab-identity",
    "question": "是否已确认实际测定构建体、精确底物与测定条件？",
    "options": ["确认", "补充证据", "禁止执行"],
}
GLOBAL_CLAIM_BOUNDARY = (
    "NEXT_ACTIONS 只汇总公开研究行动与 closed-loop 实验请求；不发送作者请求、不执行湿实验、"
    "不写正式准入账本、不修改 configs 或 38 个冻结文件、不调用 finalize、不使用 locked-lane 记录。"
    "覆盖增量与信息增益若未由上游量化则保持 null；OOD 点分数不作为真实性概率，组合代理不是成功率，"
    "不构成活性、通路验证、体内定量、滴度或产率声明。"
)
RESULT_CHANNEL_BOUNDARY = (
    "真实结果必须通过 ExperimentResult 提交，并由 closed_loop.validate_result/run_cycle 先评分再更新；"
    "本模块不生成、不接受或伪造任何真实或合成实验结果。"
)


@dataclass(frozen=True)
class _RequestReport:
    pathway_id: str
    reactions: list[dict[str, Any]]
    next_experiment: dict[str, Any]


def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _number(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _channel(value: Any) -> str | None:
    text = _text(value).lower().replace("-", "_").replace(" ", "_")
    return CHANNEL_ALIASES.get(text)


def _row_channel(row: dict[str, Any], inherited: str | None = None) -> str | None:
    return _channel(
        row.get("channel") or row.get("action_line") or row.get("line")
        or row.get("action_type") or inherited
    )


def _metric(value: Any, *, label: str, derived: bool = False,
            formula: str | None = None) -> dict[str, Any]:
    if isinstance(value, dict):
        result = dict(value)
        result.setdefault("label", label)
        if "value" not in result and "delta" in result:
            result["value"] = result["delta"]
        result.setdefault("status", "provided" if result.get("value") is not None else "not_quantified")
        return result
    number = _number(value)
    if value is not None and number is None:
        return {
            "label": label,
            "value": None,
            "qualitative": value,
            "unit": None,
            "status": "qualitative",
            "basis": "upstream action row",
            "derived": derived,
            "formula": formula,
        }
    return {
        "label": label,
        "value": number,
        "unit": "upstream_unit" if number is not None else None,
        "status": "provided" if number is not None else "not_quantified",
        "basis": "upstream action row" if number is not None else "upstream did not quantify this field",
        "derived": derived,
        "formula": formula,
    }


def _cost_effectiveness(row: dict[str, Any], information_gain: dict[str, Any]) -> dict[str, Any]:
    supplied = row.get("cost_effectiveness")
    if supplied is not None:
        return _metric(supplied, label="cost_effectiveness")
    gain = _number(information_gain.get("value"))
    cost = _number(row.get("relative_cost"))
    if cost is None:
        cost = _number(row.get("cost_index"))
    if cost is None and isinstance(row.get("cost"), dict):
        cost = _number(row["cost"].get("relative_cost") or row["cost"].get("cost_index")
                       or row["cost"].get("relative"))
    if gain is not None and cost is not None and cost > 0:
        return _metric(
            gain / cost,
            label="cost_effectiveness",
            derived=True,
            formula="expected_information_gain / relative_cost",
        )
    return _metric(None, label="cost_effectiveness")


def _ood(value: Any, reaction: dict[str, Any] | None,
         report: dict[str, Any] | None) -> dict[str, Any]:
    if isinstance(value, dict):
        result = dict(value)
        result.setdefault("status", "unknown")
        return result
    if isinstance(value, bool):
        return {"status": "ood" if value else "in_distribution", "source": "upstream action row"}
    if reaction is not None:
        distance = _number(reaction.get("ood_distance"))
        threshold = _number(reaction.get("ood_threshold"))
        abstain = reaction.get("evidence_abstain")
        if isinstance(abstain, bool):
            status = "ood" if abstain else "in_distribution"
        elif distance is not None and threshold is not None:
            status = "ood" if distance > threshold else "in_distribution"
        else:
            status = "unknown"
        return {
            "status": status,
            "distance": distance,
            "threshold": threshold,
            "source": "pathway_reliability",
        }
    return {"status": "unknown", "source": "not provided"}


def _unresolved(value: Any, report: dict[str, Any] | None,
                reaction: dict[str, Any] | None) -> dict[str, Any]:
    if isinstance(value, dict):
        result = dict(value)
        result.setdefault("status", "unknown")
        return result
    if isinstance(value, bool):
        return {"status": value, "source": "upstream action row"}
    if report is not None:
        flag = report.get("unresolved_due_to_ood")
        reasons = []
        if flag:
            reasons.append("pathway_unresolved_due_to_ood")
        if reaction and reaction.get("evidence_abstain"):
            reasons.append("reaction_evidence_abstained")
        return {
            "status": bool(flag) if isinstance(flag, bool) else None,
            "reasons": reasons,
            "source": "pathway_reliability",
        }
    return {"status": None, "reasons": [], "source": "not provided"}


def _read_documents(directory: Path) -> list[tuple[Path, Any]]:
    if not directory.is_dir():
        return []
    documents: list[tuple[Path, Any]] = []
    for path in sorted(directory.rglob("*")):
        if not path.is_file() or path.suffix.lower() not in {".json", ".jsonl"}:
            continue
        if path.suffix.lower() == ".jsonl":
            documents.extend((path, row) for row in read_jsonl(path))
        else:
            documents.append((path, read_json(path)))
    return documents


def _read_workflow_documents(output_root: Path, name: str,
                             prefixes: tuple[str, ...]) -> list[tuple[Path, Any]]:
    """Read either the fixture layout or the real ``next/`` flat layout.

    中文：兼容测试用的子目录布局与实际 next/ 平铺布局。
    """
    documents = _read_documents(output_root / name)
    next_dir = output_root / "next"
    if next_dir.is_dir():
        for path in sorted(next_dir.iterdir()):
            if not path.is_file() or path.suffix.lower() not in {".json", ".jsonl"}:
                continue
            if not path.name.startswith(prefixes):
                continue
            if path.suffix.lower() == ".jsonl":
                documents.extend((path, row) for row in read_jsonl(path))
            else:
                documents.append((path, read_json(path)))
    return documents


def _walk_dicts(node: Any, inherited_channel: str | None = None
                ) -> Iterator[tuple[str | None, dict[str, Any]]]:
    if isinstance(node, dict):
        current = _row_channel(node, inherited_channel)
        yield current, node
        for key, value in node.items():
            key_channel = _channel(key)
            yield from _walk_dicts(value, key_channel or current)
    elif isinstance(node, list):
        for value in node:
            yield from _walk_dicts(value, inherited_channel)


def _looks_like_action(row: dict[str, Any]) -> bool:
    has_identity = any(_text(row.get(key)) for key in ("action_id", "id", "title", "name", "target"))
    has_content = any(
        row.get(key) is not None
        for key in ("reason", "rationale", "description", "coverage_delta",
                    "expected_information_gain", "request", "experiment_request")
    )
    return has_identity and has_content


def _extract_actions(documents: list[tuple[Path, Any]]) -> list[dict[str, Any]]:
    actions: list[dict[str, Any]] = []
    seen: set[str] = set()
    for path, payload in documents:
        for inherited, row in _walk_dicts(payload):
            channel = _row_channel(row, inherited)
            if channel is None or not _looks_like_action(row):
                continue
            action_id = _text(row.get("action_id") or row.get("id"))
            key = f"{channel}:{action_id}" if action_id else canonical_json(row)
            if key in seen:
                continue
            seen.add(key)
            normalized = dict(row)
            normalized["channel"] = channel
            normalized["action_id"] = action_id or f"{channel}:{len(actions) + 1:03d}"
            normalized["_source"] = path
            actions.append(normalized)
    return actions


def _extract_recovery_actions(documents: list[tuple[Path, Any]]) -> list[dict[str, Any]]:
    """Adapt recovery tickets and author drafts to the decision action schema.

    中文：把 recovery ticket 与作者草稿适配成决策行动 schema。
    """
    actions: list[dict[str, Any]] = []
    seen: set[str] = set()
    priority_rank = {"P0": 1, "P1": 2, "P2": 3, "P3": 4}
    for path, row in documents:
        if not isinstance(row, dict):
            continue
        if path.name == "author_request_drafts.jsonl":
            channel = "author_request"
            action_id = _text(row.get("draft_id") or row.get("ticket_id"))
            title = _text(row.get("subject")) or f"作者请求：{row.get('candidate_id')}"
            reason = _text(row.get("body"))
            priority = 3
        elif _text(row.get("ticket_id")):
            if row.get("terminal") is True:
                continue
            if _text(row.get("author_request_draft_id")):
                # The dedicated draft row is the actionable author-request item.
                continue
            state = _text(row.get("recovery_state"))
            if state in {"deferred_source_rights", "deferred_citation_identity_audit"} \
                    or state.startswith("queued_"):
                channel = "online_recovery"
            elif _text(row.get("layer")) == "measurement_reviews":
                channel = "online_recovery" if _text(row.get("priority")) in {"P0", "P1"} \
                    else "author_request"
            else:
                continue
            action_id = _text(row.get("ticket_id"))
            if _text(row.get("layer")) == "annotation_dispositions":
                priority = 1 if state.startswith("queued_") else 2
                title = f"{row.get('priority') or 'P' + str(priority)} {row.get('candidate_id')}（{row.get('annotation_status')}）"
                reasons = row.get("unresolved_reasons") or row.get("actions") or []
                reason = "；".join(_text(item) for item in reasons) if isinstance(reasons, list) \
                    else _text(reasons)
            else:
                title = f"{row.get('priority', '')} {row.get('candidate_id') or row.get('input_id')}".strip()
                reasons = row.get("unresolved_reasons") or []
                reason = "；".join(_text(item) for item in reasons) if isinstance(reasons, list) \
                    else _text(reasons)
                priority = priority_rank.get(_text(row.get("priority")), 3)
        else:
            continue
        key = f"{channel}:{action_id}"
        if not action_id or key in seen:
            continue
        seen.add(key)
        normalized = dict(row)
        normalized.update({
            "channel": channel,
            "action_id": action_id,
            "title": title,
            "reason": reason,
            "priority": priority,
            "_source": path,
        })
        actions.append(normalized)
    return actions or _extract_actions(documents)


def _selection_lists(node: Any) -> Iterator[list[Any]]:
    if isinstance(node, dict):
        for key in ("selected_reactions", "selections", "selection", "selected", "selected_rows",
                    "panel_reactions", "panel", "panel_selection", "selected_panel", "experiments"):
            value = node.get(key)
            if isinstance(value, list):
                yield value
            elif isinstance(value, dict):
                for nested_key in ("reactions", "selected_reactions", "selections", "rows"):
                    if isinstance(value.get(nested_key), list):
                        yield value[nested_key]
        if node.get("selected") is True and _text(node.get("reaction_id")):
            yield [node]
        reports = node.get("reports")
        if isinstance(reports, list):
            selected_ids = {
                _text(value) for value in node.get("selected_reaction_ids", [])
                if isinstance(value, (str, int))
            }
            for report in reports:
                if not isinstance(report, dict):
                    continue
                reaction_id = _text(report.get("reaction_id") or report.get("selected_reaction_id"))
                if report.get("selected") is True or reaction_id in selected_ids:
                    yield [report]
        for value in node.values():
            yield from _selection_lists(value)
    elif isinstance(node, list):
        for value in node:
            yield from _selection_lists(value)


def _resolve_report_path(value: Any, *, output_root: Path, repo_root: Path,
                         source_path: Path) -> Path | None:
    shown = _text(value)
    if not shown:
        return None
    candidate = Path(shown)
    choices = [candidate] if candidate.is_absolute() else [
        source_path.parent / candidate,
        output_root / candidate,
        repo_root / candidate,
    ]
    allowed_roots = (output_root.resolve(), (repo_root / "artifacts" / "reaction-reliability").resolve())
    for choice in choices:
        resolved = choice.resolve()
        if resolved.is_file() and any(resolved.is_relative_to(root) for root in allowed_roots):
            return resolved
    return None


def _merge_report(row: dict[str, Any], *, output_root: Path, repo_root: Path,
                  source_path: Path) -> dict[str, Any]:
    merged = dict(row)
    report = row.get("report") or row.get("pathway_report")
    if not isinstance(report, dict):
        report_path = _resolve_report_path(
            row.get("report_path"), output_root=output_root, repo_root=repo_root,
            source_path=source_path,
        )
        if report_path is not None:
            payload = read_json(report_path)
            reports = payload.get("reports", []) if isinstance(payload, dict) else payload
            if isinstance(reports, list):
                reaction_id = _text(row.get("reaction_id"))
                pathway_id = _text(row.get("pathway_id"))
                report = next(
                    (item for item in reports if isinstance(item, dict)
                     and (not pathway_id or item.get("pathway_id") == pathway_id)
                     and any(r.get("reaction_id") == reaction_id for r in item.get("reactions", [])
                             if isinstance(r, dict))),
                    None,
                )
    if isinstance(report, dict):
        merged = {**report, **{key: value for key, value in row.items() if key != "report"}}
        merged["_report"] = report
    return merged


def _extract_panel(documents: list[tuple[Path, Any]], *, output_root: Path,
                   repo_root: Path) -> list[dict[str, Any]]:
    selected: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    for path, payload in documents:
        direct_selection = isinstance(payload, dict) and _text(payload.get("reaction_id")) and (
            payload.get("selected") is True or "select" in path.name.lower() or "panel" in path.name.lower()
        )
        direct_list = isinstance(payload, list) and any(
            isinstance(row, dict) and _text(row.get("reaction_id")) for row in payload
        ) and ("select" in path.name.lower() or "panel" in path.name.lower())
        values_to_check = [[payload]] if direct_selection else [payload] if direct_list else []
        for values in [*values_to_check, *_selection_lists(payload)]:
            for value in values:
                if not isinstance(value, dict):
                    continue
                row = _merge_report(value, output_root=output_root, repo_root=repo_root,
                                    source_path=path)
                if not _text(row.get("reaction_id")) and isinstance(row.get("next_experiment"), dict):
                    row["reaction_id"] = row["next_experiment"].get("reaction_id")
                    row["enzyme"] = row.get("enzyme") or row["next_experiment"].get("enzyme")
                reaction_id = _text(row.get("reaction_id"))
                if not reaction_id:
                    continue
                pathway_id = _text(row.get("pathway_id"))
                key = (pathway_id or "panel_selected", reaction_id)
                if key in seen:
                    continue
                seen.add(key)
                row["pathway_id"] = pathway_id
                row["reaction_id"] = reaction_id
                row["_source"] = path
                selected.append(row)
    return selected


def _extract_identities(documents: list[tuple[Path, Any]]) -> dict[str, dict[str, Any]]:
    identities: dict[str, dict[str, Any]] = {}
    for path, payload in documents:
        for _, row in _walk_dicts(payload):
            reaction_id = _text(row.get("reaction_id") or row.get("model_reaction_id"))
            if not reaction_id:
                continue
            if not any(key in row for key in ("uniprot", "accession", "substrate_smiles",
                                               "substrate_name", "construct_sequence",
                                               "actual_assayed_chain", "reference_sequence")):
                continue
            normalized = dict(row)
            normalized["_source"] = path
            identities[reaction_id] = normalized
    return identities


def _required_json(path: Path, missing: list[str], label: str) -> tuple[Any, Path] | None:
    if not path.is_file():
        missing.append(label)
        return None
    return read_json(path), path


def _reaction_row(report: dict[str, Any], reaction_id: str) -> dict[str, Any] | None:
    return next(
        (row for row in report.get("reactions", [])
         if isinstance(row, dict) and row.get("reaction_id") == reaction_id),
        None,
    )


def _reliability_match(reports: list[dict[str, Any]], pathway_id: str,
                       reaction_id: str) -> tuple[dict[str, Any], dict[str, Any] | None]:
    exact = [report for report in reports if report.get("pathway_id") == pathway_id
             and _reaction_row(report, reaction_id) is not None]
    route = pathway_id.split("__enzyme_budget_", 1)[0]
    prefixed = [report for report in reports
                if _text(report.get("pathway_id")).split("__enzyme_budget_", 1)[0] == route
                and _reaction_row(report, reaction_id) is not None]
    containing = [report for report in reports if _reaction_row(report, reaction_id) is not None]
    candidates = exact or prefixed or containing
    if not candidates:
        raise ValueError(f"panel reaction is absent from pathway reliability: {reaction_id}")
    return candidates[0], _reaction_row(candidates[0], reaction_id)


def _exact_construct(row: dict[str, Any]) -> tuple[str, str]:
    for key in ("actual_assayed_chain", "construct_sequence", "assayed_chain"):
        sequence = _text(row.get(key)).upper()
        if not sequence:
            continue
        role = _text(
            row.get("construct_sequence_role") or row.get("sequence_role") or row.get("chain_role")
        ).lower()
        if key != "actual_assayed_chain" and any(
            marker in role for marker in ("reference", "representative", "database", "predicted", "alphafold")
        ):
            continue
        if row.get("construct_sequence_is_assayed") is False and key != "actual_assayed_chain":
            continue
        return sequence, f"{key}:{row.get('_source', 'upstream')}"
    return "", ""


def _identity(row: dict[str, Any], resolved: dict[str, Any] | None,
              hda: dict[str, Any] | None) -> dict[str, Any]:
    sources = [item for item in (row, resolved, hda) if item]

    def first(key: str) -> str:
        return next((_text(item.get(key)) for item in sources if _text(item.get(key))), "")

    construct, construct_source = "", ""
    for item in sources:
        construct, construct_source = _exact_construct(item)
        if construct:
            break
    domain = (hda or {}).get("domain") if isinstance(hda, dict) else None
    pair = domain.get("pair", {}) if isinstance(domain, dict) else {}
    if not isinstance(pair, dict):
        pair = {}
    substrate_smiles = first("substrate_smiles") or _text(pair.get("smiles"))
    return {
        "uniprot": first("uniprot") or first("accession"),
        "substrate_name": first("substrate_name"),
        "substrate_smiles": substrate_smiles,
        "construct_sequence": construct,
        "construct_sequence_source": construct_source,
    }


def _request_for(row: dict[str, Any], identity: dict[str, Any], *,
                 reliability_report: dict[str, Any], reliability_reaction: dict[str, Any] | None,
                 index: int) -> tuple[dict[str, Any], dict[str, Any]]:
    pathway_id = _text(row.get("pathway_id")) or _text(reliability_report.get("pathway_id"))
    reaction_id = _text(row.get("reaction_id"))
    enzyme = _text(row.get("enzyme")) or _text((reliability_reaction or {}).get("enzyme"))
    if not enzyme:
        raise ValueError(f"panel reaction has no enzyme identity: {reaction_id}")
    reason = _text(row.get("reason") or row.get("rationale"))
    if not reason:
        reason = _text((reliability_report.get("next_experiment") or {}).get("reason"))
    reason = reason or "Panel-selected reaction; upstream did not provide a more specific rationale."
    reaction = dict(reliability_reaction or {})
    reaction.update({"reaction_id": reaction_id, "enzyme": enzyme})
    report = _RequestReport(
        pathway_id=pathway_id or f"panel_selected_{index:03d}",
        reactions=[reaction],
        next_experiment={"reaction_id": reaction_id, "reason": reason},
    )
    request = request_from_report(report, request_prefix=f"public-research-20261216:{report.pathway_id}")
    request = replace(
        request,
        uniprot=identity["uniprot"],
        substrate_name=identity["substrate_name"],
        substrate_smiles=identity["substrate_smiles"],
        construct_sequence=identity["construct_sequence"],
    )
    payload = asdict(request)
    payload["required_fields"] = list(request.required_fields)
    missing = [key for key in ("uniprot", "substrate_name", "substrate_smiles", "construct_sequence")
               if not _text(payload.get(key))]
    readiness = {
        "request_id": request.request_id,
        "reaction_id": reaction_id,
        "identity_complete": not missing,
        "missing_identity_fields": missing,
        "construct_sequence_source": identity["construct_sequence_source"] or None,
        "execution_authorized": False,
        "status": "draft_request_not_executed",
    }
    return payload, readiness


def _raw_action(row: dict[str, Any], *, channel: str, source: Path,
                reliability_report: dict[str, Any] | None = None,
                reliability_reaction: dict[str, Any] | None = None,
                request_id: str | None = None) -> dict[str, Any]:
    information_gain = _metric(
        row.get("expected_information_gain", row.get("information_gain")),
        label="expected_information_gain",
    )
    title = _text(row.get("title") or row.get("name") or row.get("target"))
    if not title:
        title = f"{CHANNEL_LABELS[channel]}: {_text(row.get('reaction_id') or row.get('action_id'))}"
    rationale = _text(row.get("rationale") or row.get("reason") or row.get("description"))
    if reliability_report and not rationale:
        rationale = _text((reliability_report.get("next_experiment") or {}).get("reason"))
    raw_decisions = row.get("required_owner_decisions") or row.get("owner_decisions") or []
    if isinstance(raw_decisions, (str, dict)):
        raw_decisions = [raw_decisions]
    supplied_alternatives = row.get("alternatives")
    if isinstance(supplied_alternatives, str):
        supplied_alternatives = [supplied_alternatives]
    alternatives = list(supplied_alternatives or DEFAULT_ALTERNATIVES[channel])
    action = {
        "action_id": _text(row.get("action_id") or row.get("id")),
        "channel": channel,
        "title": title,
        "rationale": rationale or "上游未提供更具体理由；保留为待 owner 审核的行动。",
        "upstream_priority": _number(row.get("priority", row.get("rank"))),
        "coverage_delta": _metric(row.get("coverage_delta", row.get("expected_coverage_delta")),
                                  label="coverage_delta"),
        "expected_information_gain": information_gain,
        "cost_effectiveness": _cost_effectiveness(row, information_gain),
        "ood": _ood(row.get("ood"), reliability_reaction, reliability_report),
        "unresolved": _unresolved(row.get("unresolved"), reliability_report, reliability_reaction),
        "alternatives": alternatives,
        "alternatives_basis": "upstream" if supplied_alternatives else "channel_default",
        "stop_rule": _text(row.get("stop_rule")) or DEFAULT_STOP_RULES[channel],
        "stop_rule_basis": "upstream" if _text(row.get("stop_rule")) else "channel_default",
        "required_owner_decisions": list(raw_decisions),
        "claim_boundary": CHANNEL_CLAIM_BOUNDARIES[channel],
        "status": "draft_not_sent" if channel == "author_request" else "planned_not_executed",
        "source_refs": [_text(row.get("_source") or source)],
    }
    if request_id:
        action["experiment_request_id"] = request_id
    if channel == "author_request":
        draft = row.get("draft") or row.get("request") or row.get("message")
        if draft is not None:
            action["draft"] = draft
        action["delivery"] = {
            "status": "draft_only_not_sent",
            "sent": False,
            "send_count": 0,
            "requires_owner_approval": True,
        }
    targets = row.get("targets") or row.get("sources") or row.get("locators")
    if targets is not None:
        action["targets"] = targets
    if channel == "wet_lab":
        action["execution"] = {"status": "not_executed", "experiments_performed": 0}
    return action


def _decision_key(value: Any) -> str:
    if isinstance(value, dict):
        return _text(value.get("decision_id") or value.get("id") or value.get("question"))
    return _text(value)


def _owner_decisions(actions: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, str]]:
    decisions: dict[str, dict[str, Any]] = {}
    mapping: dict[str, str] = {}
    for action in actions:
        channel = action["channel"]
        standard = STANDARD_DECISIONS[channel]
        standard_decision = decisions.setdefault(standard["decision_id"], {
            **standard,
            "status": "pending_owner",
            "applies_to": [],
        })
        if action["action_id"] not in standard_decision["applies_to"]:
            standard_decision["applies_to"].append(action["action_id"])
        if channel == "wet_lab":
            existing = decisions.setdefault(IDENTITY_DECISION["decision_id"], {
                **IDENTITY_DECISION,
                "status": "pending_owner",
                "applies_to": [],
            })
            if action["action_id"] not in existing["applies_to"]:
                existing["applies_to"].append(action["action_id"])
    upstream_questions: set[str] = set()
    for action in actions:
        upstream_questions.update(_decision_key(value) for value in action["required_owner_decisions"]
                                  if _decision_key(value))
    for question in sorted(upstream_questions):
        decision_id = f"owner-upstream-{len([key for key in decisions if key.startswith('owner-upstream-')]) + 1:03d}"
        decisions[decision_id] = {
            "decision_id": decision_id,
            "question": question,
            "options": ["批准", "修改", "暂缓"],
            "status": "pending_owner",
            "applies_to": [action["action_id"] for action in actions
                           if question in {_decision_key(value)
                                           for value in action["required_owner_decisions"]}],
        }
        mapping[question] = decision_id
    for action in actions:
        required = {mapping.get(_decision_key(value), _decision_key(value))
                    for value in action["required_owner_decisions"] if _decision_key(value)}
        required.add(STANDARD_DECISIONS[action["channel"]]["decision_id"])
        if action["channel"] == "wet_lab":
            required.add(IDENTITY_DECISION["decision_id"])
        action["required_owner_decisions"] = sorted(required)
    return list(decisions.values()), mapping


def _priority_key(action: dict[str, Any]) -> tuple[Any, ...]:
    upstream = action["upstream_priority"]
    cost = _number(action["cost_effectiveness"].get("value"))
    gain = _number(action["expected_information_gain"].get("value"))
    return (
        0 if upstream is not None else 1,
        upstream if upstream is not None else CHANNEL_ORDER.index(action["channel"]),
        -(cost if cost is not None else -math.inf),
        -(gain if gain is not None else -math.inf),
        action["action_id"],
    )


def _action_lines(actions: list[dict[str, Any]]) -> dict[str, Any]:
    lines: dict[str, Any] = {}
    for order, channel in enumerate(CHANNEL_ORDER, 1):
        selected = [action for action in actions if action["channel"] == channel]
        lines[channel] = {
            "label": CHANNEL_LABELS[channel],
            "default_order": order,
            "status": "actions_planned" if selected else "no_actions_provided",
            "action_count": len(selected),
            "action_ids": [action["action_id"] for action in selected],
            "coverage_delta": {
                "status": "not_aggregated",
                "reason": "不同行动的覆盖口径可能不同；逐行动值见 actions。",
            },
            "expected_information_gain": {
                "status": "not_aggregated",
                "reason": "信息增益不保证可加；逐行动值见 actions。",
            },
            "cost_effectiveness": {
                "status": "not_aggregated",
                "reason": "成本口径由上游定义；逐行动值见 actions。",
            },
            "ood_unresolved_counts": {
                "ood": sum(action["ood"].get("status") == "ood" for action in selected),
                "unresolved": sum(action["unresolved"].get("status") is True for action in selected),
                "unknown": sum(action["ood"].get("status") in {None, "unknown"}
                               or action["unresolved"].get("status") is None for action in selected),
            },
            "alternatives": DEFAULT_ALTERNATIVES[channel],
            "stop_rule": DEFAULT_STOP_RULES[channel],
            "required_owner_decisions": sorted({
                decision for action in selected for decision in action["required_owner_decisions"]
            }),
            "claim_boundary": CHANNEL_CLAIM_BOUNDARIES[channel],
        }
    return lines


def _base_payload(status: str, inputs: dict[str, Any]) -> dict[str, Any]:
    action_lines = _action_lines([])
    if status == BLOCKED_STATUS:
        for line in action_lines.values():
            line["status"] = "blocked"
    return {
        "schema_version": SCHEMA_VERSION,
        "status": status,
        "generated_at": utc_now(),
        "claim_boundary": GLOBAL_CLAIM_BOUNDARY,
        "inputs": inputs,
        "missing_inputs": [],
        "invalid_inputs": [],
        "action_lines": action_lines,
        "actions": [],
        "experiment_requests": [],
        "request_readiness": [],
        "owner_decisions": [],
        "result_channel": {
            "type": "biocandidate.closed_loop.ExperimentResult",
            "entrypoint": "biocandidate.closed_loop.run_cycle",
            "fields": [field.name for field in fields(ExperimentResult)],
            "required_fields": [
                field.name for field in fields(ExperimentResult)
                if field.name != "synthetic"
            ],
            "validation": [
                "request_id and reaction_id must match the request",
                "construct_sequence and substrate_smiles must match the request",
                "pH, temperature, buffer and enzyme concentration are required",
                "source, date and operator_or_lab provenance are required",
                "the frozen prior is scored before any update",
            ],
            "synthetic_results_allowed_for_real_run": False,
            "results_generated_by_this_module": 0,
            "claim_boundary": RESULT_CHANNEL_BOUNDARY,
        },
        "governance": {
            "network_requests": 0,
            "author_requests_sent": 0,
            "wet_experiments_performed": 0,
            "new_admissions": 0,
            "writes_configs": False,
            "calls_finalize": False,
            "modifies_frozen_files": False,
            "uses_locked_lane_records": False,
            "execution_authorized": False,
        },
    }


def _file_records(paths: Iterable[Path], *, root: Path) -> list[dict[str, Any]]:
    records: dict[str, dict[str, Any]] = {}
    for path in paths:
        identity = file_identity(path, root=root)
        records[identity["path"]] = identity
    return [records[key] for key in sorted(records)]


def _write_markdown(path: Path, text: str) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text.rstrip() + "\n", encoding="utf-8")
    os.replace(temporary, path)


def _display_metric(metric: dict[str, Any]) -> str:
    value = metric.get("value")
    if value is None:
        return "未量化"
    return f"{value} ({metric.get('unit') or 'upstream_unit'})"


def _markdown(payload: dict[str, Any]) -> str:
    lines = [
        "# 公开研究 NEXT_ACTIONS",
        "",
        f"生成时间：{payload['generated_at']}。",
        f"状态：**{payload['status']}**。",
        "",
        "> 本报告只汇总行动与请求，不发送作者请求、不执行湿实验、不写正式账本。",
        "",
    ]
    if payload["status"] == BLOCKED_STATUS:
        lines += ["## 阻塞输入", ""]
        for item in payload["missing_inputs"]:
            lines.append(f"- 缺失：{item}")
        for item in payload["invalid_inputs"]:
            lines.append(f"- 无效：{item}")
        lines += [
            "",
            "未生成行动或实验请求；等待上游工件补齐后由主代理重新运行。",
            "",
        ]
    else:
        lines += ["## 三条行动线", "", "| 顺序 | 行动线 | 行动数 | 状态 |", "| --- | --- | ---: | --- |"]
        for channel in CHANNEL_ORDER:
            line = payload["action_lines"][channel]
            lines.append(
                f"| {line['default_order']} | {line['label']} | {line['action_count']} | {line['status']} |"
            )
        lines += [
            "",
            "## 优先行动",
            "",
            "| 优先级 | 行动线 | 行动 | 理由 | coverage delta | 信息增益 | 成本效益 | OOD | unresolved |",
            "| ---: | --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        shown_actions = payload["actions"][:50]
        if len(payload["actions"]) > len(shown_actions):
            lines += ["", f"仅展示前 {len(shown_actions)} 条；完整 {len(payload['actions'])} 条见 `next_actions.json`。", ""]
        for action in shown_actions:
            rationale = action["rationale"].replace("|", "\\|").replace("\n", " ")
            lines.append(
                f"| {action['priority']} | {CHANNEL_LABELS[action['channel']]} | {action['title']} | "
                f"{rationale} | {_display_metric(action['coverage_delta'])} | "
                f"{_display_metric(action['expected_information_gain'])} | "
                f"{_display_metric(action['cost_effectiveness'])} | {action['ood'].get('status')} | "
                f"{action['unresolved'].get('status')} |"
            )
        lines += ["", "## 行动细节", ""]
        for action in shown_actions:
            lines += [
                f"### {action['priority']}. {action['title']}",
                "",
                f"- 行动 ID：`{action['action_id']}`",
                f"- 理由：{action['rationale']}",
                f"- 替代方案：{'；'.join(action['alternatives'])}",
                f"- 停止规则：{action['stop_rule']}",
                f"- 所需 owner 决策：{', '.join(action['required_owner_decisions'])}",
                f"- 声明边界：{action['claim_boundary']}",
                "",
            ]
        lines += [
            "## Closed-loop 实验请求",
            "",
            "| request_id | pathway | reaction | enzyme | 身份完整 | 缺失字段 |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
        readiness = {row["request_id"]: row for row in payload["request_readiness"]}
        for request in payload["experiment_requests"]:
            state = readiness[request["request_id"]]
            lines.append(
                f"| `{request['request_id']}` | {request['pathway_id']} | {request['reaction_id']} | "
                f"{request['enzyme']} | {state['identity_complete']} | "
                f"{', '.join(state['missing_identity_fields']) or '—'} |"
            )
        if not payload["experiment_requests"]:
            lines.append("| — | — | — | — | — | 未选择反应 |")
        lines += [
            "",
            "真实结果仍须通过 `ExperimentResult` → `closed_loop.validate_result` → "
            "`closed_loop.run_cycle` 通道提交；本模块未生成结果。",
            "",
            "## Owner 决策",
            "",
        ]
        for decision in payload["owner_decisions"]:
            lines.append(
                f"- `{decision['decision_id']}`（{decision['status']}）：{decision['question']}"
            )
        if not payload["owner_decisions"]:
            lines.append("- 无。")
    lines += [
        "",
        "## 声明边界",
        "",
        payload["claim_boundary"],
        "",
        "## 治理检查",
        "",
        "- 网络请求 0；作者请求发送 0；湿实验执行 0；新增准入 0。",
        "- 不写 `configs/`，不调用 `finalize()`，不修改 38 个冻结文件，不使用 locked-lane 记录。",
        "",
    ]
    return "\n".join(lines)


def _persist(output_root: Path, payload: dict[str, Any]) -> dict[str, Any]:
    next_dir = Path(output_root) / "next"
    next_dir.mkdir(parents=True, exist_ok=True)
    write_json(next_dir / "next_actions.json", payload)
    _write_markdown(next_dir / "NEXT_ACTIONS_CN.md", _markdown(payload))
    return payload


def _blocked(output_root: Path, inputs: dict[str, Any], *, missing: list[str],
             invalid: list[str] | None = None) -> dict[str, Any]:
    payload = _base_payload(BLOCKED_STATUS, inputs)
    payload["missing_inputs"] = sorted(set(missing))
    payload["invalid_inputs"] = list(invalid or [])
    payload["blocker"] = "missing_required_inputs" if missing else "invalid_required_inputs"
    payload["reason"] = "；".join([*payload["missing_inputs"], *payload["invalid_inputs"]])
    return _persist(output_root, payload)


def _run_impl(output_root: Path, repo_root: Path) -> dict[str, Any]:
    output_root = Path(output_root).resolve()
    repo_root = Path(repo_root).resolve()
    inputs: dict[str, Any] = {}
    missing: list[str] = []

    panel_documents = _read_workflow_documents(output_root, "panel", ("panel_",))
    recovery_documents = _read_workflow_documents(
        output_root, "recovery", ("recovery_", "author_request_")
    )
    sequence_documents = _read_documents(output_root / "sequence_resolution")
    sequence_summary = output_root / "next" / "sequence_summary.json"
    if sequence_summary.is_file():
        sequence_documents.append((sequence_summary, read_json(sequence_summary)))
    if not panel_documents:
        missing.append("panel")
    if not recovery_documents:
        missing.append("recovery")
    if not sequence_documents:
        missing.append("sequence_resolution")

    reliability_input = _required_json(
        repo_root / "artifacts" / "reaction-reliability" / "pathways"
        / "10h2da_pathway_reliability.json",
        missing,
        "pathway_reliability",
    )
    hda_input = _required_json(
        output_root / "hda" / "candidate_matrix.json", missing, "hda_candidate_matrix"
    )
    literature_input = _required_json(
        output_root / "literature" / "bias_report.json", missing, "literature_bias_report"
    )

    inputs["workflow_artifacts"] = {
        "panel": _file_records((path for path, _ in panel_documents), root=output_root),
        "recovery": _file_records((path for path, _ in recovery_documents), root=output_root),
        "sequence_resolution": _file_records(
            (path for path, _ in sequence_documents), root=output_root
        ),
    }
    for label, item in (("pathway_reliability", reliability_input),
                        ("hda_candidate_matrix", hda_input),
                        ("literature_bias_report", literature_input)):
        inputs[label] = file_identity(item[1], root=repo_root) if item else {"status": "missing"}

    if missing:
        return _blocked(output_root, inputs, missing=missing)

    try:
        selected = _extract_panel(panel_documents, output_root=output_root, repo_root=repo_root)
        if selected:
            full_sequence = output_root / "next" / "sequence_resolution.jsonl"
            if full_sequence.is_file() and all(path != full_sequence for path, _ in sequence_documents):
                sequence_documents.extend((full_sequence, row) for row in read_jsonl(full_sequence))
        recovery_actions = _extract_recovery_actions(recovery_documents)
        sequence_actions = _extract_actions(sequence_documents)
        panel_blocked = not selected
        if panel_blocked and not recovery_actions and not sequence_actions:
            return _blocked(
                output_root, inputs,
                missing=["panel: no selected_reactions/selections rows"],
            )
        identities = _extract_identities(sequence_documents)
        reliability_payload = reliability_input[0]
        reliability_reports = reliability_payload.get("reports") if isinstance(reliability_payload, dict) else None
        if not isinstance(reliability_reports, list) or not reliability_reports:
            raise ValueError("pathway_reliability.reports must be a non-empty list")
        hda_payload = hda_input[0]
        hda_candidates = hda_payload.get("candidates") if isinstance(hda_payload, dict) else None
        if not isinstance(hda_candidates, list):
            raise ValueError("hda_candidate_matrix.candidates must be a list")
        hda_by_reaction = {
            _text(row.get("model_reaction_id") or row.get("reaction_id")): row
            for row in hda_candidates if isinstance(row, dict)
            and _text(row.get("model_reaction_id") or row.get("reaction_id"))
        }
        literature_payload = literature_input[0]
        if not isinstance(literature_payload, dict):
            raise ValueError("literature_bias_report must be an object")

        raw_actions = [
            _raw_action(row, channel=row["channel"], source=row["_source"])
            for row in [*recovery_actions, *sequence_actions]
            if row["channel"] in {"online_recovery", "author_request"}
        ]
        requests: list[dict[str, Any]] = []
        readiness: list[dict[str, Any]] = []
        panel_reaction_ids: set[str] = set()
        for index, row in enumerate(selected, 1):
            reaction_id = row["reaction_id"]
            panel_reaction_ids.add(reaction_id)
            report, reaction = _reliability_match(
                reliability_reports, row["pathway_id"], reaction_id
            )
            identity = _identity(row, identities.get(reaction_id), hda_by_reaction.get(reaction_id))
            request, request_state = _request_for(
                row, identity, reliability_report=report, reliability_reaction=reaction, index=index
            )
            requests.append(request)
            readiness.append(request_state)
            wet_row = dict(row)
            wet_row["action_id"] = f"wet-lab:{reaction_id}"
            wet_row["channel"] = "wet_lab"
            wet_row["_source"] = row["_source"]
            raw_actions.append(_raw_action(
                wet_row, channel="wet_lab", source=row["_source"],
                reliability_report=report, reliability_reaction=reaction,
                request_id=request["request_id"],
            ))
        for row in recovery_actions:
            if row["channel"] == "wet_lab" and _text(row.get("reaction_id")) in panel_reaction_ids:
                continue
            raw_actions.append(_raw_action(row, channel="wet_lab", source=row["_source"]))

        unique: dict[str, dict[str, Any]] = {}
        for action in raw_actions:
            unique.setdefault(action["action_id"], action)
        actions = sorted(unique.values(), key=_priority_key)
        for priority, action in enumerate(actions, 1):
            action["priority"] = priority
        owner_decisions, _ = _owner_decisions(actions)

        payload = _base_payload("partial" if panel_blocked else READY_STATUS, inputs)
        payload.update({
            "actions": actions,
            "panel_status": {
                "status": "blocked" if panel_blocked else "selected",
                "reason": "No candidate passed the hard panel constraints." if panel_blocked else None,
            },
            "action_lines": _action_lines(actions),
            "experiment_requests": requests,
            "request_readiness": readiness,
            "owner_decisions": owner_decisions,
            "ranking_basis": (
                "Explicit upstream priority/rank first; then channel order "
                "(online, author, wet lab), cost effectiveness, expected information gain and action id. "
                "This is a transparent triage order, not a scientific effect estimate."
            ),
            "coverage_context": {
                "source": "literature/bias_report.json",
                "counts": literature_payload.get("counts", {}),
                "actual_chain": literature_payload.get("actual_chain", {}),
                "route3": literature_payload.get("route3", {}),
                "claim_boundary": "Historical review counts are context, not new admissions or guaranteed recovery.",
            },
            "reliability_context": {
                "source": inputs["pathway_reliability"]["path"],
                "claim_boundary": reliability_payload.get("claim_boundary"),
                "report_count": len(reliability_reports),
                "ood_prior_mean": reliability_payload.get("ood_prior_mean"),
                "flux_requirement_mmol_gdw_h": reliability_payload.get("flux_requirement_mmol_gdw_h"),
            },
            "execution_authorized": False,
            "next_step": "Owner reviews pending decisions; no action is executed by this module.",
        })
        return _persist(output_root, payload)
    except (OSError, ValueError, TypeError, KeyError, json.JSONDecodeError) as error:
        return _blocked(
            output_root, inputs, missing=[],
            invalid=[f"{type(error).__name__}: {error}"],
        )


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Build ``next`` actions, or persist an explicit blocked report.

    中文：生成下一步行动报告；必需输入缺失或无效时返回 blocked，不伪造行动。
    """
    try:
        return _run_impl(Path(output_root), Path(repo_root))
    except (OSError, ValueError, TypeError, KeyError, json.JSONDecodeError) as error:
        return _blocked(
            Path(output_root), {"workflow_artifacts": {}}, missing=[],
            invalid=[f"{type(error).__name__}: {error}"],
        )


__all__ = ["run"]
