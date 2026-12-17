"""HTTP-facing functions for the laboratory pages.

Each method takes parsed JSON (or query parameters) and returns ``(status,
payload)``; the workbench server does the socket work. Every write goes through
the store, so nothing here can bypass the event log, and every record passes
through :mod:`biocandidate.lab.checks` before it can be called usable.

Role rules are enforced here, not in the page: an experimenter may upload and
read, but cannot create campaigns (that fixes a lane), change a lane, attach
evidence, or run the integrity check. On loopback the server treats the user as
the owner.

中文：实验室页面的 HTTP 处理函数。每个写入都经过存储（因而都进事件日志），
每条记录都先过检查模块。角色规则在这里强制执行，而不是靠页面：
实验员可以上传和查看，但不能建 campaign（那会确定数据流）、改数据流、
附加证据或运行完整性检查。
"""

from __future__ import annotations

import base64
import json
import time
from pathlib import Path
from typing import Any, Sequence
from urllib.parse import unquote

from . import checks, export, homology, ingest, ledger, retrain, template
from .scoring import Predictor, Scorer
from .store import LabStore, NotFound, StoreError, file_sha256

JSON = "application/json; charset=utf-8"
LEVEL_GUIDE = {
    "fitted": {"name": "已拟合的 kcat / Km", "tables": ["记录"],
               "hint": "你自己拟合好了，只填结果。系统只检查门槛，无法复核拟合。"},
    "rates": {"name": "初速表", "tables": ["记录", "初速"],
              "hint": "填各底物浓度的初速和活性酶浓度，系统做质控、拟合 Km / kcat。"},
    "raw": {"name": "仪器原始时间序列", "tables": ["记录", "板图", "时间序列"],
            "hint": "上传酶标仪导出的时间 × 孔位表，系统自动选线性窗、算初速、拟合；提交前可调整窗口。"},
}
LANE_GUIDE = {
    "learning": {
        "name": "学习流",
        "hint": "入库时由当时的工作模型打分，立刻看到「预测 vs 实测」，随后进入下一版模型的训练集。",
    },
    "locked": {
        "name": "基准锁定",
        "hint": "属于正式评测（v2 队列、F1A 裁决、panel）。只反馈质控结果，不显示任何预测或残差，"
                "不进入工作模型训练，直到 owner 在该协议的最终评测后解锁。",
    },
}


class NoRoute(LookupError):
    """A path the API does not serve.

    中文：API 不提供服务的路径。
    """


class LabApi:
    """The laboratory endpoints of the workbench.

    中文：工作台的实验室端点。
    """

    def __init__(self, root: Path | str, store: LabStore | None = None,
                 predictor: Predictor | None = None, repo_root: Path | str | None = None,
                 engine: retrain.Engine | None = None) -> None:
        self.root = Path(root).resolve()
        self.repo_root = Path(repo_root or self.root.parent).resolve()
        self.store = store or LabStore(self.root)
        #: whether MMseqs2 can be run here, looked for on the first ask and kept
        self._tool: dict[str, Any] | None = None
        self._tool_at = 0.0
        # Without a predictor nothing can be scored; records then wait for one
        # and the page says so, instead of uploads failing.
        self.scorer: Scorer | None = None
        # Retraining needs both the model and the development corpus behind
        # the engine; without either the page says retraining is not set up.
        self.retrainer: retrain.Retrainer | None = None
        if predictor is not None:
            self.scorer = Scorer(self.store, predictor, repo_root=self.repo_root)
            if engine is not None:
                self.retrainer = retrain.Retrainer(
                    self.store, self.scorer, engine, repo_root=self.scorer.repo_root)

    # --- dispatch -------------------------------------------------------------

    def handle(self, method: str, path: str, query: dict[str, list[str]] | None = None,
               body: bytes = b"", actor: str = "owner") -> tuple[int, Any, str]:
        """Route one request. Returns ``(status, payload, content_type)``.

        中文：路由一个请求，返回 (状态码, 内容, 媒体类型)。
        """
        query = query or {}
        path = path.rstrip("/") or "/"
        try:
            return self._route(method, path, query, body, actor)
        except NoRoute as error:
            return 404, {"error": str(error)}, JSON
        except NotFound as error:
            return 404, {"error": str(error)}, JSON
        except PermissionError as error:
            return 403, {"error": str(error)}, JSON
        except ingest.IngestError as error:
            return 400, {"error": str(error)}, JSON
        except StoreError as error:
            return 409, {"error": str(error)}, JSON
        except homology.HomologyUnavailable as error:
            return 409, {"error": str(error)}, JSON
        except json.JSONDecodeError as error:
            return 400, {"error": f"invalid JSON: {error}"}, JSON
        except (KeyError, TypeError, ValueError) as error:
            return 400, {"error": f"{type(error).__name__}: {error}"}, JSON

    def _route(self, method: str, path: str, query: dict[str, list[str]], body: bytes,
               actor: str) -> tuple[int, Any, str]:
        if path.startswith("/api/lab"):
            rest = path[len("/api/lab"):]
            return self._api(method, rest, query, body, actor)
        raise NoRoute(f"no route for {path}")

    def _api(self, method: str, rest: str, query: dict[str, list[str]], body: bytes,
             actor: str) -> tuple[int, Any, str]:
        parts = [unquote(part) for part in rest.split("/") if part]
        data: dict[str, Any] = {}
        if body:
            parsed = json.loads(body.decode("utf-8"))
            if not isinstance(parsed, dict):
                raise ValueError("request body must be a JSON object")
            data = parsed
        head = parts[0] if parts else ""
        if method == "GET" and head == "meta":
            return 200, self.meta(actor), JSON
        if method == "GET" and head == "template":
            content, media, filename = self.download_template(_one(query, "mode", "fitted"))
            if _one(query, "download"):
                return 200, content, media
            return 200, {"filename": filename, "media_type": media,
                         "content_b64": base64.b64encode(content).decode()}, JSON
        if method == "GET" and head == "export":
            # a staging bundle for the governed admission process; built in memory
            content, _ = export.build(self.store, _one(query, "campaign_id"))
            return 200, content, "application/zip"
        if head == "campaigns":
            if method == "GET":
                return 200, {"campaigns": self.store.list_campaigns()}, JSON
            if method == "POST":
                self._owner(actor, "创建 campaign")
                campaign = self.store.create_campaign(
                    str(data.get("campaign_id", "")), str(data.get("program", "")),
                    data.get("lane"), str(data.get("note", "")), actor)
                return 201, {"campaign": campaign}, JSON
        if method == "POST" and head == "campaign-lane":
            self._owner(actor, "更改数据流")
            campaign = self.store.set_campaign_lane(
                str(data.get("campaign_id", "")), str(data.get("lane", "")), actor,
                str(data.get("reason", "")))
            return 200, {"campaign": campaign}, JSON
        if method == "POST" and head in ("preview", "submit"):
            return self._intake(head == "submit", data, actor)
        if method == "POST" and head == "score-pending":
            return 200, self._report(self.score_pending()), JSON
        if method == "GET" and head == "ledger":
            return 200, self.error_ledger(), JSON
        if head == "homology":
            if method == "GET":
                return 200, {"homology": self.homology_status()}, JSON
            if method == "POST":
                self._owner(actor, "运行同源预筛")
                return 200, {"homology": homology.prescreen(
                    self.store, repo_root=self.repo_root, actor=actor,
                    campaign_id=_one(data, "campaign_id") or None)}, JSON
        if method == "GET" and head == "models":
            return 200, self.models(), JSON
        if head == "retrain":
            if method == "GET":
                return 200, {"retrain": self.retrain_status()}, JSON
            if method == "POST" and len(parts) == 2 and parts[1] == "start":
                self._owner(actor, "启动重训")
                return 202, {"started": self._retrain().start(actor, manual=True)}, JSON
            if method == "POST" and len(parts) == 2 and parts[1] == "settings":
                self._owner(actor, "更改重训设置")
                return 200, {"settings": self._retrain().set_settings(data, actor)}, JSON
        if method == "POST" and head == "model-activate":
            self._owner(actor, "切换工作模型版本")
            model = self._retrain().activate(str(data.get("version", "")),
                                             str(data.get("note", "")), actor)
            return 200, {"model": model, "active": self.models()["active"]}, JSON
        if head == "records" and method == "GET":
            if len(parts) == 1:
                return 200, {"records": self.store.list_records(
                    campaign_id=_one(query, "campaign_id"), status=_one(query, "status"),
                    program=_one(query, "program"), lane=_one(query, "lane"))}, JSON
            if len(parts) == 2:
                return 200, self.store.get(parts[1]), JSON
        if (method == "POST" and len(parts) == 3 and head == "records"
                and parts[2] == "annotate"):
            self._owner(actor, "附加证据")
            return 200, self.store.annotation(parts[1], str(data.get("kind", "")),
                                              data.get("payload") or {}, actor), JSON
        if method == "GET" and len(parts) == 2 and head == "attachments":
            return self._attachment(parts[1])
        if method == "GET" and head == "verify":
            self._owner(actor, "完整性检查")
            return 200, self.store.verify(), JSON
        if method == "GET" and head == "fields":
            return 200, {"fields": template.field_guide(_one(query, "mode", "fitted")),
                         "record_fields": list(ingest.RECORD_FIELDS)}, JSON
        raise NoRoute(f"no route for {method} /api/lab/{rest}")

    @staticmethod
    def _owner(actor: str, action: str) -> None:
        if actor != "owner":
            raise PermissionError(f"「{action}」只有 owner 可以做（当前角色：{actor}）")

    # --- endpoints ------------------------------------------------------------

    def meta(self, actor: str) -> dict[str, Any]:
        """Everything the page needs before its first request.

        中文：页面第一次请求前需要的全部信息。
        """
        integrity = self.store.verify()
        return {
            "actor": actor,
            "programs": {name: program.as_dict() for name, program in checks.PROGRAMS.items()},
            "lanes": LANE_GUIDE,
            "levels": LEVEL_GUIDE,
            "working_thresholds": checks.WORKING,
            "reason_codes": list(checks.REASON_CODES),
            "store": self.store.stats(),
            "root": str(self.root),
            "integrity": integrity,
            "claim_boundary": (
                "这里的一切都是决策辅助与工程反馈：检查通过只表示记录可用于工作模型或满足协议门槛，"
                "不是对测量值的科学认证；工作模型的指标不进入任何受冻结协议约束的结论。"
            ),
            "scoring": self.models(),
        }

    # --- predict-then-learn ---------------------------------------------------

    def models(self) -> dict[str, Any]:
        """The working-model lineage as it stands: what is active, and what waits for it.

        中文：工作模型版本线的现状：当前生效的版本，以及在等它的记录数。
        """
        if self.scorer is None:
            return {"configured": False, "active": None, "available": False,
                    "error": "这台服务器没有接入工作模型：记录照常入库，只是不打分。",
                    "waiting": 0, "ineligible": 0, "history": []}
        return {"configured": True, **self.scorer.status()}

    def score_pending(self) -> dict[str, Any]:
        """Score what has piled up; any signed-in role may ask, it only ever adds scores.

        中文：补打分。任何已登录角色都可以触发，它只会给学习流的合格记录补上打分。
        """
        if self.scorer is None:
            raise StoreError("这台服务器没有接入工作模型")
        report = self.scorer.catch_up()
        # records that were only waiting for a model may be what a run needed
        if report["scored"] and self.retrainer is not None:
            report["retrain"] = self.retrainer.maybe_start()
        return report

    def homology_status(self) -> dict[str, Any]:
        """Whether MMseqs2 can run here, and how much of the store has been screened.

        中文：这里能否运行 MMseqs2，以及库中已有多少记录做过预筛。
        """
        if self._tool is None or (not self._tool.get("available") and time.monotonic() - self._tool_at > 300):
            # looked for again until it is found, at most every five minutes:
            # the tool may be installed later, and probing it is not free
            self._tool = homology.available()
            self._tool_at = time.monotonic()
        return {"tool": self._tool, "reference": homology.REFERENCE,
                "reference_present": (self.repo_root / homology.REFERENCE).is_file(),
                "annotated": homology.annotated(self.store), "thresholds": homology.THRESHOLDS}

    def retrain_status(self) -> dict[str, Any]:
        """What retraining is waiting for, what is running, and what has run.

        中文：重训还在等什么、正在跑什么、跑过什么。
        """
        if self.retrainer is None:
            return {"configured": False, "running": None, "runs": [], "plan": None,
                    "error": "这台服务器没有接入重训：它需要工作模型，也需要先验训练时用的开发语料"}
        return self.retrainer.status()

    def _retrain(self) -> retrain.Retrainer:
        if self.retrainer is None:
            raise StoreError("这台服务器没有接入重训")
        return self.retrainer

    def error_ledger(self) -> dict[str, Any]:
        """The error ledger next to the model lineage it describes.

        中文：误差账本，连同它描述的模型版本线。
        """
        return {**ledger.build(self.store), "models": self.models()}

    @staticmethod
    def _report(report: dict[str, Any]) -> dict[str, Any]:
        """A scoring report in the words the page shows.

        中文：把打分报告转成页面显示的文字。
        """
        if report.get("error"):
            text = f"工作模型暂时无法运行，记录已入库、继续等待打分：{report['error']}"
        elif report.get("failed"):
            text = "有些记录没有得到打分：" + "；".join(
                f"{record_id}（{reason}）" for record_id, reason in report["failed"].items())
        else:
            text = None
        return {**report, "message": text}

    def _intake(self, store: bool, data: dict[str, Any], actor: str
                ) -> tuple[int, dict[str, Any], str]:
        mode = str(data.get("mode", "fitted"))
        campaign_id = str(data.get("campaign_id", "")).strip()
        if not campaign_id:
            raise ValueError("请先选择 campaign")
        campaign = self.store.get_campaign(campaign_id)
        if campaign is None:
            raise NotFound(f"campaign「{campaign_id}」不存在；请先创建")
        files = data.get("files") or []
        if not isinstance(files, list) or not files:
            raise ValueError("没有收到文件")
        if not all(isinstance(item, dict) for item in files):
            raise ValueError("files 里的每一项都必须是 {name, b64} 或 {name, text}")
        window = data.get("window") or None
        forced = data.get("forced") or None
        if window is not None and not isinstance(window, dict):
            raise ValueError("window 必须是对象，例如 {\"r2_min\": 0.995}")
        if forced is not None and not (
                isinstance(forced, dict)
                and all(isinstance(span, (list, tuple)) and len(span) == 2 for span in forced.values())):
            raise ValueError("forced 必须是 {孔位: [起始下标, 结束下标]}")
        try:
            upload = ingest.parse_upload(files, mode=mode)
            bundles = ingest.build_bundles(upload, mode=mode, window=window, forced=forced)
        except ingest.IngestError as error:
            if store:
                self.store.note_rejected_upload(
                    _file_meta(files), campaign_id, mode, str(error), actor)
            raise
        # evaluated exactly as submit will store them, against the store and
        # against the rows before them in this upload
        evaluations, existing, prepared = self.store.evaluate(bundles, campaign_id)
        if not store:
            records = [
                {**bundle, "record_id": None, "already_stored": existing[index],
                 "evaluation": evaluations[index], "evaluation_at_upload": evaluations[index],
                 "attachments": [], "annotations": []}
                for index, bundle in enumerate(prepared)]
            return 200, {"stored": False, "campaign": campaign, "upload_warnings": upload.warnings,
                         "files": upload.files, "records": records}, JSON
        stored = self.store.submit(
            prepared, evaluations, upload.files, campaign_id, mode, actor,
            file_bodies=[ingest._file_bytes(item) for item in files])
        # predict-then-learn: the rows just stored are scored now, by the
        # version active now, and never again. A preview never predicts.
        scoring = self._report(self.scorer.score(stored)) if self.scorer is not None else None
        if scoring and scoring["scored"]:
            stored = [self.store.get(view["record_id"]) for view in stored]
        # new scored records may be what the next run was waiting for; the
        # training itself happens in the background, never in this request
        trigger = None
        if scoring and scoring["scored"] and self.retrainer is not None:
            trigger = self.retrainer.maybe_start()
        return 201, {"stored": True, "campaign": campaign, "upload_warnings": upload.warnings,
                     "files": upload.files, "records": stored, "scoring": scoring,
                     "retrain": trigger}, JSON

    def download_template(self, mode: str) -> tuple[bytes, str, str]:
        """The template workbook of one granularity as ``(bytes, media_type, filename)``.

        中文：一种上传粒度的模板文件：(内容, 媒体类型, 文件名)。
        """
        return template.build_template(mode)

    def _attachment(self, digest: str) -> tuple[int, bytes, str]:
        path = self.store.attachment_path(digest)
        return 200, path.read_bytes(), "application/octet-stream"


def _one(query: dict[str, list[str]], name: str, default: str | None = None) -> str | None:
    values = query.get(name)
    if isinstance(values, str):      # accepted for callers that skip parse_qs
        return values or default
    return values[0] if values else default


def _file_meta(files: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    """Name, size, and hash of each uploaded file, computed here when the
    parser stopped before recording them.

    中文：每个上传文件的名称、大小与哈希；解析器提前终止时在这里补算。
    """
    out = []
    for item in files:
        try:
            body = ingest._file_bytes(item)
            out.append({"name": item.get("name"), "size_bytes": len(body),
                        "sha256": file_sha256(body)})
        except ingest.IngestError:
            out.append({"name": item.get("name")})
    return out
