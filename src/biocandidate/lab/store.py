"""Append-only storage for laboratory records, with a hash-chained event log.

Nothing here is ever updated or deleted. A record keeps the bytes it had when
it was uploaded, bound to a SHA256 of its content, and every change in the
store is an event whose hash chains to the previous one inside the same
SQLite transaction. The chain lives in the database (so it commits atomically
with the data) and is mirrored to ``journal/*.jsonl`` for human audit;
:meth:`LabStore.verify` recomputes both.

A record's *current* standing is not stored. Whether a measurement now passes
its gates depends on what arrived later (a third batch, a homology result), so
:meth:`LabStore.list_records` re-evaluates the frozen content against the live
context. What the experimenter saw at upload time is kept unchanged in the
payload.

The store writes only under its own ``root`` (``artifacts/lab-intake``). It has
no code path into ``configs/`` or the canonical admission ledger.

中文：实验室记录的只追加存储与哈希链事件日志。记录永不更新或删除，内容以 SHA256
绑定；每次变更都是一条与前一事件哈希相连的事件，和数据在同一事务中提交，并镜像为
可人工审查的 JSONL。记录的「当前是否合格」不落库，而是读取时用最新上下文对冻结
内容重新评估。本存储只写自己的根目录，没有通向 configs/ 或正式账本的代码路径。
"""

from __future__ import annotations

import hashlib
import json
import math
import sqlite3
import threading
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

from . import checks

SCHEMA_VERSION = 2
GENESIS = "0" * 64
#: The parts of a bundle that the content hash covers (see :func:`content_of`).
#: Everything else in the payload is derived bookkeeping.
CONTENT_KEYS = ("record", "fit", "kcat", "log10_kcat", "points", "wells", "computed",
                "errors", "warnings")
ACTORS = ("owner", "lab", "system")


class StoreError(ValueError):
    """A request the store refuses rather than record.

    中文：存储拒绝记录的请求。
    """


class NotFound(StoreError):
    """A request naming a campaign, record, or attachment that does not exist.

    中文：请求指向的 campaign、记录或附件不存在。
    """


def canonical_json(payload: Any) -> str:
    return json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":"),
                      allow_nan=False)


def payload_sha256(payload: Any) -> str:
    return hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def file_sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def content_of(bundle: dict[str, Any]) -> dict[str, Any]:
    """What one record is, for both its content hash and its storage.

    The lane is left out on purpose. It is a property of the campaign that an
    owner decision can change, and the same measurement sent again after such a
    decision is still the same record; the lane a record arrived under is kept
    in its own column.

    中文：一条记录的内容，哈希与存储共用。lane 有意不计入：它是 campaign 的属性，
    可能因 owner 的决定而变，之后重传的同一条测量仍是同一条记录；入库时的 lane 另存一列。
    """
    record = {name: value for name, value in bundle["record"].items() if name != "lane"}
    return {**{key: bundle.get(key) for key in CONTENT_KEYS}, "record": record}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _cv_percent(values: Sequence[float]) -> float | None:
    if len(values) < 2:
        return None
    mean = sum(values) / len(values)
    if mean == 0:
        return None
    variance = sum((value - mean) ** 2 for value in values) / (len(values) - 1)
    return 100.0 * math.sqrt(variance) / abs(mean)


_SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS events (
    seq INTEGER PRIMARY KEY,
    ts TEXT NOT NULL,
    actor TEXT NOT NULL,
    action TEXT NOT NULL,
    subject TEXT NOT NULL,
    payload TEXT NOT NULL,
    payload_sha256 TEXT NOT NULL,
    prev_hash TEXT NOT NULL,
    hash TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS campaigns (
    campaign_id TEXT PRIMARY KEY,
    program TEXT NOT NULL,
    lane TEXT NOT NULL,
    note TEXT NOT NULL,
    created_at TEXT NOT NULL,
    created_by TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS uploads (
    upload_id TEXT PRIMARY KEY,
    ts TEXT NOT NULL,
    actor TEXT NOT NULL,
    campaign_id TEXT NOT NULL,
    mode TEXT NOT NULL,
    files TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS records (
    record_id TEXT PRIMARY KEY,
    measurement_id TEXT NOT NULL,
    campaign_id TEXT NOT NULL,
    program TEXT NOT NULL,
    lane TEXT NOT NULL,
    condition_key TEXT NOT NULL,
    sequence_sha256 TEXT NOT NULL,
    upload_id TEXT NOT NULL,
    created_at TEXT NOT NULL,
    created_by TEXT NOT NULL,
    content_sha256 TEXT NOT NULL,
    status TEXT NOT NULL,
    working_ready INTEGER NOT NULL,
    protocol_ready INTEGER NOT NULL,
    reason_codes TEXT NOT NULL,
    kcat REAL,
    log10_kcat REAL,
    batch_id TEXT NOT NULL,
    payload TEXT NOT NULL,
    FOREIGN KEY (campaign_id) REFERENCES campaigns (campaign_id)
);
CREATE INDEX IF NOT EXISTS records_condition ON records (condition_key);
CREATE INDEX IF NOT EXISTS records_campaign ON records (campaign_id, created_at);
CREATE TABLE IF NOT EXISTS attachments (
    sha256 TEXT PRIMARY KEY,
    name TEXT NOT NULL,
    size_bytes INTEGER NOT NULL,
    media_type TEXT NOT NULL,
    created_at TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS record_attachments (
    record_id TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    PRIMARY KEY (record_id, sha256),
    FOREIGN KEY (record_id) REFERENCES records (record_id),
    FOREIGN KEY (sha256) REFERENCES attachments (sha256)
);
CREATE TABLE IF NOT EXISTS annotations (
    annotation_id TEXT PRIMARY KEY,
    record_id TEXT NOT NULL,
    kind TEXT NOT NULL,
    payload TEXT NOT NULL,
    ts TEXT NOT NULL,
    actor TEXT NOT NULL,
    seq INTEGER NOT NULL UNIQUE,
    FOREIGN KEY (record_id) REFERENCES records (record_id)
);
CREATE INDEX IF NOT EXISTS annotations_record ON annotations (record_id, kind, seq);
CREATE TABLE IF NOT EXISTS scores (
    record_id TEXT PRIMARY KEY,
    model_version TEXT NOT NULL,
    model_path TEXT NOT NULL,
    model_sha256 TEXT NOT NULL,
    prediction_log10 REAL NOT NULL,
    sigma_log10 REAL,
    label_log10 REAL NOT NULL,
    residual_log10 REAL NOT NULL,
    z REAL,
    scored_at TEXT NOT NULL,
    actor TEXT NOT NULL,
    FOREIGN KEY (record_id) REFERENCES records (record_id)
);
"""


class LabStore:
    """The laboratory store under one root directory.

    中文：位于一个根目录下的实验室存储。
    """

    def __init__(self, root: Path | str) -> None:
        self.root = Path(root).resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        (self.root / "journal").mkdir(exist_ok=True)
        (self.root / "attachments").mkdir(exist_ok=True)
        self.db_path = self.root / "store.sqlite"
        self._lock = threading.RLock()
        self._db = sqlite3.connect(str(self.db_path), check_same_thread=False,
                                   isolation_level=None, timeout=30.0)
        self._db.row_factory = sqlite3.Row
        self._db.execute("PRAGMA journal_mode=WAL")
        self._db.execute("PRAGMA synchronous=FULL")
        self._db.execute("PRAGMA foreign_keys=ON")
        self._db.executescript(_SCHEMA)
        version = self._db.execute("SELECT value FROM meta WHERE key='schema_version'").fetchone()
        if version is None:
            self._db.execute("INSERT INTO meta (key, value) VALUES ('schema_version', ?)",
                             (str(SCHEMA_VERSION),))
        elif int(version["value"]) != SCHEMA_VERSION:
            raise StoreError(f"store schema version {version['value']} is not "
                             f"{SCHEMA_VERSION}; refusing to open it")

    # --- transactions and events ---------------------------------------------

    def close(self) -> None:
        with self._lock:
            self._db.close()

    def _event(self, action: str, subject: str, payload: dict[str, Any], actor: str) -> dict[str, Any]:
        """Append one chained event inside the current transaction.

        中文：在当前事务内追加一条链式事件。
        """
        if actor not in ACTORS:
            raise StoreError(f"unknown actor {actor!r}")
        body = canonical_json(payload)
        digest = hashlib.sha256(body.encode("utf-8")).hexdigest()
        last = self._db.execute("SELECT seq, hash FROM events ORDER BY seq DESC LIMIT 1").fetchone()
        seq = 1 if last is None else int(last["seq"]) + 1
        previous = GENESIS if last is None else last["hash"]
        stamp = _now()
        chain = hashlib.sha256(
            f"{previous}\n{seq}\n{stamp}\n{actor}\n{action}\n{subject}\n{digest}".encode("utf-8")
        ).hexdigest()
        self._db.execute(
            "INSERT INTO events (seq, ts, actor, action, subject, payload, payload_sha256, "
            "prev_hash, hash) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (seq, stamp, actor, action, subject, body, digest, previous, chain))
        event = {"seq": seq, "ts": stamp, "actor": actor, "action": action, "subject": subject,
                 "payload": payload, "payload_sha256": digest, "prev": previous, "hash": chain}
        return event

    def _mirror(self, events: Iterable[dict[str, Any]]) -> None:
        """Append committed events to the human-readable journal file.

        中文：把已提交的事件追加到可人工审查的日志文件。
        """
        by_month: dict[str, list[dict[str, Any]]] = {}
        for event in events:
            by_month.setdefault(event["ts"][:7], []).append(event)
        for month, group in by_month.items():
            path = self.root / "journal" / f"{month}.jsonl"
            with path.open("a", encoding="utf-8", newline="\n") as handle:
                for event in group:
                    handle.write(canonical_json(event) + "\n")
                handle.flush()

    def _commit(self, events: list[dict[str, Any]]) -> None:
        self._db.execute("COMMIT")
        self._mirror(events)

    # --- campaigns ------------------------------------------------------------

    def create_campaign(self, campaign_id: str, program: str, lane: str | None, note: str,
                        actor: str) -> dict[str, Any]:
        """Register a campaign: its project line and its data lane.

        The lane is fixed here, before any label exists. Changing it later is
        an owner action that leaves an event.

        中文：登记一个 campaign：项目线与数据流。数据流在任何标签出现之前确定。
        """
        campaign_id = campaign_id.strip()
        if not campaign_id or len(campaign_id) > 120:
            raise StoreError("campaign_id 必填，且不超过 120 个字符")
        if program not in checks.PROGRAMS:
            raise StoreError(f"未知的项目线 {program!r}；可选 {sorted(checks.PROGRAMS)}")
        lane = lane or checks.PROGRAMS[program].default_lane
        if lane not in checks.LANES:
            raise StoreError(f"未知的数据流 {lane!r}；可选 {list(checks.LANES)}")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                if self._db.execute("SELECT 1 FROM campaigns WHERE campaign_id = ?",
                                    (campaign_id,)).fetchone():
                    raise StoreError(f"campaign「{campaign_id}」已存在")
                stamp = _now()
                self._db.execute(
                    "INSERT INTO campaigns (campaign_id, program, lane, note, created_at, "
                    "created_by) VALUES (?, ?, ?, ?, ?, ?)",
                    (campaign_id, program, lane, note.strip(), stamp, actor))
                event = self._event("campaign.create", campaign_id,
                                    {"program": program, "lane": lane}, actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return self.get_campaign(campaign_id)

    def set_campaign_lane(self, campaign_id: str, lane: str, actor: str,
                          reason: str = "") -> dict[str, Any]:
        """Change a campaign's lane; owner only, and always recorded.

        中文：更改 campaign 的数据流；仅 owner，且必留痕。
        """
        if actor != "owner":
            raise StoreError("只有 owner 能更改数据流")
        if lane not in checks.LANES:
            raise StoreError(f"未知的数据流 {lane!r}；可选 {list(checks.LANES)}")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                row = self._db.execute("SELECT * FROM campaigns WHERE campaign_id = ?",
                                       (campaign_id,)).fetchone()
                if row is None:
                    raise NotFound(f"campaign「{campaign_id}」不存在")
                if row["lane"] == lane:
                    raise StoreError("数据流没有变化")
                self._db.execute("UPDATE campaigns SET lane = ? WHERE campaign_id = ?",
                                 (lane, campaign_id))
                event = self._event("campaign.lane", campaign_id,
                                    {"from": row["lane"], "to": lane, "reason": reason.strip()},
                                    actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return self.get_campaign(campaign_id)

    def get_campaign(self, campaign_id: str) -> dict[str, Any] | None:
        with self._lock:
            row = self._db.execute("SELECT * FROM campaigns WHERE campaign_id = ?",
                                   (campaign_id,)).fetchone()
            return None if row is None else self._campaign_view(row)

    def list_campaigns(self) -> list[dict[str, Any]]:
        with self._lock:
            rows = self._db.execute(
                "SELECT * FROM campaigns ORDER BY created_at, campaign_id").fetchall()
            counts = {row["campaign_id"]: (row["n"], row["ready"]) for row in self._db.execute(
                "SELECT campaign_id, COUNT(*) AS n, SUM(working_ready) AS ready "
                "FROM records GROUP BY campaign_id")}
            return [self._campaign_view(row, counts.get(row["campaign_id"], (0, 0)))
                    for row in rows]

    def _campaign_view(self, row: sqlite3.Row, counts: tuple[int, int] | None = None) -> dict[str, Any]:
        lane_history = [
            {"ts": event["ts"], "from": event["from"], "to": event["to"], "reason": event["reason"],
             "actor": event["actor"]}
            for event in self._events_for("campaign.lane", row["campaign_id"])
        ]
        program = checks.PROGRAMS[row["program"]]
        total, ready = counts or (0, 0)
        return {
            "campaign_id": row["campaign_id"], "program": row["program"], "lane": row["lane"],
            "note": row["note"], "created_at": row["created_at"], "created_by": row["created_by"],
            "records": int(total), "working_ready": int(ready),
            "program_name": program.name, "protocol_status": program.protocol_status,
            "default_lane": program.default_lane, "lane_history": lane_history,
        }

    def _events_for(self, action: str, subject: str) -> list[dict[str, Any]]:
        rows = self._db.execute(
            "SELECT ts, actor, payload FROM events WHERE action = ? AND subject = ? ORDER BY seq",
            (action, subject)).fetchall()
        return [{"ts": row["ts"], "actor": row["actor"], **json.loads(row["payload"])}
                for row in rows]

    # --- records --------------------------------------------------------------

    def submit(self, bundles: Sequence[dict[str, Any]], evaluations: Sequence[dict[str, Any]],
               files: Sequence[dict[str, Any]], campaign_id: str, mode: str, actor: str,
               file_bodies: Sequence[bytes] = ()) -> list[dict[str, Any]]:
        """Store one upload: its files, its records, and the feedback it received.

        中文：存入一次上传：文件、记录，以及它当时得到的反馈。
        """
        if not bundles:
            raise StoreError("没有可存入的记录")
        if len(bundles) != len(evaluations):
            raise StoreError("每条记录都需要一份评估结果")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                campaign = self._db.execute(
                    "SELECT * FROM campaigns WHERE campaign_id = ?", (campaign_id,)).fetchone()
                if campaign is None:
                    raise NotFound(f"campaign「{campaign_id}」不存在；请先创建")
                upload_id = "up-" + uuid.uuid4().hex[:12]
                stamp = _now()
                stored_files = []
                for index, meta in enumerate(files):
                    digest = meta.get("sha256") or ""
                    if not digest:
                        continue
                    if not self._db.execute("SELECT 1 FROM attachments WHERE sha256 = ?",
                                            (digest,)).fetchone():
                        body = file_bodies[index] if index < len(file_bodies) else b""
                        if file_sha256(body) != digest:
                            raise StoreError(f"{meta.get('name')}: 文件内容与哈希不一致")
                        target = self.root / "attachments" / digest[:2] / digest
                        target.parent.mkdir(exist_ok=True)
                        target.write_bytes(body)
                        self._db.execute(
                            "INSERT INTO attachments (sha256, name, size_bytes, media_type, "
                            "created_at) VALUES (?, ?, ?, ?, ?)",
                            (digest, meta.get("name", "upload"), len(body),
                             meta.get("media_type", "application/octet-stream"), stamp))
                    stored_files.append({"sha256": digest, "name": meta.get("name"),
                                         "size_bytes": meta.get("size_bytes")})
                self._db.execute(
                    "INSERT INTO uploads (upload_id, ts, actor, campaign_id, mode, files) "
                    "VALUES (?, ?, ?, ?, ?, ?)",
                    (upload_id, stamp, actor, campaign_id, mode, canonical_json(stored_files)))
                events: list[dict[str, Any]] = []
                stored: list[dict[str, Any]] = []
                for bundle, evaluation in zip(bundles, evaluations):
                    bundle = self._stamp(bundle, campaign)
                    content = content_of(bundle)
                    digest = payload_sha256(content)
                    measurement_id = str(bundle["record"].get("measurement_id") or "")
                    same = self._db.execute(
                        "SELECT record_id FROM records WHERE campaign_id = ? AND measurement_id = ? "
                        "AND content_sha256 = ?", (campaign_id, measurement_id, digest)).fetchone()
                    if same is not None:
                        # The same measurement with the same content is already
                        # in the store: re-uploading a file must not turn every
                        # unchanged row into a duplicate.
                        stored.append({**self._load(same["record_id"]),
                                       "already_stored": same["record_id"]})
                        continue
                    record = bundle["record"]
                    record_id = "rec-" + uuid.uuid4().hex[:12]
                    smiles = checks.canonical_smiles(str(record.get("substrate_smiles") or ""))
                    self._db.execute(
                        "INSERT INTO records (record_id, measurement_id, campaign_id, program, "
                        "lane, condition_key, sequence_sha256, upload_id, created_at, created_by, "
                        "content_sha256, status, working_ready, protocol_ready, reason_codes, "
                        "kcat, log10_kcat, batch_id, payload) "
                        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                        (record_id, str(record.get("measurement_id") or ""), campaign_id,
                         campaign["program"], campaign["lane"],
                         checks.condition_key(record, smiles),
                         hashlib.sha256(str(record.get("sequence") or "").encode()).hexdigest(),
                         upload_id, stamp, actor, digest, evaluation["status"],
                         int(evaluation["working_ready"]), int(evaluation["protocol_ready"]),
                         canonical_json(evaluation["reason_codes"]), bundle.get("kcat"),
                         bundle.get("log10_kcat"), str(record.get("batch_id") or ""),
                         canonical_json({"record_id": record_id, "upload_id": upload_id,
                                         "campaign_id": campaign_id, "content_sha256": digest,
                                         "content": content,
                                         "evaluation_at_upload": evaluation})))
                    for meta in stored_files:
                        self._db.execute(
                            "INSERT OR IGNORE INTO record_attachments (record_id, sha256) "
                            "VALUES (?, ?)", (record_id, meta["sha256"]))
                    events.append(self._event("record.create", record_id,
                                              {"upload_id": upload_id, "content_sha256": digest,
                                               "status": evaluation["status"],
                                               "working_ready": evaluation["working_ready"]},
                                              actor))
                    stored.append({**self._load(record_id), "already_stored": None})
                self._commit(events)
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return stored

    def _load(self, record_id: str) -> dict[str, Any]:
        row = self._db.execute("SELECT * FROM records WHERE record_id = ?",
                               (record_id,)).fetchone()
        if row is None:
            raise NotFound(f"记录 {record_id} 不存在")
        return self._view(row)

    def _context(self, row: sqlite3.Row) -> dict[str, Any]:
        homology = self._db.execute(
            "SELECT payload FROM annotations WHERE record_id = ? AND kind = 'homology' "
            "ORDER BY seq DESC LIMIT 1", (row["record_id"],)).fetchone()
        labeled = row["log10_kcat"] is not None
        return self._context_for(
            condition_key=row["condition_key"], campaign_id=row["campaign_id"],
            measurement_id=row["measurement_id"], exclude=row["record_id"],
            # a record without a kcat adds no batch to its condition
            batch_id=(row["batch_id"] or row["record_id"]) if labeled else None,
            kcat=float(row["kcat"]) if labeled else None,
            homology=None if homology is None else json.loads(homology["payload"]),
            content_sha256=row["content_sha256"])

    def _stamp(self, bundle: dict[str, Any], campaign: sqlite3.Row) -> dict[str, Any]:
        """Bind one bundle to its campaign's program and lane, as it will be stored.

        中文：把一条 bundle 绑定到其 campaign 的项目线与数据流（入库时的形态）。
        """
        record = dict(bundle["record"])
        record["campaign_id"] = campaign["campaign_id"]
        record["program"] = campaign["program"]
        record["lane"] = campaign["lane"]
        return {**bundle, "record": record}

    def evaluate(self, bundles: Sequence[dict[str, Any]], campaign_id: str
                 ) -> tuple[list[dict[str, Any]], list[str | None], list[dict[str, Any]]]:
        """Evaluate each bundle exactly as :meth:`submit` would store it.

        The store has not seen any of these rows yet, so two rows of one upload
        that share a measurement id would otherwise both pass the duplicate
        check; the rows before one are held against it here. Returns the
        evaluations, for each row the id of the stored record it is identical
        to (``None`` when it is new), and the stamped bundles.

        中文：按 submit 入库时的形态逐条评估。对照库中已有记录，也对照本次上传中
        靠前的行。返回评估结果、每行与之完全相同的已入库记录 ID（新行为 None），以及
        绑定了 campaign 的 bundle。
        """
        with self._lock:
            campaign = self._db.execute(
                "SELECT * FROM campaigns WHERE campaign_id = ?", (campaign_id,)).fetchone()
            if campaign is None:
                raise NotFound(f"campaign「{campaign_id}」不存在；请先创建")
            stamped = [self._stamp(bundle, campaign) for bundle in bundles]
            evaluations: list[dict[str, Any]] = []
            existing: list[str | None] = []
            seen: dict[str, str] = {}
            for bundle in stamped:
                record = bundle["record"]
                digest = payload_sha256(content_of(bundle))
                smiles = checks.canonical_smiles(str(record.get("substrate_smiles") or ""))
                labeled = bundle.get("log10_kcat") is not None
                context = self._context_for(
                    condition_key=checks.condition_key(record, smiles), campaign_id=campaign_id,
                    measurement_id=str(record.get("measurement_id") or ""), exclude=None,
                    # the record itself is one batch of its condition
                    batch_id=str(record.get("batch_id") or "prospective") if labeled else None,
                    kcat=bundle.get("kcat") if labeled else None, homology=None,
                    content_sha256=digest)
                measurement_id = str(record.get("measurement_id") or "")
                if measurement_id in seen and seen[measurement_id] != digest:
                    context["duplicate"] = True
                seen.setdefault(measurement_id, digest)
                existing.append(context["already_stored"])
                evaluations.append(checks.evaluate(record, bundle, context))
            return evaluations, existing, stamped

    def _context_for(self, *, condition_key: str, campaign_id: str, measurement_id: str,
                     exclude: str | None, batch_id: str | None, kcat: float | None,
                     homology: dict[str, Any] | None,
                     content_sha256: str | None = None) -> dict[str, Any]:
        """What the rest of the store implies for one measurement.

        Records are ordered by insertion (``rowid``): ``created_at`` has one
        second of resolution, so two uploads in the same second would otherwise
        be ordered by their random ids.

        中文：库中其他记录对这一条的影响：批次数与批间 CV、campaign 基准条件、重复、同源结果。
        记录按插入顺序排列：created_at 只精确到秒，同一秒内的上传若按随机 ID 排序会错序。
        """
        # Only measurements that passed the working gates are evidence of a
        # batch: a kcat rejected for consuming a quarter of the substrate
        # must not help the next record reach three batches.
        siblings = self._db.execute(
            "SELECT record_id, batch_id, kcat FROM records "
            "WHERE condition_key = ? AND log10_kcat IS NOT NULL AND working_ready = 1 "
            "AND (? IS NULL OR record_id != ?)", (condition_key, exclude, exclude)).fetchall()
        batches = {sibling["batch_id"] or sibling["record_id"] for sibling in siblings}
        kcats = [float(sibling["kcat"]) for sibling in siblings]
        if batch_id is not None:
            batches.add(batch_id)
            kcats.append(float(kcat))
        # The earliest accepted record of a campaign defines its conditions;
        # later records are compared against it, and it is not compared with
        # itself, so whoever uploaded first is never blamed for a later deviation.
        reference = self._db.execute(
            "SELECT record_id, payload FROM records WHERE campaign_id = ? "
            "AND status = 'accepted' ORDER BY rowid LIMIT 1",
            (campaign_id,)).fetchone()
        campaign_reference = None
        if reference is not None and reference["record_id"] != exclude:
            other = json.loads(reference["payload"])["content"]["record"]
            campaign_reference = list(checks.campaign_conditions(
                other, checks.canonical_smiles(str(other.get("substrate_smiles") or ""))))
        same_id = self._db.execute(
            "SELECT record_id, content_sha256, status FROM records WHERE campaign_id = ? "
            "AND measurement_id = ? AND (? IS NULL OR record_id != ?)",
            (campaign_id, measurement_id, exclude, exclude)).fetchall()
        # One measurement, one record. The same content again is that record
        # (reported, never stored twice). Different content is a duplicate only
        # when the earlier record stands: a rejected row may be corrected and
        # sent again under its measurement id.
        already_stored = None
        if content_sha256 and exclude is None:
            already_stored = next((row["record_id"] for row in same_id
                                   if row["content_sha256"] == content_sha256), None)
        duplicate = any(row["status"] != "rejected" and row["content_sha256"] != content_sha256
                        for row in same_id)
        return {
            "duplicate": duplicate,
            "already_stored": already_stored,
            "batches_in_condition": len(batches) or 1,
            "batch_cv_percent": _cv_percent(kcats),
            "campaign_reference": campaign_reference,
            "homology": homology,
        }

    def _view(self, row: sqlite3.Row) -> dict[str, Any]:
        payload = json.loads(row["payload"])
        content = payload["content"]
        live = checks.evaluate(content["record"], content, self._context(row))
        record_id = row["record_id"]
        annotations = [
            {"kind": item["kind"], "payload": json.loads(item["payload"]), "ts": item["ts"],
             "actor": item["actor"], "seq": item["seq"]}
            for item in self._db.execute(
                "SELECT kind, payload, ts, actor, seq FROM annotations WHERE record_id = ? "
                "ORDER BY seq", (record_id,)).fetchall()
        ]
        attachments = [
            {"sha256": item["sha256"], "name": item["name"], "size_bytes": item["size_bytes"],
             "media_type": item["media_type"]}
            for item in self._db.execute(
                "SELECT a.sha256, a.name, a.size_bytes, a.media_type FROM attachments a "
                "JOIN record_attachments r ON r.sha256 = a.sha256 WHERE r.record_id = ?",
                (record_id,)).fetchall()
        ]
        score = self._db.execute("SELECT * FROM scores WHERE record_id = ?",
                                 (record_id,)).fetchone()
        campaign = self._db.execute("SELECT lane FROM campaigns WHERE campaign_id = ?",
                                    (row["campaign_id"],)).fetchone()
        # the lane the campaign is on now governs scoring; ``lane`` in the view
        # is the one the record arrived under
        campaign_lane = None if campaign is None else campaign["lane"]
        return {
            "record_id": record_id, "upload_id": row["upload_id"],
            "campaign_id": row["campaign_id"], "created_at": row["created_at"],
            "created_by": row["created_by"], "content_sha256": row["content_sha256"],
            "program": row["program"], "lane": row["lane"], **content,
            "evaluation": live,
            "evaluation_at_upload": payload["evaluation_at_upload"],
            "annotations": annotations, "attachments": attachments,
            "campaign_lane": campaign_lane,
            "scoring": self._scoring_view(row["log10_kcat"] is not None, live, score, campaign_lane),
        }

    def _scoring_view(self, labeled: bool, live: dict[str, Any], score: sqlite3.Row | None,
                      lane: str | None) -> dict[str, Any]:
        """What predict-then-learn says about one record.

        中文：先测后学对一条记录的结论：已打分（残差已冻结）、基准锁定、无标签、
        不合格，还是等待打分。
        """
        if score is not None:
            sigma = score["sigma_log10"]
            prediction = score["prediction_log10"]
            z = score["z"]
            return {
                "status": "scored",
                "model": {"version": score["model_version"], "path": score["model_path"],
                          "sha256": score["model_sha256"]},
                "prediction_log10": prediction,
                "prediction_kcat": 10.0 ** prediction,
                "sigma_log10": sigma,
                "label_log10": score["label_log10"],
                "residual_log10": score["residual_log10"],
                "measured_over_predicted": 10.0 ** score["residual_log10"],
                "z": z,
                "interval95_log10": None if not sigma else [prediction - 1.96 * sigma,
                                                            prediction + 1.96 * sigma],
                "covered95": None if z is None else abs(z) <= 1.96,
                "scored_at": score["scored_at"],
                "note": "这条预测在入库时由当时的工作模型版本作出并冻结；该版本训练时没有见过这条记录。",
            }
        if lane == "locked":
            return {"status": "locked",
                    "reason": "这条 campaign 处于基准锁定：只反馈质控结果，不做预测，也不进入工作模型训练。"}
        if not labeled:
            return {"status": "unlabeled",
                    "reason": "没有可用的 kcat 标签（无活性、失败或读不出数值），无法比较预测与实测。"}
        if not live["working_ready"]:
            return {"status": "ineligible",
                    "reason": "记录没有通过工作模型的门槛，数值不用于打分。"}
        return {"status": "pending", "reason": "已合格，等待工作模型打分。"}

    def get(self, record_id: str) -> dict[str, Any]:
        with self._lock:
            return self._load(record_id)

    def list_records(self, campaign_id: str | None = None, status: str | None = None,
                     program: str | None = None, lane: str | None = None) -> list[dict[str, Any]]:
        """List records with their live standing under the current context.

        ``status`` filters on the live status (``accepted`` / ``rejected`` /
        ``attempt``), not on the status the record had when it was uploaded.

        中文：按当前上下文列出记录及其现行状态。status 按现行状态筛选。
        """
        clauses, params = [], []
        for column, value in (("campaign_id", campaign_id), ("program", program),
                              ("lane", lane)):
            if value is not None:
                clauses.append(f"{column} = ?")
                params.append(value)
        where = (" WHERE " + " AND ".join(clauses)) if clauses else ""
        with self._lock:
            rows = self._db.execute(
                "SELECT * FROM records" + where + " ORDER BY rowid",
                params).fetchall()
            views = [self._view(row) for row in rows]
        if status is not None:
            views = [view for view in views if view["evaluation"]["status"] == status]
        return views

    def note_rejected_upload(self, files: Sequence[dict[str, Any]], campaign_id: str, mode: str,
                             reason: str, actor: str) -> dict[str, Any]:
        """Record an upload that could not be interpreted at all.

        Nothing is stored as a measurement; only the attempt and its reason
        enter the log, so a file that was tried and dropped is still visible.

        中文：记录一次完全无法解读的上传。不产生测量记录，只把这次尝试和原因写入日志。
        """
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                event = self._event("upload.rejected", campaign_id,
                                    {"mode": mode, "reason": reason[:2000],
                                     "files": [{"name": item.get("name"),
                                                "sha256": item.get("sha256"),
                                                "size_bytes": item.get("size_bytes")}
                                               for item in files]}, actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return event

    def annotation(self, record_id: str, kind: str, body: dict[str, Any], actor: str) -> dict[str, Any]:
        """Attach evidence to a record (for example a homology pre-screen).

        中文：给一条记录附加证据（例如同源预筛结果）。只追加，不改动记录本身。
        """
        if not kind or len(kind) > 60:
            raise StoreError("annotation kind 必填")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                row = self._db.execute("SELECT 1 FROM records WHERE record_id = ?",
                                       (record_id,)).fetchone()
                if row is None:
                    raise NotFound(f"记录 {record_id} 不存在")
                event = self._event("record.annotate", record_id, {"kind": kind, **body}, actor)
                self._db.execute(
                    "INSERT INTO annotations (annotation_id, record_id, kind, payload, ts, "
                    "actor, seq) VALUES (?, ?, ?, ?, ?, ?, ?)",
                    ("ann-" + uuid.uuid4().hex[:12], record_id, kind, canonical_json(body),
                     event["ts"], actor, event["seq"]))
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return self._load(record_id)

    def annotated(self, kind: str) -> int:
        """How many records carry an annotation of one kind.

        中文：带有某一类注释的记录数。
        """
        with self._lock:
            row = self._db.execute(
                "SELECT COUNT(DISTINCT record_id) AS n FROM annotations WHERE kind = ?",
                (kind,)).fetchone()
        return int(row["n"])

    def attachment_path(self, digest: str) -> Path:
        """Path of a stored attachment; the digest is validated as hexadecimal.

        中文：返回已存附件的路径；先校验哈希为十六进制。
        """
        if len(digest) != 64 or any(character not in "0123456789abcdef" for character in digest):
            raise NotFound("attachment id 必须是 64 位十六进制 SHA256")
        path = self.root / "attachments" / digest[:2] / digest
        if not path.is_file():
            raise NotFound("附件不存在")
        return path

    def attachment_meta(self, digest: str) -> dict[str, Any] | None:
        """The stored name and size of an attachment; ``None`` when unknown.

        中文：附件入库时的名称与大小；未登记返回 None。
        """
        if len(digest) != 64 or any(character not in "0123456789abcdef" for character in digest):
            return None
        with self._lock:
            row = self._db.execute(
                "SELECT sha256, name, size_bytes, media_type FROM attachments WHERE sha256 = ?",
                (digest,)).fetchone()
        return None if row is None else {
            "sha256": row["sha256"], "name": row["name"], "size_bytes": row["size_bytes"],
            "media_type": row["media_type"]}

    # --- predict-then-learn ---------------------------------------------------

    def score(self, record_id: str, scoring: dict[str, Any], actor: str = "system") -> dict[str, Any]:
        """Deposit a record's prediction and freeze its residual. Once; never rewritten.

        The residual is computed here from the stored label, not taken from the
        caller, so a score can never disagree with the record it belongs to.

        中文：存入一条记录的预测并冻结残差。只此一次，不改写。残差由库里保存的标签
        在这里计算，不取调用方给的值，因此打分不可能与它所属的记录不一致。
        """
        for key in ("version", "path", "sha256"):
            if not scoring.get(key):
                raise StoreError(f"打分缺少 {key}")
        try:
            prediction = float(scoring["prediction_log10"])
        except (KeyError, TypeError, ValueError) as error:
            raise StoreError("打分缺少 prediction_log10") from error
        if not math.isfinite(prediction):
            raise StoreError("预测值不是有限数，拒绝存入")
        sigma = scoring.get("sigma_log10")
        if sigma is not None:
            sigma = float(sigma)
            if not math.isfinite(sigma) or sigma <= 0:
                sigma = None
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                row = self._db.execute(
                    "SELECT r.log10_kcat, c.lane FROM records r "
                    "JOIN campaigns c ON c.campaign_id = r.campaign_id WHERE r.record_id = ?",
                    (record_id,)).fetchone()
                if row is None:
                    raise NotFound(f"记录 {record_id} 不存在")
                if row["lane"] == "locked":
                    # the lane the campaign is on now, not the one the record
                    # arrived under: a locked benchmark record is never predicted
                    raise StoreError(f"记录 {record_id} 所在的 campaign 处于基准锁定，不打分")
                if row["log10_kcat"] is None:
                    raise StoreError(f"记录 {record_id} 没有 kcat 标签，不能打分")
                if self._db.execute("SELECT 1 FROM scores WHERE record_id = ?",
                                    (record_id,)).fetchone():
                    raise StoreError(f"记录 {record_id} 已经打过分；残差一经冻结不再改写")
                label = float(row["log10_kcat"])
                residual = label - prediction
                z = None if sigma is None else residual / sigma
                self._db.execute(
                    "INSERT INTO scores (record_id, model_version, model_path, model_sha256, "
                    "prediction_log10, sigma_log10, label_log10, residual_log10, z, scored_at, "
                    "actor) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (record_id, str(scoring["version"]), str(scoring["path"]), str(scoring["sha256"]),
                     prediction, sigma, label, residual, z, _now(), actor))
                event = self._event("record.score", record_id,
                                    {"model_version": str(scoring["version"]),
                                     "prediction_log10": prediction, "residual_log10": residual},
                                    actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return self._load(record_id)["scoring"]

    def pending_scores(self) -> list[dict[str, Any]]:
        """Records that may be scored now and have not been.

        A record may be scored when its campaign is on the learning lane *now*
        (an owner can unlock a locked campaign), it carries a label, and no
        score exists for it. Whether it currently passes the working gates is
        in each view's live evaluation.

        中文：现在可以打分而尚未打分的记录：所在 campaign 当前在学习流、有标签、未打分。
        它现在是否通过工作模型门槛，见各视图的现行评估。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT r.* FROM records r JOIN campaigns c ON c.campaign_id = r.campaign_id "
                "LEFT JOIN scores s ON s.record_id = r.record_id "
                "WHERE c.lane = 'learning' AND r.log10_kcat IS NOT NULL AND s.record_id IS NULL "
                "ORDER BY r.rowid").fetchall()
            return [self._view(row) for row in rows]

    def scored_records(self) -> list[dict[str, Any]]:
        """Every scored record with its frozen score, in the order they were scored.

        中文：全部已打分的记录及其冻结的打分，按打分先后排列。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT r.* FROM records r JOIN scores s ON s.record_id = r.record_id "
                "ORDER BY s.scored_at, s.rowid").fetchall()
            return [self._view(row) for row in rows]

    def scored_versions(self) -> list[dict[str, Any]]:
        """Each version that scored at least one record, and how many it scored.

        中文：打过分的每个版本，以及各自打分的记录数。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT model_version, model_path, model_sha256, COUNT(*) AS n, "
                "MIN(scored_at) AS first_scored_at, MAX(scored_at) AS last_scored_at "
                "FROM scores GROUP BY model_version, model_path, model_sha256 "
                "ORDER BY MIN(rowid)").fetchall()
        return [{"version": row["model_version"], "path": row["model_path"],
                 "sha256": row["model_sha256"], "n": int(row["n"]),
                 "first_scored_at": row["first_scored_at"],
                 "last_scored_at": row["last_scored_at"]} for row in rows]

    def model_history(self) -> list[dict[str, Any]]:
        """Every version ever activated, oldest first.

        中文：激活过的全部版本，由旧到新。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT ts, actor, payload FROM events WHERE action = 'model.activate' "
                "ORDER BY seq").fetchall()
        return [{"ts": row["ts"], "actor": row["actor"], **json.loads(row["payload"])}
                for row in rows]

    def activate_model(self, model: dict[str, Any], note: str, actor: str) -> dict[str, Any]:
        """Record which working-model version is active from now on.

        The active version is not a setting: it is the newest ``model.activate``
        event, so which model scored which record is always answerable from the
        log. Activating what is already active writes nothing.

        中文：记录从现在起生效的工作模型版本。激活版本不是一项设置，而是最新的一条
        model.activate 事件，因此哪个模型给哪些记录打过分总能从日志回答。重复激活
        当前版本不写事件。
        """
        if actor not in ("owner", "system"):
            raise StoreError("只有 owner 能切换工作模型版本")
        for key in ("version", "path", "sha256"):
            if not model.get(key):
                raise StoreError(f"激活的模型缺少 {key}")
        with self._lock:
            current = self.active_model()
            if current is not None and all(current.get(key) == model[key]
                                           for key in ("version", "sha256")):
                return current
            self._db.execute("BEGIN IMMEDIATE")
            try:
                event = self._event("model.activate", str(model["version"]),
                                    {**model, "note": note.strip()}, actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
            return self.active_model() or {}

    def active_model(self) -> dict[str, Any] | None:
        """The newest ``model.activate`` event, or ``None`` when none was ever activated.

        中文：最新一条 model.activate 事件；从未激活过任何版本时为 None。
        """
        with self._lock:
            row = self._db.execute(
                "SELECT ts, actor, payload FROM events WHERE action = 'model.activate' "
                "ORDER BY seq DESC LIMIT 1").fetchone()
        if row is None:
            return None
        return {"ts": row["ts"], "actor": row["actor"], **json.loads(row["payload"])}

    # --- settings and retraining runs -----------------------------------------

    def get_settings(self) -> dict[str, Any]:
        """The newest value of every setting, as it was last set.

        中文：每项设置的当前值，即最后一次设置的结果。未设置过的项不出现。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT subject, payload FROM events WHERE action = 'settings.change' "
                "ORDER BY seq").fetchall()
        return {row["subject"]: json.loads(row["payload"])["value"] for row in rows}

    def set_setting(self, name: str, value: Any, actor: str, *, default: Any = None) -> dict[str, Any]:
        """Change one setting; owner only, and always recorded.

        A setting is never stored on its own: the current value is the newest
        event, so who changed what and when stays answerable from the log.
        ``default`` is what the setting was before anything was logged, so
        the first change records what it changed from.

        中文：更改一项设置；仅 owner，且必留痕。设置的当前值就是最新一条事件，
        因此谁在何时改了什么总能从日志回答。default 是从未设置过时的取值，
        这样第一次改动也记下了它是从什么改过来的。
        """
        if actor != "owner":
            raise StoreError(f"只有 owner 能更改设置「{name}」")
        if not name or len(name) > 60:
            raise StoreError("设置名必填，且不超过 60 个字符")
        body = canonical_json(value)  # refuses NaN and anything that cannot be stored
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                previous = self._db.execute(
                    "SELECT payload FROM events WHERE action = 'settings.change' AND subject = ? "
                    "ORDER BY seq DESC LIMIT 1", (name,)).fetchone()
                event = self._event("settings.change", name,
                                    {"value": json.loads(body),
                                     "previous": default if previous is None
                                     else json.loads(previous["payload"])["value"]},
                                    actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return self.get_settings()

    def start_model_run(self, run: dict[str, Any], actor: str) -> dict[str, Any]:
        """Record that a retraining run began, with the split it will use.

        This is written before any training happens, so the split of a run is
        fixed in the log while nothing is yet known about how it will turn out.

        中文：记录一次重训开始，连同它将使用的划分。写在任何训练之前，因此一次重训
        的划分在结果未知时就已固定在日志里。
        """
        if actor not in ("owner", "system"):
            raise StoreError("只有 owner 能启动重训")
        for key in ("run_id", "version"):
            if not run.get(key):
                raise StoreError(f"重训缺少 {key}")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                if self._db.execute(
                        "SELECT 1 FROM events WHERE action = 'model.run.start' AND subject = ?",
                        (str(run["version"]),)).fetchone():
                    raise StoreError(f"版本 {run['version']} 已经开始过一次重训")
                event = self._event("model.run.start", str(run["version"]), run, actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return {"ts": event["ts"], "actor": actor, **run}

    def finish_model_run(self, run_id: str, outcome: dict[str, Any], actor: str = "system"
                         ) -> dict[str, Any]:
        """Record how a retraining run ended. Once; never rewritten.

        中文：记录一次重训的结局。只此一次，不改写。
        """
        if actor not in ("owner", "system"):
            raise StoreError("只有 owner 能结束重训")
        with self._lock:
            self._db.execute("BEGIN IMMEDIATE")
            try:
                logged = [(row["action"], json.loads(row["payload"])) for row in self._db.execute(
                    "SELECT action, payload FROM events WHERE action IN "
                    "('model.run.start', 'model.run.finish') ORDER BY seq").fetchall()]
                if any(payload.get("run_id") == run_id and action == "model.run.finish"
                       for action, payload in logged):
                    raise StoreError(f"重训 {run_id} 已经结束；结局一经记录不再改写")
                started = next((payload["version"] for action, payload in logged
                                if action == "model.run.start" and payload.get("run_id") == run_id),
                               None)
                if started is None:
                    raise NotFound(f"重训 {run_id} 没有开始记录")
                event = self._event("model.run.finish", str(started),
                                    {"run_id": run_id, **outcome}, actor)
                self._commit([event])
            except BaseException:
                self._db.execute("ROLLBACK")
                raise
        return {"ts": event["ts"], "actor": actor, "run_id": run_id, **outcome}

    def record_labels(self, record_ids: Sequence[str]) -> dict[str, dict[str, str]]:
        """How to name records on a page: measurement id, construct, campaign. No evaluation.

        中文：页面上称呼记录的方式：测量编号、构建体、campaign。不做任何评估。
        """
        ids = list(dict.fromkeys(record_ids))
        out: dict[str, dict[str, str]] = {}
        with self._lock:
            for start in range(0, len(ids), 500):
                chunk = ids[start:start + 500]
                rows = self._db.execute(
                    "SELECT record_id, measurement_id, campaign_id, payload FROM records "
                    f"WHERE record_id IN ({','.join('?' * len(chunk))})", chunk).fetchall()
                for row in rows:
                    record = json.loads(row["payload"])["content"]["record"]
                    out[row["record_id"]] = {
                        "measurement_id": row["measurement_id"], "campaign_id": row["campaign_id"],
                        "construct_id": str(record.get("construct_id") or "")}
        return out

    def model_runs(self) -> list[dict[str, Any]]:
        """Every retraining run with its start and, when it has one, its outcome; oldest first.

        A run that began and never ended was interrupted, by a server that
        stopped or a training step that died; it is reported as such rather
        than left looking as if it were still going.

        中文：全部重训，含开始信息及其结局（若已有），由旧到新。开始了却没有结局的重训
        是被中断的（服务停止或训练进程崩溃），如实标为中断，而不是看起来还在进行。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT seq, ts, actor, action, payload FROM events "
                "WHERE action IN ('model.run.start', 'model.run.finish') ORDER BY seq").fetchall()
        runs: dict[str, dict[str, Any]] = {}
        for row in rows:
            payload = json.loads(row["payload"])
            run = runs.setdefault(payload["run_id"], {"run_id": payload["run_id"]})
            if row["action"] == "model.run.start":
                run.update({key: value for key, value in payload.items() if key != "run_id"},
                           started_at=row["ts"], started_by=row["actor"])
            else:
                run.update({key: value for key, value in payload.items() if key != "run_id"},
                           finished_at=row["ts"], finished_by=row["actor"])
        return list(runs.values())

    # --- statistics and verification -----------------------------------------

    def stats(self) -> dict[str, Any]:
        with self._lock:
            by_status = {row["status"]: row["n"] for row in self._db.execute(
                "SELECT status, COUNT(*) AS n FROM records GROUP BY status")}
            by_program = {row["program"]: row["n"] for row in self._db.execute(
                "SELECT program, COUNT(*) AS n FROM records GROUP BY program")}
            campaigns = self._db.execute("SELECT COUNT(*) AS n FROM campaigns").fetchone()["n"]
            events = self._db.execute("SELECT COUNT(*) AS n FROM events").fetchone()["n"]
        return {"records": sum(by_status.values()), "by_status": by_status,
                "by_program": by_program, "campaigns": int(campaigns), "events": int(events),
                "schema_version": SCHEMA_VERSION}

    def verify(self) -> dict[str, Any]:
        """Recompute the event chain, every record's content hash, and the journal mirror.

        中文：重算事件哈希链、每条记录的内容哈希，并核对日志镜像。
        """
        issues: list[str] = []
        with self._lock:
            events = self._db.execute(
                "SELECT seq, ts, actor, action, subject, payload, payload_sha256, prev_hash, "
                "hash FROM events ORDER BY seq").fetchall()
            previous = GENESIS
            for position, event in enumerate(events, start=1):
                if event["seq"] != position:
                    issues.append(f"事件序号不连续：第 {position} 条的序号是 {event['seq']}")
                body = hashlib.sha256(event["payload"].encode("utf-8")).hexdigest()
                if body != event["payload_sha256"]:
                    issues.append(f"事件 {event['seq']} 的内容与记录的哈希不符")
                expected = hashlib.sha256(
                    f"{event['prev_hash']}\n{event['seq']}\n{event['ts']}\n{event['actor']}\n"
                    f"{event['action']}\n{event['subject']}\n{event['payload_sha256']}".encode(
                        "utf-8")).hexdigest()
                if expected != event["hash"]:
                    issues.append(f"事件 {event['seq']} 的链哈希不匹配")
                if event["prev_hash"] != previous:
                    issues.append(f"事件 {event['seq']} 未链接到前一条事件")
                previous = event["hash"]
            records = self._db.execute(
                "SELECT record_id, content_sha256, payload FROM records").fetchall()
            for row in records:
                payload = json.loads(row["payload"])
                if payload_sha256(payload["content"]) != row["content_sha256"]:
                    issues.append(f"记录 {row['record_id']} 的内容在上传后被改动")
                if payload["content_sha256"] != row["content_sha256"]:
                    issues.append(f"记录 {row['record_id']} 的哈希登记不一致")
            logged_scores = {
                event["subject"]: json.loads(event["payload"]) for event in events
                if event["action"] == "record.score"}
            scored = self._db.execute(
                "SELECT s.record_id, s.model_version, s.prediction_log10, s.residual_log10, "
                "s.label_log10, r.log10_kcat FROM scores s JOIN records r "
                "ON r.record_id = s.record_id").fetchall()
            for row in scored:
                # the frozen residual must still be "label minus prediction" of
                # the record it belongs to, and must be the one the log recorded
                if (row["label_log10"] != row["log10_kcat"]
                        or abs(row["label_log10"] - row["prediction_log10"] - row["residual_log10"]) > 1e-9):
                    issues.append(f"记录 {row['record_id']} 的残差与它的标签或预测不符")
                logged = logged_scores.get(row["record_id"])
                if logged is None:
                    issues.append(f"记录 {row['record_id']} 有打分却没有打分事件")
                elif (logged["model_version"] != row["model_version"]
                        or logged["prediction_log10"] != row["prediction_log10"]
                        or logged["residual_log10"] != row["residual_log10"]):
                    issues.append(f"记录 {row['record_id']} 的打分在存入后被改动")
            mirrored = sum(
                1 for path in sorted((self.root / "journal").glob("*.jsonl"))
                for line in path.read_text(encoding="utf-8").splitlines() if line.strip())
            if mirrored != len(events):
                issues.append(f"日志镜像有 {mirrored} 行，数据库有 {len(events)} 条事件；"
                              "可运行 rebuild_journal() 重建镜像")
        return {"ok": not issues, "events": len(events), "records": len(records),
                "head": previous, "issues": issues}

    def rebuild_journal(self) -> int:
        """Rewrite the journal files from the committed events.

        中文：按已提交事件重建日志镜像文件。
        """
        with self._lock:
            rows = self._db.execute(
                "SELECT seq, ts, actor, action, subject, payload, payload_sha256, prev_hash, "
                "hash FROM events ORDER BY seq").fetchall()
            for path in (self.root / "journal").glob("*.jsonl"):
                path.unlink()
            self._mirror([
                {"seq": row["seq"], "ts": row["ts"], "actor": row["actor"],
                 "action": row["action"], "subject": row["subject"],
                 "payload": json.loads(row["payload"]), "payload_sha256": row["payload_sha256"],
                 "prev": row["prev_hash"], "hash": row["hash"]}
                for row in rows
            ])
            return len(rows)
