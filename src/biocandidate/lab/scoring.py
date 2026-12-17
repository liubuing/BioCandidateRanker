"""Predict-then-learn: one frozen score per usable record, from the working model that was active when it arrived.

Nothing here trains anything. What this module fixes is the order of events,
which is what makes a residual an honest statement about error on new data:

* a record is scored **once**, when it is stored, by the working-model version
  active at that moment;
* the prediction and its residual (measured minus predicted) are frozen with
  the record's content hash and are never recomputed;
* the version that scores a record was therefore always trained before that
  record existed;
* a record on the locked lane is never predicted at all. That rule is enforced
  twice: here, and again in the store, which refuses such a score.

Version ``v0`` is the frozen prior, referenced read-only; no event is needed
for it. Every later version becomes active through a ``model.activate`` event,
and a score always names the exact bytes (SHA256) that produced it.

The model sits behind the ``predictor`` callable, so neither this module nor
its tests import torch.

中文：先测后学。每条合格记录只在入库时由当时生效的工作模型版本打一次分，预测与
残差（实测减预测）随记录冻结、永不重算；打分它的版本一定在它出现之前就训练好了。
基准锁定的记录从不被预测，这条规则在这里和存储层各拦一次。v0 即冻结的先验（只读
引用）；之后的每个版本经 model.activate 事件生效，打分总是记下产生它的模型文件的哈希。
模型通过 predictor 回调接入，本模块及其测试都不依赖 torch。
"""

from __future__ import annotations

import hashlib
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Callable, Sequence

from . import checks
from .store import LabStore, StoreError

TASK = "log10_kcat"
#: The frozen prior: version ``v0`` of the working-model lineage, read-only.
PRIOR = {"version": "v0", "path": "artifacts/full-homology-baseline/best.pt",
         "label": "冻结的先验（只读）"}


class ScoringUnavailable(RuntimeError):
    """No working model can be run right now; nothing is lost, records keep waiting.

    中文：当前无法运行工作模型。记录不会丢，只是继续等待打分。
    """


@dataclass(frozen=True)
class ModelVersion:
    """One version of the working-model lineage, identified by its bytes.

    中文：工作模型版本线上的一个版本，以文件内容（哈希）为身份。
    """

    version: str
    path: str
    sha256: str
    label: str
    note: str = ""
    since: str | None = None
    #: true for the prior, which is used before anything was ever activated
    implicit: bool = False
    #: the version's offline error, when the predictor can report it
    reference: dict[str, Any] | None = None

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)

    def identity(self) -> dict[str, str]:
        return {"version": self.version, "path": self.path, "sha256": self.sha256}


#: ``predictor(model_path, rows) -> one result per row``, where a row is a
#: candidate as the workbench's ``run_prediction`` takes it and a result is
#: ``{"prediction_log10": float, "sigma_log10": float | None}`` or
#: ``{"error": str}``. It may also expose ``reference(model_path)``.
Predictor = Callable[[str, list[dict[str, Any]]], list[dict[str, Any]]]


def candidate(view: dict[str, Any]) -> dict[str, Any]:
    """The model input for one stored record.

    The substrate goes in as its canonical SMILES, which is what the frozen
    loaders canonicalize to before training, so a molecule written two ways
    scores the same.

    中文：一条已入库记录对应的模型输入。底物以规范 SMILES 输入，与冻结的数据加载器
    训练前的规范化一致，因此同一分子不同写法得到同一个预测。
    """
    record = view["record"]
    smiles = checks.canonical_smiles(str(record.get("substrate_smiles") or "")) or ""
    return {
        "candidate_id": str(view["record_id"]),
        "sequence": str(record.get("sequence") or ""),
        "substrate_smiles": smiles,
        "substrate_name": str(record.get("substrate_name") or ""),
        "organism": str(record.get("organism") or ""),
        "ec": str(record.get("ec") or ""),
        "enzyme_type": str(record.get("enzyme_type") or "unknown"),
        "reaction": str(record.get("reaction") or ""),
    }


class Scorer:
    """Score records that are waiting for a score, with the active working model.

    中文：用当前生效的工作模型为等待打分的记录打分。
    """

    def __init__(self, store: LabStore, predictor: Predictor, *, repo_root: Path | str,
                 prior: dict[str, Any] | None = None) -> None:
        self.store = store
        self.predictor = predictor
        self.repo_root = Path(repo_root).resolve()
        self.prior = dict(prior or PRIOR)
        self._digests: dict[tuple[str, int, int], str] = {}

    # --- which model ----------------------------------------------------------

    def active(self) -> ModelVersion:
        """The version that scores records from now on, with the hash of its bytes.

        Raises :class:`ScoringUnavailable` when the file is missing or, for an
        activated version, no longer the file that was activated.

        中文：从现在起负责打分的版本，连同其文件哈希。文件缺失，或已激活的版本被换成
        别的文件时，抛出 ScoringUnavailable。
        """
        event = self.store.active_model()
        if event is None:
            spec = {**self.prior, "note": "", "implicit": True}
        else:
            spec = {**event, "note": event.get("note", ""), "implicit": False}
        path = self._resolve(str(spec["path"]))
        digest = self._digest(path)
        if not spec["implicit"] and spec.get("sha256") != digest:
            raise ScoringUnavailable(
                f"工作模型 {spec['version']} 的文件与激活时记录的哈希不一致：{spec['path']}")
        return ModelVersion(
            version=str(spec["version"]), path=str(spec["path"]).replace("\\", "/"),
            sha256=digest, label=str(spec.get("label") or spec["version"]),
            note=str(spec.get("note") or ""), since=spec.get("ts"),
            implicit=bool(spec["implicit"]), reference=self._reference(path))

    def history(self) -> list[dict[str, Any]]:
        """Every version that ever scored a record, current one first.

        The prior needs no event, so a lineage can begin with it without ever
        saying so; the scores themselves are therefore read as well, or the
        version that scored the first records would be missing from the list.

        中文：曾经打过分的全部版本，当前版本排最前。先验不需要事件，所以还要读打分
        记录本身，否则给最早的记录打分的那个版本不会出现在列表里。
        """
        out: list[dict[str, Any]] = []
        try:
            out.append({**self.active().as_dict(), "replaced": False, "scored": 0})
        except ScoringUnavailable:
            pass
        known = {(item["version"], item["sha256"]) for item in out}
        events = self.store.model_history()
        for position, event in enumerate(reversed(events)):
            key = (event["version"], event["sha256"])
            if key in known:
                continue
            known.add(key)
            out.append({"version": event["version"], "path": event["path"],
                        "sha256": event["sha256"], "label": event["version"],
                        "note": event.get("note", ""), "since": event["ts"],
                        "implicit": False, "reference": None,
                        # the newest activation is current even when its file is missing
                        "replaced": position > 0, "scored": 0})
        used = self.store.scored_versions()
        for item in used:
            key = (item["version"], item["sha256"])
            if key in known:
                continue
            known.add(key)
            out.append({"version": item["version"], "path": item["path"], "sha256": item["sha256"],
                        "label": item["version"], "note": "", "since": None,
                        "implicit": item["version"] == self.prior["version"], "reference": None,
                        "replaced": True, "scored": 0})
        counts = {(item["version"], item["sha256"]): item["n"] for item in used}
        for item in out:
            item["scored"] = counts.get((item["version"], item["sha256"]), 0)
            # a version that was replaced still has the offline error its file
            # records, as long as the file is still the bytes that were recorded
            if item.get("reference") is None and self._is_current(item["path"], item["sha256"]):
                item["reference"] = self._reference(item["path"])
        return out

    def _is_current(self, relative: str, digest: str) -> bool:
        """Whether the file at ``relative`` is still the bytes recorded for a version.

        中文：``relative`` 处的文件是否仍是某个版本登记过的那些字节。
        """
        path = self.repo_root / relative
        return path.is_file() and self._digest(path) == digest

    def file_identity(self, relative: str) -> dict[str, str]:
        """The repo-relative path of a checkpoint and the hash of its bytes.

        中文：一个检查点在仓库内的相对路径，及其文件内容的哈希。
        """
        path = self._resolve(relative)
        return {"path": path.relative_to(self.repo_root).as_posix(), "sha256": self._digest(path)}

    def _resolve(self, relative: str) -> Path:
        path = (self.repo_root / relative).resolve()
        if not path.is_relative_to(self.repo_root):
            raise ScoringUnavailable(f"工作模型路径不在仓库内：{relative}")
        if not path.is_file():
            raise ScoringUnavailable(f"工作模型文件不存在：{relative}")
        return path

    def _digest(self, path: Path) -> str:
        stat = path.stat()
        key = (str(path), stat.st_size, stat.st_mtime_ns)
        digest = self._digests.get(key)
        if digest is None:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            self._digests[key] = digest
        return digest

    def _reference(self, path: Path) -> dict[str, Any] | None:
        describe = getattr(self.predictor, "reference", None)
        if describe is None:
            return None
        try:
            return describe(str(path))
        except Exception:  # noqa: BLE001 - a description is optional, never a reason to fail
            return None

    # --- scoring --------------------------------------------------------------

    def score(self, views: Sequence[dict[str, Any]]) -> dict[str, Any]:
        """Score every view that is waiting for a score; the rest are left alone.

        Returns a report: which model ran, which records were scored, and why
        the others were not. A model that cannot run is reported, not raised:
        the records stay stored and keep waiting.

        中文：为每一份等待打分的记录打分，其余不动。返回报告：用的是哪个模型、给哪些
        记录打了分、其余为什么没打。模型跑不了只报告、不抛出：记录已入库，继续等待。
        """
        waiting = [view for view in views if view["scoring"]["status"] == "pending"]
        skipped = {view["record_id"]: view["scoring"].get("reason", view["scoring"]["status"])
                   for view in views if view["scoring"]["status"] != "pending"}
        report: dict[str, Any] = {"model": None, "scored": [], "failed": {}, "skipped": skipped,
                                  "error": None}
        if not waiting:
            return report
        try:
            model = self.active()
            results = self.predictor(model.path, [candidate(view) for view in waiting])
        except Exception as error:  # noqa: BLE001 - any failure leaves the records waiting
            report["error"] = f"{type(error).__name__}: {error}"
            return report
        if not isinstance(results, list) or len(results) != len(waiting):
            report["error"] = (f"工作模型返回了 {len(results) if isinstance(results, list) else type(results).__name__} 个结果，"
                               f"应有 {len(waiting)} 个")
            return report
        report["model"] = model.as_dict()
        for view, result in zip(waiting, results):
            record_id = view["record_id"]
            prediction = (result or {}).get("prediction_log10")
            if not isinstance(result, dict) or isinstance(prediction, bool) \
                    or not isinstance(prediction, (int, float)):
                report["failed"][record_id] = str((result or {}).get("error") or "没有得到预测值")
                continue
            try:
                self.store.score(record_id, {**model.identity(), "prediction_log10": prediction,
                                             "sigma_log10": (result or {}).get("sigma_log10")})
                report["scored"].append(record_id)
            except StoreError as error:
                report["failed"][record_id] = str(error)
        return report

    def catch_up(self) -> dict[str, Any]:
        """Score what has piled up: a model that was unavailable, a campaign unlocked.

        中文：补打分：模型此前不可用，或 campaign 刚被解锁时积压的记录。
        """
        return self.score(self.store.pending_scores())

    def status(self) -> dict[str, Any]:
        """The active version, whether it can run, and how many records wait for it.

        中文：当前生效的版本、它现在能否运行，以及有多少记录在等它。
        """
        pending = self.store.pending_scores()
        waiting = sum(view["scoring"]["status"] == "pending" for view in pending)
        try:
            model: dict[str, Any] | None = self.active().as_dict()
            error = None
        except ScoringUnavailable as failure:
            model, error = None, str(failure)
        return {"active": model, "available": model is not None, "error": error,
                "waiting": waiting, "ineligible": len(pending) - waiting,
                "history": self.history()}
