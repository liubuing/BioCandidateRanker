"""The model behind retraining: frozen loaders, the frozen training loop, and no training maths of our own.

Everything that touches a weight goes through code that is in the frozen
release manifest. The development corpus is read with the frozen UniKP
adapter, split with the frozen homology manifest the prior was trained
under, and aggregated the way the prior's own run did it (split first, then
merge repeated measurements), which reproduces the counts recorded in the
prior's checkpoint. The anchor is that run's validation partition.

Two consequences follow for what may be written down:

* the corpus may not be redistributed, so nothing derived from it that
  carries a measurement (a sequence, a SMILES, a kcat) is ever written into
  a working-model directory. Rows are named by their index in the source
  file, which is how the frozen split manifest names them too;
* the prior is read, never written, and a run saves only to the file it is
  handed.

The fine-tune is deliberately small: a fresh optimizer at a low learning
rate for a few epochs, from the parent's weights, on laboratory records
(labelled ``direct``, as the frozen normalized-kinetics reader labels a
measurement) beside a replay sample from the prior's training partition.

中文：重训背后的模型：冻结的加载器与冻结的训练循环，不含任何自写的训练数学。开发语料
用冻结的 UniKP 适配器读取，按先验训练时使用的同源切分清单划分，并按先验那次训练的
做法（先切分再合并重复测量）聚合，可复现先验检查点里记录的条数；锚点就是那次训练的
验证分区。该语料不可再分发，因此任何携带其测量内容的东西（序列、SMILES、kcat）都不会
被写进工作模型目录，行只以源文件行号指称。先验只读不写；一次重训只保存到交给它的
那个文件。微调刻意很小：从父版权重出发，新的优化器、低学习率、几个 epoch。
"""

from __future__ import annotations

import hashlib
import os
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator, Sequence

from .retrain import EngineUnavailable, Progress
from .scoring import PRIOR, TASK

#: Rows per batch when only predicting; training takes its batch size from the recipe.
EVALUATION_BATCH = 64
#: How laboratory records are labelled for the loss, as the frozen
#: normalized-kinetics reader labels a measurement it reads.
LAB_EVIDENCE = "direct"
LAB_SOURCE = "lab-intake"
#: Where the frozen split manifest lives when the path recorded in the
#: prior's checkpoint no longer resolves (a repository that was moved).
SPLIT_IN_REPOSITORY = "artifacts/homology-final/homology_split.json"


@contextmanager
def _safe_globals() -> Iterator[None]:
    """Allowlist the one type torch 2.6+ refuses in checkpoints saved before it.

    The frozen ``training.load_checkpoint`` loads with ``weights_only=True``,
    and the prior's optimizer state embeds ``torch.torch_version.TorchVersion``.
    ``training.py`` cannot change, so the allowlist lives here as it does in
    the workbench. It names that one trusted type and nothing a checkpoint
    could choose for itself.

    中文：放行 torch 2.6+ 默认拒绝的旧检查点内嵌的 TorchVersion 类型。training.py 属于
    冻结发布，不能改，所以放行列表写在这里。只放行这一个可信类型。
    """
    import torch
    from torch.torch_version import TorchVersion

    with torch.serialization.safe_globals([TorchVersion]):
        yield


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class TorchEngine:
    """The :class:`biocandidate.lab.retrain.Engine` that runs real checkpoints.

    中文：运行真实检查点的引擎。
    """

    def __init__(self, repo_root: Path | str, *, device: str = "cpu",
                 prior: str = PRIOR["path"], corpus_path: Path | str | None = None,
                 split_path: Path | str | None = None) -> None:
        self.repo_root = Path(repo_root).resolve()
        self.device = device
        self.prior = prior
        self.corpus_path = None if corpus_path is None else Path(corpus_path)
        self.split_path = None if split_path is None else Path(split_path)
        self._lock = threading.RLock()
        self._located: dict[str, Any] | None = None
        self._files: dict[str, Any] | None = None
        self._train: list[Any] | None = None
        self._anchor: list[Any] | None = None
        self._models: dict[str, tuple[Any, int, int]] = {}
        self._order: list[str] = []

    # --- the development corpus -----------------------------------------------

    def describe(self) -> dict[str, Any]:
        """Whether the corpus and its split can be found and are the files the prior was trained on.

        Hashes two files and reads the prior's manifest; it does not parse the
        corpus, so it is cheap enough to call on every status request.

        中文：开发语料及其切分能否找到，且是否就是先验训练时用的文件。只算两个文件的
        哈希并读先验的清单，不解析语料，因此每次查询状态时调用也足够快。
        """
        with self._lock:
            if self._located is None:
                try:
                    self._located = self._read_prior()
                except Exception as error:  # noqa: BLE001 - reported, never raised, by describe()
                    return {"available": False, "identity": None, "train": None, "anchor": None,
                            "source_path": None, "error": f"读不出先验检查点：{type(error).__name__}: {error}"}
            # an unavailable corpus is looked for again next time: the file may arrive
            if self._files is None or not self._files.get("available"):
                self._files = self._check(self._located)
            # paths of the files stay inside the engine: the caller serializes this
            return {key: value for key, value in self._files.items()
                    if key not in ("corpus_file", "split_file")}

    def train_keys(self) -> list[tuple[str, str]]:
        """The enzyme-substrate pair of every row of the prior's training partition, in row order.

        中文：先验训练分区每一行的酶-底物对，按行序排列。
        """
        with self._lock:
            self._load_corpus()
            return [(record.sequence, record.substrate_smiles) for record in self._train]

    def _read_prior(self) -> dict[str, Any]:
        import torch

        path = self._resolve(self.prior)
        with _safe_globals():
            payload = torch.load(path, map_location="cpu", weights_only=True)
        manifest = payload.get("data_manifest") or {}
        identity = (manifest.get("source") or {}).get("identity")
        if not isinstance(identity, dict) or not identity.get("sha256"):
            raise EngineUnavailable("先验检查点里没有记录开发语料的身份，无法确定回放样本与锚点")
        # the prior's manifest nests the source: {"source": {"identity": ..., "source": path}}
        recorded = (manifest.get("split") or {}).get("path")
        source = (manifest.get("source") or {}).get("source")
        return {
            "identity": {key: identity[key] for key in ("sha256", "size_bytes", "row_count")
                         if key in identity},
            "split_sha256": ((manifest.get("split") or {}).get("identity") or {}).get("sha256"),
            "corpus": [path for path in (self.corpus_path, Path(source) if source else None)
                       if path is not None],
            "split": [path for path in (
                self.split_path, Path(recorded) if recorded else None,
                self.repo_root / SPLIT_IN_REPOSITORY) if path is not None],
        }

    def _check(self, located: dict[str, Any]) -> dict[str, Any]:
        state: dict[str, Any] = {"available": False, "error": None, "identity": located["identity"],
                                 "split_sha256": located["split_sha256"],
                                 "train": None, "anchor": None, "source_path": None}
        found = self._find(located["corpus"], located["identity"].get("size_bytes"),
                           located["identity"]["sha256"], "开发语料")
        if isinstance(found, str):
            state["error"] = found
            return state
        state["source_path"] = str(found)
        if not located["split_sha256"]:
            state["error"] = "先验检查点里没有记录切分清单的哈希，无法确认锚点样本"
            return state
        split = self._find(located["split"], None, located["split_sha256"], "同源切分清单")
        if isinstance(split, str):
            state["error"] = split
            return state
        state.update(available=True, corpus_file=found, split_file=split)
        return state

    @staticmethod
    def _find(candidates: Sequence[Path], size: int | None, digest: str, what: str) -> Path | str:
        """The first candidate that exists, and whether it is the file with the recorded identity.

        中文：第一个存在的候选路径，并核对它是否就是记录过身份的那个文件。
        """
        for candidate in candidates:
            if not candidate.is_file():
                continue
            if size is not None and candidate.stat().st_size != size:
                return f"{what}文件的大小与先验记录的不符：{candidate}"
            if _sha256(candidate) != digest:
                return f"{what}文件的哈希与先验记录的不符：{candidate}"
            return candidate
        shown = "；".join(str(candidate) for candidate in candidates) or "（未给出路径）"
        return (f"找不到{what}（先验训练时使用的文件）：{shown}。"
                "请把文件放回原处，或启动服务时用 --dev-corpus / --dev-split 指定位置")

    def _load_corpus(self) -> None:
        """Parse the corpus once per process, exactly as the prior's run did. The lock is held.

        中文：每个进程只解析一次语料，做法与先验那次训练完全一致。调用时须已持锁。
        """
        if self._train is not None:
            return
        from biocandidate.data import (
            aggregate_pair_measurements,
            apply_split_manifest,
            read_unikp_json,
        )

        state = self._files or self._check(self._located or self._read_prior())
        if not state.get("available"):
            raise EngineUnavailable(str(state.get("error") or "开发语料不可用"))
        read = read_unikp_json(state["corpus_file"])
        records = apply_split_manifest(
            read.records, state["split_file"], source_identity=dict(state["identity"]))
        aggregated = aggregate_pair_measurements(
            sorted(records, key=lambda record: record.source_row))
        self._train = [record for record in aggregated if record.split == "train"]
        self._anchor = [record for record in aggregated if record.split == "validation"]
        if not self._train or not self._anchor:
            self._train = self._anchor = None
            raise EngineUnavailable("开发语料的训练分区或验证分区为空")
        self._files = {**state, "train": len(self._train), "anchor": len(self._anchor)}

    # --- predictions ----------------------------------------------------------

    def predict(self, model_path: str, rows: Sequence[dict[str, Any]]) -> list[float]:
        """The model's log10 kcat for each row. One number in, one number out.

        中文：模型对每一行给出的 log10 kcat。
        """
        return self._forward(model_path, self._records(rows))

    def anchor(self, model_path: str) -> dict[str, Any]:
        """The frozen ``evaluate_model`` on the public validation partition.

        中文：在公开验证分区上运行冻结的 evaluate_model。
        """

        from biocandidate.evaluation import evaluate_model

        with self._lock:
            self._load_corpus()
            records = list(self._anchor)
        model = self._cached(model_path)
        metrics = evaluate_model(model, self._loader(model, records), self._device(), model.config)
        return {"n": int(metrics[TASK]["count"]), "rmse": float(metrics[TASK]["rmse"]),
                "mae": float(metrics[TASK]["mae"])}

    def _forward(self, model_path: str, records: Sequence[Any]) -> list[float]:
        import torch

        from biocandidate.training import move_batch

        model = self._cached(model_path)
        task = model.config.task_names.index(TASK)
        out: list[float] = []
        with torch.no_grad():
            for batch in self._loader(model, records):
                output = model(move_batch(batch, self._device()))
                out.extend(float(value) for value in output["mean"][:, task].cpu())
        return out

    # --- the fine-tune --------------------------------------------------------

    def fine_tune(self, model_path: str, rows: Sequence[dict[str, Any]], replay: Sequence[int],
                  target: Path, *, seed: int, hyperparameters: dict[str, Any],
                  manifest: dict[str, Any], progress: Progress | None = None) -> dict[str, Any]:
        """Fine-tune a copy of ``model_path`` and save it to ``target``; the source is not touched.

        中文：微调 ``model_path`` 的一份副本并保存到 ``target``；源文件不动。
        """
        import torch

        from torch.utils.data import DataLoader

        from biocandidate.data import EnzymeSubstrateCollator
        from biocandidate.evaluation import evaluate_model
        from biocandidate.training import (
            RecordDataset,
            create_lr_scheduler,
            run_epoch,
            save_checkpoint,
        )

        started = time.perf_counter()
        with self._lock:
            self._load_corpus()
            chosen = [self._train[index] for index in replay]
            anchor = list(self._anchor)
        device = self._device()
        epochs = int(hyperparameters["epochs"])
        model = self._fresh(model_path)
        if TASK not in model.config.task_names:
            raise EngineUnavailable("这个检查点没有训练 log10_kcat 任务")
        records = self._records(rows) + chosen
        generator = torch.Generator().manual_seed(seed)
        loader = DataLoader(
            RecordDataset(records), batch_size=int(hyperparameters["batch_size"]), shuffle=True,
            collate_fn=EnzymeSubstrateCollator(context_buckets=model.config.context_buckets,
                                               task_names=model.config.task_names),
            num_workers=0, generator=generator)
        optimizer = torch.optim.AdamW(model.parameters(),
                                      lr=float(hyperparameters["learning_rate"]),
                                      weight_decay=float(hyperparameters["weight_decay"]))
        scheduler = create_lr_scheduler(optimizer, warmup_epochs=0, total_epochs=epochs)
        # half the cores train, the other half keep serving records
        threads = torch.get_num_threads()
        torch.set_num_threads(max(1, (os.cpu_count() or 2) // 2))
        torch.manual_seed(seed)
        if device.type == "cuda":
            torch.cuda.manual_seed_all(seed)
            os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
        # the same seed and the same data give the same weights where the backend
        # allows it; an operation that cannot be made deterministic warns. (The file's
        # bytes are another matter: the frozen save_checkpoint writes its archive through
        # a randomly named temporary directory, so equal weights are not an equal file.)
        deterministic = torch.are_deterministic_algorithms_enabled()
        torch.use_deterministic_algorithms(True, warn_only=True)
        try:
            history: list[dict[str, Any]] = []
            for epoch in range(1, epochs + 1):
                metrics = run_epoch(model, loader, device, optimizer)
                scheduler.step()
                history.append({"epoch": epoch, "loss": metrics.loss,
                                "observed_labels": metrics.observed_labels})
                if progress is not None:
                    progress("train", f"第 {epoch}/{epochs} 轮，训练 {len(records)} 条"
                             f"（实验记录 {len(rows)} + 回放 {len(chosen)}）",
                             0.05 + 0.65 * epoch / epochs)
            # measured before saving, so that the file carries its own anchor error
            measured = evaluate_model(model, self._loader(model, anchor), device, model.config)
            save_checkpoint(
                target, model, optimizer, epoch=epochs, data_manifest=manifest,
                metrics={"epoch": epochs, "train_loss": history[-1]["loss"],
                         "train_observed_labels": history[-1]["observed_labels"],
                         "validation_observed_labels": int(measured[TASK]["count"]),
                         "validation_tasks": measured}, data_loader_generator_state=generator.get_state())
        finally:
            torch.set_num_threads(threads)
            torch.use_deterministic_algorithms(deterministic, warn_only=True)
        anchor_metrics = measured[TASK]
        return {
            "sha256": _sha256(target), "epochs": history,
            "seconds": round(time.perf_counter() - started, 1),
            "anchor": {"n": int(anchor_metrics["count"]), "rmse": float(anchor_metrics["rmse"]),
                       "mae": float(anchor_metrics["mae"])},
            "replay_indices": list(replay),
            "replay_source_rows": sorted({row for record in chosen
                                          for row in (record.source_rows or (record.source_row,))}),
            "device": str(device), "records": len(records), "deterministic_algorithms": True,
        }

    # --- helpers --------------------------------------------------------------

    def _device(self):
        import torch

        return torch.device(self.device)

    def _resolve(self, relative: str) -> Path:
        path = (self.repo_root / relative).resolve()
        if not path.is_relative_to(self.repo_root):
            raise EngineUnavailable(f"模型路径不在仓库内：{relative}")
        if not path.is_file():
            raise EngineUnavailable(f"模型文件不存在：{relative}")
        return path

    def _cached(self, relative: str) -> Any:
        """A loaded, evaluated model, reused while the file behind it is unchanged.

        中文：已加载并处于评估模式的模型；只要文件未变就复用。
        """
        with self._lock:
            path = self._resolve(relative)
            stat = path.stat()
            key = str(path)
            entry = self._models.get(key)
            if entry is not None and entry[1] == stat.st_mtime_ns and entry[2] == stat.st_size:
                return entry[0]
            model = self._load(path)
            self._models[key] = (model, stat.st_mtime_ns, stat.st_size)
            self._order.append(key)
            while len(self._order) > 4:
                self._models.pop(self._order.pop(0), None)
            return model

    def _fresh(self, relative: str) -> Any:
        """A private copy to train: never the one that serves predictions.

        中文：一份用于训练的私有副本，绝不是正在提供预测的那一份。
        """
        with self._lock:
            return self._load(self._resolve(relative))

    def _load(self, path: Path) -> Any:

        from biocandidate.training import load_checkpoint

        with _safe_globals():
            model, _ = load_checkpoint(path, self._device())
        return model.eval()

    def _records(self, rows: Sequence[dict[str, Any]]) -> list[Any]:
        """Laboratory rows as the governed record type, with exactly the input they were scored with.

        中文：把实验记录行转成受治理的记录类型，模型输入与打分时完全一致。
        """
        from biocandidate.data import EnzymeSubstrateRecord
        from biocandidate.data.schema import EvidenceTier

        out = []
        for index, row in enumerate(rows):
            data = row["candidate"]
            label = row.get("label_log10")
            out.append(EnzymeSubstrateRecord(
                candidate_id=str(row["record_id"]), sequence=str(data["sequence"]),
                substrate_smiles=str(data["substrate_smiles"]),
                substrate_name=str(data.get("substrate_name") or ""),
                organism=str(data.get("organism") or ""), ec=str(data.get("ec") or ""),
                enzyme_type=str(data.get("enzyme_type") or "unknown"),
                reaction=str(data.get("reaction") or ""),
                log10_kcat=None if label is None else float(label),
                evidence_tier=EvidenceTier(LAB_EVIDENCE), source_dataset=LAB_SOURCE,
                source_row=index))
        return out

    def _loader(self, model: Any, records: Sequence[Any]) -> Any:
        from torch.utils.data import DataLoader

        from biocandidate.data import EnzymeSubstrateCollator
        from biocandidate.training import RecordDataset

        return DataLoader(RecordDataset(records), batch_size=EVALUATION_BATCH, shuffle=False,
                          collate_fn=EnzymeSubstrateCollator(
                              context_buckets=model.config.context_buckets,
                              task_names=model.config.task_names),
                          num_workers=0)


__all__ = ["TorchEngine"]
