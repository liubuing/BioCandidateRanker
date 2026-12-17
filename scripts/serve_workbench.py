"""Serve an interactive workbench for the project's own capabilities.

The page can run real kcat predictions through the frozen checkpoints, browse
the checkpoints with their recorded validation metrics, and execute the
read-only governance scripts. It exists because the capabilities are otherwise
locked behind CLI invocations with JSON files. The laboratory pages let an
experimenter upload measurements, read the checks they pass, and have what is
usable scored and kept for the next working model; that model is retrained in
the background once enough new records have arrived, and takes over only if it
passes a gate fixed in code.

Endpoints (all JSON unless noted):
  GET  /                the workbench page
  GET  /lab             the laboratory intake page: upload, feedback, records
  GET  /login           the key login page, used when the server serves a LAN
  GET  /dashboard       the readiness dashboard, if it has been generated
  GET  /api/health      server and device status
  GET  /api/models      checkpoints with config and validation metrics
  POST /api/predict     {model, candidates[], calibration_artifact?}
  POST /api/governance  {action} from a fixed allowlist
  *    /api/lab/...     laboratory intake; see biocandidate.lab.api
  POST /api/auth/login  {key} opens a session; /logout and GET /role complete it

Local-only by default: the server binds to 127.0.0.1, the person at the
keyboard is the owner, and the governance actions are an allowlist, not a
shell. Bound to a LAN address (``--host 0.0.0.0``), every request must carry
a session opened with one of two keys printed at start-up: the owner may do
anything, an experimenter may only upload and read. The code that enforces
this is biocandidate.lab.auth; nothing here depends on the page for it.

中文：交互工作台服务器：通过冻结检查点跑真实 kcat 预测、浏览检查点及其验证指标、
执行只读治理脚本。实验室页面让实验员上传测量、查看检查结果，合格的数据被打分并
留给下一版工作模型；新记录攒够后在工作台之外的后台线程里重训，通过写死在代码里的
验收门才接管打分。默认仅绑定本机；绑定局域网地址后，每个请求都要带钥匙登录
开启的会话，实验员账号只能上传和查看。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Sequence
from urllib.parse import parse_qs, quote

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

INDEX_PATH = Path(__file__).resolve().parent / "workbench_static" / "index.html"
#: Pages the server hands out as static files.
LAB_PATH = INDEX_PATH.with_name("lab.html")
LOGIN_PATH = INDEX_PATH.with_name("login.html")
PAGES = {"/": INDEX_PATH, "/index.html": INDEX_PATH, "/lab": LAB_PATH, "/login": LOGIN_PATH}
#: The laboratory and login APIs take workbooks and plate exports, so their
#: request bodies may be far larger than the workbench's JSON.
LAB_PREFIXES = ("/api/lab/", "/api/auth/")
LAB_BODY_LIMIT = 64_000_000
WORKBENCH_BODY_LIMIT = 8_000_000
#: How much of a request body the server will still read before refusing it;
#: reading it to the end is what lets the client see the 413.
DRAIN_LIMIT = 256_000_000
#: Reachable without a session when the server is bound to a LAN address.
OPEN_PATHS = frozenset({"/login", "/api/auth/login", "/api/auth/role"})
#: The pages are single files with inline script and style and load nothing
#: from elsewhere; this keeps them that way and bars framing.
PAGE_CSP = (
    "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data: blob:; connect-src 'self'; frame-ancestors 'none'; "
    "base-uri 'self'; form-action 'self'"
)
DEFAULT_CHECKPOINT_GLOBS = ("artifacts/*/best.pt", "artifacts/*/*/best.pt")

GOVERNANCE_ACTIONS: dict[str, list[str]] = {
    "license_audit": [sys.executable, "scripts/audit_development_corpus_license.py"],
    "pool_dashboard": [sys.executable, "scripts/prospective_pool_dashboard.py"],
    "request_status": [sys.executable, "scripts/external_request_status.py"],
    "figure1_regenerate": [sys.executable, "scripts/figure1_data_task_map.py"],
    "archive_verify": [
        sys.executable,
        "scripts/verify_release_archive.py",
        "artifacts/release-archive/software-implementation-v12.zip",
    ],
}
GOVERNANCE_TIMEOUT_SECONDS = 120

WARNING_TEXT = "Computational ranking only; not experimental validation."
CHECKPOINT_SUFFIX = ".pt"


def _safe_load_globals():
    """Allowlist the globals torch 2.6+ refuses by default.

    Checkpoints saved before torch 2.6 embed torch.torch_version.TorchVersion,
    and the feature-MLP checkpoints embed numpy object reconstruction, which
    weights_only loading rejects. training.load_checkpoint is part of the
    frozen release manifest, so the shim lives here instead. Only stdlib-free
    trusted types are allowed: no arbitrary class from the checkpoint resolves.
    
中文：放行 torch 2.6+ 默认拒绝的全局量（旧检查点内嵌 torch 对象所需）。
"""
    import numpy as np
    import torch
    from torch.torch_version import TorchVersion

    allowed = [TorchVersion, np.ndarray, np.dtype]
    for name in ("_reconstruct",):
        allowed.append(getattr(np._core.multiarray, name, None))
    for dtype_name in ("float16", "float32", "float64", "int8", "int16",
                       "int32", "int64", "uint8", "bool_"):
        allowed.append(getattr(np, f"{dtype_name}", None))
        allowed.append(getattr(np.dtypes, f"{dtype_name[0].upper()}{dtype_name[1:]}DType", None))
    allowed = [item for item in allowed if item is not None]
    return torch.serialization.safe_globals(allowed)


class ModelCache:
    """Load checkpoints on demand and keep a small pool of live models.
中文：按需加载检查点并维护小的活模型池。
"""

    def __init__(self, root: Path, device: str, capacity: int = 2):
        self.root = root
        self.device = device
        self.capacity = capacity
        self._entries: dict[str, tuple[Any, dict, float]] = {}
        self._order: list[str] = []
        self.lock = threading.Lock()

    def get(self, relative: str):
        """Return the cached model for a checkpoint, loading it on first use or mtime change.
中文：返回检查点的缓存模型，首次使用或 mtime 变化时加载。
"""
        import torch
        from biocandidate.training import load_checkpoint

        path = self.resolve(relative)
        stamp = path.stat().st_mtime
        with self.lock:
            entry = self._entries.get(relative)
            if entry and entry[2] == stamp:
                self._order.remove(relative)
                self._order.append(relative)
                return entry[0], entry[1]
        with _safe_load_globals():
            model, checkpoint = load_checkpoint(path, torch.device(self.device))
        with self.lock:
            self._entries[relative] = (model, checkpoint, stamp)
            self._order.append(relative)
            while len(self._order) > self.capacity:
                self._entries.pop(self._order.pop(0), None)
        return model, checkpoint

    def resolve(self, relative: str) -> Path:
        """Refuse anything outside the repository or outside the checkpoint set.
中文：拒绝仓库之外或检查点集合之外的任何路径。
"""
        candidate = self.resolve_data(relative)
        if candidate.suffix != CHECKPOINT_SUFFIX:
            raise ValueError("model path must point at a checkpoint file")
        return candidate

    def resolve_data(self, relative: str) -> Path:
        """Any repository file: checkpoints, calibration artifacts, and so on.
中文：任意仓库文件：检查点、校准工件等。
"""
        candidate = (self.root / relative).resolve()
        if not candidate.is_relative_to(self.root):
            raise ValueError("path must stay inside the repository")
        if not candidate.is_file():
            raise ValueError(f"file not found: {relative}")
        return candidate


def list_models(root: Path) -> list[dict[str, Any]]:
    """Summarize every checkpoint without loading it onto the accelerator.
中文：不把检查点载入加速器即汇总其信息。
"""
    import torch

    models: list[dict[str, Any]] = []
    for pattern in DEFAULT_CHECKPOINT_GLOBS:
        for path in sorted(root.glob(pattern)):
            try:
                with _safe_load_globals():
                    payload = torch.load(path, map_location="cpu", weights_only=True)
                if "model_config" not in payload:
                    # Feature-MLP baselines store a different layout; they are
                    # listed for completeness but are not prediction models.
                    models.append(
                        {
                            "path": path.relative_to(root).as_posix(),
                            "tasks": [],
                            "feature_baseline": payload.get("feature"),
                            "epoch": payload.get("selected_epoch"),
                            "size_bytes": path.stat().st_size,
                            "validation": {},
                        }
                    )
                    continue
                config = payload["model_config"]
                validation = payload.get("metrics", {}).get("validation_tasks", {})
                models.append(
                    {
                        "path": path.relative_to(root).as_posix(),
                        "tasks": list(config.get("task_names", [])),
                        "protein_encoder": config.get("protein_encoder"),
                        "esm2_model_name": config.get("esm2_model_name"),
                        "d_model": config.get("d_model"),
                        "fusion_mode": config.get("fusion_mode"),
                        "uncertainty_mode": config.get("uncertainty_mode"),
                        "epoch": payload.get("epoch"),
                        "size_bytes": path.stat().st_size,
                        "validation": {
                            task: {
                                key: validation[task][key]
                                for key in ("count", "mae", "rmse", "pearson")
                                if key in validation[task]
                            }
                            for task in config.get("task_names", [])
                            if task in validation
                        },
                    }
                )
            except Exception as error:  # noqa: BLE001 - listing must survive one bad file
                models.append(
                    {
                        "path": path.relative_to(root).as_posix(),
                        "error": f"{type(error).__name__}: {error}",
                    }
                )
    return models


def parse_candidates(payload: Any) -> list[dict[str, Any]]:
    """Validate and normalize the candidate list from a request body.
中文：校验并规范化请求体中的候选列表。
"""
    if isinstance(payload, dict):
        rows = payload.get("candidates")
    else:
        rows = payload
    if not isinstance(rows, list) or not rows:
        raise ValueError("request must carry a non-empty candidates list")
    normalized: list[dict[str, Any]] = []
    for index, row in enumerate(rows):
        if not isinstance(row, dict):
            raise ValueError(f"candidate {index} is not an object")
        sequence = str(row.get("sequence", "")).strip()
        smiles = str(row.get("substrate_smiles", "")).strip()
        if not sequence:
            raise ValueError(f"candidate {index} is missing sequence")
        if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYXBZJUOacdefghiklmnpqrstvwyxbzjuo\s]+", sequence):
            raise ValueError(
                f"candidate {index} sequence contains non-residue characters"
            )
        if not smiles:
            raise ValueError(f"candidate {index} is missing substrate_smiles")
        normalized.append(
            {
                "candidate_id": str(row.get("candidate_id", index)),
                "sequence": sequence.upper().replace(" ", ""),
                "substrate_smiles": smiles,
                "substrate_name": str(row.get("substrate_name", "")),
                "organism": str(row.get("organism", "")),
                "ec": str(row.get("ec", "")),
                "enzyme_type": str(row.get("enzyme_type", "unknown")),
                "reaction": str(row.get("reaction", "")),
            }
        )
    return normalized


def run_prediction(
    cache: ModelCache,
    model_path: str,
    candidates: list[dict[str, Any]],
    calibration_artifact: str | None,
    fba_payload: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Mirror cli.predict_command's in-memory flow and result shape.

    cli.py is part of the frozen release manifest, so the shared logic is
    re-expressed here rather than refactored; a test pins the two together.
    An optional fba_payload attaches governed FBA context features produced by
    biocandidate.fba_context.
    
中文：镜像 cli.predict_command 的内存流程与结果形状（cli.py 属冻结发布）。
"""
    import torch
    from biocandidate.data import FBAFeatureMetadata, EnzymeSubstrateRecord

    model, checkpoint = cache.get(model_path)

    fba_metadata = None
    fba_context: tuple[float, ...] = ()
    if fba_payload:
        body = fba_payload.get("metadata", {})
        features = fba_payload.get("features")
        if not isinstance(features, list) or not features:
            raise ValueError("fba payload must carry a non-empty features list")
        fba_metadata = FBAFeatureMetadata(
            schema_version=int(body.get("schema_version", 1)),
            feature_ids=tuple(body.get("feature_ids", ())),
            model_id=str(body.get("model_id", "")),
            solver_id=str(body.get("solver_id", "")),
            objective_id=str(body.get("objective_id", "")),
            condition_id=str(body.get("condition_id", "")),
        )
        if len(fba_metadata.feature_ids) != model.config.fba_context_dim:
            raise ValueError(
                f"FBA feature width {len(fba_metadata.feature_ids)} does not match "
                f"checkpoint configured width {model.config.fba_context_dim}"
            )
        if len(features) != len(fba_metadata.feature_ids):
            raise ValueError(
                f"fba features length {len(features)} != feature_ids length "
                f"{len(fba_metadata.feature_ids)}"
            )
        fba_context = tuple(float(value) for value in features)

    records = [
        EnzymeSubstrateRecord(
            candidate_id=row["candidate_id"],
            sequence=row["sequence"],
            substrate_smiles=row["substrate_smiles"],
            substrate_name=row["substrate_name"],
            organism=row["organism"],
            ec=row["ec"],
            enzyme_type=row["enzyme_type"],
            reaction=row["reaction"],
            fba_context=fba_context,
            fba_feature_metadata=fba_metadata,
            source_dataset="workbench",
            source_row=index,
        )
        for index, row in enumerate(candidates)
    ]

    from biocandidate.data.collate import EnzymeSubstrateCollator

    collator = EnzymeSubstrateCollator(
        context_buckets=model.config.context_buckets,
        fba_context_dim=model.config.fba_context_dim,
    )
    batch = {
        name: value.to(cache.device) for name, value in collator(records).items()
    }
    model.eval()
    with torch.no_grad():
        output = model(batch)

    calibration_payload = None
    calibration_task = None
    calibrator = None
    conformal_intervals: dict[str, Any] = {}
    if calibration_artifact:
        from biocandidate.calibration import (
            conformal_calibrator_from_dict,
            load_calibration_artifact,
        )

        calibrator, calibration_payload = load_calibration_artifact(
            cache.resolve_data(calibration_artifact)
        )
        identities = calibration_payload["identities"]
        calibration_task = identities.get("task")
        if calibration_task not in model.config.task_names:
            raise ValueError("calibration artifact task is not defined by the checkpoint")
        checkpoint_path = cache.resolve(model_path)
        expected = {
            "checkpoint": {
                "sha256": hashlib.sha256(checkpoint_path.read_bytes()).hexdigest(),
                "size_bytes": checkpoint_path.stat().st_size,
            },
            "task": calibration_task,
        }
        if identities != expected:
            raise ValueError("calibration artifact identity mismatch")
        conformal_intervals = {
            name: conformal_calibrator_from_dict(body)
            for name, body in calibration_payload.get("conformal_intervals", {}).items()
        }

    validation_tasks = checkpoint.get("metrics", {}).get("validation_tasks", {})
    predictions = []
    for row, record in enumerate(records):
        tasks: dict[str, Any] = {}
        for index, task in enumerate(model.config.task_names):
            observed = int(validation_tasks.get(task, {}).get("count", 0))
            if observed == 0:
                tasks[task] = {
                    "status": "untrained_no_labels",
                    "mean": None,
                    "standard_deviation": None,
                }
                continue
            mean_value = output["mean"][row, index]
            deviation_value = output["standard_deviation"][row, index]
            mean = float(mean_value)
            deviation = float(deviation_value)
            intervals: dict[str, Any] | None = None
            calibrated_deviation: float | None = None
            if calibrator is not None and task == calibration_task:
                calibrated_mean, calibrated = calibrator.calibrate(
                    mean_value.reshape(1), deviation_value.reshape(1)
                )
                calibrated_deviation = float(calibrated[0])
                intervals = {}
                for name, conformal in conformal_intervals.items():
                    bounds = conformal.interval(
                        calibrated_mean,
                        calibrated if conformal.normalized else None,
                    )
                    intervals[name] = {
                        "lower": None if not math.isfinite(float(bounds[0][0])) else float(bounds[0][0]),
                        "upper": None if not math.isfinite(float(bounds[1][0])) else float(bounds[1][0]),
                    }
            tasks[task] = {
                "status": "trained",
                "mean": mean,
                "standard_deviation": deviation,
                "raw_standard_deviation": deviation,
                "calibrated_standard_deviation": calibrated_deviation,
                "conformal_intervals": intervals,
            }
        predictions.append({"candidate_id": record.candidate_id, "tasks": tasks})

    result = {
        "checkpoint": model_path,
        "input_identity": {
            "row_count": len(candidates),
            "sha256": hashlib.sha256(
                json.dumps(candidates, sort_keys=True).encode("utf-8")
            ).hexdigest(),
        },
        "predictions": predictions,
        "warning": WARNING_TEXT,
    }
    if fba_metadata is not None:
        result["fba"] = {
            "attached": True,
            "metadata": {
                "model_id": fba_metadata.model_id,
                "objective_id": fba_metadata.objective_id,
                "condition_id": fba_metadata.condition_id,
                "feature_ids": list(fba_metadata.feature_ids),
            },
            "note": (
                "FBA context was attached, but no shipped checkpoint was trained "
                "with flux labels: the flux pathway is untrained, so this "
                "demonstrates the plumbing rather than a validated input."
            ),
        }
    return result


def fba_scenario_vector(root: Path, body: dict[str, Any]) -> dict[str, Any]:
    """Encode one scenario as a surrogate's fba_context input.
中文：把一个场景编码为代理的 fba_context 输入。
"""
    from biocandidate import fba_surrogate

    # Defaults come from the model registry, not from a re-export: the yeast
    # model's medium (10 / 1000) differs from the E. coli one, and relying on a
    # re-exported constant is how this broke when an unused import was tidied.
    from biocandidate.fba_context import DEFAULT_GLUCOSE, DEFAULT_OXYGEN, MODEL_REGISTRY

    model_id = str(body.get("model_id", "iML1515"))
    spec = MODEL_REGISTRY.get(model_id, {})
    return fba_surrogate.scenario_input_vector(
        model_id,
        str(body.get("preset", "baseline")),
        float(body.get("glucose", spec.get("default_glucose", DEFAULT_GLUCOSE))),
        float(body.get("oxygen", spec.get("default_oxygen", DEFAULT_OXYGEN))),
        str(body.get("target", "growth")),
    )


def fba_surrogate_predict(root: Path, body: dict[str, Any]) -> dict[str, Any]:
    """Predict growth for one scenario through a distilled surrogate checkpoint.
中文：通过蒸馏代理检查点预测一个场景的生长。
"""
    from biocandidate import fba_surrogate

    model_id = str(body.get("model_id", "iML1515"))
    target = str(body.get("target", "growth"))
    surrogate_path = body.get("surrogate_path") or f"artifacts/fba-surrogate-{model_id}/best.pt"
    vector = fba_scenario_vector(root, {**body, "target": target})
    candidate = {
        "candidate_id": f"surrogate-{model_id}-{body.get('preset', 'baseline')}-{target}",
        "sequence": "X",
        "substrate_smiles": "O",
        "reaction": fba_surrogate.MODEL_REGISTRY[model_id]["objective_id"],
        **fba_surrogate.CARRIER_CONTEXT,
    }
    result = run_prediction(
        WorkbenchHandler.cache,
        surrogate_path,
        parse_candidates([candidate]),
        None,
        fba_payload={"features": vector["features"], "metadata": vector["metadata"]},
    )
    task = result["predictions"][0]["tasks"].get("log10_flux", {})
    if task.get("status") != "trained":
        raise ValueError("surrogate checkpoint has no trained log10_flux task")
    out_of_range = vector.get("out_of_range", [])
    return {
        "surrogate": surrogate_path,
        "gem_model_id": model_id,
        "target": target,
        # Extrapolation is not a crash, so the value is still returned, but it is
        # labelled and the caller is told to use cobra instead. The key belongs on
        # the returned payload, not on the intermediate prediction result.
        "out_of_range": out_of_range,
        "out_of_range_note": (
            "This query is outside the surrogate's trained envelope; use the FBA "
            "run above for a valid answer."
        )
        if out_of_range
        else None,
        "value": 10 ** float(task["mean"]),
        "mean_log10": float(task["mean"]),
        "standard_deviation_log10": task.get("standard_deviation"),
        "condition_id": vector["metadata"]["condition_id"],
        "claim_boundary": fba_surrogate.SURROGATE_CLAIM_BOUNDARY,
    }


def run_governance(root: Path, action: str) -> dict[str, Any]:
    """Execute one allowlisted governance script and return its JSON output.
中文：执行一个白名单治理脚本并返回其 JSON 输出。
"""
    if action not in GOVERNANCE_ACTIONS:
        known = ", ".join(sorted(GOVERNANCE_ACTIONS))
        raise ValueError(f"unknown governance action {action!r}; known: {known}")
    command = GOVERNANCE_ACTIONS[action]
    completed = subprocess.run(
        command,
        cwd=root,
        capture_output=True,
        text=True,
        timeout=GOVERNANCE_TIMEOUT_SECONDS,
        check=False,
    )
    if completed.returncode != 0:
        return {
            "action": action,
            "ok": False,
            "returncode": completed.returncode,
            "stderr": completed.stderr[-4000:],
        }
    try:
        parsed = json.loads(completed.stdout)
    except json.JSONDecodeError:
        parsed = {"raw": completed.stdout[-4000:]}
    return {"action": action, "ok": True, "result": parsed}


_FBA_MODEL_CACHE: dict[str, Any] = {}
_FBA_LOCK = threading.Lock()


def _fba_model(model_id: str, root: Path):
    """Load each registered GEM once; cobra models are reused via context managers.
中文：每个注册 GEM 只加载一次；cobra 模型经上下文管理器复用。
"""
    from biocandidate import fba_context

    with _FBA_LOCK:
        if model_id not in _FBA_MODEL_CACHE:
            config = fba_context.load_model_config(model_id, root=root)
            resolved = root / config["path"]
            _FBA_MODEL_CACHE[model_id] = {
                "model": fba_context.load_model(model_id, resolved),
                "sha256": config["sha256"],
            }
        return _FBA_MODEL_CACHE[model_id]


def fba_status(root: Path) -> dict[str, Any]:
    """Report availability, hashes, presets, and surrogate coverage per GEM model.
中文：逐 GEM 模型报告可用性、哈希、预设与代理覆盖。
"""
    from biocandidate import fba_context

    models = {}
    for model_id in fba_context.model_ids():
        entry = {}
        try:
            config = fba_context.load_model_config(model_id, root=root)
            resolved = root / config["path"]
            entry.update(
                {
                    "available": resolved.is_file(),
                    "sha256": config["sha256"],
                    "objective_id": fba_context.MODEL_REGISTRY[model_id]["objective_id"],
                    "citation": fba_context.MODEL_REGISTRY[model_id]["citation"],
                    "presets": fba_context.presets_for(model_id),
                "default_glucose": fba_context.MODEL_REGISTRY[model_id].get("default_glucose"),
                "default_oxygen": fba_context.MODEL_REGISTRY[model_id].get("default_oxygen"),
                }
            )
            # The surrogate has its own scenario vocabulary: for yeast the FBA
            # presets and the trained scenarios do not overlap at all, and
            # feeding an FBA preset name to the surrogate fails.
            try:
                from biocandidate import fba_surrogate

                entry["surrogate_scenarios"] = sorted(
                    fba_surrogate.SCENARIOS_BY_MODEL.get(model_id, {})
                )
                entry["surrogate_targets"] = list(
                    fba_surrogate.MODEL_TARGETS.get(model_id, ())
                )
            except Exception as error:  # noqa: BLE001 - status must survive
                entry["surrogate_scenarios"] = []
                entry["surrogate_targets"] = []
                entry["surrogate_error"] = str(error)
        except Exception as error:  # noqa: BLE001 - status must survive a bad config
            entry.update({"available": False, "error": str(error)})
        models[model_id] = entry

    surrogates = []
    for path in sorted(root.glob("artifacts/fba-surrogate-*/best.pt")):
        gem_model_id = path.parent.name.replace("fba-surrogate-", "")
        metrics_file = path.parent / "metrics.json"
        metrics = (
            json.loads(metrics_file.read_text(encoding="utf-8"))
            if metrics_file.is_file()
            else {}
        )
        surrogates.append(
            {
                "path": path.relative_to(root).as_posix(),
                "gem_model_id": gem_model_id,
                "test_rmse_log10": metrics.get("test_rmse_log10"),
                "mean_baseline_rmse_log10": metrics.get("test_mean_baseline_rmse_log10"),
            }
        )
    return {
        "models": models,
        "surrogates": surrogates,
        "feature_width_note": (
            "Both models emit 8-wide vectors matching ModelConfig.fba_context_dim."
        ),
    }


def fba_run(root: Path, body: dict[str, Any]) -> dict[str, Any]:
    """Run the governed FBA context for one registered model and scenario body.
中文：为一个注册模型与场景请求运行受治理 FBA 上下文。
"""
    from biocandidate import fba_context

    model_id = str(body.get("model_id", "iML1515"))
    entry = _fba_model(model_id, root)
    return fba_context.run_fba_context(
        model_id=model_id,
        preset=str(body.get("preset", "baseline")),
        glucose=None if body.get("glucose") is None else float(body["glucose"]),
        oxygen=None if body.get("oxygen") is None else float(body["oxygen"]),
        growth_min=float(body.get("growth_min", 0.0)),
        with_fva=bool(body.get("with_fva", False)),
        model=entry["model"],
        model_sha256=entry["sha256"],
    )


class WorkbenchHandler(BaseHTTPRequestHandler):
    server_version = "BioCandidateRankerWorkbench/1.0"
    # A browser keeps connections open for its next request; without a limit
    # each one would hold a server thread forever.
    timeout = 120
    cache: ModelCache
    root: Path
    #: biocandidate.lab.auth.AccessControl and biocandidate.lab.api.LabApi; both
    #: are set in main() and imported lazily so that importing this module
    #: stays free of the package's heavy dependencies.
    access: Any = None
    lab: Any = None
    lab_root: Path | None = None
    #: where the development corpus the prior was trained on can be found when
    #: the path recorded in the prior's checkpoint no longer resolves
    dev_corpus: Path | None = None
    dev_split: Path | None = None
    _lab_lock = threading.Lock()

    def log_message(self, fmt: str, *args: Any) -> None:  # keep the console quiet
        pass

    def _send(self, status: int, body: bytes, content_type: str,
              headers: Sequence[tuple[str, str]] = ()) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        for name, value in headers:
            self.send_header(name, value)
        self.end_headers()
        self.wfile.write(body)

    def _send_json(self, status: int, payload: Any,
                   headers: Sequence[tuple[str, str]] = ()) -> None:
        body = json.dumps(payload, indent=2).encode("utf-8")
        self._send(status, body, "application/json; charset=utf-8", headers)

    def _redirect(self, location: str) -> None:
        self.send_response(302)
        self.send_header("Location", location)
        self.send_header("Content-Length", "0")
        self.send_header("Cache-Control", "no-store")
        self.end_headers()

    def _split(self) -> tuple[str, dict[str, list[str]]]:
        """Return the request path without its query, and the parsed query.

        中文：返回去掉查询串的请求路径与解析后的查询参数。
        """
        path, _, query = self.path.partition("?")
        return path, parse_qs(query)

    def _page(self, target: Path) -> None:
        if target.is_file():
            self._send(200, target.read_bytes(), "text/html; charset=utf-8",
                       [("Content-Security-Policy", PAGE_CSP)])
        else:
            self._send_json(404, {"error": f"missing {target}"})

    # --- who is asking ---------------------------------------------------------

    def _access(self) -> Any:
        if self.access is None:
            from biocandidate.lab.auth import AccessControl

            self.access = AccessControl({}, lan=False)
        return self.access

    def _lab_api(self) -> Any:
        if self.lab is None:
            with self._lab_lock:
                if self.lab is None:
                    type(self).lab = build_lab_api(
                        self.lab_root or (self.root / "artifacts/lab-intake"),
                        self.cache, self.root, dev_corpus=self.dev_corpus, dev_split=self.dev_split)
        return self.lab

    def _guard(self, write: bool) -> str | None:
        """Refuse what must not reach a handler; return the role, or None once answered.

        Three checks, in order. The ``Host`` header must name this machine (a
        page on another site cannot then reach a localhost server through DNS
        rebinding). A state-changing request must be same-origin. And when the
        server is bound to a LAN address, every request must carry a session:
        the owner may do anything, an experimenter only what the laboratory
        pages offer.

        中文：拦截不该到达处理函数的请求，返回请求的角色（已作答时返回 None）。依次检查
        Host 头（防 DNS 重绑定）、写请求同源、以及局域网模式下的登录与角色权限。
        """
        path = self.path.partition("?")[0]
        access = self._access()
        try:
            access.check_host(self.headers.get("Host"))
            if write:
                access.check_origin(self.headers.get("Origin"), self.headers.get("Host"))
        except ValueError as error:  # AccessError
            self._send_json(403, {"error": str(error)})
            return None
        if not access.lan:
            self.actor = "owner"
            return "owner"
        role = access.role(self.headers)
        self.actor = role
        if path in OPEN_PATHS:
            return role or ""
        if role is None:
            if path.startswith("/api/"):
                self._send_json(401, {"error": "login required", "login": "/login"})
            else:
                self._redirect("/login")
            return None
        if role != "owner" and not path.startswith(LAB_PREFIXES) and path != "/lab":
            # Prediction and governance stay with the owner: an experimenter
            # must not be able to predict a locked-lane construct by pasting it
            # into the general workbench.
            if path.startswith("/api/"):
                self._send_json(403, {"error": "这个功能只有 owner 可以用；"
                                               "实验员账号请使用数据录入页 /lab"})
            else:
                self._redirect("/lab")
            return None
        return role

    # --- HTTP methods ----------------------------------------------------------

    def do_GET(self) -> None:  # noqa: N802 - stdlib API
        path, query = self._split()
        if self._guard(write=False) is None:
            return
        if path in PAGES:
            self._page(PAGES[path])
        elif path.startswith(LAB_PREFIXES):
            self._lab("GET", path, query, b"")
        elif path == "/api/health":
            self._send_json(
                200,
                {
                    "status": "ok",
                    "device": self.cache.device,
                    "loaded_models": len(self.cache._entries),
                },
            )
        elif path == "/api/models":
            try:
                self._send_json(200, {"models": list_models(self.root)})
            except Exception as error:  # noqa: BLE001
                self._send_json(500, {"error": str(error)})
        elif path == "/api/fba/status":
            try:
                self._send_json(200, fba_status(self.root))
            except Exception as error:  # noqa: BLE001
                self._send_json(500, {"error": str(error)})
        elif path == "/dashboard":
            target = self.root / "artifacts/dashboard/readiness-dashboard.html"
            if target.is_file():
                self._send(200, target.read_bytes(), "text/html; charset=utf-8")
            else:
                self._send_json(
                    404,
                    {
                        "error": "dashboard not generated yet",
                        "remedy": "python scripts/build_readiness_dashboard.py",
                    },
                )
        else:
            self._send_json(404, {"error": f"no route for {path}"})

    def do_POST(self) -> None:  # noqa: N802 - stdlib API
        path, query = self._split()
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            self._send_json(400, {"error": "invalid Content-Length"})
            return
        if length < 0:
            self._send_json(400, {"error": "invalid Content-Length"})
            return
        limit = LAB_BODY_LIMIT if path.startswith(LAB_PREFIXES) else WORKBENCH_BODY_LIMIT
        if self._guard(write=True) is None:
            self._drain(length)
            return
        if length > limit:
            self._drain(length)
            self._send_json(413, {"error": f"request body too large; the limit is {limit} bytes"})
            return
        body_bytes = self.rfile.read(length)
        if path.startswith(LAB_PREFIXES):
            self._lab("POST", path, query, body_bytes)
            return
        try:
            body = json.loads(body_bytes or b"{}")
        except json.JSONDecodeError as error:
            self._send_json(400, {"error": f"invalid JSON: {error}"})
            return

        if path == "/api/predict":
            try:
                candidates = parse_candidates(body)
                model_path = body.get("model")
                if not model_path:
                    raise ValueError("request must name a model checkpoint")
                result = run_prediction(
                    self.cache,
                    str(model_path),
                    candidates,
                    body.get("calibration_artifact"),
                    fba_payload=body.get("fba"),
                )
                self._send_json(200, result)
            except Exception as error:  # noqa: BLE001 - surfaced to the page
                self._send_json(400, {"error": f"{type(error).__name__}: {error}"})
        elif path == "/api/fba/scenario_vector":
            try:
                self._send_json(200, fba_scenario_vector(self.root, body))
            except Exception as error:  # noqa: BLE001
                self._send_json(400, {"error": f"{type(error).__name__}: {error}"})
        elif path == "/api/fba/surrogate_predict":
            try:
                self._send_json(200, fba_surrogate_predict(self.root, body))
            except Exception as error:  # noqa: BLE001
                self._send_json(400, {"error": f"{type(error).__name__}: {error}"})
        elif path == "/api/fba/run":
            try:
                self._send_json(200, fba_run(self.root, body))
            except Exception as error:  # noqa: BLE001
                self._send_json(400, {"error": f"{type(error).__name__}: {error}"})
        elif path == "/api/governance":
            try:
                self._send_json(200, run_governance(self.root, str(body.get("action"))))
            except Exception as error:  # noqa: BLE001
                self._send_json(400, {"error": str(error)})
        else:
            self._send_json(404, {"error": f"no route for {path}"})

    def _drain(self, length: int) -> None:
        """Read an unread request body to the end, so the client sees the answer.

        中文：把不处理的请求体读完丢弃，让客户端能读到错误响应而不是连接被重置。
        """
        remaining = length
        while 0 < remaining <= DRAIN_LIMIT:
            chunk = self.rfile.read(min(65536, remaining))
            if not chunk:
                break
            remaining -= len(chunk)
        if remaining > 0:
            self.close_connection = True

    # --- laboratory and login requests -----------------------------------------

    def _lab(self, method: str, path: str, query: dict[str, list[str]], raw: bytes) -> None:
        """Hand a laboratory or login request to the module that owns it.

        中文：把实验室与登录请求交给负责的模块。
        """
        try:
            if path.startswith("/api/auth/"):
                status, payload, headers = self._auth(method, path, raw)
                self._send_json(status, payload, headers)
                return
            lab = self._lab_api()
            if method == "GET" and path == "/api/lab/template" and query.get("download"):
                content, media_type, filename = lab.download_template(
                    (query.get("mode") or ["fitted"])[0])
                self._send(200, content, media_type, _attachment_headers(filename))
                return
            status, payload, content_type = lab.handle(
                method, path, query, raw, getattr(self, "actor", None) or "lab")
            if isinstance(payload, (bytes, bytearray)):
                # Never rendered inline: an upload is served back as a download
                # whatever its name or type, so no uploaded page can run here.
                headers = []
                if path.startswith("/api/lab/attachments/"):
                    meta = lab.store.attachment_meta(path.rsplit("/", 1)[-1]) or {}
                    headers = _attachment_headers(str(meta.get("name") or "attachment"))
                elif path == "/api/lab/export":
                    headers = _attachment_headers("lab-staging-bundle.zip")
                self._send(status, bytes(payload), content_type, headers)
                return
            self._send_json(status, payload)
        except Exception as error:  # noqa: BLE001 - a bug must not drop the connection silently
            self._send_json(500, {"error": f"{type(error).__name__}: {error}"})

    def _auth(self, method: str, path: str, raw: bytes
              ) -> tuple[int, Any, list[tuple[str, str]]]:
        """The login, logout, and who-am-I endpoints.

        中文：登录、退出与「我是谁」端点。
        """
        access = self._access()
        if method == "GET" and path == "/api/auth/role":
            from biocandidate.lab.auth import ROLE_LABELS

            return 200, {"role": getattr(self, "actor", None), "lan": access.lan,
                         "labels": ROLE_LABELS}, []
        if method != "POST":
            return 404, {"error": f"no route for {method} {path}"}, []
        try:
            data = json.loads(raw.decode("utf-8") or "{}")
        except (UnicodeDecodeError, json.JSONDecodeError) as error:
            return 400, {"error": f"invalid JSON: {error}"}, []
        if not isinstance(data, dict):
            return 400, {"error": "request body must be a JSON object"}, []
        if path == "/api/auth/login":
            if not access.lan:
                return 200, {"role": "owner", "lan": False}, []
            role = access.login(str(data.get("key", "")))
            if role is None:
                time.sleep(0.5)  # a wrong key must not be cheap to retry
                return 401, {"error": "钥匙不对：请向负责人重新索取登录链接"}, []
            return 200, {"role": role, "lan": True}, [
                ("Set-Cookie", access.cookie(access.open_session(role)))]
        if path == "/api/auth/logout":
            access.logout(self.headers)
            return 200, {"role": None}, [("Set-Cookie", access.clear_cookie())]
        return 404, {"error": f"no route for {method} {path}"}, []


class WorkbenchPredictor:
    """The working model behind the laboratory's predict-then-learn.

    It runs a checkpoint through the same ``run_prediction`` the workbench page
    uses and reports, per row, the log10 kcat the model predicts together with
    the uncertainty the model itself states. That uncertainty is not
    calibrated here: the error ledger measures how often it holds, which is
    the honest way to find out.

    中文：实验室「先测后学」背后的工作模型。用与工作台页面相同的 run_prediction 跑检查点，
    逐行返回模型预测的 log10 kcat 及其自报的不确定度。这里不做校准：区间多久罩住一次实测，
    由误差账本如实统计。
    """

    def __init__(self, cache: ModelCache, root: Path) -> None:
        self.cache = cache
        self.root = root
        self._references: dict[tuple[str, int, int], dict[str, Any] | None] = {}

    def __call__(self, model_path: str, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        result = run_prediction(self.cache, model_path, rows, None)
        out: list[dict[str, Any]] = []
        for prediction in result["predictions"]:
            task = (prediction.get("tasks") or {}).get("log10_kcat") or {}
            mean = task.get("mean")
            if task.get("status") != "trained" or not isinstance(mean, (int, float)):
                out.append({"error": "这个检查点没有训练 log10_kcat 任务，无法给 kcat 打分"})
                continue
            deviation = task.get("standard_deviation")
            usable = (isinstance(deviation, (int, float)) and math.isfinite(deviation)
                      and deviation > 0)
            out.append({"prediction_log10": float(mean),
                        "sigma_log10": float(deviation) if usable else None})
        return out

    def reference(self, model_path: str) -> dict[str, Any] | None:
        """The version's offline error on its own validation split, as recorded in the checkpoint.

        中文：该版本在自己的验证集上的离线误差，读自检查点内记录的指标。
        """
        path = self.cache.resolve_data(model_path)
        stat = path.stat()
        key = (str(path), stat.st_size, stat.st_mtime_ns)
        if key not in self._references:
            self._references[key] = self._read_reference(path)
        return self._references[key]

    @staticmethod
    def _read_reference(path: Path) -> dict[str, Any] | None:
        import torch

        try:
            with _safe_load_globals():
                payload = torch.load(path, map_location="cpu", weights_only=True)
        except Exception:  # noqa: BLE001 - a description is optional, never a reason to fail
            return None
        config = payload.get("model_config") or {}
        if "log10_kcat" not in (config.get("task_names") or []):
            return None
        metrics = (payload.get("metrics") or {}).get("validation_tasks", {}).get("log10_kcat") or {}
        count = metrics.get("count") or 0
        if not count or not isinstance(metrics.get("rmse"), (int, float)):
            return None
        mae = metrics.get("mae")
        return {
            "rmse_log10": float(metrics["rmse"]),
            "mae_log10": float(mae) if isinstance(mae, (int, float)) else None,
            "n": int(count), "split": "validation",
            "note": "这是开发集验证集上的离线误差，不是对新数据的前瞻误差；请以账本里的实测为准。",
        }


def build_lab_api(lab_root: Path, cache: ModelCache, root: Path, *,
                  dev_corpus: Path | None = None, dev_split: Path | None = None) -> Any:
    """The laboratory API with the working model and the retraining engine behind it.

    中文：接上工作模型与重训引擎的实验室 API。
    """
    from biocandidate.lab.api import LabApi
    from biocandidate.lab.finetune import TorchEngine

    engine = TorchEngine(root, device=cache.device, corpus_path=dev_corpus, split_path=dev_split)
    return LabApi(lab_root, predictor=WorkbenchPredictor(cache, root), repo_root=root, engine=engine)


def binds_lan(host: str) -> bool:
    """Whether a bind address lets other machines reach the server.

    Anything but a loopback address does, including ``0.0.0.0`` and ``::``
    (which name every interface) and this machine's own LAN address.

    中文：绑定地址是否让别的机器能访问到服务器。除回环地址外都可以，
    包括 0.0.0.0、:: 和本机的局域网地址。
    """
    from biocandidate.lab.auth import LOOPBACK_NAMES

    return str(host).strip().lower() not in LOOPBACK_NAMES


def _attachment_headers(filename: str) -> list[tuple[str, str]]:
    """Serve a file as a download, with its name safe to put in a header.

    中文：让文件以附件下载，文件名可以安全地放进响应头。
    """
    safe = "".join(
        character if 32 <= ord(character) < 127 and character not in '\\"' else "_"
        for character in filename).strip() or "attachment"
    encoded = quote(filename, safe="")
    return [("Content-Disposition", f'attachment; filename="{safe}"; filename*=UTF-8\'\'{encoded}')]


def main() -> int:
    """Bind the workbench server and serve until interrupted.

    中文：绑定工作台服务并服务至中断。
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="bind address (default 127.0.0.1, local-only); any other address, "
        "such as 0.0.0.0, serves the LAN and requires key login",
    )
    parser.add_argument("--port", type=int, default=8808)
    parser.add_argument(
        "--device",
        default=None,
        help="torch device (default: cuda when available, else cpu)",
    )
    parser.add_argument(
        "--lab-root",
        type=Path,
        default=None,
        help="laboratory store directory (default: <root>/artifacts/lab-intake)",
    )
    parser.add_argument(
        "--allow-hosts",
        default="",
        help="extra host names to accept in the Host header, comma-separated",
    )
    parser.add_argument(
        "--session-hours",
        type=float,
        default=12.0,
        help="hours a login lasts on a LAN-bound server (default 12)",
    )
    parser.add_argument(
        "--dev-corpus",
        type=Path,
        default=None,
        help="development corpus the prior was trained on, when it is not at the path the "
        "prior's checkpoint records; retraining replays a sample of it",
    )
    parser.add_argument(
        "--dev-split",
        type=Path,
        default=None,
        help="the frozen homology split manifest, when it is not where the prior's "
        "checkpoint records; its validation partition is retraining's anchor",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    if args.device:
        device = args.device
    else:
        import torch

        device = "cuda" if torch.cuda.is_available() else "cpu"

    from biocandidate.lab.auth import AccessControl

    lan = binds_lan(args.host)
    lab_root = (args.lab_root or (root / "artifacts/lab-intake")).resolve()
    extra_hosts = [host.strip().lower() for host in args.allow_hosts.split(",") if host.strip()]
    WorkbenchHandler.root = root
    WorkbenchHandler.cache = ModelCache(root, device)
    WorkbenchHandler.lab_root = lab_root
    WorkbenchHandler.dev_corpus = args.dev_corpus
    WorkbenchHandler.dev_split = args.dev_split
    WorkbenchHandler.lab = None
    access = (
        AccessControl.create(lab_root, lan=True, extra_hosts=extra_hosts,
                             session_seconds=max(1, int(args.session_hours * 3600)))
        if lan else AccessControl({}, lan=False))
    WorkbenchHandler.access = access
    if (lab_root / "store.sqlite").is_file():
        # an existing store that cannot be opened must fail here, not at the
        # first upload of the day
        WorkbenchHandler.lab = build_lab_api(lab_root, WorkbenchHandler.cache, root,
                                             dev_corpus=args.dev_corpus, dev_split=args.dev_split)
        retrainer = getattr(WorkbenchHandler.lab, "retrainer", None)
        if retrainer is not None:
            # said at startup, so a corpus that cannot be found is not a surprise
            # on the day the first retraining is due
            corpus = retrainer.engine.describe()
            report_retraining = ("ready" if corpus.get("available")
                                 else f"blocked: {corpus.get('error')}")

    server = ThreadingHTTPServer((args.host, args.port), WorkbenchHandler)
    port = server.server_address[1]
    shown = "127.0.0.1" if args.host in ("0.0.0.0", "::", "") else args.host
    address = f"[{shown}]" if ":" in shown else shown
    base = f"http://{address}:{port}"
    report: dict[str, Any] = {
        "serving": f"{base}/",
        "root": str(root),
        "device": device,
        "lab": f"{base}/lab",
        "lab_root": str(lab_root),
        "dashboard": f"{base}/dashboard",
        "access": "lan: every request needs a key login" if lan else "local-only",
    }
    if lan:
        report["login_links"] = access.login_urls(port)
        report["note"] = ("share only the 'lab' link with experimenters; the 'owner' link "
                          "can change lanes and run governance actions")
    if WorkbenchHandler.lab is not None:
        report["retraining"] = report_retraining
    print(json.dumps(report, indent=2))
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
