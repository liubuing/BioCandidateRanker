"""Conditional (temperature/pH) kcat training under draft feature contract v2.

治理角色: standalone draft experiment for docs/FEATURE_CONTRACT_V2_CN.md.
Touches no frozen source file: it imports biocandidate model/data components,
wraps the context encoder with a condition projection, and trains a
chunk_transformer reference architecture on the CatPred-DB kcat splits with
temperature/pH conditions. The judgment experiment: does conditioning beat the
unconditional reference (chunk-transformer-seed42, test RMSE 1.2076)?

中文: 契约 v2 草案的条件化训练实验。不改任何冻结源文件:导入 biocandidate 组件,
给上下文编码器包一层条件投影,在 CatPred-DB kcat 分片上以温度/pH 条件训练
chunk_transformer 参照架构。判定实验:条件化能否胜过无条件参照(test RMSE 1.2076)?
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from pathlib import Path

import torch
import torch.nn as nn
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biocandidate import BioCandidateRanker, ModelConfig  # noqa: E402
from biocandidate.data.collate import EnzymeSubstrateCollator  # noqa: E402
from biocandidate.data.schema import EnzymeSubstrateRecord, EvidenceTier  # noqa: E402
from biocandidate.model.encoders import ContextEncoder  # noqa: E402

CATPRED = ROOT / "artifacts" / "external" / "catpred-db"
OUT = None  # set in main from --output-dir
SPLIT_MAP = {"train": "train", "val": "validation", "test": "test"}
TASKS = ("log10_kcat",)
RETRACTIONS_PATH = ROOT / "configs" / "catpred_retractions.json"


def sha256_file(path: Path) -> str:
    """Return the file's SHA256 digest.
    中文：返回文件的 SHA256 摘要。
    """
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def retracted_checkpoint_hashes() -> set[str]:
    """Load the hashes of checkpoints whose metrics have been retracted.
    中文：读取已撤回指标的 checkpoint 哈希集合。
    """
    if not RETRACTIONS_PATH.is_file():
        return set()
    payload = json.loads(RETRACTIONS_PATH.read_text(encoding="utf-8"))
    hashes: set[str] = set()
    for entry in payload.get("retractions", []):
        hashes.update(entry.get("checkpoint_sha256", []))
    return hashes


def assert_checkpoint_allowed(path: Path, allow_retracted: bool = False) -> str:
    """Refuse a checkpoint whose metrics are under retraction unless explicitly allowed.
    中文：拒绝使用指标已撤回的 checkpoint；除非显式允许。
    """
    digest = sha256_file(path)
    if digest in retracted_checkpoint_hashes() and not allow_retracted:
        raise SystemExit(
            f"refusing retracted checkpoint {path} ({digest}); "
            f"see {RETRACTIONS_PATH.relative_to(ROOT)}")

    return digest


class _PairsDataset(torch.utils.data.Dataset):
    """Dataset that owns its own pair list instead of closing over a loop variable.
    中文：数据集自己持有 pair 列表，避免闭包捕获循环变量导致 split 串线。
    """

    def __init__(self, pairs: list[tuple]) -> None:
        self.pairs = pairs

    def __len__(self) -> int:
        return len(self.pairs)

    def __getitem__(self, index: int) -> tuple:
        return self.pairs[index]


def build_split_loaders(records: dict[str, list], cond: dict[str, list],
                        collator, batch_size: int = 64) -> dict[str, DataLoader]:
    """Build one loader per split, each bound to its own records and conditions.
    中文：为每个 split 构建独立 loader，各自绑定自己的记录与条件张量。
    """
    loaders: dict[str, DataLoader] = {}
    for split in ("train", "validation", "test"):
        pairs = list(zip(records[split], cond[split]))

        def _collate(items, _collator=collator):
            batch = _collator([record for record, _ in items])
            batch["conditions"] = torch.stack([condition for _, condition in items])
            return batch

        loaders[split] = DataLoader(
            _PairsDataset(pairs),
            batch_size=batch_size,
            shuffle=(split == "train"),
            collate_fn=_collate,
            num_workers=0,
        )
    # Regression guard for the 2026-11-12 leak: all three loaders previously
    # closed over the final loop value and silently served the test split.
    for split, loader in loaders.items():
        if len(loader.dataset) != len(records[split]):
            raise RuntimeError(
                f"loader isolation failed for {split}: "
                f"{len(loader.dataset)} rows vs {len(records[split])} records")
    return loaders



class ConditionedContextEncoder(nn.Module):
    """Wrap the frozen ContextEncoder and add a T/pH condition projection.

    The batch loop assigns `_conditions` before each forward; this keeps the
    frozen forward path untouched while injecting the condition vector.
    中文: 包冻结的 ContextEncoder,前向时叠加条件投影;条件由训练循环在每个批次
    前通过 `_conditions` 赋值,冻结前向路径保持不动。
    """

    def __init__(self, inner: ContextEncoder, d_model: int) -> None:
        super().__init__()
        self.inner = inner
        self.cond_proj = torch.nn.Sequential(
            torch.nn.Linear(3, d_model), torch.nn.SiLU(), torch.nn.Linear(d_model, d_model))
        self._conditions: torch.Tensor | None = None

    def forward(self, context_ids, fba_context, fba_context_mask):
        tokens, mask = self.inner(context_ids, fba_context, fba_context_mask)
        if self._conditions is not None:
            tokens = tokens + self.cond_proj(self._conditions).unsqueeze(1)
        return tokens, mask


def load_rows() -> list[dict]:
    rows = []
    for split_csv, split in SPLIT_MAP.items():
        with open(CATPRED / "kcat" / f"kcat_{split_csv}.csv", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                try:
                    value = float(row["log10_value"])
                except (TypeError, ValueError):
                    continue
                temp = float(row["temperature"]) if row.get("temperature") not in ("", "NaN", "nan", None) else None
                ph = float(row["ph"]) if row.get("ph") not in ("", "NaN", "nan", None) else None
                rows.append({
                    "sequence": (row.get("sequence") or "").strip(),
                    "smiles": (row.get("reactant_smiles") or "").strip(),
                    "reaction": (row.get("reaction_smiles") or "").strip(),
                    "log10_kcat": value,
                    "temperature": temp,
                    "ph": ph,
                    "split": split,
                    "ec": (row.get("ec") or "").strip(),
                })
    return rows


def make_record(row: dict, index: int) -> EnzymeSubstrateRecord:
    return EnzymeSubstrateRecord(
        sequence=row["sequence"], substrate_smiles=row["smiles"], organism="",
        ec=row["ec"], enzyme_type="wildtype", candidate_id=f"cpd-{index}",
        substrate_name="", reaction=row["reaction"], evidence_tier=EvidenceTier.DIRECT,
        source_dataset="catpred-db", source_row=index, split=row["split"],
        kinetic_label_metadata=(), log10_kcat=row["log10_kcat"],
        log10_km=None, log10_kcat_per_km=None,
    )


def condition_tensor(row: dict, stats: dict) -> torch.Tensor:
    t, p = row["temperature"], row["ph"]
    if t is None and p is None:
        return torch.tensor([0.0, 0.0, 0.0])
    parts = []
    if t is None:
        parts.append(0.0)
    else:
        parts.append((t - stats["t_mean"]) / stats["t_std"])
    if p is None:
        parts.append(0.0)
    else:
        parts.append((p - stats["p_mean"]) / stats["p_std"])
    parts.append(1.0)
    return torch.tensor(parts, dtype=torch.float32)


def gaussian_nll(mean, log_variance, labels, label_mask, evidence_weight):
    mask = label_mask[:, 0].float()
    y = labels[:, 0]
    nll = 0.5 * (log_variance[:, 0] + (y - mean[:, 0]) ** 2 / torch.exp(log_variance[:, 0]))
    weighted = (nll * mask * evidence_weight).sum() / (mask * evidence_weight).sum().clamp_min(1.0)
    return weighted


def predict(model, loader, device):
    model.eval()
    means, logvars, labels = [], [], []
    with torch.no_grad():
        for batch in loader:
            conditions = batch.pop("conditions").to(device)
            model.context._conditions = conditions
            for key in list(batch):
                batch[key] = batch[key].to(device)
            output = model(batch)
            model.context._conditions = None
            means.append(output["mean"][:, 0].cpu())
            logvars.append(output["log_variance"][:, 0].cpu())
            labels.append(batch["labels"][:, 0].cpu())
    return torch.cat(means), torch.cat(logvars), torch.cat(labels)


def metrics(mean, logvar, y):
    resid = mean - y
    rmse = math.sqrt(torch.mean(resid ** 2).item())
    mae = torch.mean(resid.abs()).item()
    a, b = mean.numpy(), y.numpy()
    import numpy as np
    pearson = float(np.corrcoef(a, b)[0, 1])
    sd = torch.exp(0.5 * logvar)
    cov1 = torch.mean(((y - mean).abs() <= sd).float()).item()
    cov2 = torch.mean(((y - mean).abs() <= 2 * sd).float()).item()
    return {"rmse": round(rmse, 4), "mae": round(mae, 4), "pearson": round(pearson, 4),
            "coverage_1sigma": round(cov1, 3), "coverage_2sigma": round(cov2, 3)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--output-dir', default=None,
                        help='output directory; defaults to artifacts/catpred-baseline/conditional-seed<seed>')
    parser.add_argument('--split-json', default=None, help='optional family-cold split manifest to override CSV splits')
    parser.add_argument('--device', default=None, help='cuda, cpu, or a torch device string')
    parser.add_argument('--batch-size', type=int, default=64)
    args = parser.parse_args()
    seed = args.seed
    out_dir = Path(args.output_dir) if args.output_dir else Path(
        f'artifacts/catpred-baseline/conditional-seed{seed}')
    if not out_dir.is_absolute():
        out_dir = ROOT / out_dir
    globals()['OUT'] = out_dir
    device = torch.device(args.device) if args.device else torch.device(
        'cuda' if torch.cuda.is_available() else 'cpu')
    torch.manual_seed(seed)
    OUT.mkdir(parents=True, exist_ok=True)

    rows = load_rows()
    if args.split_json:
        split_payload = json.loads(Path(args.split_json).read_text(encoding="utf-8"))
        assignment = {int(r["source_row"]): r["split"] for r in split_payload["rows"]}
        for index, row in enumerate(rows):
            if index not in assignment:
                raise ValueError(f"split manifest missing source_row {index}")
            row["split"] = assignment[index]
    train_rows = [r for r in rows if r["split"] == "train"]
    temps = [r["temperature"] for r in train_rows if r["temperature"] is not None]
    phs = [r["ph"] for r in train_rows if r["ph"] is not None]
    stats = {
        "t_mean": statistics.mean(temps), "t_std": statistics.stdev(temps),
        "p_mean": statistics.mean(phs), "p_std": statistics.stdev(phs),
    }
    print("condition stats:", json.dumps(stats))

    records = {s: [] for s in ("train", "validation", "test")}
    cond = {s: [] for s in ("train", "validation", "test")}
    for index, row in enumerate(rows):
        records[row["split"]].append(make_record(row, index))
        cond[row["split"]].append(condition_tensor(row, stats))

    collator = EnzymeSubstrateCollator(context_buckets=4096, fba_context_dim=8, task_names=TASKS)
    loaders = build_split_loaders(records, cond, collator, batch_size=args.batch_size)

    condition_coverage = {}
    for split in ("train", "validation", "test"):
        rows_for_split = [r for r in rows if r["split"] == split]
        condition_coverage[split] = {
            "rows": len(rows_for_split),
            "temperature_present": sum(r["temperature"] is not None for r in rows_for_split),
            "ph_present": sum(r["ph"] is not None for r in rows_for_split),
            "both_present": sum(
                r["temperature"] is not None and r["ph"] is not None for r in rows_for_split),
            "neither_present": sum(
                r["temperature"] is None and r["ph"] is None for r in rows_for_split),
        }

    config = ModelConfig(task_names=TASKS, d_model=128, num_heads=8, protein_layers=3,
                         molecule_layers=4, fusion_layers=2, protein_chunk_size=128,
                         protein_encoder="chunk_transformer", fusion_mode="task_query",
                         uncertainty_mode="heteroscedastic")
    model = BioCandidateRanker(config).to(device)
    model.context = ConditionedContextEncoder(model.context, config.d_model).to(device)

    optimizer = torch.optim.AdamW(model.parameters(), lr=2e-4)
    best_val, best_state, patience_left = math.inf, None, 5
    best_epoch = None
    history = []
    for epoch in range(1, 31):
        model.train()
        losses = []
        for batch in loaders["train"]:
            conditions = batch.pop("conditions").to(device)
            model.context._conditions = conditions
            for key in batch:
                batch[key] = batch[key].to(device)
            output = model(batch)
            model.context._conditions = None
            loss = gaussian_nll(output["mean"], output["log_variance"],
                                batch["labels"], batch["label_mask"], batch["evidence_weight"])
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            losses.append(loss.item())
        val_mean, val_logvar, val_y = predict(model, loaders["validation"], device)
        val = metrics(val_mean, val_logvar, val_y)
        history.append({"epoch": epoch, "train_loss": round(statistics.mean(losses), 4), "val": val})
        print(json.dumps(history[-1]))
        if val["rmse"] < best_val:
            best_val, patience_left = val["rmse"], 5
            best_epoch = epoch
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        else:
            patience_left -= 1
            if patience_left == 0:
                print(f"early stop at epoch {epoch}")
                break

    model.load_state_dict(best_state)
    test_mean, test_logvar, test_y = predict(model, loaders["test"], device)
    test = metrics(test_mean, test_logvar, test_y)
    validation = history[best_epoch - 1]["val"] if best_epoch else None

    # counterfactual ablation: zero out conditions on test (v1-equivalent behaviour)
    ablated = []
    model.eval()
    with torch.no_grad():
        for batch in loaders["test"]:
            conditions = batch.pop("conditions").to(device)
            model.context._conditions = torch.zeros_like(conditions)
            for key in batch:
                batch[key] = batch[key].to(device)
            output = model(batch)
            ablated.append((output["mean"][:, 0].cpu(), output["log_variance"][:, 0].cpu(),
                            batch["labels"][:, 0].cpu()))
    a_mean = torch.cat([x[0] for x in ablated]); a_logvar = torch.cat([x[1] for x in ablated])
    a_y = torch.cat([x[2] for x in ablated])
    test_ablated = metrics(a_mean, a_logvar, a_y)

    torch.save({"model_state": best_state, "config": config.to_dict(), "condition_stats": stats},
               OUT / "best.pt")
    checkpoint_sha256 = sha256_file(OUT / "best.pt")
    result = {
        "period": "draft feature-contract v2 experiment (docs/FEATURE_CONTRACT_V2_CN.md v0.1, unfrozen)",
        "seed": seed, "architecture": "chunk_transformer + condition projection on context token",
        "feature_contract": "v2-draft",
        "condition_stats": stats,
        "condition_coverage": condition_coverage,
        "split_rows": {split: len(records[split]) for split in ("train", "validation", "test")},
        "best_epoch": best_epoch,
        "validation_metrics": validation,
        "test_metrics": test,
        "test_ablated_conditions": test_ablated,
        "checkpoint_sha256": checkpoint_sha256,
        "unconditional_reference_test_rmse": 1.2076,
        "reference_run": "artifacts/catpred-baseline/draft-runs/chunk-transformer-seed42",
        "judgment": None,
        "epochs_run": len(history),
        "loader_isolation_verified": True,
        "claim_boundary": "Draft-period experiment; not frozen evidence, not external validation.",
    }
    gain = 1.2076 - test["rmse"]
    result["judgment"] = (
        f"conditional test RMSE {test['rmse']} vs unconditional reference 1.2076: "
        f"{'improvement' if gain > 0.02 else ('marginal' if gain > -0.02 else 'no improvement over reference')} "
        f"(delta {gain:+.4f}); ablated-conditions control {test_ablated['rmse']}")
    (OUT / "result.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
