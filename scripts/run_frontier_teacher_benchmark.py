"""Run the first frontier-teacher disagreement benchmark on 10-HDA candidates.

Teachers:
  * BioCandidateRanker frozen prior (existing predictions);
  * UniKP Mode B, three frozen ExtraTrees seeds;
  * CataPro Mode B, three frozen kcat-head seeds;
  * CatPred Mode B is registered but blocked because candidate PDB structures
    are unavailable; no structure is fabricated.

The script extracts/reuses ProtT5, MolT5+MACCS, and UniKP SMILES-transformer
features, runs the local frozen teachers, and reports disagreement. There are
no ground-truth labels for these 18 candidates, so the output is a teacher
agreement/priority analysis, not an accuracy benchmark.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import pickle
import re
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))
_USER_SITE = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
if _USER_SITE not in sys.path:
    sys.path.insert(0, _USER_SITE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import MACCSkeys  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from biocandidate.frontier_teachers import (  # noqa: E402
    TeacherPrediction,
    TeacherRegistry,
    file_sha256,
    prediction_matrix,
)

CANDIDATE_FILES = {
    "task1_10h2da_pathway": ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway.json",
    "task2_10hda_terminal_oxidation": ROOT / "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation.json",
}
PREDICTION_FILES = {
    "task1_10h2da_pathway": ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json",
    "task2_10hda_terminal_oxidation": ROOT / "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation-predictions.json",
}
UNIKP_ROOT = Path(
    r"D:\biological\Metabolic model prediction\Integrated_Yeast_MetaTwin_Deployment"
    r"\04_prediction_plugins\UniKP"
)
PROTT5 = UNIKP_ROOT / "models" / "prot_t5_xl_uniref50"
MOLT5 = ROOT / "artifacts/catapro-mode-b/models/molt5-base-smiles2caption"
UNIKP_MODE_B = ROOT / "artifacts/external/sota-homology-cold/unikp-mode-b"
CATAPRO_MODE_B = ROOT / "artifacts/catapro-mode-b/full"
OUT_DIR = ROOT / "artifacts/frontier-teachers"
SEEDS = (7, 42, 123)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sequence_text(sequence: str) -> str:
    sequence = sequence if len(sequence) <= 1000 else sequence[:500] + sequence[-500:]
    return re.sub(r"[UZOB]", "X", " ".join(sequence))


def load_candidates() -> list[dict]:
    rows = []
    for task, path in CANDIDATE_FILES.items():
        payload = json.loads(path.read_text(encoding="utf-8"))
        for row in payload["candidates"]:
            rows.append({
                "candidate_id": row["candidate_id"],
                "task": task,
                "sequence": row["sequence"],
                "substrate_smiles": row["substrate_smiles"],
                "substrate_name": row["substrate_name"],
                "organism": row["organism"],
                "ec": row["ec"],
                "reaction": row["reaction"],
            })
    return rows


def load_prior_predictions() -> dict[str, dict]:
    out = {}
    for path in PREDICTION_FILES.values():
        payload = json.loads(path.read_text(encoding="utf-8"))
        for row in payload["predictions"]:
            out[row["candidate_id"]] = row["tasks"]["log10_kcat"]
    return out


def _cache_file(cache_dir: Path, key: str, identity: str) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    return cache_dir / f"{key}-{identity[:12]}.npy"


def _cache_meta(path: Path) -> dict:
    return json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))


def _write_cache(path: Path, array: np.ndarray, metadata: dict) -> None:
    np.save(path, array)
    path.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def extract_prott5(sequences: list[str], device: str) -> dict[str, np.ndarray]:
    from transformers import AutoTokenizer, T5EncoderModel

    identity = sha256(PROTT5 / "pytorch_model.bin")
    tokenizer = AutoTokenizer.from_pretrained(str(PROTT5), do_lower_case=False, local_files_only=True)
    encoder = T5EncoderModel.from_pretrained(str(PROTT5), local_files_only=True).to(device).eval()
    output = {}
    for sequence in sequences:
        key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        path = _cache_file(OUT_DIR / "cache/prott5", key, identity)
        if path.exists():
            meta = _cache_meta(path)
            if meta.get("sequence_sha256") == key and meta.get("model_sha256") == identity:
                output[sequence] = np.load(path, allow_pickle=False)
                continue
        batch = tokenizer([sequence_text(sequence)], add_special_tokens=True,
                          padding=True, return_tensors="pt").to(device)
        with torch.inference_mode():
            hidden = encoder(**batch).last_hidden_state[0].cpu().numpy()
        length = int(batch["attention_mask"][0].sum())
        vector = hidden[:length - 1].astype(np.float64).mean(axis=0)
        _write_cache(path, vector, {
            "sequence_sha256": key, "model_sha256": identity,
            "shape": list(vector.shape), "pooling": "mean_over_residues_excluding_eos",
        })
        output[sequence] = vector
    del encoder, tokenizer
    if device == "cuda":
        torch.cuda.empty_cache()
    return output


def extract_molt5_maccs(smiles_list: list[str], device: str) -> dict[str, np.ndarray]:
    from transformers import T5EncoderModel, T5Tokenizer

    identity = sha256(MOLT5 / "pytorch_model.bin")
    tokenizer = T5Tokenizer.from_pretrained(str(MOLT5), local_files_only=True)
    encoder = T5EncoderModel.from_pretrained(str(MOLT5), local_files_only=True).to(device).eval()
    output = {}
    for smiles in smiles_list:
        key = hashlib.sha256(smiles.encode("utf-8")).hexdigest()
        path = _cache_file(OUT_DIR / "cache/molt5_maccs", key, identity)
        if path.exists():
            meta = _cache_meta(path)
            if meta.get("smiles_sha256") == key and meta.get("model_sha256") == identity:
                output[smiles] = np.load(path, allow_pickle=False)
                continue
        ids = tokenizer(smiles, return_tensors="pt").input_ids.to(device)
        with torch.inference_mode():
            value = encoder(input_ids=ids).last_hidden_state[0, :-1].mean(dim=0).cpu().numpy()
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"invalid SMILES: {smiles}")
        maccs = np.asarray(list(MACCSkeys.GenMACCSKeys(mol).ToBitString()), dtype=np.float32)
        vector = np.concatenate([value, maccs]).astype(np.float32)
        if vector.shape != (935,):
            raise ValueError(f"unexpected molecule feature shape: {vector.shape}")
        _write_cache(path, vector, {
            "smiles_sha256": key, "model_sha256": identity,
            "shape": list(vector.shape), "representation": "MolT5 mean768 + MACCS167",
        })
        output[smiles] = vector
    del encoder, tokenizer
    if device == "cuda":
        torch.cuda.empty_cache()
    return output


def extract_unikp_smiles(smiles_list: list[str]) -> dict[str, np.ndarray]:
    code_dir = UNIKP_ROOT / "code"
    models_dir = UNIKP_ROOT / "models"
    sys.path.insert(0, str(code_dir))
    from build_vocab import WordVocab
    from pretrain_trfm import TrfmSeq2seq
    from utils import split as split_smiles

    import __main__
    __main__.WordVocab = WordVocab
    vocab = WordVocab.load_vocab(str(models_dir / "vocab.pkl"))
    trfm = TrfmSeq2seq(len(vocab), 256, len(vocab), 4)
    trfm.load_state_dict(torch.load(models_dir / "trfm_12_23000.pkl",
                                    map_location="cpu", weights_only=True))
    trfm.eval()
    identity = sha256(models_dir / "trfm_12_23000.pkl")
    output = {}
    pad_index, unk_index, sos_index, eos_index = 0, 1, 2, 3
    for smiles in smiles_list:
        key = hashlib.sha256(smiles.encode("utf-8")).hexdigest()
        path = _cache_file(OUT_DIR / "cache/unikp_smiles", key, identity)
        if path.exists():
            meta = _cache_meta(path)
            if meta.get("smiles_sha256") == key and meta.get("model_sha256") == identity:
                output[smiles] = np.load(path, allow_pickle=False)
                continue
        tokens = split_smiles(smiles)
        if len(tokens) > 218:
            tokens = tokens[:109] + tokens[-109:]
        ids = [vocab.stoi.get(token, unk_index) for token in tokens]
        ids = [sos_index] + ids + [eos_index]
        ids.extend([pad_index] * (220 - len(ids)))
        vector = np.asarray(trfm.encode(torch.t(torch.tensor([ids]))))[0]
        if vector.shape != (1024,):
            raise ValueError(f"unexpected UniKP SMILES feature shape: {vector.shape}")
        _write_cache(path, vector, {
            "smiles_sha256": key, "model_sha256": identity,
            "shape": list(vector.shape), "representation": "UniKP SMILES transformer",
        })
        output[smiles] = vector
    return output


def run_unikp(rows: list[dict], prot: dict[str, np.ndarray],
              smi: dict[str, np.ndarray]) -> list[TeacherPrediction]:
    x = np.stack([
        np.concatenate([smi[row["substrate_smiles"]], prot[row["sequence"]]])
        for row in rows
    ]).astype(np.float32)
    predictions = []
    for seed in SEEDS:
        with (UNIKP_MODE_B / f"seed{seed}" / "model.pkl").open("rb") as handle:
            model = pickle.load(handle)
        values = model.predict(x)
        for row, value in zip(rows, values):
            predictions.append(TeacherPrediction(
                candidate_id=row["candidate_id"], teacher="unikp_mode_b",
                seed=seed, log10_kcat=float(value),
                metadata={"model_sha256": sha256(UNIKP_MODE_B / f"seed{seed}" / "model.pkl")},
            ))
    return predictions


def run_catapro(rows: list[dict], prot: dict[str, np.ndarray],
                mol: dict[str, np.ndarray], device: str) -> list[TeacherPrediction]:
    import run_catapro_mode_b as run

    module = run.source_module("training/kcat/model.py")
    x = np.stack([
        np.concatenate([prot[row["sequence"]], mol[row["substrate_smiles"]]])
        for row in rows
    ]).astype(np.float32)
    xt = torch.from_numpy(x).to(device)
    predictions = []
    for seed in SEEDS:
        model = module.KcatModel(rate=0.0, device=device)
        model.load_state_dict(torch.load(
            CATAPRO_MODE_B / f"seed{seed}" / "best.pt", map_location=device, weights_only=True
        ))
        model.eval()
        with torch.inference_mode():
            values = torch.cat([
                model(xt[start:start + 64, :1024], xt[start:start + 64, 1024:]).ravel().cpu()
                for start in range(0, len(rows), 64)
            ]).numpy()
        for row, value in zip(rows, values):
            predictions.append(TeacherPrediction(
                candidate_id=row["candidate_id"], teacher="catapro_mode_b",
                seed=seed, log10_kcat=float(value),
                metadata={"model_sha256": sha256(CATAPRO_MODE_B / f"seed{seed}" / "best.pt")},
            ))
    return predictions


def disagreement_analysis(predictions: list[TeacherPrediction], rows: list[dict]) -> dict:
    matrix = prediction_matrix(predictions)
    teachers = list(matrix.columns)
    per_candidate = []
    for candidate_id, values in matrix.iterrows():
        per_candidate.append({
            "candidate_id": candidate_id,
            **{teacher: float(values[teacher]) for teacher in teachers},
            "teacher_mean": float(values.mean()),
            "teacher_std": float(values.std(ddof=0)),
            "teacher_range": float(values.max() - values.min()),
        })
    pairwise = {}
    for i, left in enumerate(teachers):
        for right in teachers[i + 1:]:
            rho, p = spearmanr(matrix[left], matrix[right])
            pairwise[f"{left}__{right}"] = {
                "spearman": float(rho), "p_value": float(p),
                "pearson": float(matrix[left].corr(matrix[right])),
            }
    top = sorted(per_candidate, key=lambda row: -row["teacher_std"])[:10]
    return {
        "teachers": teachers,
        "candidates": int(len(matrix)),
        "pairwise": pairwise,
        "top_disagreement": top,
        "per_candidate": per_candidate,
        "claim_boundary": (
            "No ground-truth labels for these candidates. Disagreement identifies "
            "where teacher reliability is uncertain; it does not identify the correct teacher."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rows = load_candidates()
    prior = load_prior_predictions()
    sequences = sorted({row["sequence"] for row in rows})
    smiles = sorted({row["substrate_smiles"] for row in rows})
    print(f"candidates={len(rows)} unique_sequences={len(sequences)} unique_smiles={len(smiles)}")

    print("extracting ProtT5...")
    prot = extract_prott5(sequences, args.device)
    print("extracting MolT5+MACCS...")
    mol = extract_molt5_maccs(smiles, args.device)
    print("extracting UniKP SMILES features...")
    smi = extract_unikp_smiles(smiles)

    predictions = []
    for row in rows:
        value = prior[row["candidate_id"]]
        predictions.append(TeacherPrediction(
            candidate_id=row["candidate_id"], teacher="biocandidate_prior",
            seed=0, log10_kcat=float(value["mean"]),
            metadata={"standard_deviation": float(value["standard_deviation"])},
        ))
    print("running UniKP Mode B...")
    predictions.extend(run_unikp(rows, prot, smi))
    print("running CataPro Mode B...")
    predictions.extend(run_catapro(rows, prot, mol, args.device))

    registry = TeacherRegistry()
    registry.save(OUT_DIR / "teacher_registry.json")
    frame = pd.DataFrame([prediction.to_dict() for prediction in predictions])
    frame.to_csv(OUT_DIR / "teacher_predictions.csv", index=False)
    analysis = disagreement_analysis(predictions, rows)
    (OUT_DIR / "disagreement_summary.json").write_text(
        json.dumps(analysis, indent=2) + "\n", encoding="utf-8"
    )
    pd.DataFrame(analysis["per_candidate"]).to_csv(
        OUT_DIR / "teacher_disagreement.csv", index=False
    )

    manifest = {
        "build": "frontier_teacher_disagreement_10hda",
        "date": str(date.today()),
        "inputs": {
            **{name: {"path": str(path), "sha256": sha256(path)} for name, path in CANDIDATE_FILES.items()},
            **{name: {"path": str(path), "sha256": sha256(path)} for name, path in PREDICTION_FILES.items()},
            "prot_t5_weight": {"path": str(PROTT5 / "pytorch_model.bin"), "sha256": sha256(PROTT5 / "pytorch_model.bin")},
            "molt5_weight": {"path": str(MOLT5 / "pytorch_model.bin"), "sha256": sha256(MOLT5 / "pytorch_model.bin")},
            "unikp_smiles_weight": {"path": str(UNIKP_ROOT / "models/trfm_12_23000.pkl"), "sha256": sha256(UNIKP_ROOT / "models/trfm_12_23000.pkl")},
        },
        "models": {
            "unikp_mode_b": {str(seed): sha256(UNIKP_MODE_B / f"seed{seed}" / "model.pkl") for seed in SEEDS},
            "catapro_mode_b": {str(seed): sha256(CATAPRO_MODE_B / f"seed{seed}" / "best.pt") for seed in SEEDS},
        },
        "registry": registry.to_dict(),
        "outputs": {
            path.name: {"sha256": sha256(path), "size_bytes": path.stat().st_size}
            for path in sorted(OUT_DIR.iterdir())
            if path.is_file() and path.name != "manifest.json"
        },
        "claim_boundary": (
            "Teacher disagreement benchmark only. No ground truth, no accuracy claim, "
            "no teacher is declared correct. CatPred is blocked for missing candidate PDBs."
        ),
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print("\nPairwise agreement:")
    print(json.dumps(analysis["pairwise"], indent=1))
    print("\nTop disagreement:")
    print(pd.DataFrame(analysis["top_disagreement"]).to_string(index=False))
    print(f"-> {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
