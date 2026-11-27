"""Verify the historical F1a manifest or archive the corrected offline predictions."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

PREDICTIONS = ROOT / "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation-predictions.json"
INPUT_SPEC = ROOT / "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation.json"
SEQUENCE_DIR = ROOT / "artifacts/10h2da-yeast-prediction/sequences"
OUTPUT = ROOT / "configs/f1a_prospective_freeze.json"
MODEL_FIELDS = (
    "candidate_id", "sequence", "substrate_smiles", "substrate_name",
    "organism", "ec", "enzyme_type", "reaction",
)

# The four enzymes F1a names, by UniProt accession and the candidate id used in
# the stored prediction, so the manifest resolves to exact prediction entries.
F1A_ENZYMES = (
    {"uniprot": "Q04458", "gene": "HFD1", "role": "long-chain fatty aldehyde dehydrogenase (category evidence)"},
    {"uniprot": "P47771", "gene": "ALD2", "role": "broad aldehyde dehydrogenase"},
    {"uniprot": "P54114", "gene": "ALD3", "role": "broad aldehyde dehydrogenase"},
    {"uniprot": "P54115", "gene": "ALD6", "role": "broad aldehyde dehydrogenase"},
)

SUBSTRATE = {
    "name": "10-oxodecanoate",
    "note": "the F1a substrate, i.e. the second oxidation step of the 10-HDA route",
}

ASSAY = {
    "design": "purified enzyme or competent lysate, kcat and Km on 10-oxodecanoate",
    "detection": "NADH coupled at 340 nm; the coupling enzyme must be shown not to be rate limiting",
    "condition_matching": (
        "pH, temperature, buffer and enzyme concentration recorded per enzyme so the "
        "four are compared under matched conditions"
    ),
}

def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_freeze() -> dict[str, Any]:
    """Assemble a versioned record of current C10 inputs and stored predictions."""
    if not PREDICTIONS.is_file():
        raise SystemExit(f"missing stored predictions: {PREDICTIONS}")

    payload = json.loads(PREDICTIONS.read_text(encoding="utf-8"))
    inputs = json.loads(INPUT_SPEC.read_text(encoding="utf-8"))["candidates"]
    model_inputs = [{field: row[field] for field in MODEL_FIELDS} for row in inputs]
    model_input_sha = hashlib.sha256(json.dumps(model_inputs, sort_keys=True).encode()).hexdigest()
    if payload.get("input_identity") != {"row_count": len(inputs), "sha256": model_input_sha}:
        raise ValueError("stored predictions do not match the logical model inputs")
    by_candidate = {
        entry["candidate_id"]: entry for entry in payload.get("predictions", [])
    }
    by_input = {row["candidate_id"]: row for row in inputs}
    if len(by_input) != len(inputs) or len(by_candidate) != len(payload["predictions"]):
        raise ValueError("duplicate candidate identity")
    if by_input.keys() != by_candidate.keys():
        raise ValueError("stored inputs and predictions cover different candidates")
    sequence_files = {}
    for row in inputs:
        fasta = SEQUENCE_DIR / f"{row['uniprot']}.fasta"
        lines = fasta.read_text(encoding="ascii").splitlines()
        if not lines or not lines[0].startswith(">") or "".join(lines[1:]) != row["sequence"]:
            raise ValueError(f"input sequence differs from {fasta.name}")
        sequence_files[fasta.name] = sha256(fasta)

    frozen: list[dict[str, Any]] = []
    for enzyme in F1A_ENZYMES:
        candidate_id = f"{enzyme['gene']}_{enzyme['uniprot']}_10oxo"
        inputs_row = by_input.get(candidate_id)
        if (not inputs_row or inputs_row["uniprot"] != enzyme["uniprot"]
                or inputs_row["substrate_smiles"] != "O=CCCCCCCCCC(=O)O"):
            raise ValueError(f"incorrect C10 input for {candidate_id}")
        task = by_candidate[candidate_id]["tasks"]["log10_kcat"]
        if (task.get("status") != "trained" or not math.isfinite(task["mean"])
                or not math.isfinite(task["standard_deviation"])
                or task["standard_deviation"] <= 0):
            raise ValueError(f"{candidate_id} carries no finite trained kcat estimate")
        frozen.append(
            {
                "uniprot": enzyme["uniprot"],
                "gene": enzyme["gene"],
                "category_role": enzyme["role"],
                "candidate_id": candidate_id,
                "predicted_log10_kcat": task["mean"],
                "predicted_kcat_s-1": 10 ** task["mean"],
                "predicted_standard_deviation_log10": task["standard_deviation"],
            }
        )

    # The predicted ordering is what F1a tests. Sorting descending by prediction
    # and recording the rank here is the whole point of freezing early.
    for rank, entry in enumerate(
        sorted(frozen, key=lambda item: -item["predicted_log10_kcat"]), start=1
    ):
        entry["predicted_rank"] = rank

    estimates = [entry["predicted_log10_kcat"] for entry in frozen]
    spread = max(estimates) - min(estimates)
    deviations = [entry["predicted_standard_deviation_log10"] for entry in frozen]

    return {
        "schema_version": 2,
        "purpose": "F1a corrected offline prediction record for the royal jelly acid programme",
        "archived_on": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "status": "archived_corrected_input_baseline",
        "substrate": SUBSTRATE,
        "assay_plan": ASSAY,
        "predictions": sorted(frozen, key=lambda item: item["predicted_rank"]),
        "prediction_identity": {
            "predictions_path": PREDICTIONS.relative_to(ROOT).as_posix(),
            "predictions_sha256": sha256(PREDICTIONS),
            "input_spec_path": INPUT_SPEC.relative_to(ROOT).as_posix(),
            "input_spec_sha256": sha256(INPUT_SPEC),
            "logical_model_inputs_sha256": model_input_sha,
            "sequence_files": sorted(sequence_files.items()),
        },
        "decision_rule": {
            "primary": "Spearman rank correlation between predicted and measured kcat across the four enzymes",
            "secondary": "whether the measured best enzyme matches the predicted rank-1 enzyme",
            "pre_registered": False,
            "note": (
                "Historical decision rule carried forward as a reference. "
                "This archive alone does not establish prospective timing."
            ),
        },
        "discriminating_power_check": {
            "predicted_spread_log10": spread,
            "max_standard_deviation_log10": max(deviations),
            "spread_exceeds_uncertainty": spread > max(deviations),
            "note": (
                "Descriptive comparison only. Single-row standard deviations do not "
                "determine uncertainty of differences or statistical power."
            ),
        },
        "claim_boundary": "Corrected C10 predictions archived offline; no measured outcomes.",
    }


def verify_manifest(path: Path) -> dict[str, Any]:
    """Check recorded byte identities, including inputs in a separate archive."""
    manifest = json.loads(path.read_text(encoding="utf-8"))
    identity = manifest["prediction_identity"]
    sequence_directory = ROOT / identity.get("sequence_directory", SEQUENCE_DIR)
    files = [(ROOT / identity[f"{key}_path"], identity[f"{key}_sha256"])
             for key in ("predictions", "input_spec")]
    files += [(sequence_directory / name, digest) for name, digest in identity["sequence_files"]]
    if historical := manifest.get("historical_manifest"):
        files.append((ROOT / historical["path"], historical["sha256"]))
    if recovered := manifest.get("recovered_historical_input"):
        files.append((ROOT / recovered["path"], recovered["sha256"]))
    checks = []
    for file, expected in files:
        observed = sha256(file) if file.is_file() else None
        checks.append({"path": file.relative_to(ROOT).as_posix(), "expected": expected,
                       "observed": observed, "matches": observed == expected and expected is not None})
    return {"all_match": all(check["matches"] for check in checks), "files": checks}


def recover_historical_input() -> bytes | None:
    """Recover known pre-correction bytes only if the original hash agrees."""
    historical = json.loads(OUTPUT.read_text(encoding="utf-8"))
    expected = historical["prediction_identity"]["input_spec_sha256"]
    raw = INPUT_SPEC.read_bytes()
    if hashlib.sha256(raw).hexdigest() == expected:
        return raw
    raw = raw.replace(b"O=CCCCCCCCCC(=O)O", b"O=CCCCCCCCC(=O)O")
    raw = raw.replace(b"OCCCCCCCCCC(=O)O", b"OCCCCCCCCC(=O)O")
    raw = raw.replace(b"\r\n", b"\n").rstrip(b"\r\n")
    for newline in (b"\n", b"\r\n"):
        for ending in (b"", newline):
            candidate = raw.replace(b"\n", newline) + ending
            if hashlib.sha256(candidate).hexdigest() == expected:
                return candidate
    return None


def archive_corrected(target: Path) -> dict[str, Any]:
    """Create a new directory so mutable prediction paths cannot break a new record."""
    target = target.resolve()
    target.relative_to(ROOT)
    freeze = build_freeze()
    target.mkdir(parents=True, exist_ok=False)
    identity = freeze["prediction_identity"]
    for key, original in (("predictions", PREDICTIONS), ("input_spec", INPUT_SPEC)):
        archived = target / original.name
        shutil.copyfile(original, archived)
        if sha256(archived) != identity[f"{key}_sha256"]:
            raise ValueError(f"{original.name} changed while archiving")
        identity[f"{key}_path"] = archived.relative_to(ROOT).as_posix()
    seq_dir = target / "sequences"
    seq_dir.mkdir()
    for name, digest in identity["sequence_files"]:
        shutil.copyfile(SEQUENCE_DIR / name, seq_dir / name)
        if sha256(seq_dir / name) != digest:
            raise ValueError(f"{name} changed while archiving")
    identity["sequence_directory"] = seq_dir.relative_to(ROOT).as_posix()
    freeze["historical_manifest"] = {"path": OUTPUT.relative_to(ROOT).as_posix(),
                                     "sha256": sha256(OUTPUT)}
    if original_input := recover_historical_input():
        recovered = target / "historical-input-bytes.json"
        recovered.write_bytes(original_input)
        freeze["recovered_historical_input"] = {
            "path": recovered.relative_to(ROOT).as_posix(), "sha256": sha256(recovered),
            "role": "Exact match to the historical input hash. This contains the pre-correction C9 inputs.",
        }
    (target / "manifest.json").write_text(json.dumps(freeze, indent=2) + "\n", encoding="utf-8")
    return freeze


def main() -> int:
    """Audit the original manifest by default or archive the current inputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--verify", type=Path, default=OUTPUT)
    action.add_argument("--archive", type=Path, help="new directory under repository root")
    args = parser.parse_args()
    if args.archive is not None:
        target = ROOT / args.archive
        archive_corrected(target)
        report = verify_manifest(target / "manifest.json")
    else:
        report = verify_manifest(ROOT / args.verify)
    print(json.dumps(report, indent=2))
    return 0 if report["all_match"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
