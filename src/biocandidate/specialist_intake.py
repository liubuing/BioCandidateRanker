"""Audit direct 10-HDA specialist measurements before fitting the head.

Input uses the normalized kinetics JSONL contract plus the metadata described
in the specialist data spec. The audit does not fit, score or expose labels.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

from rdkit import Chem

from .data.normalized_kinetics import CANONICAL_KINETIC_UNITS, read_normalized_kinetics_jsonl
from .specialist import DEFAULT_MIN_ROWS, SpecialistHead, SpecialistRow
from .substrate_context import SUBSTRATE_FEATURE_IDS, describe

PARTITIONS = ("train", "validation", "test")
_CANONICAL_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
_CARBOXYLATE_OXYGEN = Chem.MolFromSmarts("[O-;$([O-][CX3](=O))]")


def _sha(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _text(obj: dict, key: str) -> str:
    value = obj.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{key} must be a non-empty string")
    return value.strip()


def _number(obj: dict, key: str) -> float:
    value = obj.get(key)
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{key} must be a finite number")
    return float(value)


def _read_rows(path: Path, prior_sha: str | None):
    records = read_normalized_kinetics_jsonl(path).records
    rows = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
    seen_ids = set()
    source_rows = set()
    assigned: dict[tuple, str] = {}
    panel_conditions = {}
    for raw, record in zip(rows, records, strict=True):
        measurement = _text(raw, "measurement_id")
        if raw.get("synthetic") or raw.get("simulated"):
            raise ValueError(f"{measurement}: simulated labels cannot enter the intake")
        if measurement in seen_ids:
            raise ValueError(f"duplicate measurement_id {measurement}")
        seen_ids.add(measurement)
        locator = (record.source_dataset, _text(raw, "source_locator"))
        if locator in source_rows:
            raise ValueError(f"duplicate physical source row {locator}")
        source_rows.add(locator)
        split = _text(raw, "split")
        if split not in PARTITIONS:
            raise ValueError(f"{measurement}: unknown split {split}")
        campaign = _text(raw, "campaign_id")
        family = _text(raw, "family_id")
        if set(record.sequence) - _CANONICAL_RESIDUES:
            raise ValueError(f"{measurement}: ambiguous exact protein sequence")
        keys = [("family", family), ("campaign", campaign), ("sequence", record.sequence)]
        if raw.get("batch_id") is not None:
            keys.append(("batch", record.source_dataset, _text(raw, "batch_id")))
        for key in keys:
            if assigned.setdefault(key, split) != split:
                raise ValueError(f"{measurement}: {key[0]} crosses splits")
        assay = raw.get("assay_conditions")
        if not isinstance(assay, dict):
            raise ValueError(f"{measurement}: missing assay conditions")
        ph = _number(assay, "ph")
        temperature = _number(assay, "temperature_c")
        if not 0 <= ph <= 14 or temperature <= -273.15:
            raise ValueError(f"{measurement}: invalid assay pH or temperature")
        features = describe(record.substrate_smiles)
        substrate = Chem.MolFromSmiles(record.substrate_smiles)
        conditions = (Chem.MolToSmiles(substrate), ph, temperature, _text(assay, "readout"),
                      _text(assay, "buffer"), _text(raw, "reaction"))
        if panel_conditions.setdefault(campaign, conditions) != conditions:
            raise ValueError(f"{measurement}: campaign mixes substrates, reactions or conditions")
        item = None
        prior = raw.get("prior_kcat")
        if (record.log10_kcat is not None and split != "test" and prior_sha is not None
                and prior is not None):
            if not isinstance(prior, dict) or prior.get("checkpoint_sha256") != prior_sha:
                raise ValueError(f"{measurement}: kcat prior has the wrong checkpoint identity")
            mean, sd = _number(prior, "mean"), _number(prior, "sd")
            if sd <= 0:
                raise ValueError(f"{measurement}: prior standard deviation must be positive")
            item = SpecialistRow(mean, sd, [features[f] for f in SUBSTRATE_FEATURE_IDS],
                                 family, record.log10_kcat, record.sequence, campaign)
        # Count acidic protonation states together for ladder coverage. Retain the
        # exact substrate for campaign matching and the original model features.
        for (idx,) in substrate.GetSubstructMatches(_CARBOXYLATE_OXYGEN):
            oxygen = substrate.GetAtomWithIdx(idx)
            oxygen.SetFormalCharge(0)
            oxygen.SetNumExplicitHs(1)
        ladder_smiles = Chem.MolToSmiles(substrate)
        if ladder_smiles != conditions[0]:
            features = describe(ladder_smiles)
        yield split, campaign, family, record, ladder_smiles, features, item


def _assess(protocol_path: Path, records_path: Path, checkpoint: Path | None):
    protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
    req = protocol["data_requirements"]
    anchor = protocol["anchor_design"]
    minimum = req["direct_measurement_rows_minimum"]
    blockers = []
    counts = {s: {"measurements": 0, **dict.fromkeys(CANONICAL_KINETIC_UNITS, 0)}
              for s in PARTITIONS}
    declared = protocol.get("frozen_inputs", {})
    prior_sha = _sha(checkpoint) if checkpoint is not None and checkpoint.is_file() else None
    records_sha = _sha(records_path) if records_path.is_file() else None
    if protocol["status"] != "frozen":
        blockers.append("protocol_is_draft")
    if records_sha is None:
        blockers.append("missing_direct_measurements")
    elif declared.get("records_sha256") != records_sha:
        blockers.append("records_not_bound_to_frozen_protocol")
    if prior_sha is None or declared.get("prior_checkpoint_sha256") != prior_sha:
        blockers.append("prior_not_bound_to_frozen_protocol")

    campaigns = defaultdict(set)
    trained_rows = defaultdict(list)
    family_substrates = defaultdict(set)
    family_chains = defaultdict(set)
    family_forms = defaultdict(set)
    if records_sha is not None:
        for split, campaign, family, record, ladder_smiles, features, row in _read_rows(records_path, prior_sha):
            counts[split]["measurements"] += 1
            for endpoint in CANONICAL_KINETIC_UNITS:
                counts[split][endpoint] += getattr(record, endpoint) is not None
            campaigns[campaign].add(record.sequence)
            family_substrates[family].add(ladder_smiles)
            family_chains[family].add(features["carbon_chain_length"])
            family_forms[family].add(features["chemical_form"])
            if row is not None:
                trained_rows[split].append(row)
        if _sha(records_path) != records_sha:
            raise ValueError("measurement file changed during audit")
    total = sum(c["measurements"] for c in counts.values())
    if total < minimum:
        blockers.append("insufficient_independent_measurements")
    if len(family_substrates) < anchor["anchor_families_minimum"]:
        blockers.append("insufficient_families")
    ladder = anchor["substrate_ladder"]
    incomplete = sorted(f for f in family_substrates
                        if len(family_substrates[f]) < ladder["substrates_per_family_minimum"]
                        or len(family_chains[f]) < ladder["chain_lengths_minimum"]
                        or len(family_forms[f]) < ladder["chemical_forms_minimum"])
    if incomplete:
        blockers.append("incomplete_substrate_ladders")
    if len(campaigns) < req["campaigns_minimum"] or any(
        len(c) < req["constructs_per_campaign_minimum"] for c in campaigns.values()
    ):
        blockers.append("insufficient_campaign_coverage")
    # Absolute measurement intake is shared by all three endpoints; only kcat
    # has a specialist prior. The calibration floor comes from the 95% quantile.
    if any(counts[s]["log10_kcat"] < n for s, n in zip(PARTITIONS, (DEFAULT_MIN_ROWS, 19, 2))):
        blockers.append("insufficient_kcat_by_partition")
    if any(len(trained_rows[s]) < counts[s]["log10_kcat"] for s in ("train", "validation")):
        blockers.append("missing_bound_kcat_prior_values")
    report = {"ready_for_kcat_fit": not blockers, "blockers": blockers,
              "independent_measurements": total, "minimum_measurements": minimum,
              "counts_by_split": counts, "campaigns": len(campaigns),
              "families": len(family_substrates), "incomplete_ladders": incomplete,
              "records_sha256": records_sha, "prior_checkpoint_sha256": prior_sha}
    return report, trained_rows


def audit_intake(protocol: Path, records: Path, checkpoint: Path | None = None) -> dict:
    report, _ = _assess(protocol, records, checkpoint)
    return report


def fit_kcat(protocol: Path, records: Path, checkpoint: Path, *, sequence_context: bool = True):
    """Fit only after a successful audit. Test labels never enter the head."""
    report, rows = _assess(protocol, records, checkpoint)
    if not report["ready_for_kcat_fit"]:
        raise ValueError("specialist intake blocked: " + ", ".join(report["blockers"]))
    families = sorted({r.family for r in rows["train"]})
    head = SpecialistHead(SUBSTRATE_FEATURE_IDS, families, sequence_context=sequence_context)
    head.fit(rows["train"], prior_identity=report["prior_checkpoint_sha256"])
    head.calibrate(rows["validation"])
    return head, report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", type=Path, default=Path("configs/10hda_small_model_data_protocol.json"))
    parser.add_argument("--records", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    try:
        report = audit_intake(args.protocol, args.records, args.checkpoint)
    except (OSError, ValueError, KeyError) as exc:
        report = {"ready_for_kcat_fit": False, "blockers": [str(exc)]}
    print(json.dumps(report, indent=2))
    return 0 if report["ready_for_kcat_fit"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
