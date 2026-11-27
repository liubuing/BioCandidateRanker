"""Build the 10-HDA domain feature matrix for the specialist head.

Assembles the operational domain of the fatty-acid-derivative infrastructure
(first proof case 10-HDA): the L1 shortlist roster (20 entries) crossed with a
stratified substrate-ladder sample, enriched with

* the frozen prior's own (mean, sd) per pair, via the workbench inference path
  (torch>=2.6 safe loading), batched;
* the 21-feature substrate contract from ``biocandidate.substrate_context``
  (recomputed here, deterministic);
* family assignments and FBA minimum-enzyme burdens where the fusion pilot
  provides them.

Sequence provenance: UniProt reviewed FASTAs under
``artifacts/10h2da-yeast-prediction/sequences`` (C7A8S0 was found DELETED in
UniProt on 2026-11-28; the provisional replacement is unreviewed Q2MHE2,
Acinetobacter sp. OC4 CYP153, flagged in every output row).

Claim boundary: this is the inference roster and input assembly. There are no
labels here; nothing is trained; the prior is untouched. Pair predictions are
uncalibrated model outputs (sd~1.3) and must not be read as rankings.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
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

from biocandidate.substrate_context import (  # noqa: E402
    SUBSTRATE_FEATURE_IDS,
    descriptor_vector,
)

SHORTLIST = ROOT / "configs/10hda_candidate_shortlist.json"
LADDER = ROOT / "artifacts/10hda-small-model/hda_substrate_ladder-seed.csv"
SEQ_DIR = ROOT / "artifacts/10h2da-yeast-prediction/sequences"
PILOT = ROOT / "artifacts/fusion-yeast-pilot/pilot_results.json"
TASK_PREDICTIONS = {
    "task1": ROOT / "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json",
    "task2": ROOT / "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation-predictions.json",
}
OUT_DIR = ROOT / "artifacts/10hda-small-model/domain"

MODEL_PATH = "artifacts/full-homology-baseline/best.pt"

# Provisional replacement: C7A8S0 (Marinobacter CYP153A) is deleted in UniProt
# (verified 2026-11-28). Q2MHE2 is a full-length unreviewed CYP153 from
# Acinetobacter sp. OC4; replacement pending verification against the source
# paper's material (10.1021/acs.jafc.5b03833).
UNIPROT_REPLACEMENTS = {"C7A8S0": "Q2MHE2"}

FAMILY_BY_GENE = {
    "SFA1": "alcohol_dehydrogenase",
    "ADH1": "alcohol_dehydrogenase",
    "ADH2": "alcohol_dehydrogenase",
    "AlkJ": "alcohol_dehydrogenase",
    "HFD1": "aldehyde_dehydrogenase",
    "ALD2": "aldehyde_dehydrogenase",
    "ALD3": "aldehyde_dehydrogenase",
    "ALD6": "aldehyde_dehydrogenase",
    "CYP52M1": "cyp_omega_hydroxylase",
    "CYP153A": "cyp_omega_hydroxylase",
    "CYP505": "cyp_omega_hydroxylase",
    "TES1": "thioesterase",
    "FAA2": "acyl_coa_synthetase",
    "POX1": "beta_oxidation",
    "FOX2": "beta_oxidation",
    "POT1": "beta_oxidation",
    "fadM": "export",
}

# ladder chemical_form -> families that act on that form
FORMS_BY_FAMILY = {
    "alcohol_dehydrogenase": {"alcohol", "hydroxy_acid"},
    "aldehyde_dehydrogenase": {"aldehyde", "oxo_acid", "acid_aldehyde_mixed"},
    "cyp_omega_hydroxylase": {"acid", "hydroxy_acid"},
    "thioesterase": {"thioester"},
    "acyl_coa_synthetase": {"acid"},
    "beta_oxidation": {"thioester"},
    # export rows are not kcat-ranked (shortlist note); no ladder pairing
}

CONTEXT_BY_UNIPROT = {
    "Q9WWW2": ("Pseudomonas putida", "1.1.99.1", "AlkJ"),
    "P77712": ("Escherichia coli", "3.1.2.2", "fadM"),
    "Q2MHE2": ("Acinetobacter sp. OC4", "1.14.14.1", "CYP153A"),
}

REACTION_TEMPLATE = {
    "alcohol_dehydrogenase": "{sub} + NAD+ = {oxo} + NADH",
    "aldehyde_dehydrogenase": "{oxo} + NAD+ + H2O = {diacid} + NADH",
    "cyp_omega_hydroxylase": "{sub} + NADPH + O2 + H+ = {hydroxy} + NADP+ + H2O",
    "thioesterase": "{sub} + H2O = {acid} + CoA",
    "acyl_coa_synthetase": "{sub} + CoA + ATP = {thioester} + AMP + diphosphate",
    "beta_oxidation": "{sub} + CoA = {shortened} + acetyl-CoA",
}

MAX_PER_FORM_CHAIN = 2
PREDICTION_BATCH = 64


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_sequence(accession: str) -> str:
    lines = (SEQ_DIR / f"{accession}.fasta").read_text().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">"))


def stratified_ladder() -> list[dict]:
    rows = list(csv.DictReader(LADDER.open(encoding="utf-8-sig")))
    picked: dict[tuple[str, str], int] = {}
    chosen = []
    for row in rows:
        if row.get("status") != "draft_candidate":
            continue
        key = (row["chemical_form"], row["chain_carbons"])
        if picked.get(key, 0) >= MAX_PER_FORM_CHAIN:
            continue
        picked[key] = picked.get(key, 0) + 1
        chosen.append(row)
    return chosen


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default=str(OUT_DIR))
    args = parser.parse_args()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    shortlist = json.loads(SHORTLIST.read_text(encoding="utf-8"))
    ladder = stratified_ladder()

    # --- roster ---------------------------------------------------------------
    roster = []
    for c in shortlist["candidates"]:
        uniprot = UNIPROT_REPLACEMENTS.get(c["uniprot"], c["uniprot"])
        gene = c["gene"]
        family = FAMILY_BY_GENE.get(gene, "unassigned")
        organism, ec, _ = CONTEXT_BY_UNIPROT.get(uniprot, (None, None, None))
        roster.append({
            "gene": gene,
            "uniprot_original": c["uniprot"],
            "uniprot": uniprot,
            "role": c["role"],
            "tier": c["tier"],
            "family": family,
            "organism": organism or "",
            "ec": ec or "",
            "replaced_accession": "yes" if c["uniprot"] in UNIPROT_REPLACEMENTS else "no",
            "sequence_sha256": hashlib.sha256(
                load_sequence(uniprot).encode("ascii")
            ).hexdigest(),
        })
    with (out_dir / "roster.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(roster[0].keys()))
        writer.writeheader()
        writer.writerows(roster)

    # --- ladder pairs ----------------------------------------------------------
    ladder_descriptors = {}
    for row in ladder:
        smiles = row["isomeric_smiles"]
        try:
            ladder_descriptors[row["substrate_id"]] = (
                descriptor_vector(smiles), smiles, row
            )
        except ValueError:
            continue

    pair_specs = []
    for enzyme in roster:
        family = enzyme["family"]
        if family not in FORMS_BY_FAMILY:
            continue
        for sub_id, (_vec, smiles, row) in ladder_descriptors.items():
            if row["chemical_form"] in FORMS_BY_FAMILY[family]:
                pair_specs.append((enzyme, sub_id, smiles, row))

    # --- block A: the original 18 pairs with full curated contexts -------------
    block_a = []
    for task, path in TASK_PREDICTIONS.items():
        payload = json.loads(path.read_text(encoding="utf-8"))
        inputs = json.loads(path.with_name(
            path.name.replace("-predictions.json", ".json")
        ).read_text(encoding="utf-8"))["candidates"]
        by_id = {i + 1: c for i, c in enumerate(inputs)}  # source_row order
        for i, pred in enumerate(payload["predictions"], start=1):
            c = by_id[i]
            block_a.append({
                "candidate_id": pred["candidate_id"],
                "sequence": c["sequence"],
                "substrate_smiles": c["substrate_smiles"],
                "substrate_name": c["substrate_name"],
                "organism": c["organism"],
                "ec": c["ec"],
                "reaction": c["reaction"],
                "prior_mean": pred["tasks"]["log10_kcat"]["mean"],
                "prior_sd": pred["tasks"]["log10_kcat"]["standard_deviation"],
            })

    # --- prior predictions for ladder pairs (batched) ---------------------------
    import serve_workbench as wb
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    cache = wb.ModelCache(ROOT, device=device, capacity=1)

    def context_for(enzyme, sub_row, smiles):
        organism, ec, _ = CONTEXT_BY_UNIPROT.get(
            enzyme["uniprot"], (None, None, None))
        name = sub_row["name"]
        template = REACTION_TEMPLATE[enzyme["family"]]
        reaction = template.format(sub=name, oxo="oxidized " + name,
                                   diacid="oxidized " + name,
                                   hydroxy="omega-hydroxy " + name,
                                   acid="hydrolyzed " + name,
                                   thioester="activated " + name,
                                   shortened="chain-shortened " + name)
        return organism or "unknown", ec or "", reaction

    ladder_rows = []
    batch = []
    for idx, (enzyme, sub_id, smiles, sub_row) in enumerate(pair_specs, start=1):
        organism, ec, reaction = context_for(enzyme, sub_row, smiles)
        batch.append({
            "candidate_id": f"{enzyme['uniprot']}__{sub_id}",
            "sequence": load_sequence(enzyme["uniprot"]),
            "substrate_smiles": smiles,
            "substrate_name": sub_row["name"],
            "organism": organism,
            "ec": ec,
            "enzyme_type": "wildtype",
            "reaction": reaction,
            "_enzyme": enzyme,
            "_sub_row": sub_row,
        })
        if len(batch) >= PREDICTION_BATCH or idx == len(pair_specs):
            result = wb.run_prediction(cache, MODEL_PATH, [
                {k: b[k] for k in ("candidate_id", "sequence", "substrate_smiles",
                                   "substrate_name", "organism", "ec",
                                   "enzyme_type", "reaction")}
                for b in batch
            ], None)
            for b, pred in zip(batch, result["predictions"]):
                ladder_rows.append({
                    **b,
                    "prior_mean": pred["tasks"]["log10_kcat"]["mean"],
                    "prior_sd": pred["tasks"]["log10_kcat"]["standard_deviation"],
                })
            batch = []
            print(f"predicted {len(ladder_rows)}/{len(pair_specs)}")

    # --- assemble matrix ---------------------------------------------------------
    pilot = json.loads(PILOT.read_text(encoding="utf-8"))
    fba_by_step = {}
    for reaction_id, info in pilot["enzyme_cost_to_sustain_anchor"].items():
        fba_by_step[info["uniprot"]] = info["min_enzyme_mg_gdw"]

    uniprot_by_id = {}
    for e in roster:
        uniprot_by_id.setdefault(e["uniprot"], e)

    fields = (["pair_id", "block", "gene", "uniprot", "family", "role", "tier",
               "substrate_id", "substrate_name", "smiles", "chemical_form",
               "chain_carbons", "prior_mean", "prior_sd", "fba_min_enzyme_mg_gdw",
               "replaced_accession"]
              + [f"feat_{f}" for f in SUBSTRATE_FEATURE_IDS])

    with (out_dir / "domain_pairs.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        n_block_a = 0
        for row in block_a:
            uniprot = row["candidate_id"].split("_")[1]
            enzyme = uniprot_by_id.get(uniprot, {})
            try:
                vec = descriptor_vector(row["substrate_smiles"])
            except ValueError:
                continue
            out = {
                "pair_id": f"A_{row['candidate_id']}",
                "block": "A_curated",
                "gene": enzyme.get("gene", row["candidate_id"].split("_")[0]),
                "uniprot": uniprot,
                "family": enzyme.get("family", "unassigned"),
                "role": enzyme.get("role", ""),
                "tier": enzyme.get("tier", ""),
                "substrate_id": "",
                "substrate_name": row["substrate_name"],
                "smiles": row["substrate_smiles"],
                "chemical_form": "",
                "chain_carbons": "",
                "prior_mean": row["prior_mean"],
                "prior_sd": row["prior_sd"],
                "fba_min_enzyme_mg_gdw": fba_by_step.get(uniprot, ""),
                "replaced_accession": "yes" if uniprot == "Q2MHE2" else "no",
            }
            out.update({f"feat_{f}": v for f, v in zip(SUBSTRATE_FEATURE_IDS, vec)})
            writer.writerow(out)
            n_block_a += 1
        for row in ladder_rows:
            enzyme = row["_enzyme"]
            sub = row["_sub_row"]
            vec = descriptor_vector(row["substrate_smiles"])
            out = {
                "pair_id": f"L_{row['candidate_id']}",
                "block": "L_ladder",
                "gene": enzyme["gene"],
                "uniprot": enzyme["uniprot"],
                "family": enzyme["family"],
                "role": enzyme["role"],
                "tier": enzyme["tier"],
                "substrate_id": sub["substrate_id"],
                "substrate_name": sub["name"],
                "smiles": row["substrate_smiles"],
                "chemical_form": sub["chemical_form"],
                "chain_carbons": sub["chain_carbons"],
                "prior_mean": row["prior_mean"],
                "prior_sd": row["prior_sd"],
                "fba_min_enzyme_mg_gdw": fba_by_step.get(enzyme["uniprot"], ""),
                "replaced_accession": enzyme["replaced_accession"],
            }
            out.update({f"feat_{f}": v for f, v in zip(SUBSTRATE_FEATURE_IDS, vec)})
            writer.writerow(out)

    manifest = {
        "build": "10hda_domain_feature_matrix",
        "date": str(date.today()),
        "claim_boundary": (
            "Inference roster and input assembly only. No labels, no training, "
            "prior untouched; prior outputs are uncalibrated (sd~1.3) and are not "
            "rankings. Ladder rows use UniProt representative sequences and "
            "template reaction strings, not measured constructs."
        ),
        "inputs": {
            "shortlist": {"path": str(SHORTLIST), "sha256": sha256(SHORTLIST)},
            "ladder_seed": {"path": str(LADDER), "sha256": sha256(LADDER)},
            "pilot_fba": {"path": str(PILOT), "sha256": sha256(PILOT)},
            "task_predictions": {k: {"path": str(v), "sha256": sha256(v)}
                                 for k, v in TASK_PREDICTIONS.items()},
            "prior_checkpoint": MODEL_PATH,
        },
        "substrate_feature_contract": list(SUBSTRATE_FEATURE_IDS),
        "uniprot_replacements": {
            "C7A8S0": {
                "replacement": "Q2MHE2",
                "reason": "C7A8S0 deleted in UniProt (verified 2026-11-28); "
                          "Q2MHE2 is a provisional unreviewed CYP153 replacement "
                          "pending source-paper verification",
            }
        },
        "counts": {
            "roster": len(roster),
            "ladder_sampled": len(ladder_descriptors),
            "ladder_pairs": len(pair_specs),
            "block_a_curated_pairs": n_block_a,
            "total_rows": n_block_a + len(ladder_rows),
        },
        "ladder_stratification": f"up to {MAX_PER_FORM_CHAIN} per (form, chain)",
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                           encoding="utf-8")
    print(json.dumps(manifest["counts"], indent=1))
    print(f"-> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
