"""10-HDA route/evidence matrix for public-research workflow 4.

The matrix is an evidence map, not a label set.  It joins the two prediction
input tasks, the domain inference roster, the public evidence reviews and the
SynBioFooDB C10 screen.  Database accessions and structure leads are copied only
when a local source says so; absent Rhea/PDB/AlphaFold mappings stay ``null``.
UniProt representative sequences are never treated as assayed protein chains.

中文：10-HDA 路线与证据矩阵。只做公开来源合并和开放门槛记录，不生成正式标签、
不训练专精头，也不把数据库序列或预测结构当作实测链。
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path
from typing import Any, Iterable

from .identity import canonical_json, file_identity, read_json, utc_now, write_json

TASK1 = "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway.json"
TASK2 = "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation.json"
DOMAIN_DIR = "artifacts/10hda-small-model/domain"
EVIDENCE_DIR = "artifacts/10hda-small-model/public-evidence-20261201"
SYNBIO_DIR = "artifacts/external/synbiofoodb/c10_screen"

REVIEW_FILES = (
    "batch2-acyl-coa-review.json",
    "batch2-adh-aldh-review.json",
    "batch2-omega-beta-review.json",
    "batch3-acyl-coa-review.json",
    "batch3-adh-aldh-review.json",
    "batch3-omega-beta-review.json",
    "batch3-sabio-atf-eht-review.json",
    "campaign-lipids-review.json",
    "campaign-oxidation-review.json",
    "legacy-13-review.json",
)

EVIDENCE_LEVELS = {
    "E0_database_engineering_annotation": (
        "Database or fermentation-engineering annotation; no exact kinetic measurement."
    ),
    "E1_sequence_reaction_hypothesis": (
        "Representative sequence plus proposed reaction; uncalibrated inference only."
    ),
    "E2_primary_exact_pair_not_admitted": (
        "Primary evidence for an exact enzyme/substrate/construct, but not formally admitted."
    ),
    "E3_condition_matched_admitted_kinetics": (
        "Condition-matched, protocol-admitted direct kinetics. None are created by this workflow."
    ),
}

# Reaction ids are copied from royal_jelly_acid.ROUTE_A/ROUTE_B and the pilot's
# POX1 gate.  All other model reaction mappings deliberately remain null.
CURATED_MAP = {
    "CYP52M1_B8QHP1_dec2enoicAcid_routeA": (
        "route_A_free_acid", "omega_hydroxylation", "CAND_T2DEC_OMEGA_HYDROXYLASE_P"
    ),
    "TES1_P41903_dec2enoylCoA": (
        "route_A_free_acid", "thioesterase_release", "CAND_T2DEC_THIOESTERASE_P"
    ),
    "CYP52M1_B8QHP1_dec2enoylCoA_routeB": (
        "route_B_coa_thioester", "omega_hydroxylation", "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P"
    ),
    "TES1_P41903_10HOdec2enoylCoA": (
        "route_B_coa_thioester", "thioesterase_release", "CAND_10H2DA_COA_THIOESTERASE_P"
    ),
    "POX1_P13711_decanoylCoA": (
        "precursor_supply_and_consumption", "acyl_coa_oxidation", "r_0120"
    ),
    "CYP52M1_B8QHP1_decanoicAcid_anchor": (
        "C10_anchor", "terminal_hydroxylation_anchor", None
    ),
    "FAA2_P39518_decanoicAcid": (
        "precursor_supply", "acyl_coa_activation", None
    ),
    "FAA2_P39518_10H2DA": (
        "consumption", "product_reactivation", None
    ),
    "FOX2_Q02207_10HOdec2enoylCoA": (
        "consumption", "beta_oxidation", None
    ),
    "POT1_P27796_3oxodecanoylCoA": (
        "consumption", "beta_oxidation", None
    ),
    "CYP505_Q9Y8G7_dec2enoicAcid_control": (
        "control", "negative_control", None
    ),
}

ROLE_GATES = {
    "omega_hydroxylation": [
        "Exact enzyme-substrate turnover under matched pH, temperature and cofactor conditions",
        "Actual assayed construct chain and protein-specific normalization",
        "Host enzyme abundance and competition for the same enzyme pool",
    ],
    "thioesterase_release": [
        "Exact CoA-thioester substrate turnover and actual assayed chain",
        "Competition with native thioesterase substrates",
        "Host enzyme abundance and peroxisomal access",
    ],
    "acyl_coa_oxidation": [
        "In vivo POX1 flux and redox effect under the production condition",
        "Exact decanoyl-CoA kinetics and actual assayed chain",
    ],
    "beta_oxidation": [
        "Exact substrate/construct kinetics and in vivo contribution to 10H2DA loss",
        "Genetic perturbation with product-flux readout",
    ],
    "terminal_alcohol_oxidation": [
        "Exact saturated 10HDA versus unsaturated 10H2DA substrate identity",
        "In vivo terminal-flux partition and actual assayed chain",
    ],
    "terminal_aldehyde_oxidation": [
        "Exact 10-oxo substrate identity, chain and condition-matched kinetics",
        "In vivo sebacate branch flux and redox cost",
    ],
    "acyl_coa_activation": [
        "Exact acid/CoA substrate kinetics and in vivo precursor-supply flux",
    ],
    "product_reactivation": [
        "Direct evidence for 10H2DA re-activation and its in vivo flux",
    ],
    "terminal_hydroxylation_anchor": [
        "Exact decanoate anchor kinetics and distinction from 10H2DA chemistry",
    ],
    "negative_control": [
        "Matched negative-control assay with the same substrate and readout",
    ],
}

SYNBIO_ROLE = {
    "decreasing product degradation": "degradation",
    "increasing precursor supply": "precursor_supply",
    "increasing product export": "export",
    "increasing substrate utilization": "substrate_utilization",
    "balancing cell growth": "growth_balance",
    "increasing tolerance": "tolerance",
}

SYNBIO_GATES = [
    "Read the DOI primary source and separate engineering phenotype from intrinsic kinetics",
    "Resolve the exact enzyme, reaction, substrate and assayed construct",
    "Obtain condition-matched kcat/Km or an explicit assumed-transfer justification",
    "Verify reuse rights and host/condition relevance",
]


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _float_or_none(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _substrate_form(name: str) -> str:
    lowered = name.lower()
    if "coa" in lowered:
        return "coa_thioester"
    if "oxo" in lowered and ("acid" in lowered or "alde" in lowered):
        return "oxo_acid_or_aldehyde"
    if "hydroxy" in lowered and "acid" in lowered:
        return "omega_hydroxy_acid"
    if "decanoic acid" in lowered:
        return "saturated_fatty_acid"
    if "acid" in lowered:
        return "unsaturated_fatty_acid"
    return "unresolved"


def _evidence_nodes(payload: Any) -> Iterable[dict[str, Any]]:
    if isinstance(payload, dict):
        if "doi" in payload and any(
            key in payload for key in ("scope", "evidence_grade", "title", "new_observation")
        ):
            yield payload
        for value in payload.values():
            yield from _evidence_nodes(value)
    elif isinstance(payload, list):
        for value in payload:
            yield from _evidence_nodes(value)


def _review_index(payloads: dict[str, Any]) -> list[dict[str, Any]]:
    indexed: list[dict[str, Any]] = []
    for source_name, payload in payloads.items():
        for node in _evidence_nodes(payload):
            selected = {
                key: node[key]
                for key in (
                    "id", "doi", "pmid", "title", "evidence_grade", "scope",
                    "formal_admitted", "actual_full_assayed_sequence_closed",
                    "strict_campaign_status", "new_admissible_kinetic_rows",
                )
                if key in node
            }
            selected["source"] = f"{EVIDENCE_DIR}/{source_name}"
            selected["_search"] = canonical_json(selected).lower()
            indexed.append(selected)
    return indexed


def _review_leads(index: list[dict[str, Any]], gene: str, uniprot: str) -> list[dict[str, Any]]:
    leads: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    gene_pattern = re.compile(rf"(?<![a-z0-9]){re.escape(gene.lower())}(?![a-z0-9])")
    for node in index:
        text = node["_search"]
        if uniprot.lower() not in text and not gene_pattern.search(text):
            continue
        key = (str(node.get("doi", "")), str(node.get("id", "")))
        if key in seen:
            continue
        seen.add(key)
        leads.append({k: v for k, v in node.items() if not k.startswith("_")})
        if len(leads) == 8:
            break
    return leads


def _structure_leads(payloads: dict[str, Any]) -> list[dict[str, Any]]:
    leads: list[dict[str, Any]] = []
    lipids = payloads.get("campaign-lipids-review.json", {})
    for row in lipids.get("construct_evidence_matrix", []):
        pdb = row.get("donor_PDB_reported_in_main_Table1")
        if pdb:
            leads.append({
                "pdb": pdb,
                "scope": "donor template reported by the lipid review; not a candidate chain mapping",
                "source": f"{EVIDENCE_DIR}/campaign-lipids-review.json",
                "construct": row.get("construct") or row.get("enzyme") or row.get("gene"),
            })
    acyl = payloads.get("batch3-acyl-coa-review.json", {})
    pdb_info = acyl.get("Macs_incremental_construct_evidence", {}).get("PDB")
    if isinstance(pdb_info, dict):
        leads.append({
            "pdb_path": pdb_info.get("path"),
            "pdb_sha256": pdb_info.get("sha256"),
            "uniprot_mapping": pdb_info.get("UniProt_mapping"),
            "scope": "exact Macs deposited-chain mapping; not mapped to the 10H2DA candidate roster",
            "source": f"{EVIDENCE_DIR}/batch3-acyl-coa-review.json",
        })
    return leads


def _base_row(row_id: str, route: str | None, role: str, reaction: str | None,
              substrate_name: str, substrate_form: str, enzyme: str, uniprot: str | None,
              ec: str | None, evidence_grade: str, source: str, source_locator: str) -> dict[str, Any]:
    gates = list(ROLE_GATES.get(role, SYNBIO_GATES))
    return {
        "row_id": row_id,
        "route": route,
        "role": role,
        "reaction": reaction,
        "model_reaction_id": reaction if reaction and reaction.startswith(("CAND_", "r_")) else None,
        "substrate_name": substrate_name,
        "substrate_form": substrate_form,
        "enzyme": enzyme,
        "uniprot": uniprot,
        "uniprot_source": source if uniprot else None,
        "rhea": None,
        "rhea_source": None,
        "pdb": None,
        "pdb_source": None,
        "alphafold": None,
        "alphafold_source": None,
        "sequence_role": "database_or_representative_sequence_not_assayed_chain",
        "actual_assayed_chain": None,
        "actual_assayed_chain_source": None,
        "ec": ec,
        "evidence_grade": evidence_grade,
        "evidence_source": source,
        "source_locator": source_locator,
        "open_gates": gates,
        "gate_status": "open",
        "formal_label": False,
        "review_leads": [],
    }


def build_matrix(repo_root: str | Path) -> dict[str, Any]:
    """Build the source-bound HDA matrix without writing any files."""
    root = Path(repo_root).resolve()
    source_specs = (
        (TASK1, "task1_reaction_and_sequence_input"),
        (TASK2, "task2_terminal_oxidation_input"),
        (f"{DOMAIN_DIR}/manifest.json", "domain_inference_manifest"),
        (f"{DOMAIN_DIR}/roster.csv", "domain_inference_roster"),
        (f"{DOMAIN_DIR}/domain_pairs.csv", "domain_inference_pairs"),
        (f"{SYNBIO_DIR}/summary.json", "synbiofoodb_c10_screen_summary"),
        (f"{SYNBIO_DIR}/c10_candidate_enzymes.csv", "synbiofoodb_c10_enzyme_rows"),
        (f"{SYNBIO_DIR}/c10_compounds.csv", "synbiofoodb_c10_compounds"),
        (f"{SYNBIO_DIR}/c10_literature_leads.csv", "synbiofoodb_c10_literature_leads"),
    ) + tuple((f"{EVIDENCE_DIR}/{name}", "public_evidence_review") for name in REVIEW_FILES)
    sources = [file_identity(root / rel, root=root, role=role) for rel, role in source_specs]

    tasks = {
        "task1": read_json(root / TASK1),
        "task2": read_json(root / TASK2),
    }
    roster = _read_csv(root / f"{DOMAIN_DIR}/roster.csv")
    pairs = _read_csv(root / f"{DOMAIN_DIR}/domain_pairs.csv")
    domain_manifest = read_json(root / f"{DOMAIN_DIR}/manifest.json")
    pair_by_candidate = {row["pair_id"].removeprefix("A_"): row for row in pairs
                         if row["block"] == "A_curated"}
    roster_by_uniprot: dict[str, list[dict[str, str]]] = {}
    for row in roster:
        roster_by_uniprot.setdefault(row["uniprot"], []).append(row)

    review_payloads = {name: read_json(root / f"{EVIDENCE_DIR}/{name}") for name in REVIEW_FILES}
    review_index = _review_index(review_payloads)
    review_summary = []
    for name in REVIEW_FILES:
        payload = review_payloads[name]
        review_summary.append({
            "source": f"{EVIDENCE_DIR}/{name}",
            "counts": payload.get("counts") or payload.get("summary_counts") or {},
            "scope": payload.get("scope") or payload.get("task"),
        })

    rows: list[dict[str, Any]] = []
    for task_name, task in tasks.items():
        source = TASK1 if task_name == "task1" else TASK2
        for candidate in task["candidates"]:
            candidate_id = candidate["candidate_id"]
            gene = candidate_id.split("_", 1)[0]
            uniprot = candidate.get("uniprot")
            if candidate_id in CURATED_MAP:
                route, role, model_reaction = CURATED_MAP[candidate_id]
            elif task_name == "task2":
                route = "terminal_oxidation"
                role = ("terminal_alcohol_oxidation" if candidate["ec"].startswith("1.1.")
                        else "terminal_aldehyde_oxidation")
                model_reaction = None
            else:
                route, role, model_reaction = "unresolved", "unresolved", None
            row = _base_row(
                candidate_id, route, role, candidate["reaction"],
                candidate["substrate_name"], _substrate_form(candidate["substrate_name"]),
                gene, uniprot, candidate.get("ec"), "E1_sequence_reaction_hypothesis",
                source, f"candidates:{candidate_id}",
            )
            row["model_reaction_id"] = model_reaction
            row["reaction_source"] = source
            row["organism"] = candidate.get("organism")
            row["substrate_smiles"] = candidate.get("substrate_smiles")
            row["domain"] = {
                "tiers": sorted({r["tier"] for r in roster_by_uniprot.get(uniprot or "", [])}),
                "families": sorted({r["family"] for r in roster_by_uniprot.get(uniprot or "", [])}),
                "pair": pair_by_candidate.get(candidate_id),
            }
            pair = pair_by_candidate.get(candidate_id)
            if pair:
                row["domain"]["prior_log10_kcat_mean"] = _float_or_none(pair.get("prior_mean"))
                row["domain"]["prior_log10_kcat_sd"] = _float_or_none(pair.get("prior_sd"))
                row["domain"]["fba_min_enzyme_mg_gdw"] = _float_or_none(
                    pair.get("fba_min_enzyme_mg_gdw")
                )
                row["domain"]["prior_status"] = "uncalibrated_inference_not_a_rank"
            row["review_leads"] = _review_leads(review_index, gene, uniprot or "")
            rows.append(row)

    synbio_summary = read_json(root / f"{SYNBIO_DIR}/summary.json")
    compounds = {row["name"]: row for row in _read_csv(root / f"{SYNBIO_DIR}/c10_compounds.csv")}
    synbio_rows = _read_csv(root / f"{SYNBIO_DIR}/c10_candidate_enzymes.csv")
    exact_c10 = 0
    for index, source_row in enumerate(synbio_rows, 2):
        compound = compounds.get(source_row["compound"], {})
        n_carbon = int(compound["n_carbon"]) if compound.get("n_carbon") else None
        exact_c10 += int(n_carbon == 10)
        effect = source_row["expected_effect"].strip().lower()
        role = SYNBIO_ROLE.get(effect, "engineering_other")
        row_id = f"synbio:{source_row['doi']}:{source_row['uniprot_id']}:{index}"
        row = _base_row(
            row_id, "C10_context" if n_carbon == 10 else "C4_C18_context", role, None,
            source_row["compound"], compound.get("class") or "unresolved",
            source_row["gene"], source_row["uniprot_id"], None,
            "E0_database_engineering_annotation", f"{SYNBIO_DIR}/c10_candidate_enzymes.csv",
            f"row:{index}",
        )
        row.update({
            "gene_source_organism": source_row["gene_source_organism"],
            "host_species": source_row["host_species"],
            "food_chassis": source_row["food_chassis"],
            "modification_type": source_row["modification_type"],
            "expected_effect": source_row["expected_effect"],
            "doi": source_row["doi"],
            "pubchem_cid": source_row["compound_pubchem_cid"],
            "n_carbon": n_carbon,
            "in_existing_roster": source_row["in_existing_roster"],
            "open_gates": list(SYNBIO_GATES),
        })
        rows.append(row)

    return {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "scope": "10-HDA route, role, reaction, substrate-form, enzyme and open-gate matrix",
        "claim_boundary": (
            "Research evidence map only. No formal labels, no specialist-head training, "
            "no admitted kinetics, and no experimental flux claim. UniProt representative "
            "sequences and AlphaFold predictions are not assayed chains."
        ),
        "evidence_levels": EVIDENCE_LEVELS,
        "sources": sources,
        "counts": {
            "curated_task_rows": sum(len(task["candidates"]) for task in tasks.values()),
            "synbiofoodb_enzyme_rows": len(synbio_rows),
            "synbiofoodb_exact_c10_rows": exact_c10,
            "total_rows": len(rows),
            "review_files": len(REVIEW_FILES),
            "formal_labels": 0,
            "admitted_kinetic_rows": 0,
        },
        "routes": {
            "route_A_free_acid": {
                "steps": ["CAND_T2DEC_THIOESTERASE_P", "CAND_T2DEC_OMEGA_HYDROXYLASE_P"],
                "source": "src/biocandidate/royal_jelly_acid.py:ROUTE_A",
            },
            "route_B_coa_thioester": {
                "steps": ["CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P",
                          "CAND_10H2DA_COA_THIOESTERASE_P"],
                "source": "src/biocandidate/royal_jelly_acid.py:ROUTE_B",
            },
        },
        "domain_manifest_boundary": domain_manifest.get("claim_boundary"),
        "review_summary": review_summary,
        "structure_leads_not_candidate_mappings": _structure_leads(review_payloads),
        "synbiofoodb_screen": {
            "summary": synbio_summary.get("c10_screen", {}),
            "claim_boundary": synbio_summary.get("claim_boundary"),
        },
        "global_open_gates": [
            "Condition-matched direct kinetics with actual assayed chains",
            "Host enzyme abundance and enzyme-pool competition",
            "In vivo route and consumption flux partition",
            "Product export, toxicity and redox burden",
            "Licence and primary-source verification for every reused measurement",
        ],
        "candidates": rows,
    }


def _mechanism_map(matrix: dict[str, Any]) -> str:
    counts = matrix["counts"]
    lines = [
        "# 10-HDA mechanism and evidence map",
        "",
        f"Generated: {matrix['generated_at']}",
        "",
        "## Claim boundary",
        "",
        matrix["claim_boundary"],
        "",
        "## Route hypotheses",
        "",
        "```text",
        "Route A: trans-dec-2-enoyl-CoA --thioesterase--> trans-2-decenoate",
        "        --omega-hydroxylase (NADPH, O2)--> 10H2DA",
        "",
        "Route B: trans-dec-2-enoyl-CoA --omega-hydroxylase (NADPH, O2)-->",
        "        10H2DA-CoA --thioesterase--> 10H2DA",
        "",
        "Competing/context branches: POX1 and beta-oxidation; acyl-CoA activation;",
        "saturated 10HDA terminal alcohol/aldehyde oxidation to sebacate.",
        "```",
        "",
        "Route A/B model reaction identifiers are copied from `royal_jelly_acid.py`; "
        "their chemistry remains a hypothesis until exact-pair and in vivo evidence closes the gates.",
        "",
        "## Matrix summary",
        "",
        f"- Curated task rows: {counts['curated_task_rows']}",
        f"- SynBioFooDB enzyme-annotation rows: {counts['synbiofoodb_enzyme_rows']} "
        f"({counts['synbiofoodb_exact_c10_rows']} exact C10)",
        f"- Public evidence reviews merged: {counts['review_files']}",
        f"- Formal labels / admitted kinetic rows: {counts['formal_labels']} / "
        f"{counts['admitted_kinetic_rows']}",
        "",
        "## Evidence interpretation",
        "",
        "| Grade | Meaning |",
        "|---|---|",
    ]
    for grade, meaning in matrix["evidence_levels"].items():
        lines.append(f"| {grade} | {meaning} |")
    lines.extend([
        "",
        "All curated candidates are E1 sequence/reaction hypotheses. SynBioFooDB rows are "
        "E0 fermentation-engineering annotations, not kcat/Km measurements. Review hits are "
        "leads only and do not upgrade a row without an exact enzyme-substrate-construct match.",
        "",
        "## Identity and structure safeguards",
        "",
        "- Rhea, PDB and AlphaFold fields are `null` unless a consumed source supplies the mapping.",
        "- UniProt identifiers are source-bound, but their representative sequences are not assayed chains.",
        "- Donor PDB entries in the lipid review and the Macs deposited-chain record are listed "
        "separately as structure leads; they are not assigned to 10H2DA candidates.",
        "- No formal label, training row or specialist-head update is produced.",
        "",
        "## Open gates",
        "",
    ])
    lines.extend(f"- {gate}" for gate in matrix["global_open_gates"])
    lines.extend([
        "",
        "Readiness remains blocked until these gates are closed under the frozen data protocol.",
        "",
    ])
    return "\n".join(lines)


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Write ``hda/candidate_matrix.json`` and ``hda/mechanism_map.md``."""
    output_root = Path(output_root)
    out_dir = output_root / "hda"
    matrix = build_matrix(repo_root)
    matrix_path = out_dir / "candidate_matrix.json"
    mechanism_path = out_dir / "mechanism_map.md"
    write_json(matrix_path, matrix)
    mechanism_path.write_text(_mechanism_map(matrix), encoding="utf-8")
    return {
        "status": "completed",
        "output_dir": str(out_dir.resolve()),
        "counts": matrix["counts"],
        "outputs": [str(matrix_path.resolve()), str(mechanism_path.resolve())],
        "claim_boundary": matrix["claim_boundary"],
    }


__all__ = ["build_matrix", "run"]
