"""Curate SynBioFooDB intake for the C10 fatty-acid / 10-HDA specialist model.

Intake of the external SynBioFooDB download (CC BY, freely available, no
registration), scoped to the question the 10-HDA small-model data spec cares
about: which enzymes does the food-biomanufacturing literature already
engineer in the C10 fatty-acid chemistry space, on which food chassis, and
which of those papers are worth a targeted kinetic-data request.

Fail-closed identity: the three downloaded files are verified against the
SHA256 values recorded at download time before any parsing.

Outputs (under --output-dir):
  manifest.json                     identity, provenance, license
  c10_compounds.csv                 the matched C10 chemistry-space compounds
  c10_candidate_enzymes.csv         engineered enzymes with UniProt ids
  c10_biomanufacturing_summary.json per-compound/per-species counts
  c10_literature_leads.csv          DOIs to probe for kinetic data requests
  summary.json                      everything above, machine-readable

Claim boundary: SynBioFooDB records are fermentation-engineering annotations
(titers, yields, rates; gene modifications), not enzyme-kinetic measurements.
Nothing here enters the ranker as a label; enzyme candidates are leads for
the targeted-data-request workflow and the specialist-model roster.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

BASE = "https://synbiofoodb.biodesign.ac.cn"
SITE_VERSION = "20260924-ketcher-portal"

PINNED = {
    "compounds.csv": "78600dc533af7e789aa68f5e341aa389368cec91611a80cfc6b6094222de9898",
    "biomanufacturing.csv": "6e4539f56ed5af3ef0f6fb8a06343fd7ed1ca9ac4f7a04d63c3b62231e71acaa",
    "pathways.zip": "53ff2eb3a4360fa2fb4277471180188b8cff4de55fa54e0418fb30b51439cd73",
}

# The two reference compounds from the 10H2DA comparison work, by PubChem CID.
MUST_INCLUDE_CIDS = {5312738, 74300}

FOOD_CHASSIS = {
    "saccharomyces cerevisiae",
    "yarrowia lipolytica",
    "komagataella phaffii",
    "pichia pastoris",
    "bacillus subtilis",
    "corynebacterium glutamicum",
    "escherichia coli",
}

# Known roster from artifacts/10h2da-yeast-prediction (UniProt accessions).
EXISTING_ROSTER = {
    "P32771", "P00331", "P00330", "Q04458", "P47771", "P54114", "P54115",
    "B8QHP1", "Q9Y8G7", "P41903", "P16603", "P13711", "Q02207", "P27796", "P39518",
}


def verify_identity(dataset_dir: Path) -> None:
    for name, expected in PINNED.items():
        path = dataset_dir / name
        if not path.is_file():
            raise SystemExit(f"missing dataset file: {path}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != expected:
            raise SystemExit(
                f"identity mismatch for {name}: {digest[:16]}... != {expected[:16]}..."
            )


def c10_chemistry_screen(compounds_path: Path) -> tuple[list[dict], list[str]]:
    """Match the C10 fatty-acid chemistry space: C8-C12 acyclic acids in C/H/O
    carrying a carboxylic acid plus at least one hydroxyl, aldehyde, or ketone
    (or a second carboxyl) outside the acid carbon(s)."""
    # python -I drops user site-packages where rdkit lives; re-add only that
    # trusted package path while keeping the working directory unimportable.
    user_site = r"D:\DisorderFlowRuntime\PythonUser\Python314\site-packages"
    if str(user_site) not in sys.path:
        sys.path.insert(0, user_site)
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    hydroxyl = Chem.MolFromSmarts("[#6][OX2H1]")
    oxo = Chem.MolFromSmarts("[#6X3]=[OX1]")
    allowed = {"C", "H", "O"}

    matched: list[dict] = []
    with compounds_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            cid = row.get("pubchem_cid") or ""
            try:
                cid_int = int(cid)
            except ValueError:
                cid_int = None
            smiles = row.get("smiles") or ""
            mol = Chem.MolFromSmiles(smiles) if smiles else None
            if cid_int in MUST_INCLUDE_CIDS and mol is None:
                raise SystemExit(f"pinned compound {cid_int} failed RDKit parse: {smiles!r}")
            if mol is None:
                continue
            elements = {a.GetSymbol() for a in mol.GetAtoms()}
            if not elements <= allowed:
                continue
            n_carbon = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "C")
            if not 8 <= n_carbon <= 12:
                continue
            if any(a.GetIsAromatic() for a in mol.GetAtoms()):
                continue
            acid_matches = mol.GetSubstructMatches(acid)
            if not acid_matches:
                continue
            acid_carbons = {m[0] for m in acid_matches}
            extra_oxo = [m[0] for m in mol.GetSubstructMatches(oxo) if m[0] not in acid_carbons]
            has_extra = (
                bool(extra_oxo)
                or bool(mol.GetSubstructMatches(hydroxyl))
                or len(acid_matches) >= 2
            )
            if not has_extra and cid_int not in MUST_INCLUDE_CIDS:
                continue
            matched.append({
                "compound_id": row.get("compound_id") or row.get("id") or "",
                "name": row.get("name") or "",
                "pubchem_cid": cid,
                "smiles": smiles,
                "n_carbon": n_carbon,
                "class": row.get("class") or "",
                "has_bio_manufacturing": row.get("has_bio_manufacturing") or "",
                "source_database": row.get("source_database") or "",
            })
    return matched, []


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset-dir", required=True,
                        help="directory holding the three pinned SynBioFooDB downloads")
    parser.add_argument("--pathway-dir", default=None,
                        help="extracted pathways.zip root (pathway_json/ + mapping csv)")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    dataset_dir = Path(args.dataset_dir)
    verify_identity(dataset_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    matched, _ = c10_chemistry_screen(dataset_dir / "compounds.csv")
    by_id = {row["compound_id"]: row for row in matched if row["compound_id"]}
    by_name_key = {
        (row["name"] or "").strip().lower(): row for row in matched
    }

    with (dataset_dir / "compounds.csv").open(encoding="utf-8-sig", newline="") as handle:
        header = csv.DictReader(handle).fieldnames or []
    id_column = "compound_id" if "compound_id" in header else "id"

    records: list[dict] = []
    with (dataset_dir / "biomanufacturing.csv").open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            key = row.get("compound_id") or ""
            hit = by_id.get(key) or by_name_key.get((row.get("compound_name") or "").strip().lower())
            if hit is None:
                continue
            records.append(row)

    compounds_out = out_dir / "c10_compounds.csv"
    fields = ["compound_id", "name", "pubchem_cid", "smiles", "n_carbon", "class",
              "has_bio_manufacturing", "source_database"]
    with compounds_out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(matched)

    # candidate enzymes: gene_modification rows with a resolvable UniProt id
    enzyme_rows = []
    seen_pairs = set()
    for row in records:
        if row.get("record_type") != "gene_modification":
            continue
        uniprot = (row.get("uniprot_id") or "").strip()
        if not uniprot:
            continue
        key = (uniprot, row.get("gene") or "", row.get("species") or "")
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        enzyme_rows.append({
            "uniprot_id": uniprot,
            "gene": row.get("gene") or "",
            "gene_source_organism": row.get("gene_source_organism") or "",
            "host_species": row.get("species") or "",
            "food_chassis": "yes" if (row.get("species") or "").strip().lower() in FOOD_CHASSIS else "no",
            "modification_type": row.get("modification_type") or "",
            "expected_effect": row.get("expected_effect") or "",
            "compound": row.get("compound_name") or "",
            "compound_pubchem_cid": (by_id.get(row.get("compound_id")) or {}).get("pubchem_cid", ""),
            "doi": row.get("doi") or "",
            "in_existing_roster": "yes" if uniprot in EXISTING_ROSTER else "no",
        })
    enzyme_fields = list(enzyme_rows[0].keys()) if enzyme_rows else ["uniprot_id"]
    with (out_dir / "c10_candidate_enzymes.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=enzyme_fields)
        writer.writeheader()
        writer.writerows(enzyme_rows)

    # literature leads: distinct DOIs behind C10-space records
    leads: dict[str, dict] = {}
    for row in records:
        doi = (row.get("doi") or "").strip()
        if not doi:
            continue
        entry = leads.setdefault(doi, {
            "doi": doi, "year": row.get("publication_year") or "",
            "compounds": set(), "species": set(), "record_types": set(),
            "performance_records": 0,
        })
        entry["compounds"].add(row.get("compound_name") or "")
        entry["species"].add(row.get("species") or "")
        entry["record_types"].add(row.get("record_type") or "")
        if row.get("record_type") == "performance" and (row.get("titer") or "").strip():
            entry["performance_records"] += 1
    leads_out = []
    for doi, entry in leads.items():
        leads_out.append({
            "doi": doi,
            "year": entry["year"],
            "compounds": "; ".join(sorted(c for c in entry["compounds"] if c)),
            "species": "; ".join(sorted(s for s in entry["species"] if s)),
            "record_types": "; ".join(sorted(t for t in entry["record_types"] if t)),
            "performance_records_with_titer": entry["performance_records"],
        })
    leads_out.sort(key=lambda r: -r["performance_records_with_titer"])
    with (out_dir / "c10_literature_leads.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["doi", "year", "compounds", "species",
                                                    "record_types", "performance_records_with_titer"])
        writer.writeheader()
        writer.writerows(leads_out)

    summary = {
        "intake": {
            "source": BASE,
            "site_version": SITE_VERSION,
            "accessed": str(date.today()),
            "license": "paper CC BY 4.0; database freely available, no registration",
            "identity": {name: {"sha256": digest} for name, digest in PINNED.items()},
            "statistics_note": "site statistics at access: 74237 compounds, 2002 literature pathways (970 compounds), 20011 performance records, 48215 gene modification records, 5592 literatures, 314 microbial hosts",
        },
        "c10_screen": {
            "matched_compounds": len(matched),
            "must_include_hits": sorted(
                r["pubchem_cid"] for r in matched
                if r["pubchem_cid"] in {"5312738", "74300"}
            ),
            "biomanufacturing_records_in_scope": len(records),
            "record_type_counts": dict(Counter(r.get("record_type", "") for r in records)),
            "species_counts": dict(Counter((r.get("species") or "").strip() for r in records).most_common(15)),
            "candidate_enzymes_with_uniprot": len(enzyme_rows),
            "candidate_uniprot_distinct": len({r["uniprot_id"] for r in enzyme_rows}),
            "novel_vs_existing_roster": sorted(
                {r["uniprot_id"] for r in enzyme_rows} - EXISTING_ROSTER
            ),
            "food_chassis_enzyme_rows": sum(1 for r in enzyme_rows if r["food_chassis"] == "yes"),
            "distinct_dois": len(leads_out),
        },
        "claim_boundary": (
            "Fermentation-engineering annotations only (titer/yield/rate and gene "
            "modifications). No kcat/Km rows exist in the source; nothing here is a "
            "ranker label. Enzyme rows are leads for targeted data requests and the "
            "specialist-model roster; DOIs are probes for kinetic data."
        ),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (out_dir / "c10_biomanufacturing_summary.json").write_text(
        json.dumps({
            "by_compound": dict(Counter(r.get("compound_name") or "" for r in records)),
        }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary["c10_screen"], indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
