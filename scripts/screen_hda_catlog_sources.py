"""Find ordinary lipid-kinetics papers in a local catalog. Produces leads only."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, rdBase


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CATALOG = ROOT / "artifacts/external/public-database-pilot-20261118/catlog-full-20261119.jsonl.gz"
ORGANISMS = (
    "saccharomyces cerevisiae", "yarrowia lipolytica", "candida antarctica",
    "komagataella phaffii", "pichia pastoris", "phaeodactylum tricornutum", "sinorhizobium meliloti",
    "ensifer meliloti", "arabidopsis thaliana", "nicotiana tabacum", "brassica napus",
    "cuphea", "umbellularia californica", "cocos nucifera", "glycine max", "olea europaea",
    "aspergillus oryzae", "rhizomucor miehei", "thermomyces lanuginosus",
    "bacillus subtilis", "geobacillus thermoleovorans", "thermus thermophilus",
    "marinobacter aquaeolei", "labrenzia aggregata", "caldicellulosiruptor bescii",
)
ENZYMES = re.compile(
    r"thioesterase|thioester hydrolase|acyl.{0,12}coa.{0,10}(?:ligase|synthetase|oxidase|"
    r"dehydrogenase)|fatty.{0,6}(?:acid|aldehyde|alcohol)|(?:alcohol|aldehyde) dehydrogenase|"
    r"esterase|lipase|omega.{0,4}hydroxylase|cytochrome p450|cytochrome p-450|cyp153|cyp52"
)
_ACID = Chem.MolFromSmarts("[C;X3](=[O])[O;H1,-1]")
_THIOESTER = Chem.MolFromSmarts("[C;X3](=[O])[S;X2]")
_ESTER = Chem.MolFromSmarts("[C;X3](=[O])[O;X2][#6]")
_ALDEHYDE = Chem.MolFromSmarts("[C;X3;H1](=[O])[#6]")
_ALCOHOL = Chem.MolFromSmarts("[C;X4;H2,H3][O;H1]")


def _chain_from(atom: Chem.Atom, visited: frozenset[int] = frozenset()) -> int:
    if atom.GetAtomicNum() != 6 or atom.GetIsAromatic() or atom.IsInRing():
        return 0
    used = visited | {atom.GetIdx()}
    return 1 + max((_chain_from(other, used) for other in atom.GetNeighbors()
                    if other.GetIdx() not in used), default=0)


@lru_cache(maxsize=6000)
def lipid_substrate(smiles: str) -> tuple[str, int, str] | None:
    if not smiles or "." in smiles:
        return None
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    only_cho = all(atom.GetAtomicNum() in {1, 6, 8} for atom in mol.GetAtoms())
    if only_cho and not mol.GetRingInfo().NumRings():
        patterns = [("fatty_acid", _ACID), ("fatty_ester", _ESTER), ("fatty_aldehyde", _ALDEHYDE),
                    ("fatty_alcohol", _ALCOHOL)]
        n_oxygen = sum(atom.GetAtomicNum() == 8 for atom in mol.GetAtoms())
        if n_oxygen > 5:
            return None
    elif sum(atom.GetAtomicNum() == 15 for atom in mol.GetAtoms()) >= 2:
        # Only suggest the acyl fragment length. This is not proof of CoA identity.
        patterns = [("candidate_acyl_coa", _THIOESTER)]
    else:
        return None
    for kind, pattern in patterns:
        lengths = [_chain_from(mol.GetAtomWithIdx(match[0]))
                   for match in mol.GetSubstructMatches(pattern)]
        if lengths and 4 <= max(lengths) <= 18:
            return kind, max(lengths), Chem.MolToSmiles(mol, isomericSmiles=True)
    return None


def _positive(value) -> bool:
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value) and value > 0)


def screen(catalog: Path) -> dict:
    counts = Counter()
    seen = set()
    papers = defaultdict(list)
    with catalog.open("rb") as stream:
        catalog_sha = hashlib.file_digest(stream, "sha256").hexdigest()
    with gzip.open(catalog, "rt", encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            counts["catalog_records"] += 1
            organism = (row.get("organism") or "").lower().strip()
            if not any(organism == o or organism.startswith(o + " ") for o in ORGANISMS):
                continue
            enzyme = row.get("enzyme_display_name") or ""
            if not ENZYMES.search(enzyme.lower()) and not (row.get("ec_number") or "").startswith(
                ("3.1.2.", "3.1.1.3", "6.2.1.3", "1.3.3.6", "1.3.8.", "1.2.1.3", "1.2.1.4")
            ):
                continue
            endpoints = [name for name in ("kcat", "km") if _positive(row.get(name))]
            if not endpoints or not (structure := lipid_substrate(row.get("smiles") or "")):
                continue
            pmid = str(row.get("pubmed_id") or "")
            doi = (row.get("doi") or "").lower().strip()
            if not doi and not pmid.isdigit():
                counts["chemical_hits_without_primary_identifier"] += 1
                continue
            key = row.get("measurement_key") or row["record_key"]
            if key in seen:
                counts["duplicate_catalog_keys_not_counted"] += 1
                continue
            seen.add(key)
            condition = row.get("assay_conditions_summary") or ""
            sequence = row.get("sequence") or ""
            counts["paper_linked_catalog_keys"] += 1
            counts.update(f"keys_with_{name}" for name in endpoints)
            if row.get("proof_lines"):
                counts["keys_with_catalog_excerpts"] += 1
            papers[f"pmid:{pmid}" if pmid.isdigit() else doi].append({
                "measurement_key": key, "doi": doi or None, "pmid": pmid or None,
                "organism": row.get("organism"), "enzyme": enzyme, "ec": row.get("ec_number"),
                "substrate_name": row.get("substrate_name"), "canonical_index_smiles": structure[2],
                "index_substrate_class": structure[0], "index_carbon_chain_length": structure[1],
                "indexed_endpoints": endpoints, "index_has_excerpt": bool(row.get("proof_lines")),
                "index_ph": row.get("ph"), "index_temperature_c": row.get("temperature_c"),
                "index_conditions": condition, "index_license_annotation": row.get("source_license"),
                "index_reference_key": hashlib.sha256(sequence.encode()).hexdigest() if sequence else None,
                "index_accession": row.get("primary_uniprot_id") or row.get("uniprot_id"),
                "index_variant": row.get("mutation_signature"),
            })

    groups = []
    for paper, rows in papers.items():
        matched = defaultdict(set)
        for row in rows:
            ph, temperature = row["index_ph"], row["index_temperature_c"]
            if ph is None or temperature is None or not row["index_reference_key"] or not row["index_conditions"]:
                continue
            group = row["canonical_index_smiles"], str(ph), str(temperature), row["index_conditions"]
            matched[group].add(row["index_reference_key"])
        groups.append({
            "paper_index_key": paper, "catalog_keys": len(rows),
            "keys_with_kcat": sum("kcat" in r["indexed_endpoints"] for r in rows),
            "keys_with_excerpts": sum(r["index_has_excerpt"] for r in rows),
            "max_index_reference_sequences_per_substrate_and_condition": max(map(len, matched.values()), default=0),
            "rows": rows,
        })
    groups.sort(key=lambda g: (-g["max_index_reference_sequences_per_substrate_and_condition"],
                               -g["keys_with_excerpts"], -g["keys_with_kcat"], g["paper_index_key"]))
    counts["paper_index_groups"] = len(groups)
    counts["groups_with_five_index_reference_sequences"] = sum(
        g["max_index_reference_sequences_per_substrate_and_condition"] >= 5 for g in groups
    )
    return {"catalog": str(catalog), "catalog_sha256": catalog_sha, "screen_counts": dict(counts),
            "screen_scope": "Conservative organism, reaction, and structure priority screen; not exhaustive.",
            "claim_boundary": "Index keys and reference constructs are leads only. Re-read the original experiment, exact assayed chain, readout, condition, row identity and rights. There are zero admissions from this screen.",
            "primary_candidates": groups}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    result = screen(args.catalog)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    print(json.dumps(result["screen_counts"]))


if __name__ == "__main__":
    main()
