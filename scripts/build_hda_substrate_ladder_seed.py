"""Build the draft C10 substrate-ladder seed for the 10-HDA small-model protocol.

Reads the acquired SynBioFooDB compounds.csv, keeps acyclic aliphatic C4-C18
carbonyl/alcohol/thioester/ester structures, classifies chain length and
chemical form with RDKit, and writes a label-free candidate seed for
`hda_substrate_ladder.csv` per docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md.

Structures only: no kinetic labels, no campaign assignment, not frozen.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "artifacts" / "external" / "synbiofooddb" / "compounds.csv"
OUT_DIR = ROOT / "artifacts" / "10hda-small-model"
OUT = OUT_DIR / "hda_substrate_ladder-seed.csv"

MIN_C, MAX_C = 4, 18


def classify(mol: Chem.Mol) -> tuple[str, int, int, str] | None:
    """Return (form, chain_carbons, C=C count, note) for a fatty-acid-class molecule."""
    # Reject rings, metals, and anything outside CHNO(S) organic scope.
    if mol.GetNumAtoms() > 80:
        return None
    ring_info = mol.GetRingInfo()
    if ring_info.NumRings() > 0:
        return None
    allowed = {"C", "H", "N", "O", "S", "P"}
    if any(atom.GetSymbol() not in allowed for atom in mol.GetAtoms()):
        return None

    carbons = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]")))
    if not (MIN_C <= carbons <= MAX_C):
        return None

    acids = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2H1,OX1-]")))
    esters = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2][#6]")))
    thioesters = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[SX2][#6]")))
    aldehydes = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3H1](=O)[#6]")))
    alcohols = sum(
        1 for _ in mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H1][CX4,H3]"))
    )
    unsat = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[C]=[C]")))
    amines = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=O)")))

    if acids + esters + thioesters + aldehydes == 0 and alcohols == 0:
        return None
    if amines > 0:
        return None
    if esters + thioesters > 1 or acids > 2:
        return None

    if thioesters:
        form = "thioester"
    elif acids == 2 or (acids + esters) >= 2:
        form = "dicarboxylic_or_ester"
    elif acids == 1:
        if aldehydes:
            form = "acid_aldehyde_mixed"
        elif alcohols:
            form = "hydroxy_acid"
        else:
            # ketone check: non-terminal C=O with carbon on both sides
            ketone = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=O)[#6]")))
            form = "oxo_acid" if ketone else "acid"
    elif aldehydes:
        form = "aldehyde"
    elif esters:
        form = "ester"
    elif alcohols:
        form = "alcohol"
    else:
        return None

    note = ""
    if unsat and form in {"acid", "hydroxy_acid", "dicarboxylic_or_ester"}:
        note = f"C=C x{unsat}"
    return form, carbons, unsat, note


def main() -> int:
    if not SOURCE.is_file():
        print(f"missing source: {SOURCE}")
        return 1
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    kept: list[dict[str, object]] = []
    seen_inchikey: set[str] = set()
    scanned = 0
    parse_failures = 0
    with open(SOURCE, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            scanned += 1
            smiles = (row.get("smiles") or "").strip()
            if not smiles:
                continue
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                parse_failures += 1
                continue
            result = classify(mol)
            if result is None:
                continue
            form, carbons, unsat, note = result
            ikey = (row.get("inchikey") or "").strip() or Chem.MolToInchiKey(mol)
            if not ikey or ikey in seen_inchikey:
                continue
            seen_inchikey.add(ikey)
            sid = row.get("id") or ""
            cid = (row.get("pubchem_cid") or "").strip()
            kept.append(
                {
                    "substrate_id": f"sbf-{sid}",
                    "name": (row.get("name") or "").strip(),
                    "pubchem_cid": cid,
                    "isomeric_smiles": Chem.MolToSmiles(mol),
                    "chain_carbons": carbons,
                    "double_bonds": unsat,
                    "chemical_form": form,
                    "molecular_formula": (row.get("molecular_formula") or "").strip(),
                    "inchikey": ikey,
                    "source": "synbiofooddb",
                    "source_compound_id": sid,
                    "foodb_id": (row.get("foodb_id") or "").strip(),
                    "status": "draft_candidate",
                    "note": note,
                }
            )

    kept.sort(key=lambda r: (str(r["chemical_form"]), int(r["chain_carbons"]), str(r["name"])))
    fields = list(kept[0].keys()) if kept else []
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(kept)

    by_form: dict[str, int] = {}
    by_chain: dict[int, int] = {}
    for row in kept:
        by_form[str(row["chemical_form"])] = by_form.get(str(row["chemical_form"]), 0) + 1
        by_chain[int(row["chain_carbons"])] = by_chain.get(int(row["chain_carbons"]), 0) + 1
    summary = {
        "output": str(OUT),
        "rows_scanned": scanned,
        "rdkit_parse_failures": parse_failures,
        "seed_rows": len(kept),
        "by_chemical_form": dict(sorted(by_form.items())),
        "by_chain_carbons": {str(k): v for k, v in sorted(by_chain.items())},
        "scope": "structures only; no labels; draft, not frozen",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
