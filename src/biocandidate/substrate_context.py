"""Deterministic substrate descriptors for the specialist re-ranking head.

Motivation (`docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md` shortfall 1): the v1 prior
hashes organism/EC/enzyme-type/reaction strings into four categorical buckets,
so substrate-specificity signal inside a family is diluted (the HFD1
misranking). The specialist head therefore consumes, alongside the frozen
prior's own outputs, an explicit substrate feature vector computed here.

Contract:

* ``SUBSTRATE_FEATURE_IDS`` is the ordered, frozen feature list; the vector
  returned by ``descriptor_vector`` always matches it element-for-element;
* every feature is a deterministic function of the canonical SMILES (RDKit,
  no learned parameters, no randomness), so any row can be re-derived and
  audited;
* unparseable or multi-component SMILES fail closed with ``ValueError``;
* ``chemical_form`` mirrors the ladder vocabulary of the 0.2 data spec
  (acid / alcohol / aldehyde / thioester / dicarboxylic_acid /
  omega_hydroxy_acid / other).

Claim boundary: these are input features for a not-yet-trained head. Nothing
here validates the dilution hypothesis by itself; the residual analysis in
``scripts/analyze_substrate_residuals_20261128.py`` supplies the evidence.
The v1 prior is untouched.
"""

from __future__ import annotations

from typing import Any

# Ordered feature contract. Order is part of the contract: any checkpoint or
# artifact that stores these vectors must store this exact ordering.
SUBSTRATE_FEATURE_IDS: tuple[str, ...] = (
    "heavy_atoms",
    "mol_weight",
    "clogp",
    "rotatable_bonds",
    "h_bond_donors",
    "h_bond_acceptors",
    "n_carbons",
    "carbon_chain_length",
    "n_double_bonds",
    "n_triple_bonds",
    "aromatic_atom_ratio",
    "flag_carboxylic_acid",
    "flag_alcohol",
    "flag_aldehyde",
    "flag_ketone",
    "flag_thioester",
    "flag_coa",
    "flag_diacid",
    "flag_ester",
    "flag_phosphate",
    "flag_omega_hydroxy_acid",
)

SUBSTRATE_FEATURE_CONTRACT_VERSION = 1

CHEMICAL_FORMS = (
    "acid",
    "alcohol",
    "aldehyde",
    "thioester",
    "dicarboxylic_acid",
    "omega_hydroxy_acid",
    "other",
)

_SMARTS = {
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "alcohol": "[CX4][OX2H1]",
    "aldehyde": "[CX3H1]=[OX1]",
    "ketone": "[CX3](=O)([#6])[#6]",
    "thioester": "[CX3](=O)[SX2]",
    "ester": "[CX3](=O)[OX2H0][#6]",
    "phosphate": "[PX4](=O)([OX2])([OX2])[OX2]",
    "adenine": "c1ncnc2ncnc12",
    "double_bond": "C=C",
    "triple_bond": "C#C",
}


def _imports():
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

    RDLogger.DisableLog("rdApp.*")
    return Chem, Crippen, Descriptors, Lipinski, rdMolDescriptors


def _parse(smiles: str):
    Chem, *_ = _imports()
    if not smiles or not isinstance(smiles, str):
        raise ValueError("substrate SMILES is required")
    if "." in smiles:
        raise ValueError("multi-component substrate SMILES is not supported")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"substrate SMILES failed to parse: {smiles!r}")
    return mol


def _longest_carbon_chain(mol) -> int:
    """Longest simple carbon chain.

    The carbon skeleton of acyl-CoA esters is split by sulfur/nitrogen
    bridges into several connected components, so the search runs a
    double-BFS diameter per carbon component and keeps the maximum. Exact
    for acyclic components (the fatty-acid domain); for cyclic components
    the BFS diameter is used as the span. Deterministic either way.
    """
    from collections import deque

    carbon_ids = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "C"]
    if not carbon_ids:
        return 0

    neighbors: dict[int, list[int]] = {}
    for idx in carbon_ids:
        atom = mol.GetAtomWithIdx(idx)
        neighbors[idx] = [n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "C"]

    def bfs_depth(start: int, component: set[int]) -> tuple[int, int]:
        seen = {start: 0}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for nxt in neighbors[node]:
                if nxt in component and nxt not in seen:
                    seen[nxt] = seen[node] + 1
                    queue.append(nxt)
        far = max(seen, key=lambda k: seen[k])
        return far, seen[far]

    unvisited = set(carbon_ids)
    best = 0
    while unvisited:
        seed = next(iter(unvisited))
        # collect this carbon component
        component: set[int] = set()
        queue = deque([seed])
        while queue:
            node = queue.popleft()
            if node in component:
                continue
            component.add(node)
            for nxt in neighbors[node]:
                if nxt not in component:
                    queue.append(nxt)
        unvisited -= component
        far, _ = bfs_depth(seed, component)
        _, diameter = bfs_depth(far, component)
        best = max(best, diameter)
    return best + 1


def _has_match(mol, patt) -> bool:
    return mol.HasSubstructMatch(patt)


def describe(smiles: str) -> dict[str, Any]:
    """Full descriptor dictionary plus the ladder ``chemical_form`` label."""
    Chem, Crippen, Descriptors, Lipinski, _ = _imports()
    mol = _parse(smiles)

    patterns = {name: Chem.MolFromSmarts(s) for name, s in _SMARTS.items()}
    acid_matches = mol.GetSubstructMatches(patterns["carboxylic_acid"])
    n_acids = len(acid_matches)
    has_alcohol = _has_match(mol, patterns["alcohol"])
    has_aldehyde = _has_match(mol, patterns["aldehyde"])
    has_ketone = _has_match(mol, patterns["ketone"])
    has_thioester = _has_match(mol, patterns["thioester"])
    has_ester = _has_match(mol, patterns["ester"])
    has_phosphate = _has_match(mol, patterns["phosphate"])
    has_adenine = _has_match(mol, patterns["adenine"])
    is_coa = has_thioester and has_phosphate and has_adenine

    carbons = [a for a in mol.GetAtoms() if a.GetSymbol() == "C"]
    n_carbons = len(carbons)
    aromatic_atoms = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    heavy = mol.GetNumAtoms()
    chain = _longest_carbon_chain(mol)

    # omega-hydroxy acid: a carboxylic acid on an acyclic carbon skeleton whose
    # far terminal carbon bears a hydroxyl (HO-(CH2)n-C(=O)OH shapes). The
    # terminal hydroxyl carbon has exactly one carbon neighbour plus an oxygen.
    is_omega_hydroxy = False
    if n_acids == 1 and has_alcohol:
        ring_bonds = [b for b in mol.GetBonds() if b.IsInRing()]
        if not ring_bonds:
            is_omega_hydroxy = any(
                a.GetSymbol() == "C"
                and sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "C") == 1
                and any(n.GetSymbol() == "O" for n in a.GetNeighbors())
                for a in mol.GetAtoms()
            )

    flags = {
        "flag_carboxylic_acid": float(n_acids >= 1),
        "flag_alcohol": float(has_alcohol),
        "flag_aldehyde": float(has_aldehyde),
        "flag_ketone": float(has_ketone),
        "flag_thioester": float(has_thioester),
        "flag_coa": float(is_coa),
        "flag_diacid": float(n_acids >= 2),
        "flag_ester": float(has_ester),
        "flag_phosphate": float(has_phosphate),
        "flag_omega_hydroxy_acid": float(is_omega_hydroxy),
    }

    if is_coa:
        form = "thioester"
    elif n_acids >= 2:
        form = "dicarboxylic_acid"
    elif is_omega_hydroxy:
        form = "omega_hydroxy_acid"
    elif n_acids == 1:
        form = "acid"
    elif has_aldehyde:
        form = "aldehyde"
    elif has_alcohol:
        form = "alcohol"
    elif has_thioester:
        form = "thioester"
    else:
        form = "other"

    return {
        "heavy_atoms": heavy,
        "mol_weight": Descriptors.MolWt(mol),
        "clogp": Crippen.MolLogP(mol),
        "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        "h_bond_donors": Lipinski.NumHDonors(mol),
        "h_bond_acceptors": Lipinski.NumHAcceptors(mol),
        "n_carbons": n_carbons,
        "carbon_chain_length": chain,
        "n_double_bonds": len(mol.GetSubstructMatches(patterns["double_bond"])),
        "n_triple_bonds": len(mol.GetSubstructMatches(patterns["triple_bond"])),
        "aromatic_atom_ratio": aromatic_atoms / heavy if heavy else 0.0,
        **flags,
        "chemical_form": form,
    }


def descriptor_vector(smiles: str) -> list[float]:
    """Ordered feature vector matching ``SUBSTRATE_FEATURE_IDS`` exactly."""
    description = describe(smiles)
    return [float(description[name]) for name in SUBSTRATE_FEATURE_IDS]
