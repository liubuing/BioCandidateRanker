"""Reaction-reliability features for the Yeast-MetaTwin benchmark.

The module turns a COBRA reaction into two explicitly separated feature groups:

* ``BLIND_FEATURES`` -- intrinsic properties that do not use the external
  cross-reference / provenance answer (stoichiometry, formula and charge
  balance, GPR shape, compartments, host-network connectivity, cofactor
  participation, bounds);
* ``EVIDENCE_FEATURES`` -- fields joined from the deployment's evidence tables
  (cross-reference status, RXNdb similarity, enzyme/EC mappings). They are
  retained for analysis and for the later reliability model, but must never be
  used to evaluate the blind baseline.

No label is called "true" or "false" here. The benchmark stratifies evidence
(``external_crossref``, ``model_only``, ``prediction_provenance``,
``review_required``); underground reactions are candidates, not negatives.
"""

from __future__ import annotations

import hashlib
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Sequence

ELEMENT_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(formula: str | None) -> dict[str, float] | None:
    """Parse a plain molecular formula into element counts.

    Handles nested parentheses and dot-separated hydrates (``CuSO4.5H2O``).
    Returns ``None`` for empty or unsupported formulas; callers must treat that
    as unknown, never as zero.
    """
    if formula is None:
        return None
    text = str(formula).strip()
    if not text:
        return None

    def segment(value: str) -> dict[str, float] | None:
        stack: list[dict[str, float]] = [defaultdict(float)]
        i = 0
        try:
            while i < len(value):
                char = value[i]
                if char == "(":
                    stack.append(defaultdict(float))
                    i += 1
                    continue
                if char == ")":
                    if len(stack) == 1:
                        return None
                    inner = stack.pop()
                    i += 1
                    start = i
                    while i < len(value) and value[i].isdigit():
                        i += 1
                    multiplier = float(value[start:i]) if i > start else 1.0
                    for element, count in inner.items():
                        stack[-1][element] += count * multiplier
                    continue
                match = ELEMENT_RE.match(value, i)
                if match is None:
                    return None
                element, digits = match.groups()
                count = float(digits) if digits else 1.0
                stack[-1][element] += count
                i = match.end()
        except (ValueError, OverflowError):
            return None
        return dict(stack[0])

    total: dict[str, float] = defaultdict(float)
    for part in text.split("."):
        if not part:
            continue
        multiplier = 1.0
        leading = re.match(r"^(\d+)(.*)$", part)
        if leading:
            multiplier = float(leading.group(1))
            part = leading.group(2)
        parsed = segment(part)
        if parsed is None:
            return None
        for element, count in parsed.items():
            total[element] += count * multiplier
    return dict(total)


@dataclass(frozen=True)
class BalanceReport:
    formula_coverage: float
    charge_coverage: float
    element_balance_known: bool
    element_balanced: bool | None
    max_element_imbalance: float | None
    charge_balance_known: bool
    charge_balanced: bool | None
    charge_imbalance: float | None
    carbon_delta: float | None


def reaction_balance(reaction: Any) -> BalanceReport:
    """Element/charge balance from the model's own formula and charge fields."""
    items = list(reaction.metabolites.items())
    formulas = {met.id: parse_formula(met.formula) for met, _ in items}
    n_formula = sum(1 for value in formulas.values() if value is not None)
    n_charge = sum(1 for met, _ in items if met.charge is not None)
    formula_coverage = n_formula / len(items) if items else 0.0
    charge_coverage = n_charge / len(items) if items else 0.0

    element_known = n_formula == len(items) and bool(items)
    charge_known = n_charge == len(items) and bool(items)
    max_imbalance: float | None = None
    balanced: bool | None = None
    carbon_delta: float | None = None
    if element_known:
        net: dict[str, float] = defaultdict(float)
        for met, coefficient in items:
            for element, count in formulas[met.id].items():
                net[element] += coefficient * count
        max_imbalance = max((abs(value) for value in net.values()), default=0.0)
        balanced = max_imbalance <= 1e-6
        carbon_delta = float(net.get("C", 0.0))

    charge_imbalance: float | None = None
    charge_balanced: bool | None = None
    if charge_known:
        charge_imbalance = float(sum(
            coefficient * float(met.charge)
            for met, coefficient in items
        ))
        charge_balanced = abs(charge_imbalance) <= 1e-6

    return BalanceReport(
        formula_coverage=formula_coverage,
        charge_coverage=charge_coverage,
        element_balance_known=element_known,
        element_balanced=balanced,
        max_element_imbalance=max_imbalance,
        charge_balance_known=charge_known,
        charge_balanced=charge_balanced,
        charge_imbalance=charge_imbalance,
        carbon_delta=carbon_delta,
    )


def _name(metabolite: Any) -> str:
    return str(getattr(metabolite, "name", "") or "").lower()


def cofactor_flags(reaction: Any) -> dict[str, float]:
    names = [_name(met) for met in reaction.metabolites]

    def any_name(predicate) -> float:
        return float(any(predicate(name) for name in names))

    return {
        "has_atp": any_name(lambda n: n in {"atp", "adp", "amp", "phosphate", "diphosphate"}),
        "has_nad": any_name(lambda n: "nad" in n),
        "has_nadp": any_name(lambda n: "nadp" in n),
        "has_fad": any_name(lambda n: n.startswith("fad")),
        "has_fmn": any_name(lambda n: n.startswith("fmn")),
        "has_coa": any_name(lambda n: n.endswith("coa") or "coenzyme a" in n),
        "has_o2": any_name(lambda n: n == "oxygen"),
        "has_heme": any_name(lambda n: "heme" in n),
        "has_quinone": any_name(lambda n: "quinone" in n or "hydroquinone" in n),
    }


def reaction_group_id(reaction: Any) -> str:
    """Group id for leakage-controlled CV: exact metabolite-set signature."""
    signature = "|".join(sorted(met.id for met in reaction.metabolites))
    return hashlib.sha1(signature.encode("utf-8")).hexdigest()


def extract_features(
    reaction: Any,
    *,
    known_metabolite_ids: set[str],
    metabolite_to_reactions: Mapping[str, set[str]] | None = None,
) -> dict[str, Any]:
    """Intrinsic/blind reaction features plus stable grouping metadata."""
    metabolites = list(reaction.metabolites)
    n_reactants = sum(1 for coefficient in reaction.metabolites.values() if coefficient < 0)
    n_products = sum(1 for coefficient in reaction.metabolites.values() if coefficient > 0)
    genes = list(reaction.genes)
    gpr = str(reaction.gene_reaction_rule or "")
    compartments = {met.compartment for met in metabolites}
    known = [met for met in metabolites if met.id in known_metabolite_ids]
    underground = [met for met in metabolites if met.id not in known_metabolite_ids]

    known_neighbors: set[str] = set()
    underground_neighbors: set[str] = set()
    if metabolite_to_reactions is not None:
        for met in metabolites:
            for other in metabolite_to_reactions.get(met.id, ()):
                if other == reaction.id:
                    continue
                if other.startswith("r_"):
                    known_neighbors.add(other)
                else:
                    underground_neighbors.add(other)

    balance = reaction_balance(reaction)
    features: dict[str, Any] = {
        "n_reactants": n_reactants,
        "n_products": n_products,
        "n_metabolites": len(metabolites),
        "n_genes": len(genes),
        "has_gpr": float(bool(gpr.strip())),
        "gpr_and_count": len(re.findall(r"\band\b", gpr)),
        "gpr_or_count": len(re.findall(r"\bor\b", gpr)),
        "n_compartments": len(compartments),
        "is_transport": float(len(compartments) > 1),
        "has_peroxisome": float("p" in compartments),
        "has_mitochondrion": float("m" in compartments),
        "has_er": float(bool(compartments & {"er", "erm"})),
        "formula_coverage": balance.formula_coverage,
        "charge_coverage": balance.charge_coverage,
        "element_balance_known": float(balance.element_balance_known),
        "element_balanced": (
            float(balance.element_balanced) if balance.element_balanced is not None else math.nan
        ),
        "max_element_imbalance": balance.max_element_imbalance
        if balance.max_element_imbalance is not None else math.nan,
        "charge_balance_known": float(balance.charge_balance_known),
        "charge_balanced": (
            float(balance.charge_balanced) if balance.charge_balanced is not None else math.nan
        ),
        "charge_imbalance": balance.charge_imbalance
        if balance.charge_imbalance is not None else math.nan,
        "carbon_delta": balance.carbon_delta if balance.carbon_delta is not None else math.nan,
        "n_known_metabolites": len(known),
        "n_underground_metabolites": len(underground),
        "known_metabolite_fraction": len(known) / len(metabolites) if metabolites else 0.0,
        "connects_known_and_underground": float(bool(known) and bool(underground)),
        "known_neighbor_count": len(known_neighbors),
        "underground_neighbor_count": len(underground_neighbors),
        "known_neighbor_fraction": (
            len(known_neighbors) / (len(known_neighbors) + len(underground_neighbors))
            if known_neighbors or underground_neighbors else 0.0
        ),
        "reversible": float(reaction.lower_bound < 0 < reaction.upper_bound),
        "lower_bound": float(reaction.lower_bound),
        "upper_bound": float(reaction.upper_bound),
        **cofactor_flags(reaction),
        "reaction_group": reaction_group_id(reaction),
    }
    return features


BLIND_FEATURES = (
    "n_reactants", "n_products", "n_metabolites", "n_genes", "has_gpr",
    "gpr_and_count", "gpr_or_count", "n_compartments", "is_transport",
    "has_peroxisome", "has_mitochondrion", "has_er", "formula_coverage",
    "charge_coverage", "element_balance_known", "element_balanced",
    "max_element_imbalance", "charge_balance_known", "charge_balanced",
    "charge_imbalance", "carbon_delta", "n_known_metabolites",
    "n_underground_metabolites", "known_metabolite_fraction",
    "connects_known_and_underground", "known_neighbor_count",
    "underground_neighbor_count", "known_neighbor_fraction", "reversible",
    "lower_bound", "upper_bound", "has_atp", "has_nad", "has_nadp",
    "has_fad", "has_fmn", "has_coa", "has_o2", "has_heme", "has_quinone",
)

EVIDENCE_FEATURES = (
    "rxndb_direct_match", "rxndb_similarity", "has_external_crossref",
    "has_kegg_reaction", "has_metanetx_reaction", "has_ec", "n_enzyme_evidence",
    "n_unique_proteins", "n_unique_ec", "protein_mapping_fraction",
)

LABEL_COLUMNS = (
    "evidence_tier", "confidence_status", "training_role",
    "is_underground", "reference_positive", "unresolved",
)


def metabolite_reaction_index(model: Any) -> dict[str, set[str]]:
    index: dict[str, set[str]] = defaultdict(set)
    for reaction in model.reactions:
        for metabolite in reaction.metabolites:
            index[metabolite.id].add(reaction.id)
    return dict(index)
