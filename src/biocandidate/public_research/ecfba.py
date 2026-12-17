"""Host enzyme-constrained FBA contracts and Yeast-MetaTwin scenarios.

This module reproduces the documented 10H2DA anchor before adding enzyme
capacity.  Capacities are engineering assumptions or predictions unless a source
explicitly says otherwise.  Condition transfer is strict by default; a mismatch
is accepted only with ``transfer_policy="assumed_transfer"``.  Missing values
fail closed rather than being replaced with optimistic defaults.

中文：宿主酶约束 FBA。先复现 0.274011 锚点，再运行路线 A/B、POX1 扫描和低中高
酶量情景。FBA 通量是模型量，不是实验通量；缺少同条件实测数据时 readiness 保持
blocked。
"""

from __future__ import annotations

import math
import os
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterator, Literal

from .identity import file_identity, read_json, sha256_file, utc_now, write_json

SECONDS_PER_HOUR = 3600.0
MODEL_ID = "yeast_metatwin"
MODEL_CONFIG = "configs/fba_context_model_yeast_metatwin.json"
TARGET_DEMAND = "DM_CAND_10H2DA_P"
BIOMASS_ID = "r_2111"
POX1_REACTION = "r_0120"
DOCUMENTED_ANCHOR = 0.274011
ANCHOR_TOLERANCE = 1e-5
TARGET_CONFIG = Path(
    "Metabolic model prediction/Integrated_Yeast_MetaTwin_Deployment"
    "/10_generic_target_workflow/examples/target_workflow_10h2da_reference.json"
)
PREDICTIONS = "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json"
SEQUENCES = "artifacts/10h2da-yeast-prediction/sequences"
ENZYME_LEVELS_MMOL_GDW = {"low": 1e-5, "medium": 1e-3, "high": 1e-2}
POX1_UPPER_BOUNDS = (0.0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0)
CLAIM_BOUNDARY = (
    "Simulation only. FBA fluxes are model quantities, kcat values in these scenarios "
    "are uncalibrated predictions, and enzyme levels are assumed. Nothing here is an "
    "experimental flux measurement or an in-vivo quantitative prediction."
)

ROUTE_REACTIONS = {
    "A": ("CAND_T2DEC_THIOESTERASE_P", "CAND_T2DEC_OMEGA_HYDROXYLASE_P"),
    "B": ("CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P", "CAND_10H2DA_COA_THIOESTERASE_P"),
}
ROUTE_CANDIDATES = {
    "A": ("TES1_P41903_dec2enoylCoA", "CYP52M1_B8QHP1_dec2enoicAcid_routeA"),
    "B": ("CYP52M1_B8QHP1_dec2enoylCoA_routeB", "TES1_P41903_10HOdec2enoylCoA"),
}
ROUTE_ENZYMES = {
    "A": ("TES1/PTE1", "CYP52M1"),
    "B": ("CYP52M1", "TES1/PTE1"),
}


def _positive_finite(value: float, name: str) -> float:
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{name} must be positive and finite, got {value!r}")
    return number


@dataclass(frozen=True)
class HostCondition:
    """Host/assay condition to which an enzyme capacity is intended to apply."""

    condition_id: str
    host_id: str
    ph: float | None
    temperature_c: float | None
    medium_id: str
    oxygen_state: str
    total_protein_budget_g_gdw: float | None = None

    def __post_init__(self) -> None:
        for name in ("condition_id", "host_id", "medium_id", "oxygen_state"):
            if not str(getattr(self, name)).strip():
                raise ValueError(f"{name} must be non-empty")
        if self.ph is not None:
            ph = float(self.ph)
            if not math.isfinite(ph) or not 0.0 <= ph <= 14.0:
                raise ValueError(f"ph must be finite and in [0, 14], got {self.ph!r}")
        if self.temperature_c is not None:
            temperature = float(self.temperature_c)
            if not math.isfinite(temperature) or temperature <= -273.15:
                raise ValueError(f"temperature_c is invalid: {self.temperature_c!r}")
        if self.total_protein_budget_g_gdw is not None:
            _positive_finite(self.total_protein_budget_g_gdw, "total_protein_budget_g_gdw")

    @property
    def fully_specified(self) -> bool:
        return self.ph is not None and self.temperature_c is not None


@dataclass(frozen=True)
class EnzymeCapacity:
    """One reaction capacity and the evidence/condition used to obtain it."""

    reaction_id: str
    enzyme_id: str
    kcat_s_inv: float
    enzyme_mmol_gdw: float
    native_upper_bound: float
    saturation: float = 1.0
    molecular_weight_g_mol: float | None = None
    measurement_condition: HostCondition | None = None
    transfer_policy: Literal["strict", "assumed_transfer"] = "strict"
    kcat_kind: Literal["measured", "predicted", "assumed"] = "measured"
    source: str = ""

    def __post_init__(self) -> None:
        if not self.reaction_id or not self.enzyme_id or not self.source:
            raise ValueError("reaction_id, enzyme_id and source are required")
        _positive_finite(self.kcat_s_inv, "kcat_s_inv")
        _positive_finite(self.enzyme_mmol_gdw, "enzyme_mmol_gdw")
        _positive_finite(self.native_upper_bound, "native_upper_bound")
        saturation = _positive_finite(self.saturation, "saturation")
        if saturation > 1.0:
            raise ValueError(f"saturation must be <= 1, got {saturation}")
        if self.transfer_policy not in {"strict", "assumed_transfer"}:
            raise ValueError(f"unknown transfer_policy: {self.transfer_policy!r}")
        if self.kcat_kind not in {"measured", "predicted", "assumed"}:
            raise ValueError(f"unknown kcat_kind: {self.kcat_kind!r}")
        if self.molecular_weight_g_mol is not None:
            _positive_finite(self.molecular_weight_g_mol, "molecular_weight_g_mol")

    def computed_upper_bound(self) -> float:
        """min(native, kcat * E * 3600 * saturation), in mmol/gDW/h."""
        product = self.kcat_s_inv * self.enzyme_mmol_gdw * SECONDS_PER_HOUR * self.saturation
        if not math.isfinite(product):
            raise ValueError("enzyme capacity product is non-finite")
        return min(self.native_upper_bound, product)

    def validate_for_condition(self, condition: HostCondition) -> None:
        """Reject missing or mismatched conditions unless transfer is explicit."""
        if self.transfer_policy != "assumed_transfer":
            if self.measurement_condition is None:
                raise ValueError(f"{self.reaction_id}: measurement condition is missing")
            measured = self.measurement_condition
            if not condition.fully_specified or not measured.fully_specified:
                raise ValueError(f"{self.reaction_id}: condition data are incomplete")
            mismatches = {
                key: (getattr(measured, key), getattr(condition, key))
                for key in ("host_id", "ph", "temperature_c", "medium_id", "oxygen_state")
                if getattr(measured, key) != getattr(condition, key)
            }
            if mismatches:
                raise ValueError(
                    f"{self.reaction_id}: condition mismatch {mismatches}; "
                    "only explicit assumed_transfer is allowed"
                )


@dataclass(frozen=True)
class ECFBAResult:
    """Governed result of one enzyme-constrained FBA solve."""

    status: str
    objective_reaction: str
    objective_value: float | None
    condition: HostCondition
    capacities: tuple[EnzymeCapacity, ...]
    fluxes: dict[str, float] = field(default_factory=dict)
    computed_upper_bounds: dict[str, float] = field(default_factory=dict)
    applied_upper_bounds: dict[str, float] = field(default_factory=dict)
    enzyme_usage: dict[str, dict[str, float]] = field(default_factory=dict)
    total_protein_use_g_gdw: float = 0.0
    model_sha256: str | None = None
    solver_status: str = "not_solved"
    blockers: tuple[str, ...] = ()
    claim_boundary: str = CLAIM_BOUNDARY

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["condition"] = asdict(self.condition)
        payload["capacities"] = [asdict(capacity) for capacity in self.capacities]
        for capacity in payload["capacities"]:
            measured = capacity["measurement_condition"]
            capacity["measurement_condition"] = asdict(measured) if measured else None
        payload["blockers"] = list(self.blockers)
        return payload


def total_protein_use_g_gdw(capacities: tuple[EnzymeCapacity, ...]) -> float:
    """Fixed enzyme investment in g protein/gDW from mmol/gDW and g/mol."""
    total = 0.0
    for capacity in capacities:
        if capacity.molecular_weight_g_mol is None:
            raise ValueError(f"{capacity.reaction_id}: molecular weight is required")
        total += capacity.enzyme_mmol_gdw * 1e-3 * capacity.molecular_weight_g_mol
    if not math.isfinite(total):
        raise ValueError("total protein use is non-finite")
    return total


def apply_enzyme_constraints(
    model: Any,
    capacities: tuple[EnzymeCapacity, ...],
    condition: HostCondition,
) -> dict[str, Any]:
    """Tighten bounds and add shared-enzyme pool constraints on ``model``.

    Existing reaction bounds are never relaxed.  The shared constraint is the
    requested ``sum(v_i / kcat_i) <= E * 3600`` and uses the signed forward flux.
    """
    if not capacities:
        raise ValueError("at least one enzyme capacity is required")
    reaction_ids = [capacity.reaction_id for capacity in capacities]
    if len(set(reaction_ids)) != len(reaction_ids):
        raise ValueError("a reaction may have only one EnzymeCapacity")

    pools: dict[str, list[EnzymeCapacity]] = {}
    for capacity in capacities:
        capacity.validate_for_condition(condition)
        if capacity.reaction_id not in model.reactions:
            raise ValueError(f"reaction is absent from model: {capacity.reaction_id}")
        pools.setdefault(capacity.enzyme_id, []).append(capacity)

    if condition.total_protein_budget_g_gdw is not None:
        protein = total_protein_use_g_gdw(capacities)
        if protein > condition.total_protein_budget_g_gdw + 1e-12:
            raise ValueError(
                f"total protein budget exceeded: {protein:g} > "
                f"{condition.total_protein_budget_g_gdw:g} g/gDW"
            )

    computed: dict[str, float] = {}
    applied: dict[str, float] = {}
    for capacity in capacities:
        reaction = model.reactions.get_by_id(capacity.reaction_id)
        upper = capacity.computed_upper_bound()
        computed[capacity.reaction_id] = upper
        if reaction.lower_bound > upper + 1e-12:
            raise ValueError(
                f"capacity would conflict with lower bound for {capacity.reaction_id}: "
                f"{reaction.lower_bound:g} > {upper:g}"
            )
        # min with the current bound is the no-relaxation rule.
        reaction.upper_bound = min(float(reaction.upper_bound), upper)
        applied[capacity.reaction_id] = float(reaction.upper_bound)

    shared: list[dict[str, Any]] = []
    for index, (enzyme_id, pool) in enumerate(sorted(pools.items())):
        levels = {capacity.enzyme_mmol_gdw for capacity in pool}
        if len(levels) != 1:
            raise ValueError(f"shared enzyme {enzyme_id} has inconsistent E values")
        if len(pool) < 2:
            continue
        expression = sum(
            model.reactions.get_by_id(capacity.reaction_id).flux_expression / capacity.kcat_s_inv
            for capacity in pool
        )
        enzyme_level = pool[0].enzyme_mmol_gdw
        budget = enzyme_level * SECONDS_PER_HOUR
        constraint = model.problem.Constraint(
            expression, ub=budget, name=f"ECFBA_SHARED_ENZYME_{index}"
        )
        model.add_cons_vars([constraint])
        shared.append({
            "enzyme_id": enzyme_id,
            "reaction_ids": [capacity.reaction_id for capacity in pool],
            "enzyme_mmol_gdw": enzyme_level,
            "budget_mmol_s_gdw": budget,
            "formula": "sum(v_i/kcat_i) <= E*3600",
        })
    model.solver.update()
    return {
        "computed_upper_bounds": computed,
        "applied_upper_bounds": applied,
        "shared_enzyme_constraints": shared,
        "total_protein_use_g_gdw": (
            total_protein_use_g_gdw(capacities)
            if condition.total_protein_budget_g_gdw is not None else None
        ),
    }


def solve_ecfba(
    model: Any,
    capacities: tuple[EnzymeCapacity, ...],
    condition: HostCondition,
    objective_reaction: str,
    *,
    model_sha256: str | None = None,
) -> ECFBAResult:
    """Solve one ecFBA scenario on a copy of ``model``."""
    if objective_reaction not in model.reactions:
        raise ValueError(f"objective reaction is absent: {objective_reaction}")
    work = model.copy()
    audit = apply_enzyme_constraints(work, capacities, condition)
    work.objective = objective_reaction
    solution = work.optimize()
    if solution.status != "optimal":
        return ECFBAResult(
            status="blocked",
            objective_reaction=objective_reaction,
            objective_value=None,
            condition=condition,
            capacities=capacities,
            computed_upper_bounds=audit["computed_upper_bounds"],
            applied_upper_bounds=audit["applied_upper_bounds"],
            model_sha256=model_sha256,
            solver_status=str(solution.status),
            blockers=(f"solver_status:{solution.status}",),
        )

    objective_value = float(solution.objective_value)
    if not math.isfinite(objective_value):
        raise ValueError("solver returned a non-finite objective")
    tracked = {objective_reaction, *(capacity.reaction_id for capacity in capacities)}
    fluxes = {reaction_id: float(solution.fluxes[reaction_id]) for reaction_id in sorted(tracked)}
    if any(not math.isfinite(value) for value in fluxes.values()):
        raise ValueError("solver returned a non-finite flux")

    usage: dict[str, dict[str, float]] = {}
    for enzyme_id in sorted({capacity.enzyme_id for capacity in capacities}):
        pool = [capacity for capacity in capacities if capacity.enzyme_id == enzyme_id]
        enzyme_level = pool[0].enzyme_mmol_gdw
        used = sum(
            max(fluxes[capacity.reaction_id], 0.0) / capacity.kcat_s_inv
            for capacity in pool
        ) / SECONDS_PER_HOUR
        usage[enzyme_id] = {
            "used_mmol_gdw": used,
            "available_mmol_gdw": enzyme_level,
            "utilization_fraction": used / enzyme_level,
        }
    protein = (
        total_protein_use_g_gdw(capacities)
        if condition.total_protein_budget_g_gdw is not None else 0.0
    )
    return ECFBAResult(
        status="optimal",
        objective_reaction=objective_reaction,
        objective_value=objective_value,
        condition=condition,
        capacities=capacities,
        fluxes=fluxes,
        computed_upper_bounds=audit["computed_upper_bounds"],
        applied_upper_bounds=audit["applied_upper_bounds"],
        enzyme_usage=usage,
        total_protein_use_g_gdw=protein,
        model_sha256=model_sha256,
        solver_status=str(solution.status),
    )


@contextmanager
def _working_directory(path: Path) -> Iterator[None]:
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def _load_yeast_model(repo_root: Path) -> tuple[Any, dict[str, Any], dict[str, Any]]:
    """Load through fba_context.load_model and independently re-check identity."""
    from biocandidate import fba_context
    from biocandidate.royal_jelly_acid import build_candidate_extension

    config_path = repo_root / MODEL_CONFIG
    model_path = repo_root / "data/Yeast-MetaTwin.yml"
    target_path = repo_root.parent / TARGET_CONFIG
    if not target_path.is_file():
        raise FileNotFoundError(f"target config is missing: {target_path}")
    with _working_directory(repo_root):
        config = fba_context.load_model_config(MODEL_ID, root=repo_root)
        fba_context.verify_model_file(model_path, config)
        model = fba_context.load_model(MODEL_ID, model_path=model_path, verify=True)
    actual_hash = sha256_file(model_path)
    if actual_hash != config["sha256"]:
        raise ValueError("model hash changed after verified load")
    target_config = read_json(target_path)
    build_candidate_extension(model, target_config)
    identity = {
        "model_id": MODEL_ID,
        "model_path": file_identity(model_path, root=repo_root)["path"],
        "model_sha256": actual_hash,
        "model_size_bytes": model_path.stat().st_size,
        "model_config": file_identity(config_path, root=repo_root, role="model_registration"),
        "target_config": file_identity(target_path, root=repo_root.parent,
                                       role="candidate_extension_definition"),
        "verification": "fba_context.verify_model_file plus independent SHA256 comparison",
    }
    return model, identity, target_config


def _add_biomass_floor(model: Any) -> dict[str, Any]:
    """Add the pilot's 10% baseline-growth floor to a prepared model."""
    growth_max = float(model.slim_optimize())
    if not math.isfinite(growth_max) or growth_max <= 0:
        return {"status": "blocked", "blocker": "baseline_growth_not_positive"}
    biomass = model.reactions.get_by_id(BIOMASS_ID)
    model.add_cons_vars(model.problem.Constraint(
        biomass.flux_expression,
        lb=growth_max * 0.1,
        name="ECFBA_10H2DA_BIOMASS_FLOOR",
    ))
    return {
        "status": "optimal",
        "baseline_growth": growth_max,
        "biomass_floor": growth_max * 0.1,
    }


def _maximize_target_with_biomass_floor(model: Any) -> dict[str, Any]:
    """Pilot protocol: 10% baseline-growth floor, then maximise target demand."""
    work = model.copy()
    floor = _add_biomass_floor(work)
    if floor["status"] != "optimal":
        return {"status": "blocked", "target_flux": None, "growth": None,
                "blocker": floor["blocker"]}
    work.objective = TARGET_DEMAND
    solution = work.optimize()
    if solution.status != "optimal":
        return {"status": "blocked", "target_flux": None, "growth": None,
                "blocker": f"solver_status:{solution.status}"}
    return {
        "status": "optimal",
        "target_flux": float(solution.fluxes[TARGET_DEMAND]),
        "growth": float(solution.fluxes[BIOMASS_ID]),
        "baseline_growth": floor["baseline_growth"],
        "biomass_floor": floor["biomass_floor"],
    }


def _route_model(model: Any, route: str, *, pox1_closed: bool) -> Any:
    from biocandidate.royal_jelly_acid import route_context

    work = model.copy()
    route_context(route, pox1_closed=pox1_closed, glucose=1.0, oxygen=1000.0)(work)
    return work


def _pox1_scan(model: Any, route: str) -> dict[str, Any]:
    work = _route_model(model, route, pox1_closed=False)
    rows = []
    for upper_bound in POX1_UPPER_BOUNDS:
        trial = work.copy()
        trial.reactions.get_by_id(POX1_REACTION).upper_bound = upper_bound
        result = _maximize_target_with_biomass_floor(trial)
        rows.append({"pox1_upper_bound": upper_bound, **result})
    return {
        "route": route,
        "reaction_id": POX1_REACTION,
        "scan_unit": "model reaction upper bound (mmol/gDW/h), not enzyme abundance",
        "rows": rows,
    }


def _load_kcat_predictions(repo_root: Path) -> tuple[dict[str, float], dict[str, Any]]:
    path = repo_root / PREDICTIONS
    payload = read_json(path)
    kcats: dict[str, float] = {}
    for row in payload["predictions"]:
        task = row["tasks"]["log10_kcat"]
        mean = task.get("mean")
        if mean is None:
            raise ValueError(f"missing kcat prediction: {row['candidate_id']}")
        value = 10.0 ** float(mean)
        _positive_finite(value, f"kcat for {row['candidate_id']}")
        kcats[row["candidate_id"]] = value
    return kcats, file_identity(path, root=repo_root, role="uncalibrated_kcat_predictions")


def _sequence_molecular_weights(repo_root: Path) -> dict[str, float]:
    weights: dict[str, float] = {}
    for fasta in sorted((repo_root / SEQUENCES).glob("*.fasta")):
        length = sum(len(line.strip()) for line in fasta.read_text(encoding="utf-8").splitlines()
                     if not line.startswith(">"))
        weights[fasta.stem] = length * 110.0
    return weights


def _scenario_capacities(
    repo_root: Path,
    model: Any,
    route: str,
    enzyme_level: float,
    kcats: dict[str, float],
    weights: dict[str, float],
    prediction_source: str,
) -> tuple[EnzymeCapacity, ...]:
    capacities = []
    for reaction_id, candidate_id, enzyme_id in zip(
        ROUTE_REACTIONS[route], ROUTE_CANDIDATES[route], ROUTE_ENZYMES[route]
    ):
        uniprot = candidate_id.split("_")[1]
        capacities.append(EnzymeCapacity(
            reaction_id=reaction_id,
            enzyme_id=enzyme_id,
            kcat_s_inv=kcats[candidate_id],
            enzyme_mmol_gdw=enzyme_level,
            native_upper_bound=float(model.reactions.get_by_id(reaction_id).upper_bound),
            saturation=1.0,
            molecular_weight_g_mol=weights.get(uniprot),
            measurement_condition=None,
            transfer_policy="assumed_transfer",
            kcat_kind="predicted",
            source=f"{prediction_source}#predictions:{candidate_id}",
        ))
    return tuple(capacities)


def _blocked_payloads(reason: str, detail: str) -> dict[str, Any]:
    blocker = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": "blocked",
        "blocker": reason,
        "detail": detail,
        "ready_for_quantitative_in_vivo": False,
        "resolution": (
            "Install/configure COBRA, restore the hash-pinned model and target config, "
            "then supply condition-matched measured kcat, enzyme abundance and in-vivo flux."
        ),
        "claim_boundary": CLAIM_BOUNDARY,
    }
    readiness = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": "blocked",
        "ready_for_quantitative_in_vivo": False,
        "checks": {"execution_environment": False},
        "blockers": [reason],
        "claim_boundary": CLAIM_BOUNDARY,
    }
    scenarios = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": "blocked",
        "scenarios": {},
        "blockers": [reason],
        "claim_boundary": CLAIM_BOUNDARY,
    }
    return {"blocker": blocker, "readiness": readiness, "scenarios": scenarios}


def _write_host_outputs(output_root: Path, payloads: dict[str, Any]) -> None:
    out_dir = Path(output_root) / "host"
    for name in ("readiness", "scenarios", "blocker"):
        write_json(out_dir / f"{name}.json", payloads[name])


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Reproduce the anchor, run route/POX1/enzyme scenarios and write host outputs."""
    output_root = Path(output_root)
    repo_root = Path(repo_root).resolve()
    try:
        model, model_identity, _ = _load_yeast_model(repo_root)
        kcats, prediction_identity = _load_kcat_predictions(repo_root)
        weights = _sequence_molecular_weights(repo_root)
    except (ImportError, FileNotFoundError, ValueError) as error:
        reason = ("missing_cobra" if isinstance(error, ImportError)
                  else type(error).__name__)
        payloads = _blocked_payloads(reason, str(error))
        _write_host_outputs(output_root, payloads)
        return {
            "status": "blocked",
            "output_dir": str((output_root / "host").resolve()),
            "blocker": reason,
            "detail": str(error),
            "outputs": [str((output_root / "host" / f"{name}.json").resolve())
                        for name in ("readiness", "scenarios", "blocker")],
        }

    condition = HostCondition(
        condition_id="yeast_metatwin_default_assumed",
        host_id="saccharomyces_cerevisiae",
        ph=None,
        temperature_c=None,
        medium_id="glucose_1_mmol_gdw_h_oxygen_1000_mmol_gdw_h",
        oxygen_state="aerobic",
    )

    route_results: dict[str, Any] = {}
    ecfba_scenarios: dict[str, Any] = {}
    ecfba_floor_status: dict[str, Any] = {}
    for route in ("A", "B"):
        open_result = _maximize_target_with_biomass_floor(
            _route_model(model, route, pox1_closed=False)
        )
        closed_result = _maximize_target_with_biomass_floor(
            _route_model(model, route, pox1_closed=True)
        )
        route_results[route] = {"pox1_open": open_result, "pox1_closed": closed_result}
        prepared = _route_model(model, route, pox1_closed=False)
        biomass_floor = _add_biomass_floor(prepared)
        ecfba_floor_status[route] = biomass_floor
        ecfba_scenarios[route] = {}
        for level_name, enzyme_level in ENZYME_LEVELS_MMOL_GDW.items():
            capacities = _scenario_capacities(
                repo_root, model, route, enzyme_level, kcats, weights,
                prediction_identity["path"],
            )
            result = solve_ecfba(
                prepared, capacities, condition, TARGET_DEMAND,
                model_sha256=model_identity["model_sha256"],
            )
            ecfba_scenarios[route][level_name] = {
                "enzyme_level_mmol_gdw": enzyme_level,
                "result": result.to_dict(),
            }

    pox1_scans = {route: _pox1_scan(model, route) for route in ("A", "B")}
    anchor = route_results["A"]["pox1_open"].get("target_flux")
    anchor_matches = anchor is not None and abs(anchor - DOCUMENTED_ANCHOR) <= ANCHOR_TOLERANCE
    execution_ok = all(
        route_results[route]["pox1_open"].get("status") == "optimal"
        and route_results[route]["pox1_closed"].get("status") == "optimal"
        and ecfba_floor_status[route].get("status") == "optimal"
        and all(ecfba_scenarios[route][level]["result"]["status"] == "optimal"
                for level in ENZYME_LEVELS_MMOL_GDW)
        for route in ("A", "B")
    )
    blockers = [
        "missing_condition_matched_measured_kcat",
        "missing_measured_enzyme_abundance",
        "missing_in_vivo_route_and_consumption_flux",
        "missing_measured_total_protein_budget",
    ]
    if not anchor_matches:
        blockers.insert(0, "anchor_not_reproduced")

    readiness = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": "ready_for_model_scenarios_only" if execution_ok and anchor_matches else "blocked",
        "ready_for_quantitative_in_vivo": False,
        "checks": {
            "cobra_available": True,
            "model_hash_verified": True,
            "anchor_reproduced": anchor_matches,
            "route_A_B_solved": execution_ok,
            "pox1_scan_completed": True,
            "condition_matched_measured_kcat": False,
            "measured_enzyme_abundance": False,
            "measured_in_vivo_flux": False,
            "measured_total_protein_budget": False,
        },
        "model_identity": model_identity,
        "blockers": blockers,
        "claim_boundary": CLAIM_BOUNDARY,
    }
    scenarios = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": readiness["status"],
        "model_identity": model_identity,
        "host_condition": asdict(condition),
        "condition_transfer": {
            "policy": "assumed_transfer",
            "reason": (
                "Prediction inputs do not carry matched host pH/temperature/medium evidence; "
                "the transfer is explicit and prevents quantitative in-vivo readiness."
            ),
        },
        "kcat_predictions": prediction_identity,
        "enzyme_levels_mmol_gdw": ENZYME_LEVELS_MMOL_GDW,
        "anchor": {
            "documented": DOCUMENTED_ANCHOR,
            "measured": anchor,
            "tolerance": ANCHOR_TOLERANCE,
            "matches": anchor_matches,
            "protocol": "10% baseline-growth floor; maximise DM_CAND_10H2DA_P",
        },
        "routes": route_results,
        "ecfba": ecfba_scenarios,
        "ecfba_biomass_floor": ecfba_floor_status,
        "pox1_scans": pox1_scans,
        "claim_boundary": CLAIM_BOUNDARY,
        "limitations": [
            "The route A/B unconstrained LP optima need not differ; enzyme capacities are required to separate them.",
            "POX1 scan values are reaction upper bounds, not measured enzyme levels.",
            "Predicted kcat values are uncalibrated and enzyme levels are assumed.",
            "No FBA flux in this file is an experimental flux measurement.",
        ],
    }
    blocker = {
        "schema_version": "1.0",
        "generated_at": utc_now(),
        "status": "blocked_for_quantitative_in_vivo",
        "ready_for_quantitative_in_vivo": False,
        "blockers": blockers,
        "model_scenarios_available": readiness["status"] == "ready_for_model_scenarios_only",
        "required_evidence": [
            "Condition-matched direct kcat with actual assayed chains",
            "Host enzyme abundance and total protein budget",
            "In-vivo route, POX1 and terminal-oxidation flux partition",
        ],
        "claim_boundary": CLAIM_BOUNDARY,
    }
    _write_host_outputs(output_root, {
        "readiness": readiness, "scenarios": scenarios, "blocker": blocker,
    })
    return {
        "status": readiness["status"],
        "output_dir": str((output_root / "host").resolve()),
        "anchor": scenarios["anchor"],
        "model_sha256": model_identity["model_sha256"],
        "blockers": blockers,
        "outputs": [str((output_root / "host" / f"{name}.json").resolve())
                    for name in ("readiness", "scenarios", "blocker")],
        "claim_boundary": CLAIM_BOUNDARY,
    }


__all__ = [
    "ECFBAResult", "EnzymeCapacity", "HostCondition", "apply_enzyme_constraints",
    "run", "solve_ecfba", "total_protein_use_g_gdw",
]
