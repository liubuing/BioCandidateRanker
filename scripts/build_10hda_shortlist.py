"""Build the L1 10-HDA candidate triage table from frozen prediction/FBA artifacts.

This is a decision aid, not a validated ranker. It combines the frozen kcat
predictions with FBA enzyme-burden estimates, pathway role, literature evidence,
and assay tractability. Model uncertainty is shown on every row; no row is
promoted to "validated".

中文：从冻结的 kcat 预测与 FBA 酶量数据生成 10-HDA 候选分诊表。它是决策辅助，
不是经验证的排序器；每行显示模型不确定性，不把任何一行标成“已验证”。
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PRED_DIR = ROOT / "artifacts" / "10h2da-yeast-prediction"
FBA = ROOT / "artifacts" / "fusion-yeast-pilot" / "pilot_results.json"
OUT_JSON = ROOT / "configs" / "10hda_candidate_shortlist.json"
OUT_CSV = ROOT / "artifacts" / "10hda-small-model" / "l1_shortlist.csv"

TARGET = "10-HDA (10-hydroxydec-2-enoic acid)"

# Manual, auditable metadata. Scores are 0-1; higher tractability/literature is
# better, higher cofactor_burden is worse. `manual_tier` overrides the computed
# tier when assay feasibility or literature evidence dominates.
META = {
    "CYP52M1_B8QHP1_dec2enoylCoA_routeB": dict(
        gene="CYP52M1", uniprot="B8QHP1", role="production", action="overexpress",
        substrate="(E)-dec-2-enoyl-CoA", tractability=0.25, literature=0.8,
        cofactor_burden=0.9, manual_tier="A",
        note="route B; FBA needs ~1.21 mg/gDW, about half of route A; membrane P450, needs CPR/NADPH"),
    "CYP52M1_B8QHP1_dec2enoicAcid_routeA": dict(
        gene="CYP52M1", uniprot="B8QHP1", role="production", action="overexpress",
        substrate="(E)-dec-2-enoic acid", tractability=0.2, literature=0.8,
        cofactor_burden=0.9, manual_tier="B",
        note="route A; FBA needs ~2.24 mg/gDW; same enzyme as route B, harder assay"),
    "TES1_P41903_10HOdec2enoylCoA": dict(
        gene="TES1/PTE1", uniprot="P41903", role="production", action="overexpress",
        substrate="(E)-10-hydroxydec-2-enoyl-CoA", tractability=0.45, literature=0.8,
        cofactor_burden=0.1, manual_tier="A",
        note="route B product release; lowest FBA burden (~0.38 mg/gDW); acyl-CoA substrate costly"),
    "TES1_P41903_dec2enoylCoA": dict(
        gene="TES1/PTE1", uniprot="P41903", role="production", action="overexpress",
        substrate="(E)-dec-2-enoyl-CoA", tractability=0.45, literature=0.8,
        cofactor_burden=0.1, manual_tier="A",
        note="shared thioesterase step; ~0.45 mg/gDW"),
    "CYP505_Q9Y8G7_dec2enoicAcid_control": dict(
        gene="CYP505", uniprot="Q9Y8G7", role="control", action="assay control",
        substrate="(E)-dec-2-enoic acid", tractability=0.3, literature=0.3,
        cofactor_burden=0.9, manual_tier="C",
        note="regioselectivity control; not a production candidate"),
    "POX1_P13711_decanoylCoA": dict(
        gene="POX1", uniprot="P13711", role="consumption", action="delete or knock down",
        substrate="decanoyl-CoA", tractability=0.7, literature=0.9,
        cofactor_burden=0.2, manual_tier="A",
        note="beta-oxidation entry; deletion is the standard lever, but FOX2/POT1 can bypass it"),
    "FOX2_Q02207_10HOdec2enoylCoA": dict(
        gene="FOX2", uniprot="Q02207", role="consumption", action="delete or knock down",
        substrate="(E)-10-hydroxydec-2-enoyl-CoA", tractability=0.7, literature=0.9,
        cofactor_burden=0.2, manual_tier="A",
        note="highest predicted consumption-side kcat; bypasses POX1"),
    "POT1_P27796_3oxodecanoylCoA": dict(
        gene="POT1", uniprot="P27796", role="consumption", action="delete or knock down",
        substrate="3-oxodecanoyl-CoA", tractability=0.7, literature=0.8,
        cofactor_burden=0.2, manual_tier="A",
        note="thiolase; chain shortening"),
    "SFA1_P32771_10HDA": dict(
        gene="SFA1", uniprot="P32771", role="consumption", action="knock down or delete",
        substrate="10-HDA", tractability=0.85, literature=0.9,
        cofactor_burden=0.2, manual_tier="A",
        note="terminal oxidation of 10-HDA; easiest assay (NADH/NAD+); deletion protects product"),
    "ADH1_P00330_10HDA": dict(
        gene="ADH1", uniprot="P00330", role="consumption", action="knock down or delete",
        substrate="10-HDA", tractability=0.85, literature=0.6,
        cofactor_burden=0.2, manual_tier="B",
        note="broad alcohol dehydrogenase; lower evidence than SFA1"),
    "ADH2_P00331_10HDA": dict(
        gene="ADH2", uniprot="P00331", role="consumption", action="knock down or delete",
        substrate="10-HDA", tractability=0.85, literature=0.6,
        cofactor_burden=0.2, manual_tier="B",
        note="broad alcohol dehydrogenase; lower evidence than SFA1"),
    "HFD1_Q04458_10oxo": dict(
        gene="HFD1", uniprot="Q04458", role="consumption", action="knock down or delete",
        substrate="10-oxodecanoate", tractability=0.7, literature=0.8,
        cofactor_burden=0.3, manual_tier="A",
        note="literature-first but model-last; this is the explicit evidence-override case"),
    "ALD2_P47771_10oxo": dict(
        gene="ALD2", uniprot="P47771", role="consumption", action="knock down or delete",
        substrate="10-oxodecanoate", tractability=0.75, literature=0.5,
        cofactor_burden=0.3, manual_tier="B",
        note="model-preferred aldehyde dehydrogenase; weaker exact-substrate evidence"),
    "ALD3_P54114_10oxo": dict(
        gene="ALD3", uniprot="P54114", role="consumption", action="knock down or delete",
        substrate="10-oxodecanoate", tractability=0.75, literature=0.4,
        cofactor_burden=0.3, manual_tier="C",
        note="paralog; redundant with ALD2"),
    "ALD6_P54115_10oxo": dict(
        gene="ALD6", uniprot="P54115", role="consumption", action="knock down or delete",
        substrate="10-oxodecanoate", tractability=0.75, literature=0.4,
        cofactor_burden=0.3, manual_tier="C",
        note="acetaldehyde-preferring; lower long-chain evidence"),
    "FAA2_P39518_10H2DA": dict(
        gene="FAA2", uniprot="P39518", role="consumption", action="knock down (context-dependent)",
        substrate="10-HDA", tractability=0.6, literature=0.7,
        cofactor_burden=0.2, manual_tier="B",
        note="dual role: activates decanoate for production and 10-HDA for consumption"),
    "FAA2_P39518_decanoicAcid": dict(
        gene="FAA2", uniprot="P39518", role="production", action="overexpress (context-dependent)",
        substrate="decanoic acid", tractability=0.6, literature=0.7,
        cofactor_burden=0.2, manual_tier="B",
        note="precursor activation; same enzyme as the consumption-side FAA2 row"),
}

UNSCORED = [
    dict(candidate_id="CYP153A_C7A8S0", gene="CYP153A", uniprot="C7A8S0",
         role="production alternative", action="evaluate before cloning",
         substrate="dodecanoic acid", predicted_log10_kcat=None, sd=None,
         tractability=0.4, literature=0.7, cofactor_burden=0.9, manual_tier="B",
         note="SynBioFooDB C10 lead; not in the frozen prediction set"),
    dict(candidate_id="AlkJ_Q9WWW2", gene="AlkJ", uniprot="Q9WWW2",
         role="production alternative", action="evaluate before cloning",
         substrate="12-hydroxydodecanoic acid", predicted_log10_kcat=None, sd=None,
         tractability=0.5, literature=0.6, cofactor_burden=0.4, manual_tier="B",
         note="alcohol oxidase alternative; not in the frozen prediction set"),
    dict(candidate_id="fadM_P77712", gene="fadM", uniprot="P77712",
         role="export/efflux", action="overexpress",
         substrate="decanoic acid", predicted_log10_kcat=None, sd=None,
         tractability=0.6, literature=0.6, cofactor_burden=0.1, manual_tier="C",
         note="thioesterase/export lead; not a kcat-ranked enzyme"),
]


def load_predictions() -> dict[str, dict]:
    out = {}
    for name in ("task1_10h2da_pathway-predictions.json",
                 "task2_10hda_terminal_oxidation-predictions.json"):
        payload = json.loads((PRED_DIR / name).read_text(encoding="utf-8"))
        for row in payload["predictions"]:
            task = row["tasks"]["log10_kcat"]
            out[row["candidate_id"]] = {
                "mean": task.get("mean"),
                "sd": task.get("standard_deviation"),
            }
    return out


FBA_REACTION = {
    "CYP52M1_B8QHP1_dec2enoicAcid_routeA": "CAND_T2DEC_OMEGA_HYDROXYLASE_P",
    "CYP52M1_B8QHP1_dec2enoylCoA_routeB": "CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P",
    "TES1_P41903_dec2enoylCoA": "CAND_T2DEC_THIOESTERASE_P",
    "TES1_P41903_10HOdec2enoylCoA": "CAND_10H2DA_COA_THIOESTERASE_P",
    "POX1_P13711_decanoylCoA": "r_0120",
}


def load_fba() -> dict[str, float]:
    payload = json.loads(FBA.read_text(encoding="utf-8"))
    return {
        key: entry["min_enzyme_mg_gdw"]
        for key, entry in payload.get("enzyme_cost_to_sustain_anchor", {}).items()
    }


def _norm(value, values):
    lo, hi = min(values), max(values)
    if hi == lo:
        return 0.5
    return (value - lo) / (hi - lo)


def build() -> dict:
    preds = load_predictions()
    fba = load_fba()

    rows = []
    for cid, meta in META.items():
        pred = preds.get(cid, {"mean": None, "sd": None})
        rows.append({**meta, "candidate_id": cid,
                     "predicted_log10_kcat": pred["mean"], "sd": pred["sd"],
                     "linear_kcat": round(10 ** pred["mean"], 3) if pred["mean"] is not None else None,
                     "fba_min_enzyme_mg_gdw": fba.get(FBA_REACTION.get(cid, ""))})
    for meta in UNSCORED:
        rows.append({**meta, "fba_min_enzyme_mg_gdw": None,
                     "predicted_log10_kcat": None, "sd": None, "linear_kcat": None})

    prod = [r for r in rows if r["role"] == "production" and r["predicted_log10_kcat"] is not None]
    prod_kcat = [r["predicted_log10_kcat"] for r in prod]
    prod_burden = [r["fba_min_enzyme_mg_gdw"] for r in prod if r["fba_min_enzyme_mg_gdw"]]
    cons = [r for r in rows if r["role"] == "consumption" and r["predicted_log10_kcat"] is not None]
    cons_kcat = [r["predicted_log10_kcat"] for r in cons]

    for row in rows:
        kcat = row["predicted_log10_kcat"]
        if row["role"] == "production" and kcat is not None:
            k_norm = _norm(kcat, prod_kcat)
            if row["fba_min_enzyme_mg_gdw"]:
                burden_norm = 1 - _norm(row["fba_min_enzyme_mg_gdw"], prod_burden)
            else:
                burden_norm = 0.5
            row["production_score"] = round(
                0.4 * k_norm + 0.3 * burden_norm + 0.2 * row["literature"]
                + 0.1 * row["tractability"], 3)
            row["consumption_risk_score"] = None
        elif row["role"] == "consumption" and kcat is not None:
            row["production_score"] = None
            row["consumption_risk_score"] = round(
                0.5 * _norm(kcat, cons_kcat) + 0.3 * row["literature"]
                + 0.2 * row["tractability"], 3)
        else:
            row["production_score"] = None
            row["consumption_risk_score"] = None
        row["model_confidence"] = (
            "low (sd ~1.2-1.35 log10; ranking differences not separable)" if kcat is not None
            else "not scored")
        row["tier"] = row.pop("manual_tier")

    tier_order = {"A": 0, "B": 1, "C": 2}
    rows.sort(key=lambda r: (tier_order[r["tier"]], r["role"], -(r["production_score"] or 0),
                             -(r["consumption_risk_score"] or 0)))
    return {
        "schema_version": 1,
        "generated_on": "2026-11-12",
        "target_product": TARGET,
        "source_artifacts": [
            "artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json",
            "artifacts/10h2da-yeast-prediction/task2_10hda_terminal_oxidation-predictions.json",
            "artifacts/fusion-yeast-pilot/pilot_results.json",
        ],
        "weights": {
            "production_score": "0.4 kcat percentile + 0.3 inverse FBA enzyme burden + 0.2 literature + 0.1 tractability",
            "consumption_risk_score": "0.5 kcat percentile + 0.3 literature + 0.2 tractability",
            "not_a_validated_ranker": True,
        },
        "role_rule": "If the target is 10-HDA, SFA1/ADH/ALDH are consumption (knock down). If the target is 10-oxo/sebacate, their action flips to overexpress.",
        "candidates": rows,
    }


def main() -> None:
    payload = build()
    OUT_JSON.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    fields = ["tier", "role", "action", "gene", "uniprot", "substrate",
              "predicted_log10_kcat", "sd", "linear_kcat", "fba_min_enzyme_mg_gdw",
              "production_score", "consumption_risk_score", "model_confidence", "note"]
    with open(OUT_CSV, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(payload["candidates"])
    print(f"wrote {OUT_JSON.relative_to(ROOT)} and {OUT_CSV.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
