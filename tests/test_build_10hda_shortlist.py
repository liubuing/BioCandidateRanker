"""Regression tests for the L1 10-HDA triage table.

The table is a decision aid, so the tests pin the things a reader relies on:
roles are explicit, every row has a tier, the HFD1 literature override stays
visible, and the FBA mapping for TES1/CYP52M1 does not silently fall back to a
default.

中文：L1 分诊表的回归测试：角色显式、每行有档位、HFD1 文献覆盖保留、
TES1/CYP52M1 的 FBA 映射不会静默退回默认值。
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "build_10hda_shortlist_under_test", ROOT / "scripts" / "build_10hda_shortlist.py")
shortlist = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(shortlist)


def test_shortlist_roles_tiers_and_counts():
    payload = shortlist.build()
    rows = payload["candidates"]
    assert len(rows) == 20
    assert {row["tier"] for row in rows} == {"A", "B", "C"}
    assert {row["role"] for row in rows} <= {
        "production", "consumption", "control", "production alternative", "export/efflux"}
    assert sum(row["tier"] == "A" for row in rows) == 8
    assert sum(row["tier"] == "B" for row in rows) == 8
    assert sum(row["tier"] == "C" for row in rows) == 4


def test_scores_stay_in_range_and_fba_mapping_is_explicit():
    rows = {row["candidate_id"]: row for row in shortlist.build()["candidates"]}
    for row in rows.values():
        for key in ("production_score", "consumption_risk_score"):
            if row[key] is not None:
                assert 0.0 <= row[key] <= 1.0
    assert rows["TES1_P41903_10HOdec2enoylCoA"]["fba_min_enzyme_mg_gdw"] == 0.381
    assert rows["CYP52M1_B8QHP1_dec2enoylCoA_routeB"]["fba_min_enzyme_mg_gdw"] == 1.212
    assert rows["CYP52M1_B8QHP1_dec2enoicAcid_routeA"]["fba_min_enzyme_mg_gdw"] == 2.242


def test_hfd1_literature_override_is_visible():
    rows = {row["candidate_id"]: row for row in shortlist.build()["candidates"]}
    hfd1 = rows["HFD1_Q04458_10oxo"]
    assert hfd1["tier"] == "A"
    assert hfd1["role"] == "consumption"
    assert "literature-first" in hfd1["note"]
