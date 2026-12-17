"""Tests for the laboratory intake kinetics helpers.

These pin the numbers a wet-lab user will act on: the chosen initial-rate
window stops where the curve bends, the Michaelis-Menten fit recovers known
parameters, and Vmax / active-enzyme converts to kcat in s^-1.

中文：实验室录入动力学工具测试：初速窗在曲线弯曲处停止、Michaelis-Menten
拟合回收已知参数、Vmax 与活性酶浓度正确换算为 s^-1 的 kcat。
"""

from __future__ import annotations

import math
import random

import pytest

from biocandidate.lab import kinetics


# --- units -------------------------------------------------------------------


@pytest.mark.parametrize(
    "text,amount,per_time",
    [
        ("uM/min", 1e-6, 60.0),
        ("µM/min", 1e-6, 60.0),
        ("nM/s", 1e-9, 1.0),
        ("mM/h", 1e-3, 3600.0),
        ("s^-1", 1.0, 1.0),
        ("min^-1", 1.0, 60.0),
        ("1/s", 1.0, 1.0),
        ("nM", 1e-9, None),
        ("mM", 1e-3, None),
    ],
)
def test_parse_unit_accepts_common_forms(text, amount, per_time):
    unit = kinetics.parse_unit(text)
    assert unit.amount == pytest.approx(amount)
    assert unit.per_time == pytest.approx(per_time) if per_time else unit.per_time is None


@pytest.mark.parametrize("text", ["", "katal", "uM/fortnight", "M^-1 s^-1"])
def test_parse_unit_rejects_unknown_units(text):
    with pytest.raises(ValueError):
        kinetics.parse_unit(text)


def test_kcat_from_vmax_converts_units_to_per_second():
    # 10 uM/min over 100 nM active enzyme -> 1.667 s^-1
    assert kinetics.kcat_from_vmax(10.0, "uM/min", 100.0, "nM") == pytest.approx(1.6667, rel=1e-3)
    # the same physical quantities written in other units give the same answer
    assert kinetics.kcat_from_vmax(0.6, "uM/s", 0.1, "uM") == pytest.approx(6.0)
    with pytest.raises(ValueError):
        kinetics.kcat_from_vmax(10.0, "uM/min", 0.0, "nM")


# --- initial-rate window -----------------------------------------------------


def test_window_stops_where_the_curve_bends():
    times = list(range(0, 20, 2))
    product = [t * 1.0 if t <= 10 else 10.0 + (t - 10) * 0.3 for t in times]
    window = kinetics.initial_rate_window(times, product, substrate_conc=1000.0)
    assert window.valid
    assert (window.start, window.end) == (0, 5)
    assert window.slope == pytest.approx(1.0)
    assert window.consumption == pytest.approx(0.01)


def test_window_respects_the_ten_percent_consumption_rule():
    times = list(range(0, 20, 2))
    product = [t * 1.0 for t in times]
    window = kinetics.initial_rate_window(times, product, substrate_conc=80.0)
    assert window.valid
    # 8 of 80 uM is exactly 10 %; one more point would exceed it
    assert window.end == 4
    assert window.consumption == pytest.approx(0.10)


def test_window_skips_a_leading_lag():
    times = [0, 1, 2, 3, 4, 5]
    product = [0.0, 0.01, 0.5, 1.0, 1.5, 2.0]
    window = kinetics.initial_rate_window(times, product)
    assert window.valid
    # the first interval is flat, so the window opens at the second point and then
    # runs to the end: product = 0.5 * (t - 1)
    assert window.start == 1
    assert window.end == 5
    assert window.slope == pytest.approx(0.5, abs=5e-3)


def test_window_reports_why_a_curve_is_unusable():
    flat = kinetics.initial_rate_window([0, 1, 2, 3, 4], [0.0] * 5)
    assert not flat.valid and flat.reason == "slope_not_positive"
    noisy = kinetics.initial_rate_window([0, 1, 2, 3, 4], [0.0, 0.02, -0.01, 0.03, 0.0])
    assert not noisy.valid and noisy.reason == "slope_not_significant"
    short = kinetics.initial_rate_window([0, 1, 2], [0.0, 1.0, 2.0])
    assert not short.valid and short.reason == "too_short"


def test_window_rejects_malformed_input():
    with pytest.raises(ValueError, match="strictly increasing"):
        kinetics.initial_rate_window([0, 2, 1], [0.0, 1.0, 2.0])
    with pytest.raises(ValueError, match="finite"):
        kinetics.initial_rate_window([0, 1, 2, 3], [0.0, 1.0, math.nan, 3.0])


# --- Michaelis-Menten --------------------------------------------------------


def test_fit_recovers_known_parameters_without_noise():
    substrate = [5, 10, 20, 40, 80, 160, 320]
    rates = [100.0 * s / (40.0 + s) for s in substrate]
    fit = kinetics.fit_rates(substrate, rates)
    assert fit.model == "michaelis_menten"
    assert fit.km == pytest.approx(40.0, rel=1e-3)
    assert fit.vmax == pytest.approx(100.0, rel=1e-3)
    assert fit.s_max_over_km == pytest.approx(8.0)
    assert fit.r2 == pytest.approx(1.0, abs=1e-9)
    assert fit.km_se is not None and fit.km_se < 1.0
    assert len(fit.points) == 7 and len(fit.curve) == 60


def test_fit_averages_duplicate_concentrations_and_survives_noise():
    generator = random.Random(7)
    substrate = [5, 5, 10, 20, 40, 80, 160, 320]
    rates = [100.0 * s / (40.0 + s) * (1.0 + generator.uniform(-0.01, 0.01))
             for s in substrate]
    fit = kinetics.fit_rates(substrate, rates)
    assert fit.km == pytest.approx(40.0, rel=0.05)
    assert fit.vmax == pytest.approx(100.0, rel=0.05)
    assert fit.n_points == 7
    assert fit.km_se is not None and fit.km_se > 0


@pytest.mark.parametrize("substrate,rates,reason", [
    ([1, 2], [1, 2], "three"),
    ([1, 2, 0], [1, 2, 1], "positive"),
    ([1, 2, 3], [1, 2, 0], "positive"),
    ([1, 2, 3], [1, 2, math.nan], "finite"),
])
def test_fit_rejects_unusable_tables(substrate, rates, reason):
    with pytest.raises(ValueError, match=reason):
        kinetics.fit_rates(substrate, rates)


def test_fit_detects_substrate_inhibition_only_when_the_data_demand_it():
    substrate = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
    plain = [100.0 * s / (20.0 + s) for s in substrate]
    inhibited = [100.0 * s / (20.0 + s * (1.0 + s / 100.0)) for s in substrate]
    assert kinetics.fit_rates(substrate, plain).model == "michaelis_menten"
    fit = kinetics.fit_rates(substrate, inhibited)
    assert fit.model == "substrate_inhibition"
    assert fit.km == pytest.approx(20.0, rel=0.15)
    assert fit.ki == pytest.approx(100.0, rel=0.20)
    with pytest.raises(ValueError, match="unknown fit model"):
        kinetics.fit_rates(substrate, plain, model="hill")


# --- plate processing --------------------------------------------------------

TIMES = list(range(0, 10))


def _curve(rate_per_s: float, blank_rate: float = 0.02):
    return [(rate_per_s + blank_rate) * t for t in TIMES]


def _plate_map():
    return [
        {"well": "A1", "measurement_id": "m1", "substrate_conc": 10, "role": "反应"},
        {"well": "B1", "measurement_id": "m1", "substrate_conc": 10, "role": "reaction"},
        {"well": "C1", "measurement_id": "m1", "substrate_conc": 50, "role": "reaction"},
        {"well": "D1", "measurement_id": "m2", "substrate_conc": 10, "role": "reaction"},
        {"well": "E1", "role": "空白"},
        {"well": "F1", "role": "zero_control"},
    ]


def test_process_plate_extracts_blank_corrected_rates():
    fast = 100.0 * 50.0 / (40.0 + 50.0) / 60.0
    slow = 100.0 * 10.0 / (40.0 + 10.0) / 60.0
    series = {
        "A1": _curve(slow, 0.05), "B1": _curve(slow, 0.05), "C1": _curve(fast, 0.05),
        "D1": _curve(slow, 0.05), "E1": _curve(0.0, 0.05), "F1": _curve(0.0, 0.05),
    }
    result = kinetics.process_plate(TIMES, series, _plate_map(), time_unit="s")
    assert result["conversion"]["kind"] == "identity"
    assert result["blank"]["wells"] == ["E1"]
    by_well = {row["well"]: row for row in result["rates"]}
    assert set(by_well) == {"A1", "B1", "C1", "D1"}
    # the blank's own 0.05 uM/s drift is removed before the slope is taken
    assert by_well["A1"]["rate_uM_min"] == pytest.approx(slow * 60.0, rel=1e-6)
    assert by_well["C1"]["rate_uM_min"] == pytest.approx(fast * 60.0, rel=1e-6)
    # 8.3 of 50 uM is more than 10 %, so the fast well stops at the fifth second
    assert by_well["C1"]["window"]["end"] == 5
    summary = {(row["measurement_id"], row["substrate_conc"]): row for row in result["summary"]}
    assert summary[("m1", 10)]["n"] == 2 and summary[("m1", 10)]["cv_percent"] == pytest.approx(0.0)
    assert summary[("m2", 10)]["n"] == 1
    assert result["warnings"] == []


def test_process_plate_converts_absorbance_with_beer_lambert():
    series = {"A1": [0.01 * t for t in range(0, 6)], "E1": [0.0] * 6}
    plate_map = [{"well": "A1", "measurement_id": "m1", "substrate_conc": 100},
                 {"well": "E1", "role": "blank"}]
    result = kinetics.process_plate(
        [0, 1, 2, 3, 4, 5], series, plate_map, time_unit="min",
        conversion={"kind": "extinction", "epsilon_M_cm": 6220.0, "path_cm": 1.0})
    # 0.01 A/min at 340 nm is 1.608 uM NADH per minute
    assert result["rates"][0]["rate_uM_min"] == pytest.approx(1.6077, rel=1e-3)


def test_process_plate_uses_standard_wells_as_the_calibration():
    series = {
        "S1": [1050.0] * 5, "S2": [2050.0] * 5, "S3": [5050.0] * 5,
        "A1": [50.0 + 2500.0 * t for t in range(5)], "E1": [50.0] * 5,
    }
    plate_map = [
        {"well": "S1", "role": "standard", "substrate_conc": 1},
        {"well": "S2", "role": "standard", "substrate_conc": 2},
        {"well": "S3", "role": "standard", "substrate_conc": 5},
        {"well": "A1", "measurement_id": "m1", "substrate_conc": 1000},
        {"well": "E1", "role": "blank"},
    ]
    result = kinetics.process_plate(
        list(range(5)), series, plate_map, time_unit="min",
        conversion={"kind": "standard_curve"})
    assert result["conversion"]["slope"] == pytest.approx(1000.0)
    assert result["rates"][0]["rate_uM_min"] == pytest.approx(2.5)


def test_process_plate_flags_problems_instead_of_guessing():
    series = {"A1": _curve(0.3), "Z9": _curve(0.3)}
    plate_map = [{"well": "A1", "measurement_id": "m1", "substrate_conc": 10}]
    with pytest.raises(ValueError, match="missing from the plate map"):
        kinetics.process_plate(TIMES, series, plate_map)
    with pytest.raises(ValueError, match="missing from the time series"):
        kinetics.process_plate(TIMES, {"A1": _curve(0.3)}, _plate_map())
    with pytest.raises(ValueError, match="one value per time point"):
        kinetics.process_plate(TIMES, {"A1": _curve(0.3), "B1": _curve(0.3)[:-1]},
                               _plate_map()[:2])
    with pytest.raises(ValueError, match="unknown well role"):
        kinetics.process_plate(TIMES, {"A1": _curve(0.3)},
                               [{"well": "A1", "role": "mystery"}])
    result = kinetics.process_plate(TIMES, {"A1": _curve(0.3), "B1": [0.0] * 10},
                                    [{"well": "A1", "measurement_id": "m1",
                                      "substrate_conc": 10},
                                     {"well": "B1", "measurement_id": "m1",
                                      "substrate_conc": 20}])
    assert any("no blank well" in text for text in result["warnings"])
    assert any("no valid initial-rate window" in text for text in result["warnings"])
    assert [row["well"] for row in result["rates"]] == ["A1"]


def test_fit_from_summary_derives_kcat_from_the_active_enzyme_concentration():
    substrate = [5, 10, 20, 40, 80, 160, 320, 640]
    rows = [{"measurement_id": "m1", "substrate_conc": s,
             "rate_uM_min": 10.0 * s / (40.0 + s), "sd": None, "cv_percent": None, "n": 2}
            for s in substrate]
    result = kinetics.fit_from_summary(rows, measurement_id="m1", enzyme_conc=50.0,
                                       enzyme_unit="nM")
    assert result["fit"]["km"] == pytest.approx(40.0, rel=1e-3)
    assert result["kcat"] == pytest.approx(10.0 / 60.0 / 0.05, rel=1e-3)
    short = kinetics.fit_from_summary(rows[:2], measurement_id="m1", enzyme_conc=50.0,
                                      enzyme_unit="nM")
    assert short["fit"] is None and "three" in short["error"]


def test_summarize_batches_reports_log_mean_and_cv():
    # 0.8 x 1.0 x 1.25 = 1, so the geometric mean is exactly 1.0
    stats = kinetics.summarize_batches([0.8, 1.0, 1.25])
    assert stats["n"] == 3
    assert stats["mean_log10"] == pytest.approx(0.0, abs=1e-12)
    assert 17.0 < stats["cv_percent"] < 24.0
    assert kinetics.summarize_batches([])["mean_log10"] is None
