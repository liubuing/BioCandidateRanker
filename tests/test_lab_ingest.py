"""Tests for parsing laboratory uploads into normalized measurement bundles.

The page promises experimenters that an xlsx, a csv, pasted JSON, and the
manual form all behave the same. These tests hold the three upload granularities
to one record shape and pin the ways an upload is refused rather than guessed.

中文：实验室上传解析测试：xlsx、csv、JSON 与手工表单归一到同一记录形状，
三种上传粒度行为一致；上传有问题时明确拒绝而不是猜测。
"""

from __future__ import annotations

import base64
import csv
import io

import pytest

from biocandidate.lab import ingest

openpyxl = pytest.importorskip("openpyxl", reason="xlsx parsing needs openpyxl")


def _csv(name, header, rows):
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(header)
    writer.writerows(rows)
    return {"name": name, "text": buffer.getvalue()}


RECORDS_HEADER = ["measurement_id", "construct_id", "sequence", "substrate_smiles",
                  "active_enzyme_conc (nM)", "kcat (s^-1)", "Km (uM)", "最高底物浓度"]
SEQUENCE = "MSTAGKVIKCKAAVLWELKKP"


def _fitted_files():
    defaults = _csv("defaults.csv", ["ph", "value"], [
        ["ph", 7.5], ["temperature_c", 37], ["campaign_id", "ADH-C4-OH"], ["program", "hda_specialist"],
    ])
    records = _csv("records.csv", RECORDS_HEADER, [
        ["ADH-C4-01", "SCADH-01", SEQUENCE, "CCCCCO", 100, "5.0 ± 0.3", 120, 1000],
        ["ADH-C4-02", "SCADH-02", SEQUENCE[:-1] + "A", "CCCCCO", 100, "", "", "", ""],
    ])
    return [defaults, records]


# --- header matching and cells -----------------------------------------------


@pytest.mark.parametrize("cell,name", [
    ("Km (µM)", "km"), ("kcat 误差", "kcat_error"), ("kcat (s⁻¹)", "kcat"),
    ("最高底物浓度", "s_max"), ("E_active (nM)", "active_enzyme_conc"),
    ("active enzyme conc", "active_enzyme_conc"), ("ph", "ph"), ("Time (min)", "time"),
    ("kcat_per_km", "kcat_per_km"), ("zero control", "zero_control"),
])
def test_field_for_resolves_headers_without_a_fixed_order(cell, name):
    assert ingest.field_for(cell) == name


@pytest.mark.parametrize("cell", ["", None, "phosphate_buffer", "备注说明_xyz", "sample name"])
def test_field_for_does_not_guess_from_substrings(cell):
    assert ingest.field_for(cell) is None


def test_number_reads_common_spellings_and_flags_censored_text():
    assert ingest._number("12.5 ± 0.3") == (12.5, False)
    assert ingest._number("1,234.5") == (1234.5, False)
    assert ingest._number("-3") == (-3.0, False)
    assert ingest._number(2) == (2.0, False)
    assert ingest._number("<0.01") == (None, True)
    assert ingest._number("n.d.") == (None, False)
    assert ingest._number("待测") == (None, False)
    assert ingest._number("") == (None, False)


def test_sequence_accepts_a_pasted_fasta_record():
    fasta = ">SCADH-01\nMSTAGK VIKCK\nAAVLWELKKP\n"
    assert ingest._sequence(fasta) == SEQUENCE


# --- fitted uploads ----------------------------------------------------------


def test_fitted_upload_builds_one_bundle_per_row_and_applies_shared_defaults():
    upload = ingest.parse_upload(_fitted_files(), mode="fitted")
    bundles = ingest.build_bundles(upload, mode="fitted")
    assert [bundle["record"]["measurement_id"] for bundle in bundles] == ["ADH-C4-01", "ADH-C4-02"]
    first = bundles[0]["record"]
    assert first["ph"] == 7.5 and first["temperature_c"] == 37.0
    assert first["campaign_id"] == "ADH-C4-OH" and first["program"] == "hda_specialist"
    assert first["kcat"] == 5.0 and first["km"] == 120.0 and first["s_max"] == 1000.0
    assert bundles[0]["fit"]["s_max_over_km"] == pytest.approx(1000 / 120)
    assert bundles[0]["kcat"] == 5.0 and bundles[0]["log10_kcat"] == pytest.approx(0.699, abs=1e-3)


def test_fitted_upload_keeps_failed_rows_as_attempts_without_labels():
    upload = ingest.parse_upload(_fitted_files(), mode="fitted")
    bundles = ingest.build_bundles(upload, mode="fitted")
    second = bundles[1]
    assert second["record"]["status"] == "unspecified"
    assert second["kcat"] is None
    assert any("status" in text for text in second["errors"])


def test_fitted_upload_converts_units_and_rejects_unreadable_values():
    records = _csv("records.csv", RECORDS_HEADER, [
        ["m1", "c1", SEQUENCE, "CCCCCO", 100, 300, 0.05, 1],
        ["m2", "c2", SEQUENCE, "CCCCCO", 100, "n.d.", "", "", ""],
    ])
    records["text"] = records["text"].replace("kcat (s^-1)", "kcat (min^-1)").replace(
        "Km (uM)", "Km (mM)")
    files = [_csv("d.csv", ["f", "v"], [["ph", 7], ["temperature_c", 30], ["s_max", 500]]),
             records]
    bundles = ingest.build_bundles(ingest.parse_upload(files, mode="fitted"), mode="fitted")
    assert bundles[0]["kcat"] == pytest.approx(5.0)
    assert bundles[0]["fit"]["s_max_over_km"] == pytest.approx(1 / 0.05)
    # s_max belongs to a measurement, so the value in the defaults table is not inherited
    assert "s_max" not in bundles[1]["record"]
    # "n.d." is a missing value, not a parse failure: the row is asked for an
    # explicit status (or a kcat) instead of being rejected as unreadable
    assert any("status" in text for text in bundles[1]["errors"])
    assert not any("无法解析" in text for text in bundles[1]["errors"])


def test_defaults_are_never_inherited_for_per_measurement_fields():
    files = [_csv("d.csv", ["f", "v"], [["ph", 7], ["kcat", 99]]),
             _csv("records.csv", RECORDS_HEADER, [["m1", "c1", SEQUENCE, "CCO", 50, 1, 2, 10]])]
    bundles = ingest.build_bundles(ingest.parse_upload(files, mode="fitted"), mode="fitted")
    assert bundles[0]["record"]["kcat"] == 1.0
    assert any("不会被继承" in text for text in bundles[0]["warnings"])


# --- rates uploads -----------------------------------------------------------


def _rates_files(*, with_enzyme=True):
    enzyme = 10 if with_enzyme else None
    records = _csv("records.csv", ["measurement_id", "construct_id", "sequence", "ph",
                                   "temperature_c", "active_enzyme_conc"],
                   [["m1", "c1", SEQUENCE, 7.5, 37, enzyme]])
    rates = _csv("rates.csv", ["measurement_id", "substrate_conc", "rate", "rate_unit", "replicate"], [
        ["m1", 10, "2.02", "uM/min", 1], ["m1", 10, "1.98", "uM/min", 2],
        ["m1", 20, "0.050", "uM/s", 1], ["m1", 20, 3.0, "uM/min", 2],
        ["m1", 40, 4.0, "uM/min", 1],
        ["m9", 10, 9.9, "uM/min", 1],
    ])
    return [records, rates]


def test_rates_upload_fits_the_table_and_derives_kcat():
    bundles = ingest.build_bundles(
        ingest.parse_upload(_rates_files(), mode="rates"), mode="rates")
    assert len(bundles) == 1
    bundle = bundles[0]
    assert bundle["errors"] == []
    assert [row["substrate_conc"] for row in bundle["points"]] == [10, 20, 40]
    # 0.05 uM/s is 3 uM/min, so the 20 uM point averages (3 + 3) / 2
    assert bundle["points"][1]["rate_uM_min"] == pytest.approx(3.0)
    assert bundle["fit"]["km"] == pytest.approx(20.0, rel=0.02)
    assert bundle["kcat"] == pytest.approx(10.0, rel=0.02)
    assert bundle["computed"]["n_nonzero_points"] == 3
    assert bundle["computed"]["technical_cv_percent"] == pytest.approx(1.41, abs=0.05)
    assert any("m9" in text for text in bundle["warnings"])


def test_rates_upload_refuses_to_derive_kcat_without_an_active_enzyme_denominator():
    bundles = ingest.build_bundles(
        ingest.parse_upload(_rates_files(with_enzyme=False), mode="rates"), mode="rates")
    assert bundles[0]["kcat"] is None
    assert any("活性酶浓度" in text for text in bundles[0]["errors"])
    # the Km is still usable even though kcat is not
    assert bundles[0]["fit"]["km"] == pytest.approx(20.0, rel=0.02)


def test_specific_activity_units_are_rejected_with_a_reason():
    files = _rates_files()
    files[1]["text"] = files[1]["text"].replace("uM/min", "umol/min/mg")
    bundles = ingest.build_bundles(ingest.parse_upload(files, mode="rates"), mode="rates")
    assert any("速率单位" in text for text in bundles[0]["errors"])


# --- raw time-series uploads -------------------------------------------------

TIMES = list(range(10))
BLANK_DRIFT = 0.001  # every well carries the blank's spontaneous drift


def _progress(rate_per_s):
    return [(rate_per_s + BLANK_DRIFT) * t for t in TIMES]


def _raw_files(*, conversion=None, flat_well=False):
    defaults = [["campaign_id", "ADH-C6-OH"], ["time_unit", "s"], ["conc_unit", "uM"],
                ["ph", 7.5], ["temperature_c", 30], ["readout", "NADH 340 nm"]]
    if conversion:
        defaults += [["conversion_kind", conversion], ["epsilon_M_cm", 6220], ["path_cm", 1]]
    records = _csv("records.csv", ["measurement_id", "construct_id", "sequence",
                                   "active_enzyme_conc (nM)"],
                   [["m1", "c1", SEQUENCE, 10], ["m2", "c2", SEQUENCE, 10]])
    # Michaelis-Menten progress curves with Km = 20 uM and Vmax = 0.1 uM/s
    plate = [("A1", "m1", 10, 0.1 * 10 / 30), ("A2", "m1", 10, 0.1 * 10 / 30),
             ("B1", "m1", 20, 0.1 * 20 / 40), ("B2", "m1", 20, 0.1 * 20 / 40),
             ("C1", "m1", 40, 0.1 * 40 / 60), ("C2", "m1", 40, 0.1 * 40 / 60),
             ("E1", "", None, 0.0), ("Z1", "m3", 10, 0.03)]
    if flat_well:
        plate.append(("F1", "m1", 80, -BLANK_DRIFT))  # exactly cancels the blank: flat
    plate_map = _csv("plate.csv", ["well", "measurement_id", "substrate_conc"],
                     [[well, mid, conc] for well, mid, conc, _ in plate])
    # A340 = 6220 * (uM * 1e-6) under Beer-Lambert; the blank is the reference
    scale = 6220 * 1e-6 if conversion else 1.0
    series = _csv("time.csv", ["time (s)"] + [well for well, *_ in plate],
                  [[t] + [round(_progress(rate)[i] * scale, 8) for _, _, _, rate in plate]
                   for i, t in enumerate(TIMES)])
    return [_csv("defaults.csv", ["f", "v"], defaults), records, plate_map, series]


def test_raw_upload_processes_the_plate_once_and_splits_it_by_measurement():
    bundles = ingest.build_bundles(ingest.parse_upload(_raw_files(), mode="raw"), mode="raw")
    first = bundles[0]
    assert first["errors"] == []
    assert [row["substrate_conc"] for row in first["points"]] == [10, 20, 40]
    assert first["fit"]["km"] == pytest.approx(20.0, rel=0.02)
    assert first["kcat"] == pytest.approx(10.0, rel=0.02)
    assert len(first["wells"]) == 6 and first["wells"][0]["well"] == "A1"
    assert first["wells"][0]["times"] == TIMES
    # the 10 uM wells convert the largest share: 0.3 of 10 uM at nine seconds
    assert first["computed"]["consumption_percent"] == pytest.approx(3.0, abs=0.05)
    assert first["computed"]["timepoints_in_window"] == 10
    assert any("m3" in text for text in first["warnings"])
    # m2 is in the records table but has no well on the plate
    assert bundles[1]["points"] == [] and any("three" in text for text in bundles[1]["errors"])


def test_raw_upload_converts_absorbance_when_the_defaults_say_so():
    bundles = ingest.build_bundles(
        ingest.parse_upload(_raw_files(conversion="吸光度"), mode="raw"), mode="raw")
    assert bundles[0]["errors"] == []
    assert bundles[0]["kcat"] == pytest.approx(10.0, rel=0.02)


def test_raw_upload_reports_a_well_with_no_usable_window_instead_of_inventing_a_rate():
    bundles = ingest.build_bundles(
        ingest.parse_upload(_raw_files(flat_well=True), mode="raw"), mode="raw")
    first = bundles[0]
    flat = next(well for well in first["wells"] if well["well"] == "F1")
    assert flat["window"]["valid"] is False and flat["window"]["reason"] == "slope_not_positive"
    assert all(row["substrate_conc"] != 80 for row in first["points"])
    assert first["kcat"] == pytest.approx(10.0, rel=0.02)


# --- xlsx and json carry the same tables ------------------------------------


def _xlsx(sheets):
    workbook = openpyxl.Workbook()
    workbook.remove(workbook.active)
    for title, rows in sheets:
        sheet = workbook.create_sheet(title)
        for row in rows:
            sheet.append(row)
    buffer = io.BytesIO()
    workbook.save(buffer)
    return {"name": "plate-01.xlsx", "b64": base64.b64encode(buffer.getvalue()).decode()}


def test_xlsx_sheets_are_matched_by_name_and_the_readme_is_skipped():
    records = _csv("records.csv", RECORDS_HEADER, [["m1", "c1", SEQUENCE, "CCO", 50, 1, 2, 10]])
    rates = _csv("rates.csv", ["measurement_id", "substrate_conc", "rate"],
                 [["m1", 10, 2], ["m1", 20, 3], ["m1", 40, 4]])
    defaults = _csv("d.csv", ["f", "v"], [["ph", 7], ["temperature_c", 30]])
    book = {}
    for item in (records, rates, defaults):
        book[item["name"]] = list(csv.reader(io.StringIO(item["text"])))
    upload = ingest.parse_upload([_xlsx([
        ("说明", [["how", "to"], ["fill", "in"]]),
        ("记录", book["records.csv"]), ("初速", book["rates.csv"]), ("条件", book["d.csv"]),
    ])], mode="rates")
    assert upload.files[0]["name"].endswith("xlsx") and len(upload.files[0]["sha256"]) == 64
    assert len(upload.records) == 1 and len(upload.rates) == 3
    assert not any("说明" in text for text in upload.warnings)
    assert not upload.warnings
    bundles = ingest.build_bundles(upload, mode="rates")
    assert bundles[0]["record"]["ph"] == 7.0
    # Vmax is 6 uM/min; with 50 nM of active enzyme that is 2 s^-1
    assert bundles[0]["kcat"] == pytest.approx(2.0, rel=0.02)


def test_json_upload_is_equivalent_to_the_spreadsheet():
    document = {
        "defaults": {"ph": 7, "temperature_c": 30},
        "records": [{"measurement_id": "m1", "sequence": SEQUENCE, "active_enzyme_conc": 10,
                     "kcat": 4.0, "km": 25, "s_max": 200}],
        "rates": [{"measurement_id": "m1", "substrate_conc": 10, "rate": 2},
                  {"measurement_id": "m1", "substrate_conc": 20, "rate": 3},
                  {"measurement_id": "m1", "substrate_conc": 40, "rate": 4}],
    }
    upload = ingest.parse_upload(
        [{"name": "manual.json", "text": __import__("json").dumps(document)}], mode="rates")
    bundle = ingest.build_bundles(upload, mode="rates")[0]
    assert bundle["record"]["kcat"] == 4.0 and bundle["record"]["temperature_c"] == 30.0
    assert bundle["kcat"] == pytest.approx(10.0, rel=0.02)


def test_a_gbk_encoded_csv_is_read_correctly():
    payload = "测量编号,kcat (s^-1)\nm1,1.5\n".encode("gb18030")
    upload = ingest.parse_upload(
        [{"name": "结果.csv", "b64": base64.b64encode(payload).decode()}], mode="fitted")
    bundle = ingest.build_bundles(upload, mode="fitted")[0]
    assert bundle["record"]["measurement_id"] == "m1"
    assert bundle["record"]["kcat"] == 1.5


# --- refusals ----------------------------------------------------------------


@pytest.mark.parametrize("files,mode,reason", [
    ([_csv("records.csv", RECORDS_HEADER, [["m1", "c1", SEQUENCE, "CCO", 50, 1, 2, 10]])],
     "rates", "初速"),
    ([_csv("records.csv", RECORDS_HEADER, [["m1", "c1", SEQUENCE, "CCO", 50, 1, 2, 10]])],
     "raw", "时间序列"),
    ([_csv("notes.csv", ["a", "b"], [["1", 2]])], "fitted", "没有记录表"),
])
def test_a_mode_whose_tables_are_missing_is_refused(files, mode, reason):
    upload = ingest.parse_upload(files, mode=mode)
    with pytest.raises(ingest.IngestError, match=reason):
        ingest.build_bundles(upload, mode=mode)


def test_unreadable_or_ambiguous_uploads_are_refused():
    with pytest.raises(ingest.IngestError, match="cannot read workbook"):
        ingest.parse_upload([{"name": "x.xlsx", "b64": "eHl6"}], mode="fitted")
    with pytest.raises(ingest.IngestError, match="unsupported file type"):
        ingest.parse_upload([{"name": "x.pdf", "b64": "e30="}], mode="fitted")
    with pytest.raises(ingest.IngestError, match="JSON"):
        ingest.parse_upload([{"name": "x.json", "text": "{not json"}], mode="fitted")
    with pytest.raises(ingest.IngestError, match="unknown input level"):
        ingest.parse_upload([], mode="guess")
    duplicated = _csv("records.csv", ["measurement_id", "kcat", "Km (uM)", "km"],
                      [["m1", 1, 2, 3]])
    with pytest.raises(ingest.IngestError, match="同一个字段"):
        ingest.parse_upload([duplicated], mode="fitted")
    two_plates = _raw_files()
    with pytest.raises(ingest.IngestError, match="一块板"):
        ingest.parse_upload(two_plates + [dict(two_plates[-1], name="time2.csv")], mode="raw")


def test_an_explicit_input_level_that_contradicts_the_mode_is_refused():
    files = _fitted_files()
    files[1]["text"] = files[1]["text"].replace("measurement_id", "input_level,measurement_id")
    files[1]["text"] = files[1]["text"].replace("ADH-C4-01", "raw,ADH-C4-01")
    with pytest.raises(ingest.IngestError, match="input_level"):
        ingest.build_bundles(ingest.parse_upload(files, mode="fitted"), mode="fitted")
