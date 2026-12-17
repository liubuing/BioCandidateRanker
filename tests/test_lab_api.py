"""Tests for the laboratory HTTP surface: access control, templates, and routes.

Three things are pinned here. The templates are their own worked examples: an
untouched template uploads cleanly and recovers the example's kcat and Km, so
the contract between the spreadsheet and the parser is tested rather than
described. The API enforces roles on the server, not in the page. And a
LAN-bound server refuses what a local-only one never sees: requests without a
session, with a foreign ``Host``, or with a cross-origin write.

中文：实验室 HTTP 层测试：访问控制、模板与路由。模板即示例：原样上传能通过检查并
回收示例的 kcat 与 Km；角色规则在服务端强制执行；绑定局域网的服务器拒绝未登录的
请求、外来的 Host 与跨源写请求。
"""

from __future__ import annotations

import base64
import hashlib
import http.client
import importlib.util
import io
import json
import re
import sys
import threading
import time
import zipfile
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import serve_workbench as workbench  # noqa: E402
from biocandidate.lab import auth, ingest, template  # noqa: E402
from biocandidate.lab.api import LabApi  # noqa: E402
from biocandidate.lab.store import LabStore  # noqa: E402

from test_lab_checks import GOOD  # noqa: E402

try:
    import openpyxl
except ImportError:  # pragma: no cover - the environment decides
    openpyxl = None

OWNER_KEY = "o" * 24
LAB_KEY = "l" * 24


def template_file(mode: str) -> dict:
    content, _, filename = template.build_template(mode)
    return {"name": filename, "b64": base64.b64encode(content).decode("ascii")}


def json_files(*rows: dict, defaults: dict | None = None) -> list[dict]:
    document: dict = {"records": list(rows)}
    if defaults is not None:
        document["defaults"] = defaults
    return [{"name": "rows.json", "text": json.dumps(document, ensure_ascii=False)}]


def call(api: LabApi, method: str, path: str, body=None, actor: str = "owner",
         query: dict | None = None) -> tuple[int, dict]:
    raw = b"" if body is None else json.dumps(body).encode("utf-8")
    status, payload, _ = api.handle(method, path, query, raw, actor)
    assert isinstance(payload, dict)
    return status, payload


@pytest.fixture()
def lab(tmp_path):
    keeper = LabStore(tmp_path / "lab-intake")
    yield LabApi(tmp_path / "lab-intake", store=keeper)
    keeper.close()


# --- access control ------------------------------------------------------------


def test_a_local_server_treats_the_person_at_the_keyboard_as_the_owner():
    access = auth.AccessControl({}, lan=False)
    assert access.role({}) == "owner"
    assert access.login_urls(8808) == {}


def test_keys_are_generated_once_and_open_sessions(tmp_path):
    access = auth.AccessControl.create(tmp_path, lan=True, session_seconds=60)
    saved = json.loads((tmp_path / "keys.json").read_text(encoding="utf-8"))
    assert set(saved) >= {"owner", "lab"} and saved["owner"] != saved["lab"]
    assert access.login(saved["owner"]) == "owner"
    again = auth.AccessControl.create(tmp_path, lan=True)
    assert again.login(" " + saved["lab"] + "\n") == "lab"
    assert again.login("not-a-key") is None
    assert again.login("") is None
    # a pasted key may hold any character; compare_digest refuses non-ASCII text
    assert again.login("钥匙" + saved["owner"]) is None


def test_a_session_is_a_cookie_only_its_opener_can_use(tmp_path):
    access = auth.AccessControl.create(tmp_path, lan=True)
    assert access.role({"Cookie": f"{auth.COOKIE_NAME}=forged"}) is None
    token = access.open_session("lab")
    cookie = access.cookie(token)
    assert cookie.startswith(f"{auth.COOKIE_NAME}={token}; HttpOnly; SameSite=Strict; Path=/")
    assert access.role({"Cookie": cookie.split(";")[0]}) == "lab"
    # the key itself also opens a session, for scripts that do not keep cookies
    assert access.role({"Authorization": f"Bearer {access._keys['owner']}"}) == "owner"
    access.logout({"Cookie": cookie.split(";")[0]})
    assert access.role({"Cookie": cookie.split(";")[0]}) is None
    assert "Max-Age=0" in access.clear_cookie()


def test_sessions_expire_and_unknown_roles_are_refused(tmp_path):
    access = auth.AccessControl.create(tmp_path, lan=True)
    token = access.open_session("owner")
    access._sessions[token] = ("owner", time.time() - 1)
    assert access.role({"Cookie": f"{auth.COOKIE_NAME}={token}"}) is None
    assert token not in access._sessions
    with pytest.raises(auth.AccessError, match="unknown role"):
        access.open_session("visitor")


def test_keys_matter_only_when_other_machines_can_reach_the_server():
    with pytest.raises(auth.AccessError, match="keys are missing"):
        auth.AccessControl({"owner": OWNER_KEY}, lan=True)
    assert auth.AccessControl({}, lan=False).lan is False


def test_a_broken_key_file_is_reported_and_never_overwritten(tmp_path):
    path = tmp_path / "keys.json"
    path.write_text("{not json", encoding="utf-8")
    with pytest.raises(auth.AccessError, match="not valid JSON"):
        auth.AccessControl.create(tmp_path, lan=True)
    assert path.read_text(encoding="utf-8") == "{not json"


def test_the_host_header_must_name_this_machine():
    local = auth.AccessControl({}, lan=False)
    for header in ("127.0.0.1:8808", "localhost:8808", "[::1]:8808", "LOCALHOST"):
        local.check_host(header)
    for header in ("evil.example:8808", "127.0.0.1.evil.example", "", None):
        with pytest.raises(auth.AccessError, match="not allowed"):
            local.check_host(header)
    named = auth.AccessControl({"owner": OWNER_KEY, "lab": LAB_KEY}, lan=False,
                               allowed_hosts=["MyLab.Box"])
    named.check_host("mylab.box:8808")
    with pytest.raises(auth.AccessError):
        named.check_host("other.box:8808")


def test_state_changing_requests_must_be_same_origin():
    access = auth.AccessControl({}, lan=False)
    access.check_origin("http://127.0.0.1:8808", "127.0.0.1:8808")
    access.check_origin(None, "127.0.0.1:8808")      # curl and scripts send no Origin
    for origin in ("http://evil.example", "https://127.0.0.1.evil.example:8808", "null", "::::"):
        with pytest.raises(auth.AccessError):
            access.check_origin(origin, "127.0.0.1:8808")


def test_login_links_carry_the_key_in_the_fragment():
    access = auth.AccessControl({"owner": OWNER_KEY, "lab": LAB_KEY}, lan=True,
                                allowed_hosts=["192.168.1.5"])
    links = access.login_urls(8808)
    # one link per address this machine answers on, the explicitly allowed one included
    assert f"http://192.168.1.5:8808/login#k={LAB_KEY}" in links["lab"]
    assert f"http://192.168.1.5:8808/login#k={OWNER_KEY}" in links["owner"]
    assert all(url.endswith(f"#k={LAB_KEY}") for url in links["lab"])
    assert auth.AccessControl({"owner": OWNER_KEY, "lab": LAB_KEY}, lan=False).login_urls(8808) == {}
    assert auth.AccessControl({"owner": OWNER_KEY, "lab": LAB_KEY}, lan=True,
                              allowed_hosts=[]).login_urls(8808)["owner"]


@pytest.mark.parametrize(
    "header,expected",
    [("127.0.0.1:8808", "127.0.0.1"), ("[::1]:8808", "::1"), ("example.box", "example.box"),
     ("localhost", "localhost"), (None, ""), ("  LOCALHOST:80 ", "localhost")],
)
def test_split_host_reads_name_and_port(header, expected):
    assert auth.split_host(header) == expected


def test_parse_cookies_reads_the_session_cookie_among_others():
    parsed = auth.parse_cookies("a=1; bcr_session=tok=en; c=d")
    assert parsed == {"a": "1", "bcr_session": "tok=en", "c": "d"}
    assert auth.parse_cookies(None) == {}


def test_local_addresses_are_ipv4_without_loopback():
    for address in auth.local_addresses():
        assert re.fullmatch(r"\d+\.\d+\.\d+\.\d+", address) and not address.startswith("127.")


@pytest.mark.parametrize(
    "host,lan",
    [("127.0.0.1", False), ("localhost", False), ("::1", False), ("[::1]", False),
     ("0.0.0.0", True), ("::", True), ("192.168.1.5", True), ("mylab.box", True)],
)
def test_any_bind_address_but_loopback_serves_the_lan(host, lan):
    assert workbench.binds_lan(host) is lan


# --- templates -----------------------------------------------------------------


@pytest.mark.parametrize("mode", ingest.LEVELS)
def test_an_untouched_template_uploads_cleanly_and_recovers_the_example(mode):
    content, media_type, filename = template.build_template(mode)
    assert filename == f"lab-template-{mode}.xlsx"
    if openpyxl is None:
        assert media_type == "application/zip"
    else:
        assert media_type.endswith("spreadsheetml.sheet")
    upload = ingest.parse_upload([{"name": filename, "b64": base64.b64encode(content).decode()}],
                                 mode=mode)
    assert upload.warnings == []
    bundle, = ingest.build_bundles(upload, mode=mode)
    assert bundle["errors"] == [] and bundle["warnings"] == []
    record = {**bundle["record"], "program": "hda_specialist", "campaign_id": "demo"}
    from biocandidate.lab import checks

    result = checks.evaluate(record, bundle, {"batches_in_condition": 1})
    assert result["status"] == "accepted" and result["working_ready"]
    assert result["protocol_ready"] is False       # one batch, no homology screen yet
    assert bundle["kcat"] == pytest.approx(template.EXAMPLE_KCAT, rel=0.01)
    assert bundle["fit"]["km"] == pytest.approx(template.EXAMPLE_KM, rel=0.05)
    assert bundle["fit"]["s_max_over_km"] >= 5
    assert bundle["record"]["measurement_id"] == template.EXAMPLE_ID


def test_the_raw_example_picks_a_valid_window_for_every_reaction_well():
    upload = ingest.parse_upload([template_file("raw")], mode="raw")
    bundle, = ingest.build_bundles(upload, mode="raw")
    reactions = [well for well in bundle["wells"] if well["role"] == "reaction"]
    assert len(reactions) == 16
    assert all(well["window"]["valid"] for well in reactions)
    assert all(well["rate_uM_min"] > 0 for well in reactions)
    computed = bundle["computed"]
    assert computed["n_nonzero_points"] == 8
    assert computed["timepoints_in_window"] >= 4
    assert computed["consumption_percent"] <= 10
    assert computed["technical_cv_percent"] < 2
    assert computed["plate"]["blank"]["wells"] == ["H1"]
    # the rates example states the window of the raw plate it summarises
    assert computed["consumption_percent"] == pytest.approx(9.8, abs=0.2)


@pytest.mark.skipif(openpyxl is None, reason="openpyxl is optional")
def test_template_numbers_are_written_as_numbers_and_ids_as_text():
    content, _, _ = template.build_template("fitted")
    sheet = openpyxl.load_workbook(io.BytesIO(content))["记录"]
    header = [cell.value for cell in sheet[1]]
    row = [cell.value for cell in sheet[2]]
    by_name = dict(zip(header, row))
    assert by_name["purity_percent"] == 95 and isinstance(by_name["purity_percent"], int)
    assert isinstance(by_name["kcat (s^-1)"], float)
    assert by_name["measurement_id"] == template.EXAMPLE_ID
    assert by_name["organism"] == "Saccharomyces cerevisiae"
    conditions = openpyxl.load_workbook(io.BytesIO(content))["条件"]
    values = {row[0].value: row[1].value for row in conditions.iter_rows(min_row=2)}
    assert values["ph"] == 7.5 and values["temperature_c"] == 30
    assert values["program"] == "hda_specialist"


def test_without_openpyxl_the_same_tables_come_as_csv(monkeypatch):
    import builtins

    real_import = builtins.__import__

    def without_openpyxl(name, *args, **kwargs):
        if name == "openpyxl":
            raise ImportError("no openpyxl")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", without_openpyxl)
    content, media_type, filename = template.build_template("rates")
    assert media_type == "application/zip" and filename.endswith(".zip")
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        assert {"说明.csv", "条件.csv", "记录.csv", "初速.csv", "字段说明.csv"} <= set(archive.namelist())
        files = [{"name": name, "text": archive.read(name).decode("utf-8-sig")}
                 for name in archive.namelist() if name != "字段说明.csv"]
    upload = ingest.parse_upload(files, mode="rates")
    bundle, = ingest.build_bundles(upload, mode="rates")
    assert bundle["kcat"] == pytest.approx(template.EXAMPLE_KCAT, rel=0.01)


def test_the_field_guide_names_every_column_with_the_field_the_parser_resolves():
    for mode in ingest.LEVELS:
        guide = template.field_guide(mode)
        headers = [item["header"] for item in guide]
        assert len(set(headers)) == len(headers), mode
        assert {"measurement_id", "sequence", "substrate_smiles"} <= set(headers), mode
        assert ("kcat (s^-1)" in headers) == (mode == "fitted"), mode
        for item in guide:
            assert item["field"] == ingest.field_for(item["header"])
            assert item["required"] in ("必填", "选填") and item["meaning"]


def test_an_unknown_granularity_has_no_template():
    with pytest.raises(ingest.IngestError, match="unknown input level"):
        template.build_template("guess")


# --- API -----------------------------------------------------------------------


def test_meta_tells_the_page_everything_it_needs_before_its_first_request(lab):
    status, payload = call(lab, "GET", "/api/lab/meta", actor="lab")
    assert status == 200 and payload["actor"] == "lab"
    assert set(payload["programs"]) == {"temporal_pool", "hda_specialist"}
    assert set(payload["lanes"]) == {"learning", "locked"}
    assert set(payload["levels"]) == set(ingest.LEVELS)
    assert payload["integrity"]["ok"] and payload["store"]["records"] == 0
    assert payload["working_thresholds"]["min_s_max_over_km"] == 5
    assert "不是对测量值的科学认证" in payload["claim_boundary"]


def test_campaigns_fix_a_lane_and_only_the_owner_may_create_or_change_it(lab):
    status, payload = call(lab, "POST", "/api/lab/campaigns",
                           {"campaign_id": "ADH-C4", "program": "hda_specialist", "note": "pilot"},
                           actor="lab")
    assert status == 403 and "owner" in payload["error"]
    status, payload = call(lab, "POST", "/api/lab/campaigns",
                           {"campaign_id": "ADH-C4", "program": "hda_specialist", "note": "pilot"})
    assert status == 201
    assert payload["campaign"]["lane"] == "learning"       # the specialist line's default
    status, payload = call(lab, "POST", "/api/lab/campaigns",
                           {"campaign_id": "POOL-01", "program": "temporal_pool"})
    assert payload["campaign"]["lane"] == "locked"          # the frozen v2 pool's default
    for bad, code in (({"campaign_id": "ADH-C4", "program": "hda_specialist"}, 409),
                      ({"campaign_id": "X", "program": "nope"}, 409),
                      ({"campaign_id": "", "program": "hda_specialist"}, 409)):
        assert call(lab, "POST", "/api/lab/campaigns", bad)[0] == code
    status, payload = call(lab, "GET", "/api/lab/campaigns")
    assert [item["campaign_id"] for item in payload["campaigns"]] == ["ADH-C4", "POOL-01"]
    status, payload = call(lab, "POST", "/api/lab/campaign-lane",
                           {"campaign_id": "POOL-01", "lane": "learning"}, actor="lab")
    assert status == 403
    status, payload = call(lab, "POST", "/api/lab/campaign-lane",
                           {"campaign_id": "POOL-01", "lane": "learning", "reason": "unlocked"})
    assert status == 200 and payload["campaign"]["lane"] == "learning"
    assert payload["campaign"]["lane_history"][0]["reason"] == "unlocked"


def test_preview_shows_the_feedback_without_storing_anything(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    status, payload = call(lab, "POST", "/api/lab/preview",
                           {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)},
                           actor="lab")
    assert status == 200 and payload["stored"] is False
    record, = payload["records"]
    assert record["record_id"] is None and record["already_stored"] is None
    assert record["evaluation"]["status"] == "accepted"
    assert record["evaluation"]["working_ready"]
    assert record["record"]["campaign_id"] == "C1" and record["record"]["program"] == "hda_specialist"
    assert record["record"]["lane"] == "learning"
    assert lab.store.stats()["records"] == 0


def test_submit_stores_the_record_its_feedback_and_its_file(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)}
    status, payload = call(lab, "POST", "/api/lab/submit", body, actor="lab")
    assert status == 201 and payload["stored"] is True
    stored, = payload["records"]
    assert stored["record_id"].startswith("rec-") and stored["created_by"] == "lab"
    assert stored["already_stored"] is None
    assert stored["evaluation_at_upload"]["status"] == "accepted"
    assert stored["attachments"][0]["name"] == "rows.json"
    assert lab.store.verify()["ok"]

    status, payload = call(lab, "GET", "/api/lab/records", actor="lab")
    assert [view["record_id"] for view in payload["records"]] == [stored["record_id"]]
    status, payload = call(lab, "GET", f"/api/lab/records/{stored['record_id']}", actor="lab")
    assert status == 200 and payload["content_sha256"] == stored["content_sha256"]
    assert call(lab, "GET", "/api/lab/records/rec-missing")[0] == 404
    status, payload = call(lab, "GET", "/api/lab/records", query={"status": "rejected"})
    assert payload["records"] == []

    digest = stored["attachments"][0]["sha256"]
    status, content, media_type = lab.handle("GET", f"/api/lab/attachments/{digest}", {}, b"", "lab")
    assert (status, media_type) == (200, "application/octet-stream")
    assert json.loads(content)["records"][0]["measurement_id"] == GOOD["measurement_id"]
    assert call(lab, "GET", "/api/lab/attachments/" + "0" * 64)[0] == 404
    assert call(lab, "GET", "/api/lab/attachments/not-a-digest")[0] == 404


def test_the_same_file_sent_again_adds_nothing(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)}
    first = call(lab, "POST", "/api/lab/submit", body)[1]["records"][0]
    again = call(lab, "POST", "/api/lab/submit", body)[1]["records"][0]
    assert again["record_id"] == first["record_id"] and again["already_stored"] == first["record_id"]
    assert lab.store.stats()["records"] == 1
    status, payload = call(lab, "POST", "/api/lab/preview", body)
    assert payload["records"][0]["already_stored"] == first["record_id"]
    assert payload["records"][0]["evaluation"]["status"] == "accepted"


def test_a_corrected_row_may_be_sent_again_under_its_measurement_id(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    broken = {**GOOD, "denominator_method": "Bradford"}
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(broken)}
    rejected = call(lab, "POST", "/api/lab/submit", body)[1]["records"][0]
    assert rejected["evaluation"]["status"] == "rejected"
    # the page refuses nothing: a rejected row is kept, and it stays visible
    status, payload = call(lab, "GET", "/api/lab/records", query={"status": "rejected"})
    assert [view["record_id"] for view in payload["records"]] == [rejected["record_id"]]
    fixed = call(lab, "POST", "/api/lab/submit",
                 {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)})[1]["records"][0]
    assert fixed["evaluation"]["status"] == "accepted"
    assert "duplicate_measurement" not in fixed["evaluation"]["reason_codes"]


@pytest.mark.parametrize("mode", ["rates", "raw"])
def test_rates_and_raw_uploads_are_fitted_and_scored_through_the_api(lab, mode):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    status, payload = call(lab, "POST", "/api/lab/preview",
                           {"campaign_id": "C1", "mode": mode, "files": [template_file(mode)]},
                           actor="lab")
    assert status == 200
    record, = payload["records"]
    assert record["evaluation"]["working_ready"]
    assert record["kcat"] == pytest.approx(template.EXAMPLE_KCAT, rel=0.01)
    assert record["points"] and record["fit"]["km"] == pytest.approx(template.EXAMPLE_KM, rel=0.05)
    if mode == "raw":
        # the blank well belongs to no measurement; the zero control belongs to this one
        assert len(record["wells"]) == 17 and record["computed"]["plate"]["time_unit"] == "s"
        assert {well["role"] for well in record["wells"]} == {"reaction", "zero_control"}
    else:
        assert len(record["points"]) == 8


def test_a_hand_picked_window_is_used_but_still_tested_against_every_rule(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})

    def wells(forced):
        _, payload = call(lab, "POST", "/api/lab/preview",
                          {"campaign_id": "C1", "mode": "raw", "files": [template_file("raw")],
                           "forced": forced}, actor="lab")
        record, = payload["records"]
        return record, {well["well"]: well for well in record["wells"]}

    record, auto = wells(None)
    assert auto["A5"]["window"]["start"] == 0 and auto["A5"]["chosen_by"] == "auto"
    record, moved = wells({"A5": [2, 8]})
    assert moved["A5"]["window"]["start"] == 2 and moved["A5"]["window"]["valid"]
    assert moved["A5"]["window"]["n_points"] == 7 and moved["A5"]["chosen_by"] == "user"
    record, refused = wells({"A1": [0, 8]})
    assert refused["A1"]["window"]["valid"] is False
    assert refused["A1"]["window"]["reason"] == "consumption_exceeded"
    assert any("孔 A1" in text and "手选的线性窗未通过检查" in text for text in record["warnings"])
    # a refused hand-picked window is not used, so it is not held against the record
    assert record["computed"]["consumption_percent"] <= 10
    assert record["evaluation"]["working_ready"]


def _plate_upload(series: dict[str, list[float]], *, blank_well: bool = True) -> dict:
    """One synthetic plate as a JSON upload: one measurement, one well per concentration."""
    times = list(range(0, 121, 15))
    concentrations = {"A1": 5, "A2": 50, "A3": 100, "A4": 200, "A5": 400}
    plate = [{"well": well, "measurement_id": "m1", "substrate_conc": value}
             for well, value in concentrations.items()]
    wells = {well: values for well, values in series.items()}
    if blank_well:
        plate.append({"well": "H1", "role": "blank"})
        wells["H1"] = [0.0] * len(times)
    return {
        "defaults": {"time_unit": "s", "conc_unit": "uM", "conversion_kind": "identity"},
        "records": [{key: value for key, value in GOOD.items()
                     if key not in ("kcat", "km", "s_max", "n_nonzero_points", "consumption_percent",
                                    "timepoints_in_window", "technical_cv_percent")}],
        "plate_map": plate,
        "time_series": {"time_unit": "s", "time": times, "wells": wells},
    }


def _mm_plate() -> dict[str, list[float]]:
    """A well-behaved plate: Vmax 3 uM/min, Km 25 uM, 0.5 uM consumed per minute at most."""
    times = list(range(0, 121, 15))
    rates = {"A1": 3.0 * 5 / 30, "A2": 3.0 * 50 / 75, "A3": 3.0 * 100 / 125,
             "A4": 3.0 * 200 / 225, "A5": 3.0 * 400 / 425}
    return {well: [round(rate * second / 60.0, 4) for second in times] for well, rate in rates.items()}


def test_an_automatic_window_refused_for_consumption_fails_the_record(lab):
    """An assay too fast for its own substrate is a property of the assay, not of a window choice."""
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    series = _mm_plate()
    series["A1"] = [0.5 * second for second in range(0, 121, 15)]   # 45 % of 5 uM every 15 s
    document = _plate_upload(series)
    files = [{"name": "plate.json", "text": json.dumps(document)}]

    def preview(forced=None):
        _, payload = call(lab, "POST", "/api/lab/preview",
                          {"campaign_id": "C1", "mode": "raw", "files": files, "forced": forced},
                          actor="lab")
        return payload["records"][0]

    record = preview()
    well = next(item for item in record["wells"] if item["well"] == "A1")
    assert well["window"]["valid"] is False and well["window"]["reason"] == "consumption_exceeded"
    assert well["chosen_by"] == "auto" and well["rate_uM_min"] is None
    assert record["computed"]["consumption_percent"] > 100
    assert not record["evaluation"]["working_ready"]
    assert "consumption_exceeded" in record["evaluation"]["reason_codes"]
    assert any("孔 A1" in text and "没有合格的线性初速窗" in text for text in record["warnings"])
    # choosing that window by hand does not make it acceptable either
    refused = preview({"A1": [0, 3]})
    assert refused["computed"]["consumption_percent"] <= 10     # the refused window is not used
    assert any("手选的线性窗未通过检查" in text for text in refused["warnings"])
    assert refused["evaluation"]["working_ready"]


def test_a_plate_without_a_blank_says_so(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    document = _plate_upload(_mm_plate(), blank_well=False)
    _, payload = call(lab, "POST", "/api/lab/preview",
                      {"campaign_id": "C1", "mode": "raw",
                       "files": [{"name": "plate.json", "text": json.dumps(document)}]}, actor="lab")
    record, = payload["records"]
    assert record["computed"]["plate"]["blank"] is None
    assert any("没有空白孔" in text for text in record["warnings"])
    assert record["evaluation"]["working_ready"]
    assert record["kcat"] == pytest.approx(0.5, rel=0.02)   # 3 uM/min over 100 nM is 0.5 s^-1


def test_window_options_arrive_as_request_numbers_and_are_applied(lab):
    """The page always sends its window options; JSON numbers are floats once parsed."""
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    files = [template_file("raw")]

    def wells(window):
        _, payload = call(lab, "POST", "/api/lab/preview",
                          {"campaign_id": "C1", "mode": "raw", "files": files, "window": window},
                          actor="lab")
        record, = payload["records"]
        return record, {well["well"]: well["window"] for well in record["wells"]}

    record, default = wells({"r2_min": 0.995, "signal_noise": 3, "max_start": 3})
    assert record["evaluation"]["working_ready"]
    record, strict = wells({"r2_min": 0.999999, "signal_noise": 3.0, "max_start": 3.0})
    assert strict["A4"]["n_points"] < default["A4"]["n_points"]     # a stricter line loses points
    record, late = wells({"r2_min": 0.995, "signal_noise": 3, "max_start": 0, "min_points": 4.0})
    assert late["A4"]["start"] == 0
    # values that are not finite numbers cannot loosen anything
    _, payload = call(lab, "POST", "/api/lab/preview",
                      {"campaign_id": "C1", "mode": "raw", "files": files,
                       "window": {"r2_min": float("nan"), "max_consumption": float("inf")}}, actor="lab")
    record, = payload["records"]
    assert {well["well"]: well["window"] for well in record["wells"]} == default


def test_an_unreadable_upload_is_refused_and_still_leaves_a_trace(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    garbage = [{"name": "plate.xlsx", "b64": base64.b64encode(b"not a workbook").decode()}]
    body = {"campaign_id": "C1", "mode": "raw", "files": garbage}
    status, payload = call(lab, "POST", "/api/lab/preview", body, actor="lab")
    assert status == 400 and "cannot read workbook" in payload["error"]
    assert lab.store.stats()["events"] == 1                  # only the campaign exists
    status, payload = call(lab, "POST", "/api/lab/submit", body, actor="lab")
    assert status == 400
    assert lab.store.stats()["records"] == 0
    with lab.store._lock:
        actions = [row["action"] for row in lab.store._db.execute("SELECT action FROM events")]
    assert "upload.rejected" in actions and "record.create" not in actions


def test_malformed_requests_are_answered_not_crashed(lab):
    assert call(lab, "GET", "/api/lab/nothing")[0] == 404
    assert call(lab, "POST", "/api/lab/meta", {})[0] == 404
    assert lab.handle("POST", "/api/lab/campaigns", {}, b"{not json", "owner")[0] == 400
    assert lab.handle("POST", "/api/lab/campaigns", {}, b"[1, 2]", "owner")[0] == 400
    assert call(lab, "POST", "/api/lab/preview", {"campaign_id": "nope", "files": []})[0] == 404
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    for body in ({"campaign_id": ""}, {"campaign_id": "C1"}, {"campaign_id": "C1", "files": "x"},
                 {"campaign_id": "C1", "files": ["x"]}, {"files": json_files(GOOD)}):
        assert call(lab, "POST", "/api/lab/preview", body)[0] == 400
    base = {"campaign_id": "C1", "mode": "raw", "files": [template_file("raw")]}
    assert call(lab, "POST", "/api/lab/preview", {**base, "window": "loose"})[0] == 400
    assert call(lab, "POST", "/api/lab/preview", {**base, "forced": {"A1": 3}})[0] == 400
    assert call(lab, "POST", "/api/lab/preview", {**base, "forced": {"A1": [0]}})[0] == 400
    assert call(lab, "POST", "/api/lab/preview", {**base, "mode": "guess"})[0] == 400


def test_annotations_and_the_integrity_check_belong_to_the_owner(lab):
    call(lab, "POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)}
    stored = call(lab, "POST", "/api/lab/submit", body, actor="lab")[1]["records"][0]
    record_id = stored["record_id"]
    evidence = {"kind": "homology", "payload": {"status": "no_hit", "hits": []}}
    assert call(lab, "POST", f"/api/lab/records/{record_id}/annotate", evidence, actor="lab")[0] == 403
    assert call(lab, "GET", "/api/lab/verify", actor="lab")[0] == 403
    status, payload = call(lab, "POST", f"/api/lab/records/{record_id}/annotate", evidence)
    assert status == 200
    assert payload["annotations"][0]["kind"] == "homology"
    assert payload["content_sha256"] == stored["content_sha256"]   # the record itself is untouched
    assert call(lab, "POST", "/api/lab/records/rec-missing/annotate", evidence)[0] == 404
    status, payload = call(lab, "GET", "/api/lab/verify")
    assert status == 200 and payload["ok"] and payload["records"] == 1


def test_the_template_and_the_field_guide_are_served(lab):
    status, payload = call(lab, "GET", "/api/lab/template", query={"mode": "raw"}, actor="lab")
    assert status == 200 and payload["filename"] == "lab-template-raw.xlsx"
    assert base64.b64decode(payload["content_b64"])[:2] == b"PK"
    status, content, media_type = lab.handle("GET", "/api/lab/template", {"mode": ["raw"],
                                                                          "download": ["1"]}, b"", "lab")
    assert status == 200 and content[:2] == b"PK" and media_type.endswith("spreadsheetml.sheet")
    assert call(lab, "GET", "/api/lab/template", query={"mode": "guess"})[0] == 400
    status, payload = call(lab, "GET", "/api/lab/fields", query={"mode": "raw"})
    assert status == 200 and "well" not in [item["header"] for item in payload["fields"]]
    assert "sequence" in payload["record_fields"]


def test_every_endpoint_the_page_calls_exists_in_the_api():
    html = (ROOT / "scripts/workbench_static/lab.html").read_text(encoding="utf-8")
    source = (ROOT / "src/biocandidate/lab/api.py").read_text(encoding="utf-8")
    served = set(re.findall(r'head == "([a-z-]+)"', source))
    for group in re.findall(r"head in \(([^)]+)\)", source):
        served.update(re.findall(r'"([a-z-]+)"', group))
    called = set(re.findall(r"/api/lab/([a-z-]+)", html))
    assert called, "the page no longer calls the laboratory API by path"
    assert called <= served, called - served


def test_the_laboratory_pages_are_self_contained():
    for name in ("lab.html", "login.html"):
        html = (ROOT / "scripts/workbench_static" / name).read_text(encoding="utf-8")
        assert re.search(r'src\s*=\s*["\']https?://', html) is None, name
        assert "<link" not in html, name


def _page_html() -> str:
    """The laboratory page as text; nothing runs its script in CI."""
    return (ROOT / "scripts/workbench_static/lab.html").read_text(encoding="utf-8")


def _page_script() -> str:
    return re.findall(r"<script>(.*?)</script>", _page_html(), flags=re.S)[0]


def test_every_element_the_page_script_addresses_exists_in_the_markup():
    """Nothing runs the page's script in CI, so its addresses are checked statically."""
    html = _page_html()
    script = _page_script()
    addressed = set(re.findall(r"(?:element\('|wire\('|getElementById\(')([a-z0-9-]+)'\)", script))
    assert {"f-campaign", "f-files", "feedback-body", "records-table"} <= addressed
    in_markup = set(re.findall(r'id="([a-z0-9-]+)"', html))
    created_at_runtime = {"btn-back", "btn-recheck", "btn-submit", "btn-see-records", "btn-continue",
                          "btn-see-ledger", "btn-ledger-refresh", "btn-ledger-catch-up",
                          "btn-models-catch-up", "ledger-group", "btn-see-retrain",
                          "btn-retrain-refresh", "btn-retrain-start", "btn-retrain-settings",
                          "rt-mode", "rt-total", "rt-new"}
    assert addressed - in_markup - created_at_runtime == set()
    # and each of those is really created by the script, not merely excused
    for name in created_at_runtime:
        assert f'id="{name}"' in script, name

    # the records filters must name the parameters the API reads
    served = set(re.findall(r'_one\(query, "([a-z_]+)"', (ROOT / "src/biocandidate/lab/api.py").read_text(encoding="utf-8")))
    keys = re.search(r"const FILTER_KEYS = \{([^}]+)\}", script).group(1)
    for key in re.findall(r": '([a-z_]+)'", keys):
        assert key in served, key


def test_reading_the_ledger_for_the_model_table_does_not_count_as_drawing_the_ledger_tab():
    """The model tab reads the ledger's numbers for its table. That left the ledger tab marked as
    drawn while nothing had been drawn, so opening it after the model tab showed an empty page."""
    script = _page_script()
    body = re.search(r"async function loadModels\(\) \{(.*?)\n\}\n", script, flags=re.S).group(1)
    assert "ledgerLoaded = true" not in body
    assert "ledgerLoaded = false" in body


# --- the server ----------------------------------------------------------------


class Server:
    def __init__(self, httpd: ThreadingHTTPServer, handler: type) -> None:
        self.httpd = httpd
        self.handler = handler
        self.port = httpd.server_address[1]

    def request(self, method: str, path: str, body=None, headers: dict | None = None):
        connection = http.client.HTTPConnection("127.0.0.1", self.port, timeout=30)
        sent = {}
        payload = None
        if body is not None:
            payload = json.dumps(body).encode("utf-8")
            sent["Content-Type"] = "application/json"
        sent.update(headers or {})
        try:
            connection.request(method, path, body=payload, headers=sent)
            response = connection.getresponse()
            data = response.read()
            head = {name.lower(): value for name, value in response.getheaders()}
            parsed = json.loads(data) if "json" in head.get("content-type", "") else data
            return response.status, head, parsed
        finally:
            connection.close()

    def raw(self, method: str, path: str, body: bytes, headers: dict):
        """A request with full control over its headers, ``Host`` included."""
        connection = http.client.HTTPConnection("127.0.0.1", self.port, timeout=30)
        try:
            connection.putrequest(method, path, skip_host=True, skip_accept_encoding=True)
            for name, value in headers.items():
                connection.putheader(name, value)
            connection.putheader("Content-Length", str(len(body)))
            connection.endheaders(body)
            response = connection.getresponse()
            data = response.read()
            head = {name.lower(): value for name, value in response.getheaders()}
            return response.status, head, data
        finally:
            connection.close()


@pytest.fixture()
def server(tmp_path):
    root = tmp_path / "repo"
    (root / "artifacts").mkdir(parents=True)

    class Handler(workbench.WorkbenchHandler):
        # a subclass, so that what this fixture sets never reaches another test
        pass

    Handler.root = root
    Handler.cache = workbench.ModelCache(root, device="cpu")
    Handler.lab_root = root / "artifacts" / "lab-intake"
    Handler.lab = None
    Handler.access = None
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        yield Server(httpd, Handler)
    finally:
        httpd.shutdown()
        httpd.server_close()
        thread.join(timeout=10)


def test_pages_are_served_with_a_content_security_policy(server):
    for path, source in (("/", workbench.INDEX_PATH), ("/lab", workbench.LAB_PATH),
                         ("/login", workbench.LOGIN_PATH)):
        status, head, body = server.request("GET", path)
        assert status == 200 and body == source.read_bytes(), path
        assert head["content-type"].startswith("text/html")
        assert "frame-ancestors 'none'" in head["content-security-policy"]
        assert head["x-content-type-options"] == "nosniff"
    status, head, payload = server.request("GET", "/api/health")
    assert status == 200 and payload["status"] == "ok" and payload["device"] == "cpu"
    status, _, payload = server.request("GET", "/nope")
    assert status == 404 and "no route" in payload["error"]


def test_a_local_server_is_the_owner_and_carries_an_upload_from_file_to_record(server):
    status, _, payload = server.request("GET", "/api/auth/role")
    assert (status, payload) == (200, {"role": "owner", "lan": False, "labels": payload["labels"]})
    status, _, payload = server.request("POST", "/api/auth/login", {"key": "anything"})
    assert status == 200 and payload["role"] == "owner"

    status, _, payload = server.request("POST", "/api/lab/campaigns",
                                        {"campaign_id": "C1", "program": "hda_specialist"})
    assert status == 201
    body = {"campaign_id": "C1", "mode": "raw", "files": [template_file("raw")]}
    status, _, payload = server.request("POST", "/api/lab/preview", body)
    assert status == 200 and payload["stored"] is False
    record, = payload["records"]
    assert record["evaluation"]["working_ready"] and record["kcat"] > 0
    status, _, payload = server.request("POST", "/api/lab/submit", body)
    assert status == 201 and payload["records"][0]["record_id"].startswith("rec-")
    status, _, payload = server.request("GET", "/api/lab/records?campaign_id=C1")
    assert status == 200 and len(payload["records"]) == 1
    assert payload["records"][0]["attachments"][0]["name"] == "lab-template-raw.xlsx"

    # the template downloads as a file, and an attachment never renders inline
    status, head, content = server.request("GET", "/api/lab/template?mode=fitted&download=1")
    assert status == 200 and content[:2] == b"PK"
    assert 'attachment; filename="lab-template-fitted.xlsx"' in head["content-disposition"]
    digest = payload["records"][0]["attachments"][0]["sha256"]
    status, head, content = server.request("GET", f"/api/lab/attachments/{digest}")
    assert status == 200 and content[:2] == b"PK"
    assert head["content-disposition"].startswith("attachment;")
    assert "filename*=UTF-8''lab-template-raw.xlsx" in head["content-disposition"]
    assert head["content-type"] == "application/octet-stream"


def test_a_submission_is_stored_even_when_no_working_model_can_run(server):
    """The server's repository here holds no prior, so nothing can be scored — and nothing is lost."""
    server.request("POST", "/api/lab/campaigns",
                   {"campaign_id": "C1", "program": "hda_specialist"})
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)}
    status, _, payload = server.request("POST", "/api/lab/submit", body)
    assert status == 201
    assert payload["records"][0]["scoring"]["status"] == "pending"
    assert "不存在" in payload["scoring"]["error"] and "已入库" in payload["scoring"]["message"]
    status, _, payload = server.request("GET", "/api/lab/models")
    assert payload["configured"] is True and payload["available"] is False
    assert payload["active"] is None and payload["waiting"] == 1
    status, _, payload = server.request("GET", "/api/lab/ledger")
    assert payload["n"] == 0 and payload["overall"] is None and payload["models"]["waiting"] == 1
    status, _, payload = server.request("POST", "/api/lab/score-pending", {})
    assert status == 200 and payload["scored"] == [] and "不存在" in payload["error"]


PRIOR = ROOT / "artifacts/full-homology-baseline/best.pt"
needs_model = pytest.mark.skipif(
    PRIOR.is_file() is False or importlib.util.find_spec("torch") is None,
    reason="the frozen prior under gitignored artifacts/ and torch are required")


@pytest.fixture()
def live_server(tmp_path):
    """The server against the real repository, so the frozen prior is reachable."""
    class Handler(workbench.WorkbenchHandler):
        pass

    Handler.root = ROOT
    Handler.cache = workbench.ModelCache(ROOT, device="cpu")
    Handler.lab_root = tmp_path / "lab-intake"       # the store itself stays throwaway
    Handler.lab = None
    Handler.access = None
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        yield Server(httpd, Handler)
    finally:
        httpd.shutdown()
        httpd.server_close()
        thread.join(timeout=10)


@needs_model
def test_the_frozen_prior_scores_a_submission_through_the_server(live_server):
    digest = hashlib.sha256(PRIOR.read_bytes()).hexdigest()
    live_server.request("POST", "/api/lab/campaigns", {"campaign_id": "C1", "program": "hda_specialist"})
    body = {"campaign_id": "C1", "mode": "fitted", "files": json_files(GOOD)}
    status, _, payload = live_server.request("POST", "/api/lab/submit", body)
    assert status == 201
    record, = payload["records"]
    scoring = record["scoring"]
    assert scoring["status"] == "scored"
    assert scoring["model"] == {"version": "v0", "path": "artifacts/full-homology-baseline/best.pt",
                                "sha256": digest}
    assert -3 < scoring["prediction_log10"] < 4 and scoring["sigma_log10"] > 0
    # the same number the workbench page would give for the same input
    row, = workbench.parse_candidates([{
        "candidate_id": record["record_id"], "sequence": GOOD["sequence"],
        "substrate_smiles": GOOD["substrate_smiles"], "substrate_name": GOOD["substrate_name"],
        "organism": GOOD["organism"], "reaction": ""}])
    direct = workbench.run_prediction(workbench.ModelCache(ROOT, device="cpu"),
                                      "artifacts/full-homology-baseline/best.pt", [row], None)
    assert scoring["prediction_log10"] == pytest.approx(
        direct["predictions"][0]["tasks"]["log10_kcat"]["mean"], abs=1e-5)
    assert scoring["sigma_log10"] == pytest.approx(
        direct["predictions"][0]["tasks"]["log10_kcat"]["standard_deviation"], abs=1e-5)
    assert scoring["residual_log10"] == pytest.approx(record["log10_kcat"] - scoring["prediction_log10"])
    assert scoring["z"] == pytest.approx(scoring["residual_log10"] / scoring["sigma_log10"])
    # the prior's own idea of its error, as recorded in the checkpoint
    reference = payload["scoring"]["model"]["reference"]
    assert reference["n"] > 0 and reference["rmse_log10"] > 0 and reference["split"] == "validation"
    # the same file again is not predicted again
    status, _, payload = live_server.request("POST", "/api/lab/submit", body)
    assert payload["scoring"]["scored"] == [] and payload["records"][0]["scoring"] == scoring

    status, _, payload = live_server.request("GET", "/api/lab/ledger")
    assert payload["n"] == 1 and payload["overall"]["uncertainty"]["n"] == 1
    assert payload["overall"]["rmse_log10"] == pytest.approx(abs(scoring["residual_log10"]), abs=1e-3)
    status, _, payload = live_server.request("GET", "/api/lab/models")
    assert payload["available"] is True and payload["active"]["version"] == "v0"
    assert payload["history"][0]["scored"] == 1 and payload["waiting"] == 0


@needs_model
def test_a_locked_benchmark_upload_is_never_scored_by_the_real_model(live_server):
    live_server.request("POST", "/api/lab/campaigns", {"campaign_id": "POOL", "program": "temporal_pool"})
    body = {"campaign_id": "POOL", "mode": "fitted", "files": json_files(GOOD)}
    status, _, payload = live_server.request("POST", "/api/lab/submit", body)
    assert status == 201
    assert payload["scoring"]["scored"] == [] and payload["scoring"]["model"] is None
    assert payload["records"][0]["scoring"]["status"] == "locked"
    assert "基准锁定" in payload["scoring"]["skipped"][payload["records"][0]["record_id"]]
    status, _, payload = live_server.request("GET", "/api/lab/ledger")
    assert payload["n"] == 0 and payload["scored_total"] == 0


def test_oversized_bodies_are_refused_with_an_answer_the_client_can_read(server, monkeypatch):
    monkeypatch.setattr(workbench, "WORKBENCH_BODY_LIMIT", 1_000)
    monkeypatch.setattr(workbench, "LAB_BODY_LIMIT", 2_000)
    status, _, _ = server.request("POST", "/api/lab/campaigns",
                                  {"campaign_id": "C1", "program": "hda_specialist"})
    assert status == 201
    padding = {"note": "x" * 5_000}
    status, _, payload = server.request("POST", "/api/predict", {"candidates": [], **padding})
    assert status == 413 and "the limit is 1000 bytes" in payload["error"]
    status, _, payload = server.request("POST", "/api/lab/preview", {**padding, "campaign_id": "C1"})
    assert status == 413 and "the limit is 2000 bytes" in payload["error"]
    # a body under the limit still reaches its handler
    status, _, payload = server.request("POST", "/api/lab/preview", {"campaign_id": "C1"})
    assert status == 400 and "没有收到文件" in payload["error"]


def test_a_lan_bound_server_needs_a_login_and_keeps_the_owner_powers_for_the_owner(server, monkeypatch):
    monkeypatch.setattr(workbench.time, "sleep", lambda seconds: None)
    server.handler.access = auth.AccessControl({"owner": OWNER_KEY, "lab": LAB_KEY}, lan=True,
                                               session_seconds=60)
    # nothing is reachable without a session except the login page and its API
    status, head, _ = server.request("GET", "/lab")
    assert status == 302 and head["location"] == "/login"
    status, _, _ = server.request("GET", "/")
    assert status == 302
    status, _, payload = server.request("GET", "/api/lab/meta")
    assert status == 401 and payload["login"] == "/login"
    status, _, _ = server.request("GET", "/api/models")
    assert status == 401
    status, _, payload = server.request("POST", "/api/lab/campaigns", {"campaign_id": "X"})
    assert status == 401
    status, _, page = server.request("GET", "/login")
    assert status == 200 and b"/api/auth/login" in page
    status, _, payload = server.request("GET", "/api/auth/role")
    assert (status, payload["role"], payload["lan"]) == (200, None, True)

    # a wrong key is refused; the lab key opens a lab session
    status, _, payload = server.request("POST", "/api/auth/login", {"key": "guess"})
    assert status == 401 and "钥匙" in payload["error"]
    status, head, payload = server.request("POST", "/api/auth/login", {"key": LAB_KEY})
    assert status == 200 and payload["role"] == "lab"
    lab_cookie = head["set-cookie"].split(";")[0]
    assert "HttpOnly" in head["set-cookie"] and "SameSite=Strict" in head["set-cookie"]
    as_lab = {"Cookie": lab_cookie}

    status, _, payload = server.request("GET", "/api/lab/meta", headers=as_lab)
    assert status == 200 and payload["actor"] == "lab"
    status, head, _ = server.request("GET", "/lab", headers=as_lab)
    assert status == 200 and head["content-type"].startswith("text/html")
    # ...which stops at the laboratory: no prediction, no governance, no campaigns
    status, _, _ = server.request("GET", "/api/models", headers=as_lab)
    assert status == 403
    status, _, _ = server.request("POST", "/api/predict", {"model": "x", "candidates": []}, headers=as_lab)
    assert status == 403
    status, _, payload = server.request("POST", "/api/lab/campaigns",
                                        {"campaign_id": "X", "program": "hda_specialist"}, headers=as_lab)
    assert status == 403 and "owner" in payload["error"]
    status, head, _ = server.request("GET", "/")
    assert status == 302 and head["location"] == "/login"  # no cookie sent with this request

    # the owner creates the campaign; the experimenter uploads into it
    status, head, payload = server.request("POST", "/api/auth/login", {"key": OWNER_KEY})
    assert status == 200 and payload["role"] == "owner"
    as_owner = {"Cookie": head["set-cookie"].split(";")[0]}
    status, _, _ = server.request("POST", "/api/lab/campaigns",
                                  {"campaign_id": "C1", "program": "hda_specialist"}, headers=as_owner)
    assert status == 201
    body = {"campaign_id": "C1", "mode": "rates", "files": [template_file("rates")]}
    status, _, payload = server.request("POST", "/api/lab/submit", body, headers=as_lab)
    assert status == 201 and payload["records"][0]["created_by"] == "lab"
    status, _, payload = server.request("GET", "/api/lab/records", headers=as_lab)
    assert status == 200 and len(payload["records"]) == 1
    status, _, _ = server.request("GET", "/api/lab/verify", headers=as_lab)
    assert status == 403
    status, _, payload = server.request("GET", "/api/lab/verify", headers=as_owner)
    assert status == 200 and payload["ok"] and payload["records"] == 1

    # logging out ends the session
    status, _, _ = server.request("POST", "/api/auth/logout", {}, headers=as_lab)
    assert status == 200
    status, _, _ = server.request("GET", "/api/lab/meta", headers=as_lab)
    assert status == 401
    status, _, _ = server.request("GET", "/api/lab/meta", headers=as_owner)
    assert status == 200


def test_foreign_hosts_and_cross_origin_writes_are_refused_even_locally(server):
    status, _, body = server.raw("GET", "/", b"", {"Host": "evil.example:8808"})
    assert status == 403 and b"not allowed" in body
    status, _, body = server.raw("GET", "/", b"", {"Host": f"localhost:{server.port}"})
    assert status == 200
    body = json.dumps({"campaign_id": "C1", "program": "hda_specialist"}).encode("utf-8")
    headers = {"Host": f"127.0.0.1:{server.port}", "Content-Type": "application/json"}
    status, _, _ = server.raw("POST", "/api/lab/campaigns", body,
                              {**headers, "Origin": "http://evil.example"})
    assert status == 403
    status, _, _ = server.raw("POST", "/api/lab/campaigns", body, {**headers, "Origin": "null"})
    assert status == 403
    status, _, _ = server.raw("POST", "/api/lab/campaigns", body,
                              {**headers, "Origin": f"http://127.0.0.1:{server.port}"})
    assert status == 201
    # a GET from another site carries no Origin and is refused by the Host check alone
    status, _, _ = server.raw("GET", "/api/lab/records", b"", {"Host": f"127.0.0.1:{server.port}",
                                                              "Origin": "http://evil.example"})
    assert status == 200


def test_attachment_names_are_quoted_before_they_reach_a_header():
    headers = dict(workbench._attachment_headers('板图 "1"\r\nX-Injected: yes.xlsx'))
    disposition = headers["Content-Disposition"]
    assert "\r" not in disposition and "\n" not in disposition
    assert disposition.startswith("attachment; filename=")
    assert "filename*=UTF-8''" in disposition
    assert dict(workbench._attachment_headers("plain.csv"))["Content-Disposition"] == (
        'attachment; filename="plain.csv"; filename*=UTF-8\'\'plain.csv')
