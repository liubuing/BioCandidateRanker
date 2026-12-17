"""Tests for the append-only laboratory store.

The store's one promise is that nothing is silently rewritten: a measurement
keeps the bytes it arrived with, every change is a chained event, and
``verify`` notices a record or an event edited after the fact. Its second
promise is that a record's standing follows the evidence: a third batch turns
the batch gate green without anyone touching the earlier rows.

中文：实验室只追加存储测试：测量内容不被悄悄改写，每次变更都是链式事件，
verify 能发现事后改动；记录的现行状态随证据更新，而无需改动早先的行。
"""

from __future__ import annotations

import json
import sqlite3

import pytest

from biocandidate.lab import checks, ingest, store as store_module
from biocandidate.lab.store import LabStore, StoreError

from test_lab_checks import GOOD

SEQUENCE = GOOD["sequence"]
HOMOLOGY_CLEAN = {"status": "no_hit", "hits": []}


def _bundle(**overrides):
    record = {**GOOD, **overrides}
    item = {"name": "manual.json", "text": json.dumps({"records": [record]})}
    upload = ingest.parse_upload([item], mode="fitted")
    bundle = ingest.build_bundles(upload, mode="fitted")[0]
    evaluation = checks.evaluate(bundle["record"], bundle, {"homology": HOMOLOGY_CLEAN})
    return upload, bundle, evaluation, ingest._file_bytes(item)


@pytest.fixture()
def lab(tmp_path):
    root = tmp_path / "lab-intake"
    keeper = LabStore(root)
    keeper.create_campaign("C1", "temporal_pool", None, "wheat protease pilot", "owner")
    yield keeper
    keeper.close()


def _submit(keeper, records, actor="lab", campaign="C1"):
    bundles, files, bodies = [], [], []
    for record in records:
        upload, bundle, _, body = _bundle(**record)
        bundles.append(bundle)
        files += upload.files
        bodies.append(body)
    # what the page does: evaluate against the store, then store what was shown
    evaluations, _, bundles = keeper.evaluate(bundles, campaign)
    return keeper.submit(bundles, evaluations, files, campaign, "fitted", actor,
                         file_bodies=bodies)


# --- campaigns ---------------------------------------------------------------


def test_a_campaign_gets_its_program_default_lane_and_refuses_duplicates(lab):
    campaign = lab.get_campaign("C1")
    assert campaign["lane"] == "locked" and campaign["program"] == "temporal_pool"
    assert campaign["default_lane"] == "locked"
    lab.create_campaign("C2", "hda_specialist", None, "", "owner")
    assert lab.get_campaign("C2")["lane"] == "learning"
    with pytest.raises(StoreError, match="已存在"):
        lab.create_campaign("C1", "hda_specialist", None, "", "owner")
    with pytest.raises(StoreError, match="未知的项目线"):
        lab.create_campaign("C3", "nonsense", None, "", "owner")
    with pytest.raises(StoreError, match="未知的数据流"):
        lab.create_campaign("C3", "hda_specialist", "sideways", "", "owner")


def test_only_the_owner_can_change_a_lane_and_the_change_is_kept(lab):
    with pytest.raises(StoreError, match="只有 owner"):
        lab.set_campaign_lane("C1", "learning", "lab")
    lab.set_campaign_lane("C1", "learning", "owner", reason="owner decided to spend the pilot")
    campaign = lab.get_campaign("C1")
    assert campaign["lane"] == "learning"
    assert campaign["lane_history"] == [{
        "ts": campaign["lane_history"][0]["ts"], "from": "locked", "to": "learning",
        "reason": "owner decided to spend the pilot", "actor": "owner",
    }]
    with pytest.raises(StoreError, match="没有变化"):
        lab.set_campaign_lane("C1", "learning", "owner")


# --- storing records ---------------------------------------------------------


def test_submit_keeps_the_record_its_feedback_and_its_files(lab):
    stored = _submit(lab, [{}])[0]
    assert stored["record"]["measurement_id"] == GOOD["measurement_id"]
    assert stored["content_sha256"] and len(stored["content_sha256"]) == 64
    assert stored["evaluation"]["status"] == "accepted"
    assert stored["evaluation_at_upload"]["status"] == "accepted"
    # the lane a record arrived under is kept beside it, not inside its content
    assert stored["lane"] == "locked" and stored["program"] == "temporal_pool"
    assert "lane" not in stored["record"]
    assert stored["attachments"] and stored["attachments"][0]["name"] == "manual.json"
    assert lab.attachment_path(stored["attachments"][0]["sha256"]).is_file()
    assert lab.stats() == {"records": 1, "by_status": {"accepted": 1},
                           "by_program": {"temporal_pool": 1}, "campaigns": 1, "events": 2,
                           "schema_version": 2}

def test_records_are_never_overwritten_by_a_later_upload(lab):
    first = _submit(lab, [{"measurement_id": "m1"}])
    second = _submit(lab, [{"measurement_id": "m2", "kcat": 7.0}])
    assert first[0]["record_id"] != second[0]["record_id"]
    with lab._lock:
        records = lab._db.execute("SELECT COUNT(*) AS n FROM records").fetchone()["n"]
    assert records == 2
    # the two uploads carried different bytes, so each has its own stored file
    assert first[0]["attachments"][0]["sha256"] != second[0]["attachments"][0]["sha256"]
    assert lab.get(first[0]["record_id"])["record"]["kcat"] == GOOD["kcat"]
    assert lab.verify()["ok"]


def test_a_submission_for_an_unknown_campaign_is_refused_before_anything_is_written(lab):
    with pytest.raises(StoreError, match="不存在"):
        _submit(lab, [{}], campaign="nope")
    assert lab.stats()["records"] == 0
    with pytest.raises(StoreError, match="没有可存入"):
        lab.submit([], [], [], "C1", "fitted", "lab")


def test_a_rejected_record_is_kept_with_its_reasons(lab):
    stored = _submit(lab, [{"measurement_id": "m1", "denominator_method": "Bradford"}])[0]
    assert stored["evaluation"]["status"] == "rejected"
    assert "denominator_missing" in stored["evaluation"]["reason_codes"]
    assert stored["log10_kcat"] is not None  # the number is kept; it just may not be used
    assert stored["evaluation"]["label_log10_kcat"] is None
    assert [view["record_id"] for view in lab.list_records(status="rejected")] == [stored["record_id"]]
    assert lab.list_records(status="accepted") == []


def test_negative_attempts_are_stored_and_listed(lab):
    stored = _submit(lab, [{"measurement_id": "m1", "kcat": None, "status": "not_detected",
                            "reason": "no detectable activity", "detection_limit": 0.02}])[0]
    assert stored["evaluation"]["status"] == "attempt"
    assert stored["kcat"] is None
    assert [view["record_id"] for view in lab.list_records(status="attempt")] == [stored["record_id"]]


def test_an_upload_that_cannot_be_read_leaves_a_trace_but_no_record(lab):
    event = lab.note_rejected_upload(
        [{"name": "plate.xlsx", "sha256": "a" * 64, "size_bytes": 12}], "C1", "raw",
        "时间序列表的第一列不是时间", "lab")
    assert event["action"] == "upload.rejected"
    assert lab.stats()["records"] == 0 and lab.stats()["events"] == 2
    assert lab.verify()["ok"]


# --- standing follows the evidence -------------------------------------------


BATCHES = [{"measurement_id": f"b{index}", "batch_id": f"batch-0{index}", "kcat": value}
           for index, value in enumerate((4.6, 5.0, 5.4), start=1)]


def _homology_clean(keeper, views):
    """Attach a passing homology pre-screen, as the MMseqs job will do."""
    return [keeper.annotation(view["record_id"], "homology", HOMOLOGY_CLEAN, "system")
            for view in views]


def test_a_third_batch_clears_the_batch_gate_for_the_earlier_records(lab):
    first = _homology_clean(lab, _submit(lab, BATCHES[:1]))[0]
    by_id = {check["id"]: check for check in first["evaluation"]["checks"]}
    assert by_id["batches.count"]["level"] == "warn"
    assert first["evaluation"]["working_ready"]
    assert not first["evaluation"]["protocol_ready"]
    _submit(lab, BATCHES[1:2])
    assert len(lab.list_records()) == 2
    _submit(lab, BATCHES[2:])
    views = {view["record"]["measurement_id"]: view
             for view in _homology_clean(lab, lab.list_records())}
    for view in views.values():
        by_id = {check["id"]: check for check in view["evaluation"]["checks"]}
        assert by_id["batches.count"]["level"] == "pass"
        assert by_id["batches.cv"]["details"]["percent"] == pytest.approx(8.0, abs=0.6)
        assert view["evaluation"]["protocol_ready"], [
            check for check in view["evaluation"]["checks"]
            if check["gates"].get("protocol") and check["level"] != "pass"]
    # what the first record was told at upload time is untouched
    assert views["b1"]["evaluation_at_upload"]["protocol_ready"] is False


def test_the_same_record_sent_again_is_reported_not_stored_twice(lab):
    """Re-uploading a corrected file must not turn its unchanged rows into duplicates."""
    first = _submit(lab, [{"measurement_id": "m1"}, {"measurement_id": "m2", "kcat": 7.0}])
    again = _submit(lab, [{"measurement_id": "m1"}, {"measurement_id": "m2", "kcat": 7.0}])
    assert [view["already_stored"] for view in first] == [None, None]
    assert [view["already_stored"] for view in again] == [view["record_id"] for view in first]
    assert [view["record_id"] for view in again] == [view["record_id"] for view in first]
    assert lab.stats()["records"] == 2 and lab.verify()["ok"]
    # only the changed row is new; the rest of the file is recognised
    fixed = _submit(lab, [{"measurement_id": "m1"}, {"measurement_id": "m2", "kcat": 7.5}])
    assert fixed[0]["already_stored"] == first[0]["record_id"]
    assert fixed[1]["already_stored"] is None
    assert lab.stats()["records"] == 3


def test_a_lane_change_does_not_make_the_same_record_a_new_one(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    lab.set_campaign_lane("C1", "learning", "owner", reason="unlocked after the final evaluation")
    again = _submit(lab, [{"measurement_id": "m1"}])[0]
    assert again["already_stored"] is not None
    assert again["lane"] == "locked"  # what it arrived as is not rewritten
    assert lab.get_campaign("C1")["lane"] == "learning"


def test_a_second_measurement_wearing_an_accepted_id_is_a_duplicate(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    second = _submit(lab, [{"measurement_id": "m1", "kcat": 7.0, "batch_id": "batch-02"}])[0]
    assert second["evaluation"]["status"] == "rejected"
    assert "duplicate_measurement" in second["evaluation"]["reason_codes"]
    # the record that was there first keeps its standing
    assert lab.list_records(status="accepted")[0]["record"]["measurement_id"] == "m1"


def test_a_rejected_row_can_be_corrected_and_sent_again_under_its_id(lab):
    rejected = _submit(lab, [{"measurement_id": "m1", "denominator_method": "Bradford"}])[0]
    assert rejected["evaluation"]["status"] == "rejected"
    corrected = _submit(lab, [{"measurement_id": "m1"}])[0]
    assert corrected["record_id"] != rejected["record_id"]
    assert corrected["evaluation"]["status"] == "accepted"
    assert "duplicate_measurement" not in corrected["evaluation"]["reason_codes"]
    assert lab.verify()["ok"]


def test_two_rows_of_one_upload_cannot_share_a_measurement_id(lab):
    stored = _submit(lab, [{"measurement_id": "m1"}, {"measurement_id": "m1", "kcat": 7.0}])
    assert stored[0]["evaluation"]["status"] == "accepted"
    assert "duplicate_measurement" in stored[1]["evaluation"]["reason_codes"]
    assert len(lab.list_records()) == 2


def test_a_record_rejected_on_its_value_is_not_evidence_of_a_batch(lab):
    """A kcat from an unsaturated assay must not help the next record reach three batches."""
    _submit(lab, BATCHES[:2])
    bad = _submit(lab, [{**BATCHES[2], "s_max": 100}])[0]  # the top concentration is below Km
    assert bad["evaluation"]["status"] == "rejected"
    assert "saturation_missing" in bad["evaluation"]["reason_codes"]
    views = [view for view in _homology_clean(lab, lab.list_records())
             if view["record"]["measurement_id"] in ("b1", "b2")]
    for view in views:
        by_id = {check["id"]: check for check in view["evaluation"]["checks"]}
        assert by_id["batches.count"]["level"] == "warn"
        assert by_id["batches.count"]["details"]["batches"] == 2


def test_a_mixed_campaign_blames_the_later_record_not_the_first(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    _submit(lab, [{"measurement_id": "m2", "ph": 8.0}])
    first, second = _homology_clean(lab, lab.list_records())
    # the first record defines the campaign's conditions and is not compared with itself
    assert "campaign.consistent" not in {c["id"] for c in first["evaluation"]["checks"]}
    assert "campaign_mixed" not in first["evaluation"]["reason_codes"]
    assert second["evaluation"]["working_ready"]
    assert not second["evaluation"]["protocol_ready"]
    assert "campaign_mixed" in second["evaluation"]["reason_codes"]


def test_a_homology_annotation_changes_the_standing_without_touching_the_record(lab):
    stored = _submit(lab, [{"measurement_id": "m1"}])[0]
    by_id = {check["id"]: check for check in stored["evaluation"]["checks"]}
    # without a pre-screen the pool record cannot be protocol-ready
    assert by_id["leakage.mmseqs"]["level"] == "not_run"
    assert stored["evaluation"]["working_ready"]
    updated = lab.annotation(stored["record_id"], "homology",
                             {"status": "hit", "hits": ["dev-17"]}, "owner")
    assert "homology_hit" in updated["evaluation"]["reason_codes"]
    assert updated["evaluation"]["working_ready"]
    assert updated["annotations"][0]["payload"] == {"status": "hit", "hits": ["dev-17"]}
    assert updated["content_sha256"] == stored["content_sha256"]


# --- integrity ---------------------------------------------------------------


def test_verify_passes_on_an_untouched_store_and_mirrors_the_journal(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    report = lab.verify()
    assert report["ok"] and report["issues"] == []
    assert report["events"] == 2 and report["records"] == 1 and len(report["head"]) == 64
    lines = [line for path in (lab.root / "journal").glob("*.jsonl")
             for line in path.read_text(encoding="utf-8").splitlines()]
    assert len(lines) == 2
    assert json.loads(lines[0])["action"] == "campaign.create"
    assert json.loads(lines[1])["action"] == "record.create"
    assert json.loads(lines[1])["prev"] == json.loads(lines[0])["hash"]


def test_verify_detects_a_record_edited_after_upload(lab):
    stored = _submit(lab, [{"measurement_id": "m1"}])[0]
    with lab._lock:
        row = lab._db.execute("SELECT payload FROM records WHERE record_id = ?",
                              (stored["record_id"],)).fetchone()
        payload = json.loads(row["payload"])
        payload["content"]["record"]["kcat"] = 99.0
        lab._db.execute("UPDATE records SET payload = ? WHERE record_id = ?",
                        (json.dumps(payload), stored["record_id"]))
    report = lab.verify()
    assert not report["ok"]
    assert any("上传后被改动" in issue for issue in report["issues"])


def test_verify_detects_an_event_rewritten(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    with lab._lock:
        row = lab._db.execute("SELECT payload FROM events WHERE seq = 2").fetchone()
        payload = json.loads(row["payload"])
        payload["working_ready"] = False  # was recorded as true
        lab._db.execute("UPDATE events SET payload = ? WHERE seq = 2",
                        (store_module.canonical_json(payload),))
    report = lab.verify()
    assert not report["ok"]
    assert any("内容与记录的哈希不符" in issue for issue in report["issues"])


def test_verify_detects_a_broken_chain_and_a_stale_journal(lab):
    _submit(lab, [{"measurement_id": "m1"}])
    with lab._lock:
        lab._db.execute("DELETE FROM events WHERE seq = 1")
    report = lab.verify()
    assert any("序号不连续" in issue for issue in report["issues"])
    assert any("未链接到前一条" in issue for issue in report["issues"])
    assert any("日志镜像" in issue for issue in report["issues"])
    assert lab.rebuild_journal() == 1
    assert not any("日志镜像" in issue for issue in lab.verify()["issues"])


def test_attachment_paths_cannot_escape_the_store(lab):
    for bad in ("../../etc/passwd", "a" * 63, "z" * 64):
        with pytest.raises(StoreError):
            lab.attachment_path(bad)
    with pytest.raises(StoreError, match="不存在"):
        lab.attachment_path("a" * 64)


def test_a_store_with_another_schema_version_is_not_opened(tmp_path):
    root = tmp_path / "other"
    LabStore(root).close()
    database = sqlite3.connect(root / "store.sqlite")
    database.execute("UPDATE meta SET value = '99' WHERE key = 'schema_version'")
    database.commit()
    database.close()
    with pytest.raises(StoreError, match="refusing to open"):
        LabStore(root)
