"""Tests for the staging bundle a person hands to the governed admission process.

The bundle must be readable by the frozen normalized-kinetics reader and
must carry nothing it should not: no record from the locked lane, no record
that fails its gates, no prediction or residual. What is left out has to be
listed with the reason.

中文：交给正式准入流程的暂存包测试。包必须能被冻结的规范化动力学读取器读回，并且
不带不该带的东西：没有基准锁定的记录、没有未过门槛的记录、没有预测与残差。被排除的
记录必须连同原因列出。
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from biocandidate.lab import export
from biocandidate.lab.api import LabApi
from biocandidate.lab.scoring import Scorer
from biocandidate.lab.store import LabStore

from test_lab_api import call
from test_lab_checks import GOOD
from test_lab_retrain import FakeModel, sequence
from test_lab_store import _submit

PRIOR = Path("artifacts/full-homology-baseline/best.pt")


@pytest.fixture()
def world(tmp_path):
    """A repository holding only the prior, a store with a learning and a locked campaign."""
    repo = tmp_path / "repo"
    (repo / PRIOR).parent.mkdir(parents=True)
    (repo / PRIOR).write_bytes(b"the frozen prior, as bytes")
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "pilot", "owner")
    keeper.create_campaign("BENCH", "temporal_pool", None, "benchmark", "owner")
    scorer = Scorer(keeper, FakeModel(), repo_root=repo)
    add(keeper, scorer, 3)
    yield SimpleNamespace(store=keeper, root=tmp_path / "lab-intake", scorer=scorer)
    keeper.close()


def add(keeper: LabStore, scorer: Scorer | None, count: int, start: int = 0,
        campaign: str = "LEARN", **overrides) -> list[dict]:
    """Store records in a campaign; scored by the model when one is given."""
    views = _submit(keeper, [
        {"measurement_id": f"m{start + index}", "construct_id": f"C{start + index}",
         "sequence": sequence(start + index), **overrides} for index in range(count)],
        campaign=campaign)
    if scorer is not None and campaign != "BENCH":
        scorer.score(views)
    return views


def unpack(content: bytes) -> dict[str, bytes]:
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        assert archive.testzip() is None
        return {name: archive.read(name) for name in archive.namelist()}


# --- what goes in and what stays out -------------------------------------------------------


def test_the_bundle_holds_three_files_and_reads_back_through_the_frozen_reader(world):
    pytest.importorskip("torch")
    from biocandidate.data import read_normalized_kinetics_jsonl

    content, name = export.build(world.store)
    assert name.startswith("lab-staging-all-") and name.endswith(".zip")
    files = unpack(content)
    assert sorted(files) == ["CHECKLIST_CN.md", "kinetics.jsonl", "manifest.json"]
    rows = [json.loads(line) for line in files["kinetics.jsonl"].decode("utf-8").splitlines()]
    assert len(rows) == 3 and all(row["schema_version"] == 1 for row in rows)
    # the frozen reader accepts every row, and the labels are the stored ones
    path = Path(world.root) / "check.jsonl"
    path.write_bytes(files["kinetics.jsonl"])
    records = read_normalized_kinetics_jsonl(path).records
    assert len(records) == 3
    stored = {view["record"]["measurement_id"]: view for view in world.store.list_records()}
    for row, record in zip(rows, records):
        view = stored[row["labels"]["log10_kcat"]["provenance"]["measurement_id"]]
        assert record.log10_kcat == pytest.approx(view["log10_kcat"])
        assert record.sequence == view["record"]["sequence"] and record.substrate_smiles == "CCCCCO"
        assert record.log10_km == pytest.approx(math.log10(GOOD["km"] * 1e-6))
        assert record.kinetic_label_metadata[0].canonical_unit == "log10(s^-1)"
        provenance = row["labels"]["log10_kcat"]["provenance"]
        assert provenance["lab_store_record_id"] == view["record_id"]
        assert provenance["content_sha256"] == view["content_sha256"]
        assert row["source_dataset"] == "lab-intake:LEARN" and row["candidate_id"] == view["record_id"]


def test_locked_unusable_and_unscored_records_are_left_out_and_listed(world):
    add(world.store, world.scorer, 1, start=20, campaign="BENCH")                # locked
    add(world.store, world.scorer, 1, start=21, consumption_percent=60)          # fails a gate
    add(world.store, world.scorer, 1, start=22, status="not_detected", kcat=None,
        reason="no activity")                                                    # no label
    waiting = add(world.store, None, 1, start=23)                                 # never scored
    report = export.collect(world.store)
    assert len(report["rows"]) == 3 and report["locked"] == 1
    reasons = {item["measurement_id"]: item["reason"] for item in report["excluded"]}
    assert set(reasons) == {"m21", "m22", "m23"}
    assert reasons["m21"].startswith("未通过工作模型门槛")
    assert "没有 kcat" in reasons["m22"] and "尚未打分" in reasons["m23"]
    assert waiting[0]["scoring"]["status"] == "pending"
    files = unpack(export.build(world.store)[0])
    text = files["CHECKLIST_CN.md"].decode("utf-8")
    assert "基准锁定（locked）的记录 1 条" in text
    for measurement, reason in reasons.items():
        assert f"{measurement}（LEARN）：{reason}" in text
    manifest = json.loads(files["manifest.json"])
    assert manifest["counts"] == {"rows": 3, "excluded": 3, "locked_left_out": 1, "with_homology": 0}
    assert manifest["store"]["verified"] is True and manifest["store"]["events"] > 0
    assert manifest["kinetics_sha256"] == hashlib.sha256(files["kinetics.jsonl"]).hexdigest()
    # nothing of the working model's bookkeeping, and nothing from the locked lane
    rows = files["kinetics.jsonl"].decode("utf-8")
    assert "residual" not in rows and "prediction" not in rows and "m20" not in rows


def test_a_campaign_can_be_exported_on_its_own(world):
    world.store.create_campaign("SECOND", "hda_specialist", "learning", "", "owner")
    add(world.store, world.scorer, 2, start=30, campaign="SECOND")
    everything = export.collect(world.store)
    one = export.collect(world.store, "SECOND")
    assert len(everything["rows"]) == 5 and len(one["rows"]) == 2
    assert {row["source_dataset"] for row in one["rows"]} == {"lab-intake:SECOND"}
    assert export.build(world.store, "SECOND")[1].startswith("lab-staging-SECOND-")


def test_the_checklist_counts_what_the_provenance_gate_still_misses(world):
    add(world.store, world.scorer, 1, start=40, measurement_article_doi="", dataset_url="")
    report = export.collect(world.store)
    assert report["missing_sources"]["measurement_article_doi"] == 1
    assert report["missing_sources"]["dataset_url"] == 1
    assert report["missing_sources"]["publication_date"] == 0      # GOOD carries the other two
    text = unpack(export.build(world.store)[0])["CHECKLIST_CN.md"].decode("utf-8")
    assert "`measurement_article_doi`（首次测量文章的 DOI）：缺 1 条" in text
    assert "finalize" in text and "不是**正式准入" in text


def test_an_empty_store_makes_an_empty_bundle_that_says_so(tmp_path):
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "", "owner")
    files = unpack(export.build(keeper)[0])
    assert files["kinetics.jsonl"] == b""
    assert json.loads(files["manifest.json"])["counts"]["rows"] == 0
    assert "被排除的记录 0 条" in files["CHECKLIST_CN.md"].decode("utf-8")
    keeper.close()


# --- the API ---------------------------------------------------------------------------------


def test_the_api_serves_the_bundle_as_a_zip_to_any_signed_in_role(world):
    api = LabApi(world.root, store=world.store)
    for actor in ("owner", "lab"):
        status, payload, content_type = api.handle("GET", "/api/lab/export", {}, b"", actor)
        assert status == 200 and content_type == "application/zip"
        assert len(unpack(payload)) == 3
    status, payload, _ = api.handle("GET", "/api/lab/export", {"campaign_id": ["SECOND"]}, b"", "owner")
    assert status == 200 and json.loads(unpack(payload)["manifest.json"])["counts"]["rows"] == 0
    status, payload = call(api, "POST", "/api/lab/export", {})
    assert status == 404                                  # nothing to write: it is a download
