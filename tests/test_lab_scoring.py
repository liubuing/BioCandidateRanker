"""Tests for predict-then-learn and the error ledger.

The rule under test is an order of events, so the tests watch the order: a
record is scored once, when it is stored, by the version active at that
moment; the residual is frozen and never recomputed; a record on the locked
lane is never shown to a model at all. A fake model stands in for the working
model and records every call, so "never predicted" is a statement about what
the model was asked, not about what a page displayed.

中文：先测后学与误差账本测试。被测的是事件的顺序：记录只在入库时由当时生效的版本
打一次分；残差冻结、永不重算；基准锁定的记录从不被送去预测。用一个会记录每次调用的
假模型代替工作模型，因此「从未被预测」说的是模型被要求做什么，而不只是页面显示什么。
"""

from __future__ import annotations

import hashlib
import math
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pytest

from biocandidate.lab import ledger as ledger_module
from biocandidate.lab import scoring
from biocandidate.lab.api import LabApi
from biocandidate.lab.ledger import build, summarize
from biocandidate.lab.scoring import ModelVersion, Scorer, ScoringUnavailable
from biocandidate.lab.store import LabStore, StoreError

from test_lab_api import call, json_files
from test_lab_checks import GOOD
from test_lab_store import BATCHES, _submit

PRIOR_PATH = "artifacts/full-homology-baseline/best.pt"
NEXT_PATH = "artifacts/working-model-v001/best.pt"
#: an identity for calls straight to the store, which records but does not check it
V0 = {"version": "v0", "path": PRIOR_PATH, "sha256": "a" * 64}
UNLOCKED = {"campaign_id": "LEARN", "program": "hda_specialist"}


class FakeModel:
    """Stands in for the working model and remembers everything it was asked."""

    def __init__(self, answer=None, error: Exception | None = None, reference=None) -> None:
        self.calls: list[tuple[str, list[dict]]] = []
        self.answer = answer or (lambda row: {"prediction_log10": 1.0, "sigma_log10": 0.5})
        self.error = error
        self.reference = reference

    def __call__(self, model_path: str, rows: list[dict]) -> list[dict]:
        self.calls.append((model_path, rows))
        if self.error is not None:
            raise self.error
        return [dict(self.answer(row)) for row in rows]

    @property
    def asked(self) -> list[str]:
        """Every sequence the model was shown, in order."""
        return [row["sequence"] for _, rows in self.calls for row in rows]


@pytest.fixture()
def repo(tmp_path) -> Path:
    """A repository holding a prior and one later version, as so many bytes."""
    root = tmp_path / "repo"
    (root / PRIOR_PATH).parent.mkdir(parents=True)
    (root / PRIOR_PATH).write_bytes(b"the frozen prior, as bytes")
    (root / NEXT_PATH).parent.mkdir(parents=True)
    (root / NEXT_PATH).write_bytes(b"a fine-tuned candidate, as bytes")
    return root


@pytest.fixture()
def learn(tmp_path):
    """A store, its API, and the fake model behind it; one campaign on the learning lane."""
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "pilot", "owner")
    yield SimpleNamespace(store=keeper, root=tmp_path / "lab-intake")
    keeper.close()


def api_of(world, model: FakeModel | None, repo_root: Path | None = None) -> LabApi:
    return LabApi(world.root, store=world.store, predictor=model, repo_root=repo_root)


def scorer_of(world, model: FakeModel, repo_root: Path) -> Scorer:
    return Scorer(world.store, model, repo_root=repo_root)


# --- the store keeps the score ----------------------------------------------


def test_a_score_freezes_the_residual_of_the_stored_label(learn):
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")[0]
    scoring = learn.store.score(first["record_id"], {**V0, "prediction_log10": 0.5,
                                                     "sigma_log10": 1.2})
    label = first["log10_kcat"]
    assert scoring["status"] == "scored"
    assert scoring["residual_log10"] == pytest.approx(label - 0.5)
    assert scoring["z"] == pytest.approx((label - 0.5) / 1.2)
    assert scoring["prediction_kcat"] == pytest.approx(10 ** 0.5)
    assert scoring["measured_over_predicted"] == pytest.approx(10 ** (label - 0.5))
    assert scoring["interval95_log10"] == pytest.approx([0.5 - 1.96 * 1.2, 0.5 + 1.96 * 1.2])
    assert scoring["covered95"] is True
    view = learn.store.get(first["record_id"])
    assert view["scoring"]["z"] == scoring["z"] and view["campaign_lane"] == "learning"
    # what the caller believes the label to be counts for nothing
    assert scoring["label_log10"] == pytest.approx(label)
    assert learn.store.verify()["ok"]


def test_a_score_is_deposited_once_and_never_rewritten(learn):
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")[0]
    learn.store.score(first["record_id"], {**V0, "prediction_log10": 0.5})
    with pytest.raises(StoreError, match="已经打过分"):
        learn.store.score(first["record_id"], {"version": "v001", "path": NEXT_PATH,
                                               "sha256": "b" * 64, "prediction_log10": 9.0})
    assert learn.store.get(first["record_id"])["scoring"]["prediction_log10"] == 0.5
    assert learn.store.verify()["ok"]


def test_the_store_itself_refuses_to_score_a_locked_benchmark_record(learn):
    """The lane rule does not depend on the page or on the orchestrator remembering it."""
    learn.store.create_campaign("BENCH", "temporal_pool", None, "", "owner")    # locked by default
    locked = _submit(learn.store, [{"measurement_id": "p1"}], campaign="BENCH")[0]
    with pytest.raises(StoreError, match="基准锁定"):
        learn.store.score(locked["record_id"], {**V0, "prediction_log10": 0.5})
    assert learn.store.get(locked["record_id"])["scoring"]["status"] == "locked"
    assert learn.store.pending_scores() == []


def test_scores_need_a_label_an_existing_record_and_finite_numbers(learn):
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")[0]
    blank = _submit(learn.store, [{"measurement_id": "nodata", "status": "not_detected",
                                   "kcat": None, "reason": "nothing"}], campaign="LEARN")[0]
    with pytest.raises(StoreError, match="没有 kcat 标签"):
        learn.store.score(blank["record_id"], {**V0, "prediction_log10": 0.5})
    with pytest.raises(StoreError, match="不存在"):
        learn.store.score("rec-missing", {**V0, "prediction_log10": 0.5})
    whole = {"version": "v0", "path": PRIOR_PATH, "sha256": "a" * 64, "prediction_log10": 0.5}
    for bad in ({"prediction_log10": float("nan")}, {"prediction_log10": "x"},
                {"prediction_log10": None}, {"prediction_log10": float("inf")}):
        with pytest.raises(StoreError):
            learn.store.score(first["record_id"], {**whole, **bad})
    for missing in ("version", "path", "sha256", "prediction_log10"):
        with pytest.raises(StoreError, match=missing):
            learn.store.score(first["record_id"],
                              {key: value for key, value in whole.items() if key != missing})
    assert learn.store.get(first["record_id"])["scoring"]["status"] == "pending"


def test_records_wait_for_a_score_only_on_the_learning_lane_and_only_with_a_label(learn):
    first, second, third = _submit(learn.store, BATCHES, campaign="LEARN")
    _submit(learn.store, [{"measurement_id": "nodata", "status": "not_detected", "kcat": None,
                           "reason": "nothing"}], campaign="LEARN")
    waiting = learn.store.pending_scores()
    assert [view["record_id"] for view in waiting] == [first["record_id"], second["record_id"],
                                                       third["record_id"]]
    assert all(view["scoring"] == {"status": "pending", "reason": "已合格，等待工作模型打分。"}
               for view in waiting)
    # a negative result keeps its place in the store, but has nothing to score against
    silent = _submit(learn.store, [{"measurement_id": "nd2", "status": "inactive", "kcat": None}],
                     campaign="LEARN")[0]
    assert learn.store.get(silent["record_id"])["scoring"]["status"] == "unlabeled"
    assert len(learn.store.pending_scores()) == 3


def test_unlocking_a_campaign_puts_its_records_in_line_without_rewriting_them(learn):
    learn.store.create_campaign("BENCH", "temporal_pool", None, "", "owner")
    stored = _submit(learn.store, [{"measurement_id": "p1"}], campaign="BENCH")[0]
    assert stored["scoring"] == {
        "status": "locked",
        "reason": "这条 campaign 处于基准锁定：只反馈质控结果，不做预测，也不进入工作模型训练。"}
    learn.store.set_campaign_lane("BENCH", "learning", "owner", reason="final evaluation done")
    view = learn.store.get(stored["record_id"])
    assert view["scoring"]["status"] == "pending"
    assert view["lane"] == "locked" and view["campaign_lane"] == "learning"
    assert [item["record_id"] for item in learn.store.pending_scores()] == [stored["record_id"]]


def test_a_record_that_fails_the_working_gates_is_never_shown_to_the_model(learn, repo):
    bad = _submit(learn.store, [{"measurement_id": "bad", "denominator_method": "Bradford"}],
                  campaign="LEARN")[0]
    assert bad["log10_kcat"] is not None          # the number is kept
    assert bad["scoring"] == {"status": "ineligible",
                              "reason": "记录没有通过工作模型的门槛，数值不用于打分。"}
    # it is a candidate by lane and label, and its status is what rules it out
    assert [view["scoring"]["status"] for view in learn.store.pending_scores()] == ["ineligible"]
    model = FakeModel()
    scorer = scorer_of(learn, model, repo)
    report = scorer.score(learn.store.pending_scores())
    assert model.calls == [] and report["scored"] == []
    assert "没有通过工作模型的门槛" in report["skipped"][bad["record_id"]]
    status = scorer.status()
    assert status["waiting"] == 0 and status["ineligible"] == 1


def test_the_active_version_is_the_newest_activation_event(learn):
    assert learn.store.active_model() is None and learn.store.model_history() == []
    learn.store.activate_model({"version": "v001", "path": NEXT_PATH, "sha256": "b" * 64},
                               "accepted candidate", "owner")
    active = learn.store.active_model()
    assert (active["version"], active["sha256"], active["note"], active["actor"]) == (
        "v001", "b" * 64, "accepted candidate", "owner")
    events = learn.store.stats()["events"]
    assert learn.store.activate_model({"version": "v001", "path": NEXT_PATH, "sha256": "b" * 64},
                                      "", "system") == active
    assert learn.store.stats()["events"] == events          # the same version again writes nothing
    learn.store.activate_model({"version": "v002", "path": NEXT_PATH, "sha256": "c" * 64}, "", "system")
    assert [item["version"] for item in learn.store.model_history()] == ["v001", "v002"]
    with pytest.raises(StoreError, match="只有 owner"):
        learn.store.activate_model({"version": "v003", "path": NEXT_PATH, "sha256": "d" * 64},
                                   "", "lab")
    assert learn.store.verify()["ok"]


def test_verify_notices_a_frozen_score_edited_after_the_fact(learn):
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")[0]
    learn.store.score(first["record_id"], {**V0, "prediction_log10": 0.5, "sigma_log10": 1.2})
    assert learn.store.verify()["ok"]
    with learn.store._lock:
        learn.store._db.execute("UPDATE scores SET residual_log10 = residual_log10 + 0.5 "
                                "WHERE record_id = ?", (first["record_id"],))
    report = learn.store.verify()
    assert any("残差与它的标签或预测不符" in issue for issue in report["issues"])
    # a prediction swapped for another, with a residual made to agree, still
    # differs from what the event log recorded
    with learn.store._lock:
        learn.store._db.execute(
            "UPDATE scores SET prediction_log10 = 2.0, residual_log10 = label_log10 - 2.0 "
            "WHERE record_id = ?", (first["record_id"],))
    report = learn.store.verify()
    assert any("打分在存入后被改动" in issue for issue in report["issues"])


def test_verify_notices_a_score_whose_event_is_gone(learn):
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")[0]
    learn.store.score(first["record_id"], {**V0, "prediction_log10": 0.5})
    with learn.store._lock:
        learn.store._db.execute("DELETE FROM events WHERE action = 'record.score'")
    report = learn.store.verify()
    assert any("有打分却没有打分事件" in issue for issue in report["issues"])


# --- the orchestrator: which records reach the model -------------------------


def test_waiting_records_are_scored_together_and_the_score_names_the_model_bytes(learn, repo):
    model = FakeModel(lambda row: {"prediction_log10": 0.2, "sigma_log10": 0.8})
    stored = _submit(learn.store, BATCHES, campaign="LEARN")
    report = scorer_of(learn, model, repo).score(stored)
    assert report["scored"] == [view["record_id"] for view in stored]
    assert report["error"] is None and report["failed"] == {} and report["skipped"] == {}
    assert len(model.calls) == 1 and model.calls[0][0] == PRIOR_PATH
    assert report["model"]["version"] == "v0" and report["model"]["implicit"] is True
    assert report["model"]["sha256"] == hashlib.sha256(b"the frozen prior, as bytes").hexdigest()
    for view in stored:
        scoring = learn.store.get(view["record_id"])["scoring"]
        assert scoring["model"] == {"version": "v0", "path": PRIOR_PATH,
                                    "sha256": report["model"]["sha256"]}
        assert scoring["residual_log10"] == pytest.approx(view["log10_kcat"] - 0.2)
        assert scoring["z"] == pytest.approx((view["log10_kcat"] - 0.2) / 0.8)
    assert learn.store.verify()["ok"]


def test_nothing_on_the_locked_lane_is_ever_shown_to_the_model(learn, repo):
    model = FakeModel()
    learn.store.create_campaign("BENCH", "temporal_pool", None, "", "owner")
    learn.store.create_campaign("MIXED", "hda_specialist", "learning", "", "owner")
    locked = _submit(learn.store, [{"measurement_id": f"p{index}", "sequence": sequence}
                                   for index, sequence in enumerate(("MSTAGKVIKCK", "MSTAGKVIKCL"))],
                     campaign="BENCH")
    waiting = _submit(learn.store, [{"measurement_id": "ok1", "sequence": "MSTAGKVIKCA"}],
                      campaign="MIXED")
    rejected = _submit(learn.store, [{"measurement_id": "bad1", "sequence": "MSTAGKVIKCT",
                                      "denominator_method": "Bradford"}], campaign="MIXED")
    _submit(learn.store, [{"measurement_id": "none1", "sequence": "MSTAGKVIKCG", "kcat": None,
                           "status": "not_detected"}], campaign="MIXED")
    report = scorer_of(learn, model, repo).score(locked + waiting + rejected)
    assert report["scored"] == [waiting[0]["record_id"]]
    assert model.asked == ["MSTAGKVIKCA"]
    assert set(report["skipped"]) == {view["record_id"] for view in locked + rejected}
    for view in locked:
        assert "基准锁定" in report["skipped"][view["record_id"]]
        assert learn.store.get(view["record_id"])["scoring"]["status"] == "locked"


def test_a_preview_never_predicts_and_a_submit_scores_once(learn, repo):
    model = FakeModel()
    api = api_of(learn, model, repo)
    body = {"campaign_id": "LEARN", "mode": "fitted",
            "files": json_files({**GOOD, "sequence": "MSTAGKVIKCKAAVLWELKKP",
                                 "measurement_id": "s1"})}
    status, payload = call(api, "POST", "/api/lab/preview", body, actor="lab")
    assert status == 200 and model.calls == []
    assert "scoring" not in payload["records"][0]
    status, payload = call(api, "POST", "/api/lab/submit", body, actor="lab")
    assert status == 201
    record, = payload["records"]
    assert payload["scoring"]["scored"] == [record["record_id"]]
    assert record["scoring"]["status"] == "scored"
    assert record["scoring"]["residual_log10"] == pytest.approx(record["log10_kcat"] - 1.0)
    assert model.asked == ["MSTAGKVIKCKAAVLWELKKP"]
    # the same file again is the same record with the same frozen score
    status, payload = call(api, "POST", "/api/lab/submit", body, actor="lab")
    again, = payload["records"]
    assert again["record_id"] == record["record_id"] and payload["scoring"]["scored"] == []
    assert again["scoring"] == record["scoring"]
    assert len(model.calls) == 1


def test_a_model_that_cannot_run_leaves_the_records_waiting_for_it(learn, repo):
    broken = FakeModel(error=OSError("cuda out of memory"))
    stored = _submit(learn.store, BATCHES, campaign="LEARN")
    report = scorer_of(learn, broken, repo).score(stored)
    assert "OSError" in report["error"] and "cuda out of memory" in report["error"]
    assert report["scored"] == [] and report["model"] is None
    assert len(broken.calls) == 1
    assert [view["scoring"]["status"] for view in learn.store.pending_scores()] == ["pending"] * 3
    # later, with a model that runs, the very same records are scored
    working = FakeModel()
    scorer = scorer_of(learn, working, repo)
    status = scorer.status()
    assert status["available"] is True and status["waiting"] == 3 and status["error"] is None
    caught_up = scorer.catch_up()
    assert caught_up["scored"] == [view["record_id"] for view in stored]
    assert scorer.status()["waiting"] == 0 and learn.store.verify()["ok"]


def test_a_missing_model_file_is_reported_and_nothing_is_scored(learn, tmp_path):
    empty = tmp_path / "empty-repo"
    empty.mkdir()
    model = FakeModel()
    scorer = Scorer(learn.store, model, repo_root=empty)
    report = scorer.score(_submit(learn.store, BATCHES[:1], campaign="LEARN"))
    assert "不存在" in report["error"] and model.calls == [] and report["scored"] == []
    status = scorer.status()
    assert status == {"active": None, "available": False, "error": status["error"],
                      "waiting": 1, "ineligible": 0, "history": []}
    assert "不存在" in status["error"]
    with pytest.raises(ScoringUnavailable, match="不存在"):
        scorer.active()


def test_an_activated_version_is_used_and_its_bytes_are_checked(learn, repo):
    digest = hashlib.sha256((repo / NEXT_PATH).read_bytes()).hexdigest()
    learn.store.activate_model({"version": "v001", "path": NEXT_PATH, "sha256": digest},
                               "fine-tuned on the first 40 records", "owner")
    model = FakeModel()
    stored = _submit(learn.store, BATCHES[:1], campaign="LEARN")
    report = scorer_of(learn, model, repo).score(stored)
    assert report["model"]["version"] == "v001" and report["model"]["implicit"] is False
    assert report["model"]["since"] and model.calls[0][0] == NEXT_PATH
    assert learn.store.get(stored[0]["record_id"])["scoring"]["model"]["version"] == "v001"
    # the file replaced after activation is not the model that was activated
    (repo / NEXT_PATH).write_bytes(b"something else entirely, and longer")
    later = _submit(learn.store, [{"measurement_id": "late"}], campaign="LEARN")
    report = scorer_of(learn, model, repo).score(later)
    assert "哈希不一致" in report["error"] and len(model.calls) == 1
    assert learn.store.get(later[0]["record_id"])["scoring"]["status"] == "pending"


def test_the_history_names_every_version_that_ever_scored(learn, repo):
    scorer = scorer_of(learn, FakeModel(), repo)
    assert [item["version"] for item in scorer.history()] == ["v0"]
    first = _submit(learn.store, BATCHES[:1], campaign="LEARN")
    scorer.score(first)
    learn.store.activate_model({"version": "v001", "path": NEXT_PATH,
                                "sha256": hashlib.sha256(b"a fine-tuned candidate, as bytes").hexdigest()},
                               "accepted", "system")
    second = _submit(learn.store, BATCHES[1:2], campaign="LEARN")
    scorer.score(second)
    history = scorer.history()
    assert [(item["version"], item.get("replaced", False)) for item in history] == [
        ("v001", False), ("v0", True)]
    views = learn.store.scored_records()
    assert [view["scoring"]["model"]["version"] for view in views] == ["v0", "v001"]
    # each residual still belongs to the model that made it
    assert views[0]["scoring"]["residual_log10"] == pytest.approx(views[0]["log10_kcat"] - 1.0)


def test_row_level_failures_are_reported_and_the_other_rows_are_scored(learn, repo):
    stored = _submit(learn.store, BATCHES[:2], campaign="LEARN")
    first_id = stored[0]["record_id"]

    def answer(row):
        # every row carries the same sequence here, so tell them apart by id
        if row["candidate_id"] == first_id:
            return {"error": "substrate could not be featurized"}
        return {"prediction_log10": 1.0}

    report = scorer_of(learn, FakeModel(answer), repo).score(stored)
    assert report["scored"] == [stored[1]["record_id"]]
    assert list(report["failed"]) == [first_id]
    assert "featurized" in report["failed"][first_id]
    assert learn.store.get(first_id)["scoring"]["status"] == "pending"
    assert learn.store.get(stored[1]["record_id"])["scoring"]["status"] == "scored"

    def silent(row):
        return {"prediction_log10": None}

    report = scorer_of(learn, FakeModel(silent), repo).score(learn.store.pending_scores())
    assert report["scored"] == [] and "没有得到预测值" in report["failed"][first_id]


def test_a_predictor_that_returns_the_wrong_number_of_results_scores_nothing(learn, repo):
    stored = _submit(learn.store, BATCHES[:2], campaign="LEARN")

    def cut(model_path, rows):
        return [{"prediction_log10": 1.0}]

    report = Scorer(learn.store, cut, repo_root=repo).score(stored)
    assert "1 个结果" in report["error"] and report["scored"] == []
    assert learn.store.pending_scores()[0]["scoring"]["status"] == "pending"


def test_the_model_is_given_the_canonical_smiles_and_the_stored_sequence():
    view = {"record_id": "rec-1", "record": {
        "sequence": "MSTAGK", "substrate_smiles": "CCCCCO", "substrate_name": "1-butanol",
        "organism": "Saccharomyces cerevisiae", "ec": "1.1.1.1", "reaction": "a -> b"}}
    row = scoring.candidate(view)
    assert row == {"candidate_id": "rec-1", "sequence": "MSTAGK", "substrate_smiles": "CCCCCO",
                   "substrate_name": "1-butanol", "organism": "Saccharomyces cerevisiae",
                   "ec": "1.1.1.1", "enzyme_type": "unknown", "reaction": "a -> b"}
    # the same molecule written another way gives the same model input
    other = {**view, "record": {**view["record"], "substrate_smiles": "OCCCCC"}}
    assert scoring.candidate(other)["substrate_smiles"] == "CCCCCO"


def test_a_model_path_outside_the_repository_is_refused(learn, repo):
    learn.store.activate_model({"version": "v9", "path": "../../elsewhere/best.pt",
                                "sha256": "f" * 64}, "", "owner")
    scorer = scorer_of(learn, FakeModel(), repo)
    report = scorer.score(_submit(learn.store, BATCHES[:1], campaign="LEARN"))
    assert "不在仓库内" in report["error"]


# --- the error ledger --------------------------------------------------------


def test_summarize_reports_error_bias_and_whether_the_uncertainty_held():
    rows = [{"residual_log10": 1.0, "z": 2.0, "sigma_log10": 0.5},
            {"residual_log10": -1.0, "z": -2.0, "sigma_log10": 0.5},
            {"residual_log10": 2.0, "z": 4.0, "sigma_log10": 0.5},
            {"residual_log10": 0.5, "z": None, "sigma_log10": None}]
    summary = summarize(rows)
    assert summary["n"] == 4
    assert summary["rmse_log10"] == pytest.approx(1.25, abs=1e-4)      # sqrt of the mean square
    assert summary["mae_log10"] == pytest.approx(1.125, abs=1e-4)
    assert summary["bias_log10"] == pytest.approx(0.625, abs=1e-4)     # the model under-predicts
    assert summary["median_abs_log10"] == pytest.approx(1.0)
    assert summary["bias_factor"] == pytest.approx(10 ** 0.625, abs=0.01)
    assert summary["uncertainty"]["n"] == 3
    assert summary["uncertainty"]["z_rmse"] == pytest.approx(math.sqrt(24 / 3), abs=1e-4)
    # |z| is 2, 2 and 4: inside the 99 % bound (2.576) for two of them, outside 95 % and 68 %
    assert summary["uncertainty"]["coverage"] == {"68": 0.0, "95": 0.0, "99": 0.6667}
    assert summarize([]) is None
    blind = summarize([{"residual_log10": 0.3, "z": None, "sigma_log10": None}])
    assert blind["uncertainty"] is None and blind["rmse_factor"] == pytest.approx(10 ** 0.3, abs=0.01)


def _view(record_id, residual, *, ready=True, **fields):
    return {"record_id": record_id, "evaluation": {"working_ready": ready},
            "scoring": {"model": {"version": fields.get("version", "v0")}, "scored_at": "2026-12-06T00:00:00+00:00",
                        "prediction_log10": 1.0, "label_log10": 1.0 + residual,
                        "residual_log10": residual, "z": None, "sigma_log10": None},
            "program": fields.get("program", "hda_specialist"), "campaign_id": fields.get("campaign", "C1"),
            "record": {"measurement_id": record_id, "construct_id": fields.get("construct", "ADH-1"),
                       "substrate_name": fields.get("substrate", "1-butanol"), "organism": "yeast",
                       "input_level": fields.get("input_level", "fitted")}}


def test_the_ledger_groups_the_frozen_scores_and_counts_what_it_leaves_out():
    views = [_view("a", 0.5), _view("b", -0.5), _view("c", 1.5, construct="ADH-2"),
             _view("d", 9.0, ready=False)]          # scored once, no longer usable
    report = build(SimpleNamespace(scored_records=lambda: views))
    assert report["n"] == 3 and report["scored_total"] == 4 and report["excluded_not_ready"] == 1
    assert report["overall"]["rmse_log10"] == pytest.approx(math.sqrt((0.25 + 0.25 + 2.25) / 3), abs=1e-4)
    assert report["overall"]["bias_log10"] == pytest.approx(0.5, abs=1e-4)
    assert [(row["key"], row["n"]) for row in report["groups"]["construct"]] == [("ADH-1", 2), ("ADH-2", 1)]
    assert [(row["key"], row["n"]) for row in report["groups"]["version"]] == [("v0", 3)]
    assert [point["record_id"] for point in report["points"]] == ["a", "b", "c"]
    assert set(report["groups"]) == set(ledger_module.GROUPS)
    assert report["excluded_not_ready"] == 1 and "受冻结协议" in report["claim_boundary"]
    # every grouping resolves to a real value: a missing field would show as
    # one group of everything under an empty name
    expected = {
        "version": [("v0", 3)], "program": [("hda_specialist", 3)], "campaign": [("C1", 3)],
        "substrate": [("1-butanol", 3)], "construct": [("ADH-1", 2), ("ADH-2", 1)],
        "organism": [("yeast", 3)], "input_level": [("fitted", 3)], "family": [("（无家族编号）", 3)],
    }
    for name, rows in expected.items():
        assert [(row["key"], row["n"]) for row in report["groups"][name]] == rows, name
    assert report["points"][0]["campaign"] == "C1" and report["points"][0]["campaign_id"] == "C1"
    assert report["points"][0]["scored_at"] == "2026-12-06T00:00:00+00:00"


def test_an_empty_ledger_says_so_instead_of_showing_zeros():
    report = build(SimpleNamespace(scored_records=lambda: []))
    assert report["n"] == 0 and report["overall"] is None
    assert all(report["groups"][name] == [] for name in ledger_module.GROUPS)


def test_the_ledger_of_a_real_store_separates_the_versions(learn, repo):
    model = FakeModel(lambda row: {"prediction_log10": 1.0, "sigma_log10": 0.5})
    scorer = scorer_of(learn, model, repo)
    first = _submit(learn.store, BATCHES[:2], campaign="LEARN")
    scorer.score(first)
    learn.store.activate_model({"version": "v001", "path": NEXT_PATH,
                                "sha256": hashlib.sha256(b"a fine-tuned candidate, as bytes").hexdigest()},
                               "accepted", "system")
    second = _submit(learn.store, BATCHES[2:], campaign="LEARN")
    scorer.score(second)
    report = build(learn.store)
    assert report["n"] == 3 and report["excluded_not_ready"] == 0
    by_version = {row["key"]: row for row in report["groups"]["version"]}
    assert by_version["v0"]["n"] == 2 and by_version["v001"]["n"] == 1
    # every residual is "the stored label minus what the model said", per version
    for point in report["points"]:
        assert point["residual_log10"] == pytest.approx(point["measured_log10"] - point["predicted_log10"])
    assert report["overall"]["uncertainty"]["coverage"]["95"] == 1.0


# --- the endpoints -----------------------------------------------------------


def test_the_endpoints_expose_the_lineage_the_waiting_count_and_the_ledger(learn, repo):
    model = FakeModel()
    api = api_of(learn, model, repo)
    stored = _submit(learn.store, BATCHES[:2], campaign="LEARN")
    status, payload = call(api, "GET", "/api/lab/models", actor="lab")
    assert status == 200 and payload["configured"] is True and payload["available"] is True
    assert payload["active"]["version"] == "v0" and payload["waiting"] == 2
    assert [item["version"] for item in payload["history"]] == ["v0"]
    status, payload = call(api, "POST", "/api/lab/score-pending", {}, actor="lab")
    assert status == 200 and payload["scored"] == [view["record_id"] for view in stored]
    assert payload["message"] is None
    assert call(api, "POST", "/api/lab/score-pending", {}, actor="lab")[1]["scored"] == []
    status, payload = call(api, "GET", "/api/lab/ledger", actor="lab")
    assert status == 200 and payload["n"] == 2
    assert payload["models"]["active"]["version"] == "v0"
    assert payload["groups"]["version"][0]["key"] == "v0"
    status, payload = call(api, "GET", "/api/lab/meta", actor="lab")
    assert payload["scoring"]["waiting"] == 0 and payload["scoring"]["configured"] is True


def test_without_a_model_records_are_stored_and_say_they_are_waiting(tmp_path):
    keeper = LabStore(tmp_path / "lab-intake")
    api = LabApi(tmp_path / "lab-intake", store=keeper)
    try:
        call(api, "POST", "/api/lab/campaigns", {"campaign_id": "LEARN", "program": "hda_specialist"})
        status, payload = call(api, "POST", "/api/lab/submit",
                               {"campaign_id": "LEARN", "mode": "fitted",
                                "files": json_files(GOOD)}, actor="lab")
        assert status == 201 and payload["scoring"] is None
        assert payload["records"][0]["scoring"]["status"] == "pending"
        status, payload = call(api, "GET", "/api/lab/models")
        assert payload["configured"] is False and payload["active"] is None
        assert "没有接入工作模型" in payload["error"]
        assert call(api, "POST", "/api/lab/score-pending", {})[0] == 409
    finally:
        keeper.close()


def test_a_scoring_failure_is_reported_in_words_next_to_the_stored_records(learn, repo):
    api = api_of(learn, FakeModel(error=RuntimeError("weights are corrupt")), repo)
    status, payload = call(api, "POST", "/api/lab/submit",
                           {"campaign_id": "LEARN", "mode": "fitted", "files": json_files(GOOD)},
                           actor="lab")
    assert status == 201                                   # the upload itself succeeded
    assert "weights are corrupt" in payload["scoring"]["message"]
    assert "已入库" in payload["scoring"]["message"]
    assert payload["records"][0]["scoring"]["status"] == "pending"


def test_the_active_version_can_be_read_as_data(learn, repo):
    active = scorer_of(learn, FakeModel(), repo).active()
    assert isinstance(active, ModelVersion)
    assert active.identity() == {"version": "v0", "path": PRIOR_PATH, "sha256": active.sha256}
    assert active.as_dict()["label"] == "冻结的先验（只读）"


def test_a_score_cannot_exist_without_its_record(learn):
    """The table itself says so: its record id is a foreign key."""
    with pytest.raises(sqlite3.IntegrityError):
        with learn.store._lock:
            learn.store._db.execute(
                "INSERT INTO scores (record_id, model_version, model_path, model_sha256, "
                "prediction_log10, label_log10, residual_log10, scored_at, actor) "
                "VALUES ('rec-nope', 'v0', ?, 'a', 1.0, 2.0, 1.0, 'now', 'system')", (PRIOR_PATH,))
