"""Tests for continuous retraining of the working model.

What is under test is an order of events and a set of refusals, so the tests
watch both: the split of a run is fixed in the log before anything trains,
nothing the active version trained on is ever held out, no group of one
enzyme is cut, a candidate is judged by the gate and by nothing else, and a
candidate that fails changes nothing. A fake engine stands in for the model
and records every call, so "this record was never trained on" is a statement
about what the trainer asked for. One test at the end runs the real engine
against the frozen prior, where the machine has it.

中文：工作模型持续重训的测试。被测的是事件的顺序与一组拒绝：划分在训练前固定进日志；
当前版本训练过的记录绝不被留出；同一种酶的记录不被拆开；候选只由验收门判定；没通过
的候选什么也不改变。用会记录每次调用的假引擎代替模型。最后一个测试在有先验的机器上
运行真实引擎。
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

from biocandidate.lab import retrain
from biocandidate.lab.api import LabApi
from biocandidate.lab.retrain import (
    ANCHOR_TOLERANCE_LOG10,
    HYPERPARAMETERS,
    MIN_HELDOUT,
    MIN_TRAIN,
    Retrainer,
    choose_replay,
    group_views,
    judge,
    make_plan,
    trained_ids,
)
from biocandidate.lab.scoring import PRIOR, Scorer
from biocandidate.lab.store import LabStore, StoreError

from test_lab_api import call, json_files
from test_lab_checks import GOOD, SEQUENCE
from test_lab_scoring import FakeModel
from test_lab_store import _submit

ROOT = Path(__file__).resolve().parents[1]
PRIOR_PATH = PRIOR["path"]
ACIDS = "ACDEFGHIKLMNPQRSTVWY"
SETTINGS = {"mode": "auto", "min_total": 16, "min_new": 4}


def sequence(index: int) -> str:
    """A distinct sequence of standard residues for every index."""
    return SEQUENCE[:-2] + ACIDS[index % 20] + ACIDS[(index // 20) % 20]


def view(index: int, **record) -> dict:
    """A scored, ready record on the learning lane, as the pool reads it."""
    return {"record_id": f"r{index:03d}", "campaign_id": "LEARN", "campaign_lane": "learning",
            "evaluation": {"working_ready": True},
            "scoring": {"status": "scored", "label_log10": 0.7 + (index % 5) * 0.1},
            "record": {"sequence": sequence(index), "construct_id": f"C{index}", **record}}


class FakeEngine:
    """Stands in for the model: writes bytes where a checkpoint would go, answers from tables."""

    def __init__(self, *, available: bool = True) -> None:
        self.available = available
        #: the log10 error each side makes on laboratory rows, and on the anchor
        self.error = {"parent": 0.5, "candidate": 0.4}
        self.anchor_rmse = {"parent": 1.30, "candidate": 1.31}
        self.anchor_by_path: dict[str, float] = {}       # per-checkpoint answers, when a test needs them
        self.keys = [(f"KEY{index}", "C") for index in range(500)]
        self.calls: list[tuple] = []
        self.failure: Exception | None = None
        #: a run waits on this inside the engine; set unless a test holds it
        self.gate = threading.Event()
        self.gate.set()

    @staticmethod
    def side(model_path: str) -> str:
        return "candidate" if str(model_path).endswith("candidate.pt") else "parent"

    def describe(self) -> dict:
        return {"available": self.available, "error": None if self.available else "开发语料不可用：测试",
                "identity": {"sha256": "c" * 64, "size_bytes": 1, "row_count": 10},
                "split_sha256": "d" * 64, "train": len(self.keys), "anchor": 100,
                "source_path": "fake"}

    def train_keys(self) -> list:
        return list(self.keys)

    def predict(self, model_path, rows) -> list[float]:
        self.calls.append(("predict", model_path, [row["record_id"] for row in rows]))
        return [row["label_log10"] - self.error[self.side(model_path)] for row in rows]

    def anchor(self, model_path) -> dict:
        self.calls.append(("anchor", model_path))
        rmse = self.anchor_by_path.get(str(model_path), self.anchor_rmse[self.side(model_path)])
        return {"n": 100, "rmse": rmse, "mae": 0.9}

    def fine_tune(self, model_path, rows, replay, target, *, seed, hyperparameters, manifest,
                  progress=None) -> dict:
        self.calls.append(("fine_tune", model_path, [row["record_id"] for row in rows],
                           list(replay), seed, hyperparameters, manifest))
        if progress is not None:
            progress("train", "第 1/3 轮", 0.3)
        self.gate.wait(timeout=30)
        if self.failure is not None:
            raise self.failure
        body = f"the weights of {target.name}".encode()
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(body)
        return {"sha256": hashlib.sha256(body).hexdigest(),
                "epochs": [{"epoch": 1, "loss": 0.5, "observed_labels": len(rows) + len(replay)}],
                "seconds": 0.2, "anchor": self.anchor(str(target)),
                "replay_source_rows": [7, 8], "device": "fake", "deterministic": True}

    def trained(self) -> list[str] | None:
        """The record ids the engine was last asked to train on."""
        calls = [item for item in self.calls if item[0] == "fine_tune"]
        return None if not calls else calls[-1][2]


@pytest.fixture()
def world(tmp_path):
    """A repository holding only the prior, a store with a learning campaign, and the trainer."""
    repo = tmp_path / "repo"
    (repo / PRIOR_PATH).parent.mkdir(parents=True)
    (repo / PRIOR_PATH).write_bytes(b"the frozen prior, as bytes")
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "pilot", "owner")
    model = FakeModel()
    scorer = Scorer(keeper, model, repo_root=repo)
    engine = FakeEngine()
    yield SimpleNamespace(repo=repo, root=tmp_path / "lab-intake", store=keeper, model=model,
                          scorer=scorer, engine=engine,
                          trainer=Retrainer(keeper, scorer, engine, repo_root=repo))
    keeper.close()


def submit(world, records, campaign: str = "LEARN") -> list[dict]:
    """Store records as the page would, in the learning campaign unless told otherwise."""
    return _submit(world.store, records, campaign=campaign)


def add(world, count: int, start: int = 0, campaign: str = "LEARN", **overrides) -> list[dict]:
    """Store ``count`` records, each its own enzyme, and score them as the page would."""
    views = submit(world, [
        {"measurement_id": f"m{start + index}", "construct_id": f"C{start + index}",
         "sequence": sequence(start + index), **overrides} for index in range(count)],
        campaign=campaign)
    world.scorer.score(views)
    return views


def run_once(world, actor: str = "owner") -> dict:
    """Start a run by hand, wait for it to end, and return what the log says about it."""
    world.trainer.start(actor)
    world.trainer._thread.join(timeout=60)
    assert not world.trainer._thread.is_alive()
    return world.store.model_runs()[-1]


# --- the pool ----------------------------------------------------------------


def test_the_pool_is_scored_learning_records_that_pass_their_gates_now(world):
    add(world, 3)
    waiting = submit(world, [{"measurement_id": "m90", "sequence": sequence(90)}])[0]
    world.store.create_campaign("BENCH", "temporal_pool", None, "benchmark", "owner")
    locked = submit(world, [{"measurement_id": "p1", "sequence": sequence(91)}],
                     campaign="BENCH")[0]
    rejected = submit(world, [{"measurement_id": "m92", "sequence": sequence(92),
                                      "consumption_percent": 60}])[0]
    assert [item["record_id"] for item in retrain.pool(world.store)] == [
        item["record_id"] for item in world.store.list_records(campaign_id="LEARN")
        if item["record"]["measurement_id"] in ("m0", "m1", "m2")]
    outside = {left_out["record_id"] for left_out in (waiting, locked, rejected)}
    assert not outside & {item["record_id"] for item in retrain.pool(world.store)}
    # a campaign locked after its records were scored takes them out of the pool
    world.store.set_campaign_lane("LEARN", "locked", "owner", "benchmark starts")
    assert retrain.pool(world.store) == []
    world.store.set_campaign_lane("LEARN", "learning", "owner", "benchmark over")
    # still only the three that carry a score; the waiting one enters once it has one
    assert len(retrain.pool(world.store)) == 3
    world.scorer.catch_up()
    assert len(retrain.pool(world.store)) == 4


def test_a_training_row_is_what_the_record_was_scored_with_and_its_frozen_label(world):
    stored = add(world, 1)[0]
    fresh = world.store.get(stored["record_id"])
    row = retrain.training_row(fresh)
    assert row["record_id"] == fresh["record_id"]
    assert row["label_log10"] == pytest.approx(math.log10(GOOD["kcat"]))
    assert row["candidate"]["sequence"] == sequence(0) == fresh["record"]["sequence"]
    assert row["candidate"]["substrate_smiles"] == "CCCCCO"
    assert world.model.calls[0][1][0]["sequence"] == row["candidate"]["sequence"]


# --- groups ------------------------------------------------------------------


def test_records_of_one_enzyme_are_one_group_whatever_joins_them():
    views = [
        view(0, family_id="FAM"), view(1, family_id="FAM"),                    # a family id
        view(2, sequence="MSTAGKVIKCKAAVLWELKKPZ"),                            # uppercase, same chain
        view(3, construct_id="SHARED"), view(4, construct_id="SHARED"),        # a construct
        view(5, uniprot="P00001"), view(6, uniprot="P00001"),                  # an entry
        view(7, gene="ADH1", organism=" yeast "), view(8, gene="ADH1", organism="yeast"),
        view(9, gene="ADH1", organism="human"),                            # another organism
        view(11, organism="yeast"), view(12, organism="yeast"),            # an organism alone
        view(13, gene="ADH2"),                                             # a gene alone
        view(10),                                                          # nothing shared
    ]
    groups = group_views(views)
    members = {frozenset(ids) for ids in groups.values()}
    assert frozenset({"r000", "r001"}) in members
    assert frozenset({"r002"}) in members
    assert frozenset({"r003", "r004"}) in members
    assert frozenset({"r005", "r006"}) in members
    assert frozenset({"r007", "r008"}) in members
    assert frozenset({"r009"}) in members and frozenset({"r010"}) in members
    assert frozenset({"r011"}) in members and frozenset({"r012"}) in members
    assert frozenset({"r013"}) in members
    assert sum(len(ids) for ids in groups.values()) == len(views)
    # the name of a group does not depend on the order records arrive in
    assert group_views(views[::-1]) == groups


def test_a_campaign_is_not_a_group_when_the_same_constructs_span_two_substrates():
    """One construct measured on several substrates is the normal panel; it must stay splittable."""
    first = [view(index, campaign_id="BUTANOL") for index in range(8)]
    second = [{**view(index), "record_id": f"e{index}"} for index in range(8)]   # ETHANOL
    plan = make_plan([*first, *second], frozenset(), SETTINGS)
    assert plan.reason is None and len(plan.groups) == 8
    assert len(plan.heldout) == 4 and len(plan.train) == 12


# --- the split ---------------------------------------------------------------


def _assert_split_holds(views, seen, plan) -> None:
    """Whatever the ids, a split never cuts a group and never holds out a trained record."""
    train, heldout, dropped = set(plan.train), set(plan.heldout), set(plan.dropped)
    assert not train & heldout and not train & dropped
    assert not heldout & seen
    assert len(train) >= MIN_TRAIN and train - seen, "training must still see something new"
    for members in plan.groups.values():
        inside = set(members)
        assert not (inside & train) or not (inside & (heldout | dropped)), "a group was cut"
        if inside & heldout:
            assert inside <= heldout | dropped          # nothing of it trains this run
            assert inside & seen <= dropped              # its older records sit the run out"


def test_heldout_records_are_whole_groups_never_trained_on_and_do_not_depend_on_labels():
    views = [view(index // 2) for index in range(40)]        # 20 enzymes, two measurements each
    for index, item in enumerate(views):
        item["record_id"] = f"r{index:03d}"
    seen = frozenset(f"r{index:03d}" for index in range(10))  # the first five enzymes
    plan = make_plan(views, seen, SETTINGS)
    assert plan.reason is None
    _assert_split_holds(views, seen, plan)
    assert len(plan.heldout) == max(MIN_HELDOUT, math.ceil(0.25 * (40 - len(seen))))
    assert len(plan.groups) == 20 and not set(plan.heldout) & seen
    # the same data read again gives the same split, whatever the kcat values are
    assert make_plan(views, seen, SETTINGS) == plan
    relabelled = [{**item, "scoring": {"status": "scored", "label_log10": 9.9 - index}}
                  for index, item in enumerate(views)]
    assert make_plan(relabelled, seen, SETTINGS).heldout == plan.heldout
    assert make_plan(views[::-1], seen, SETTINGS).heldout == plan.heldout


def test_the_seen_records_of_a_heldout_group_sit_the_run_out():
    """New measurements of a known enzyme can be held out; that enzyme's older records then do not train."""
    exercised = False
    for filler in range(MIN_TRAIN, MIN_TRAIN + 60):
        views = [view(0), view(0), view(1), view(1), view(2), view(2),
                 *(view(3 + index) for index in range(filler))]
        # enzyme 0: one older measurement and one new; enzyme 1: both older; enzyme 2: both new
        for index, item in enumerate(views):
            item["record_id"] = f"r{index:03d}"
        ids = [item["record_id"] for item in views]
        seen = frozenset({ids[0], ids[2], ids[3]})
        plan = make_plan(views, seen, SETTINGS)
        assert plan.reason is None
        _assert_split_holds(views, seen, plan)
        if ids[1] in plan.heldout:
            exercised = True
            assert ids[0] in plan.dropped and ids[0] not in plan.train
    assert exercised, "no configuration put a known enzyme's new measurement in the held-out set"


def test_what_cannot_be_split_is_said_not_guessed():
    one_enzyme = [view(index, sequence=SEQUENCE) for index in range(20)]
    plan = make_plan(one_enzyme, frozenset(), SETTINGS)
    assert plan.heldout == () and plan.reason and "同一组" in plan.reason
    everything_trained = make_plan([view(index) for index in range(20)],
                                   frozenset(f"r{index:03d}" for index in range(20)), SETTINGS)
    assert everything_trained.reason and "没有它没见过的记录" in everything_trained.reason
    one_new = make_plan([view(index) for index in range(20)], frozenset(f"r{index:03d}"
                                                                        for index in range(1, 20)),
                        SETTINGS)
    assert one_new.reason and "没有新记录留给训练" in one_new.reason
    # one enzyme holds nearly all the new records: the rest are too few to be a check
    lopsided = [*(view(0, measurement_id=f"a{index}") for index in range(20)),
                *(view(index) for index in range(1, 4))]
    for index, item in enumerate(lopsided):
        item["record_id"] = f"r{index:03d}"
    assert "留不出" in make_plan(lopsided, frozenset(), SETTINGS).reason


def test_a_split_is_still_found_when_the_first_order_would_miss_it():
    """What a real run left behind: one whole enzyme held out, and one new measurement of a trained one."""
    views = [*(view(0) for _ in range(9)), *(view(1) for _ in range(8)), *(view(2) for _ in range(8))]
    for index, item in enumerate(views):
        item["record_id"] = f"r{index:03d}"
    ids = [item["record_id"] for item in views]
    # run 1 trained on enzymes 1 and 2 and held out enzyme 0; enzyme 1 was measured once more
    views.append({**view(1), "record_id": "r025"})
    seen = frozenset(ids[9:])
    plan = make_plan(views, seen, SETTINGS)
    assert plan.reason is None
    # taking the single new measurement first would spend the run: enzyme 0 is what gets held out
    assert set(plan.heldout) == set(ids[:9]) and plan.dropped == ()
    assert "r025" in plan.train and seen <= set(plan.train)


def test_the_plan_summary_separates_what_is_feasible_from_what_is_ready():
    views = [view(index) for index in range(20)]
    summary = make_plan(views, frozenset(), {**SETTINGS, "min_total": 30}).summary()
    assert summary["feasible"] and not summary["ready"]
    assert summary["eligible"] == 20 and summary["unseen"] == 20 and summary["groups"] == 20
    assert any("满 30 条" in reason for reason in summary["reasons"])
    assert make_plan(views, frozenset(), SETTINGS).summary()["ready"] is True


def test_what_a_lineage_trained_on_follows_its_ancestry_not_its_history():
    runs = [
        {"version": "v1", "parent": {"version": "v0"}, "split": {"train": ["a", "b"]}},
        {"version": "v2", "parent": {"version": "v1"}, "split": {"train": ["c"]}},
        {"version": "v3", "parent": {"version": "v1"}, "split": {"train": ["d"]}},
    ]
    assert trained_ids(runs, "v0") == frozenset()
    assert trained_ids(runs, "v1") == {"a", "b"}
    assert trained_ids(runs, "v2") == {"a", "b", "c"}
    assert trained_ids(runs, "v3") == {"a", "b", "d"}      # v2 is not on v3's path


# --- the replay sample -------------------------------------------------------


def test_the_replay_sample_always_carries_the_pairs_the_pool_shares_and_is_stable():
    keys = [("SEQA", "C"), ("SEQB", "O")] + [(f"S{index}", "N") for index in range(100)]
    wanted = {("SEQB", "O"), ("S77", "N")}
    first = choose_replay(keys, wanted, 10, seed=7)
    assert len(first) == 10 and first == sorted(first)
    assert 1 in first and 78 in first                    # the two shared rows always come
    assert first == choose_replay(keys, wanted, 10, seed=7)
    assert choose_replay(keys, wanted, 500, seed=7) == list(range(len(keys)))


def test_a_different_seed_draws_a_different_replay_sample():
    keys = [(f"S{index}", "N") for index in range(300)]
    first = choose_replay(keys, set(), 40, seed=1001)
    second = choose_replay(keys, set(), 40, seed=1002)
    assert len(set(first) & set(second)) < 40


# --- the gate ----------------------------------------------------------------


def _anchor(rmse: float) -> dict:
    return {"n": 100, "rmse": rmse, "mae": 0.9}


def test_the_gate_passes_a_candidate_that_is_not_worse_on_either_side():
    labels = [0.5, 1.0, 1.5, 2.0]
    gate = judge(labels, [0.4, 1.1, 1.3, 2.2], [0.45, 0.95, 1.55, 1.95],
                 anchor_previous=_anchor(1.30), anchor_candidate=_anchor(1.31))
    assert gate["passed"] and gate["finite"] and gate["reason"] is None
    assert gate["heldout"]["n"] == 4 and gate["heldout"]["candidate_rmse"] < gate["heldout"]["previous_rmse"]
    assert gate["anchor"]["tolerance_log10"] == ANCHOR_TOLERANCE_LOG10


def test_the_gate_rejects_a_worse_heldout_error_even_when_the_anchor_improved():
    labels = [1.0, 2.0]
    gate = judge(labels, [0.9, 1.9], [0.5, 3.0], anchor_previous=_anchor(1.30),
                 anchor_candidate=_anchor(1.20))
    assert not gate["passed"] and gate["heldout_passed"] is False and gate["anchor_passed"]
    assert "留出记录上的 RMSE 变差" in gate["reason"]


def test_the_gate_rejects_a_candidate_that_drifted_on_the_anchor():
    labels = [1.0, 2.0]
    same = [1.0, 2.0]
    within = judge(labels, same, same, anchor_previous=_anchor(1.30),
                   anchor_candidate=_anchor(1.30 + ANCHOR_TOLERANCE_LOG10 - 1e-6))
    assert within["passed"]
    drifted = judge(labels, same, same, anchor_previous=_anchor(1.30),
                    anchor_candidate=_anchor(1.30 + ANCHOR_TOLERANCE_LOG10 + 1e-3))
    assert not drifted["passed"] and "锚点" in drifted["reason"]


def test_the_anchor_is_held_to_the_prior_as_well_so_that_drift_cannot_accumulate():
    labels = [1.0, 2.0]
    same = [1.0, 2.0]
    # a parent that already gave up most of the tolerance: the candidate may not give it up again
    ratchet = judge(labels, same, same, anchor_previous=_anchor(1.34), anchor_candidate=_anchor(1.38),
                    anchor_baseline=_anchor(1.30))
    assert not ratchet["passed"] and ratchet["anchor"]["baseline_rmse"] == 1.30
    assert "先验为 1.300" in ratchet["reason"]
    # against its parent alone, the same candidate would have passed
    assert judge(labels, same, same, anchor_previous=_anchor(1.34), anchor_candidate=_anchor(1.38))["passed"]
    # a parent that had improved does not license a step back beyond the prior's bar either
    assert not judge(labels, same, same, anchor_previous=_anchor(1.20), anchor_candidate=_anchor(1.30),
                     anchor_baseline=_anchor(1.29))["passed"]
    assert judge(labels, same, same, anchor_previous=_anchor(1.34), anchor_candidate=_anchor(1.34),
                 anchor_baseline=_anchor(1.30))["passed"]


def test_the_gate_rejects_numbers_that_are_not_finite():
    labels = [1.0, 2.0]
    for broken in (float("nan"), float("inf"), None):
        gate = judge(labels, [1.0, 2.0], [1.0, broken], anchor_previous=_anchor(1.3),
                     anchor_candidate=_anchor(1.3))
        assert not gate["passed"] and gate["finite"] is False
    gate = judge(labels, [1.0, 2.0], [1.0, 2.0], anchor_previous=_anchor(1.3),
                 anchor_candidate=_anchor(float("nan")))
    assert not gate["passed"] and gate["finite"] is False
    assert not judge([], [], [], anchor_previous=_anchor(1.3), anchor_candidate=_anchor(1.3))["passed"]


# --- a run -------------------------------------------------------------------


def test_a_run_that_passes_becomes_the_next_version_and_leaves_an_account(world):
    add(world, 20)
    run = run_once(world)
    assert run["decision"] == "accepted" and run["activated"] is True
    assert run["parent"]["version"] == "v0" and run["version"] == "v1"
    directory = world.repo / "artifacts" / "working-model-v001"
    assert (directory / "best.pt").is_file() and not (directory / "candidate.pt").exists()
    document = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    assert document["decision"] == "accepted" and document["run_id"] == run["run_id"]
    assert document["split"]["train"] == run["split"]["train"]
    assert document["gate"] == run["gate"] and document["hyperparameters"] == HYPERPARAMETERS
    # the engine trained on exactly the training side logged before the run began
    assert world.engine.trained() == run["split"]["train"]
    assert not set(world.engine.trained()) & set(run["split"]["heldout"])
    # the frozen prior is byte for byte what it was
    assert (world.repo / PRIOR_PATH).read_bytes() == b"the frozen prior, as bytes"
    # the start of the run is in the log before its end, and the log still verifies
    assert run["started_at"] <= run["finished_at"] and run["started_by"] == "owner"
    assert world.store.verify()["ok"]
    active = world.scorer.active()
    assert active.version == "v1" and active.sha256 == run["artifact"]["sha256"]
    assert active.path == run["artifact"]["path"]


def test_new_records_are_scored_by_the_new_version_from_then_on(world):
    add(world, 20)
    run_once(world)
    add(world, 2, start=40)
    scored = world.store.scored_records()[-2:]
    assert [item["scoring"]["model"]["version"] for item in scored] == ["v1", "v1"]


def test_a_run_that_fails_the_gate_is_kept_as_a_candidate_and_nothing_changes(world):
    add(world, 20)
    world.engine.error["candidate"] = 0.6                     # worse than its parent
    run = run_once(world)
    assert run["decision"] == "rejected" and run["activated"] is False
    assert "留出记录上的 RMSE 变差" in run["reason"]
    directory = world.repo / "artifacts" / "working-model-v001"
    assert (directory / "candidate.pt").is_file() and not (directory / "best.pt").exists()
    assert run["artifact"]["state"] == "candidate"
    assert world.scorer.active().version == "v0"
    with pytest.raises(StoreError, match="没有通过验收门"):
        world.trainer.activate("v1", "try it anyway", "owner")
    assert world.store.active_model() is None


def test_a_candidate_that_drifted_on_the_anchor_is_not_activated(world):
    add(world, 20)
    world.engine.anchor_rmse["candidate"] = 1.30 + ANCHOR_TOLERANCE_LOG10 + 0.01
    run = run_once(world)
    assert run["decision"] == "rejected" and "锚点" in run["reason"]
    assert world.scorer.active().version == "v0"


def auto_once(world) -> dict:
    """Let the automatic trigger decide, wait for whatever it started, and return its answer."""
    answer = world.trainer.maybe_start()
    world.trainer._thread.join(timeout=60)
    assert not world.trainer._thread.is_alive()
    return answer


def test_a_refused_plan_is_not_tried_again_until_the_data_changes(world):
    """Every run gets a new seed: retrying a refused plan would be trying its gate until it passes."""
    world.trainer.set_settings({"mode": "auto", "min_total": 10, "min_new": 4}, "owner")
    add(world, 20)
    world.engine.error["candidate"] = 0.6
    assert auto_once(world)["started"] is True
    assert world.store.model_runs()[-1]["decision"] == "rejected"
    summary = world.trainer.plan().summary()
    assert summary["feasible"] is True and summary["ready"] is False and summary["repeat"] == "v1"
    assert summary["reasons"] == [summary["reasons"][-1]] and "不会自动重试" in summary["reasons"][-1]
    # more data that changes nothing: a record that fails its gate is stored but never trains
    add(world, 1, start=60, consumption_percent=60)
    refused = auto_once(world)
    assert refused["started"] is False and "不会自动重试" in refused["reason"]
    assert len(world.store.model_runs()) == 1 and world.trainer.running() is None
    # the owner may insist: a manual run is logged as one and judged like any other
    again = run_once(world)
    assert again["version"] == "v2" and again["manual"] is True and again["decision"] == "rejected"
    assert world.trainer.plan().summary()["repeat"] == "v2"
    # new usable data is a different plan, and the trigger works again
    world.engine.error["candidate"] = 0.0
    add(world, 2, start=40)
    assert world.trainer.plan().summary()["repeat"] is None
    assert auto_once(world)["started"] is True
    third = world.store.model_runs()[-1]
    assert third["version"] == "v3" and third["manual"] is False and third["decision"] == "accepted"
    assert third["split"]["sha256"] != again["split"]["sha256"]
    assert world.scorer.active().version == "v3"


def test_a_run_that_failed_rather_than_was_refused_is_simply_tried_again(world):
    world.trainer.set_settings({"mode": "auto", "min_total": 10, "min_new": 4}, "owner")
    add(world, 20)
    world.engine.failure = RuntimeError("disk full")
    assert auto_once(world)["started"] is True
    assert world.store.model_runs()[-1]["decision"] == "failed"
    assert world.trainer.plan().summary()["repeat"] is None
    world.engine.failure = None
    assert auto_once(world)["started"] is True
    assert world.store.model_runs()[-1]["decision"] == "accepted"


def test_a_run_that_raises_is_recorded_as_failed_and_leaves_no_weights(world):
    add(world, 20)
    world.engine.failure = RuntimeError("disk full")
    run = run_once(world)
    assert run["decision"] == "failed" and "disk full" in run["reason"] and run["stage"] == "train"
    directory = world.repo / "artifacts" / "working-model-v001"
    assert not (directory / "candidate.pt").exists() and not (directory / "best.pt").exists()
    assert json.loads((directory / "run.json").read_text(encoding="utf-8"))["decision"] == "failed"
    assert world.trainer.running() is None and world.scorer.active().version == "v0"
    # the next run takes the next number; a failed one is never reused
    world.engine.failure = None
    assert run_once(world)["version"] == "v2"


def test_the_second_run_starts_from_the_first_and_holds_out_only_what_it_never_trained_on(world):
    add(world, 20)
    first = run_once(world)
    add(world, 10, start=40)
    second = run_once(world)
    assert second["version"] == "v2" and second["parent"]["version"] == "v1"
    assert second["parent"]["sha256"] == first["artifact"]["sha256"]
    assert not set(second["split"]["heldout"]) & set(first["split"]["train"])
    # the first run's held-out records may now be trained on, or held out again: never both
    assert not set(second["split"]["heldout"]) & set(second["split"]["train"])
    assert set(second["split"]["train"]) <= {item["record_id"] for item in retrain.pool(world.store)}
    built_from = [item for item in world.engine.calls if item[0] == "fine_tune"][-1]
    assert built_from[1] == "artifacts/working-model-v001/best.pt"      # trained from v1
    assert world.scorer.active().version == "v2"
    assert trained_ids(world.store.model_runs(), "v2") == (
        set(first["split"]["train"]) | set(second["split"]["train"]))


def test_rolling_back_to_the_prior_makes_the_versions_records_unseen_again(world):
    add(world, 20)
    run_once(world)
    seen = world.trainer.plan().seen
    assert len(seen) == 15
    active = world.trainer.activate("v0", "the ledger turned against v1", "owner")
    assert active["version"] == "v0" and active["sha256"] == hashlib.sha256(
        b"the frozen prior, as bytes").hexdigest()
    assert world.scorer.active().version == "v0"
    plan = world.trainer.plan()
    assert plan.seen == frozenset() and len(plan.unseen) == 20
    assert [item["scoring"]["model"]["version"] for item in world.store.scored_records()] == ["v0"] * 20
    # and a later run is built from the prior, not from the version that was rolled back
    assert run_once(world)["parent"]["version"] == "v0"


def test_a_version_whose_file_changed_after_its_gate_cannot_be_activated(world):
    add(world, 20)
    run = run_once(world)
    (world.repo / run["artifact"]["path"]).write_bytes(b"something else entirely")
    world.trainer.activate("v0", "rollback", "owner")
    with pytest.raises(StoreError, match="哈希不一致"):
        world.trainer.activate("v1", "back to v1", "owner")


def test_a_version_cannot_give_up_anchor_accuracy_the_last_one_already_gave_up(world):
    add(world, 20)
    world.engine.anchor_rmse["candidate"] = 1.34          # v1 uses most of the tolerance, and passes
    first = run_once(world)
    assert first["decision"] == "accepted"
    assert first["gate"]["anchor"]["baseline_rmse"] == 1.30
    add(world, 1, start=40)
    # a fresh trainer has to evaluate the prior again to know the bar
    again = Retrainer(world.store, world.scorer, world.engine, repo_root=world.repo)
    again._baseline = None
    world.engine.anchor_by_path["artifacts/working-model-v001/best.pt"] = 1.34
    world.engine.anchor_by_path["artifacts/working-model-v002/candidate.pt"] = 1.38
    again.start("owner")
    again._thread.join(timeout=60)
    second = world.store.model_runs()[-1]
    assert second["decision"] == "rejected" and "先验为 1.300" in second["reason"]
    assert second["gate"]["anchor"]["baseline_rmse"] == 1.30
    prior_evaluations = [item for item in world.engine.calls
                         if item == ("anchor", "artifacts/full-homology-baseline/best.pt")]
    assert len(prior_evaluations) == 2            # once as v1's parent, once as the bar for v2
    assert world.scorer.active().version == "v1"


def test_a_candidate_that_passed_while_its_parent_was_replaced_waits_for_the_owner(world):
    """A gate compares a candidate with the version it was built from; that version must still be active."""
    add(world, 20)
    run_once(world)                                           # v1 is active
    world.engine.gate.clear()
    world.trainer.start("owner")                              # v2, built from v1
    held = world.engine.gate                                  # the run is waiting on this one
    try:
        while world.trainer.running()["progress"]["stage"] != "train":
            threading.Event().wait(0.01)
        world.trainer.activate("v0", "rolled back while v2 was training", "owner")
    finally:
        held.set()
    world.trainer._thread.join(timeout=60)
    second = world.store.model_runs()[-1]
    assert second["decision"] == "accepted" and second["activated"] is False
    assert world.scorer.active().version == "v0"
    # it passed, so the owner may switch to it once they have looked at it
    assert world.trainer.activate("v2", "reviewed the run", "owner")["version"] == "v2"
    assert world.scorer.active().version == "v2"


def test_only_the_owner_can_start_a_run_change_settings_or_switch_versions(world):
    with pytest.raises(StoreError, match="只有 owner"):
        world.trainer.start("lab")
    with pytest.raises(StoreError, match="只有 owner"):
        world.trainer.set_settings({"mode": "manual"}, "lab")
    with pytest.raises(StoreError, match="只有 owner"):
        world.trainer.activate("v0", "", "lab")
    assert world.store.model_runs() == []


# --- when a run starts -------------------------------------------------------


def test_nothing_starts_below_the_thresholds_and_the_reason_says_what_is_missing(world):
    add(world, 12)
    outcome = world.trainer.maybe_start()
    assert outcome == {"started": False, "reason": outcome["reason"]}
    assert "满 30 条" in outcome["reason"] and world.store.model_runs() == []


def test_reaching_the_thresholds_starts_a_run_by_itself(world):
    world.trainer.set_settings(SETTINGS, "owner")
    add(world, 15)
    assert world.trainer.maybe_start()["started"] is False
    add(world, 1, start=40)
    outcome = world.trainer.maybe_start()
    assert outcome["started"] is True and outcome["version"] == "v1"
    world.trainer._thread.join(timeout=60)
    run = world.store.model_runs()[-1]
    assert run["decision"] == "accepted" and run["started_by"] == "system"
    assert run["manual"] is False
    assert world.trainer.maybe_start()["started"] is False       # nothing new since v1


def test_manual_mode_never_starts_by_itself_and_a_manual_run_needs_only_a_split(world):
    world.trainer.set_settings({**SETTINGS, "mode": "manual"}, "owner")
    add(world, 16)
    assert "手动" in world.trainer.maybe_start()["reason"]
    assert run_once(world)["decision"] == "accepted"
    # by hand, the thresholds do not apply; the gate still does
    add(world, 1, start=40)
    second = run_once(world)
    assert second["decision"] == "accepted"


def test_two_runs_never_overlap(world):
    add(world, 20)
    world.engine.gate.clear()
    world.trainer.start("owner")
    held = world.engine.gate                                  # the run is waiting on this one
    try:
        assert world.trainer.running()["version"] == "v1"
        assert "在运行" in world.trainer.maybe_start()["reason"]
        with pytest.raises(StoreError, match="在运行"):
            world.trainer.start("owner")
        while world.trainer.running()["progress"]["stage"] != "train":
            threading.Event().wait(0.01)
        status = world.trainer.status()
        assert status["running"]["progress"]["stage"] == "train"
        # a run in progress has a start in the log and no end yet
        unfinished = world.store.model_runs()[-1]
        assert "decision" not in unfinished and "finished_at" not in unfinished
    finally:
        held.set()
    world.trainer._thread.join(timeout=60)
    assert world.trainer.running() is None
    assert world.store.model_runs()[-1]["decision"] == "accepted"


def test_an_unavailable_corpus_blocks_a_run_and_says_so(world):
    add(world, 20)
    world.engine.available = False
    with pytest.raises(StoreError, match="开发语料不可用"):
        world.trainer.start("owner")
    assert "开发语料不可用" in world.trainer.maybe_start()["reason"]
    assert world.store.model_runs() == []


def test_a_run_is_refused_while_no_split_is_possible(world):
    submit(world, [{"measurement_id": f"m{index}", "sequence": SEQUENCE}
                          for index in range(20)])
    world.scorer.score(world.store.pending_scores())
    with pytest.raises(StoreError, match="无法划分"):
        world.trainer.start("owner")


def test_a_run_ends_once_in_the_log(world):
    add(world, 20)
    run = run_once(world)
    with pytest.raises(StoreError, match="已经结束"):
        world.store.finish_model_run(run["run_id"], {"decision": "accepted"})
    with pytest.raises(StoreError, match="没有开始记录"):
        world.store.finish_model_run("run-nothing", {"decision": "failed"})
    with pytest.raises(StoreError, match="已经开始过"):
        world.store.start_model_run({"run_id": "run-again", "version": "v1"}, "system")
    assert world.store.verify()["ok"]


# --- settings ----------------------------------------------------------------


def test_settings_have_defaults_are_owner_events_and_refuse_what_makes_no_sense(world):
    assert world.trainer.settings() == {"mode": "auto", "min_total": 30, "min_new": 10}
    changed = world.trainer.set_settings({"min_total": 20, "mode": "manual"}, "owner")
    assert changed == {"mode": "manual", "min_total": 20, "min_new": 10}
    # they outlive the trainer: the newest event is the setting
    again = Retrainer(world.store, world.scorer, world.engine, repo_root=world.repo)
    assert again.settings() == changed
    events = [json.loads(line) for path in (world.root / "journal").glob("*.jsonl")
              for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    changes = [event["payload"] for event in events if event["action"] == "settings.change"]
    assert {event["value"] for event in changes} == {20, "manual"}
    assert all(event["previous"] is not None for event in changes)
    for bad in ({"mode": "sometimes"}, {"min_total": "30"}, {"min_total": 5}, {"min_new": True},
                {"colour": "red"}):
        with pytest.raises(ValueError):
            world.trainer.set_settings(bad, "owner")
    assert world.trainer.settings() == changed


# --- the API -----------------------------------------------------------------


def api_of(world, engine=True) -> LabApi:
    return LabApi(world.root, store=world.store, predictor=world.model, repo_root=world.repo,
                  engine=world.engine if engine else None)


def test_the_retrain_endpoints_report_and_enforce_roles(world):
    add(world, 20)
    api = api_of(world)
    status, payload = call(api, "GET", "/api/lab/retrain", actor="lab")
    assert status == 200 and payload["retrain"]["configured"] is True
    assert payload["retrain"]["plan"]["eligible"] == 20 and payload["retrain"]["runs"] == []
    assert payload["retrain"]["gate"]["anchor_tolerance_log10"] == ANCHOR_TOLERANCE_LOG10
    for path in ("retrain/start", "retrain/settings", "model-activate"):
        status, payload = call(api, "POST", f"/api/lab/{path}", {}, actor="lab")
        assert status == 403, path
    status, payload = call(api, "POST", "/api/lab/retrain/settings", SETTINGS)
    assert status == 200 and payload["settings"]["min_total"] == 16
    status, payload = call(api, "POST", "/api/lab/retrain/start", {})
    assert status == 202 and payload["started"]["version"] == "v1"
    api.retrainer._thread.join(timeout=60)
    status, payload = call(api, "POST", "/api/lab/model-activate", {"version": "v0"})
    assert status == 200 and payload["model"]["version"] == "v0"
    assert payload["active"]["version"] == "v0"


def test_the_upload_that_reaches_the_threshold_starts_a_run_and_says_so(world):
    api = api_of(world)
    call(api, "POST", "/api/lab/retrain/settings", SETTINGS)
    add(world, 15)
    row = {**GOOD, "measurement_id": "m40", "construct_id": "C40", "sequence": sequence(40)}
    status, payload = call(api, "POST", "/api/lab/submit", {
        "campaign_id": "LEARN", "mode": "fitted", "files": json_files(row)})
    assert status == 201 and payload["scoring"]["scored"]
    assert payload["retrain"]["started"] is True and payload["retrain"]["version"] == "v1"
    api.retrainer._thread.join(timeout=60)
    assert api.retrainer.status()["active"]["version"] == "v1"
    # until enough records the new version has not seen have arrived, an upload starts nothing
    call(api, "POST", "/api/lab/retrain/settings", {**SETTINGS, "min_new": 10})
    later = {**GOOD, "measurement_id": "m41", "construct_id": "C41", "sequence": sequence(41)}
    status, payload = call(api, "POST", "/api/lab/submit", {
        "campaign_id": "LEARN", "mode": "fitted", "files": json_files(later)})
    assert payload["retrain"]["started"] is False and "满 10 条" in payload["retrain"]["reason"]


def test_catching_up_scores_that_reach_the_threshold_also_starts_a_run(world):
    """Records that waited for a model count like any others once they have a score."""
    api = api_of(world)
    call(api, "POST", "/api/lab/retrain/settings", SETTINGS)
    submit(world, [{"measurement_id": f"m{index}", "construct_id": f"C{index}",
                    "sequence": sequence(index)} for index in range(16)])   # stored, not yet scored
    status, payload = call(api, "POST", "/api/lab/score-pending", {})
    assert status == 200 and len(payload["scored"]) == 16
    assert payload["retrain"]["started"] is True and payload["retrain"]["version"] == "v1"
    api.retrainer._thread.join(timeout=60)
    assert api.retrainer.status()["active"]["version"] == "v1"


def test_without_an_engine_the_api_says_retraining_is_not_set_up(world):
    api = api_of(world, engine=False)
    status, payload = call(api, "GET", "/api/lab/retrain")
    assert status == 200 and payload["retrain"]["configured"] is False
    for path in ("retrain/start", "retrain/settings", "model-activate"):
        status, payload = call(api, "POST", f"/api/lab/{path}", {})
        assert status == 409 and "没有接入重训" in payload["error"]
    add(world, 3)
    status, payload = call(api, "POST", "/api/lab/score-pending", {})
    assert "retrain" not in payload


# --- the real engine ---------------------------------------------------------

needs_engine = pytest.mark.skipif(
    (ROOT / PRIOR_PATH).is_file() is False or importlib.util.find_spec("torch") is None
    or importlib.util.find_spec("rdkit") is None,
    reason="the frozen prior under gitignored artifacts/, torch and rdkit are required")


def lab_row(index: int) -> dict:
    return {"record_id": f"r{index}", "label_log10": math.log10(5.0), "candidate": {
        "candidate_id": f"r{index}", "sequence": sequence(index), "substrate_smiles": "CCCCCO",
        "substrate_name": "1-butanol", "organism": "Saccharomyces cerevisiae", "ec": "",
        "enzyme_type": "unknown", "reaction": ""}}


@needs_engine
def test_the_real_engine_reads_the_corpus_the_prior_was_trained_on_and_fine_tunes(tmp_path):
    """The frozen loaders and the frozen training loop on the real prior; writes only under tmp_path."""
    from biocandidate.lab.finetune import TorchEngine

    frozen = (ROOT / PRIOR_PATH).read_bytes()
    assert hashlib.sha256(frozen).hexdigest() == (
        "4ffbde62ce889f553a125696678a50d94c68cac40a76d85a872300f38b725f13")   # the v12 identity
    # a throwaway repository holding a copy of the prior, so nothing is written near the real one
    repo = tmp_path / "repo"
    (repo / PRIOR_PATH).parent.mkdir(parents=True)
    (repo / PRIOR_PATH).write_bytes(frozen)
    engine = TorchEngine(repo, device="cpu")
    described = engine.describe()
    if not described["available"]:
        pytest.skip(f"the development corpus is not on this machine: {described['error']}")
    assert described["identity"]["sha256"] == (
        "13643b0b36374f8d3f64d8b014882cf1b3b58946eeaae2b9dcd59e8b2c2d6719")
    assert len(engine.train_keys()) == 13157             # the prior's own training count
    described = engine.describe()
    assert described["train"] == 13157 and described["anchor"] == 1640
    # the anchor is the partition the prior was validated on: its error comes back unchanged
    anchor = engine.anchor(PRIOR_PATH)
    assert anchor["n"] == 1640 and anchor["rmse"] == pytest.approx(1.29395, abs=1e-4)
    rows = [lab_row(index) for index in range(4)]
    before = engine.predict(PRIOR_PATH, rows)
    assert len(before) == 4 and all(math.isfinite(value) for value in before)
    recipe = {**HYPERPARAMETERS, "epochs": 1, "batch_size": 16}
    progress = []
    first = "artifacts/working-model-v001/candidate.pt"
    result = engine.fine_tune(PRIOR_PATH, rows, list(range(24)), repo / first, seed=1001,
                              hyperparameters=recipe, manifest={"test": "retrain"},
                              progress=lambda stage, detail, fraction: progress.append(
                                  (stage, fraction)))
    assert (repo / first).is_file()
    assert result["sha256"] == hashlib.sha256((repo / first).read_bytes()).hexdigest()
    assert progress == [("train", pytest.approx(0.7))] and result["records"] == 28
    assert result["anchor"]["n"] == 1640 and result["replay_indices"] == list(range(24))
    # a partition row may merge several measurements of the same enzyme and substrate,
    # so the 24 rows name at least the 24 source rows they begin with
    sources = result["replay_source_rows"]
    assert len(sources) >= 24 and sources == sorted(set(sources)) and sources[0] == 0
    after = engine.predict(first, rows)
    assert all(math.isfinite(value) for value in after)
    assert all(abs(value - old) < 0.5 for value, old in zip(after, before))
    # the same seed and the same data give the same weights. The files are compared by
    # content: the frozen save_checkpoint writes through a randomly named temporary
    # directory, and that name is the prefix of every record inside the archive.
    second = "artifacts/working-model-v002/candidate.pt"
    again = engine.fine_tune(PRIOR_PATH, rows, list(range(24)), repo / second, seed=1001,
                             hyperparameters=recipe, manifest={"test": "retrain"})
    assert again["anchor"] == result["anchor"] and again["epochs"] == result["epochs"]
    import torch

    def weights(relative):
        return torch.load(repo / relative, map_location="cpu", weights_only=True)["model_state_dict"]

    assert all(torch.equal(one, two) for one, two in zip(weights(first).values(),
                                                         weights(second).values()))
    # a model is only ever loaded from inside the repository
    with pytest.raises(retrain.EngineUnavailable, match="不在仓库内"):
        engine.predict(str(tmp_path / "elsewhere.pt"), rows)
    # the frozen prior did not move
    assert (ROOT / PRIOR_PATH).read_bytes() == frozen
    # what was written is a checkpoint the frozen loader reads, carrying where it came from
    import torch

    payload = torch.load(repo / first, map_location="cpu", weights_only=True)
    assert payload["data_manifest"] == {"test": "retrain"}
    assert payload["metrics"]["validation_tasks"]["log10_kcat"]["count"] == 1640
    assert payload["metrics"]["validation_tasks"]["log10_km"]["count"] == 0
    assert payload["model_config"]["task_names"][0] == "log10_kcat"
