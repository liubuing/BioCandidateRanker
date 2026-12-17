"""Continuous retraining of the working model: split, fine-tune, gate, activate or set aside.

A working-model version is never replaced because someone pressed a button.
A run starts from the weights of the version that is active now, fine-tunes
them on laboratory records that were *scored first*, and is then judged by a
gate that is written down in this file, before the run begins.

The order of events is what keeps that judgment honest:

* **Scored first.** Only records that carry a frozen score enter a training
  set (:mod:`biocandidate.lab.scoring`), so every record has an honest
  residual from a model that had not seen it, whether or not it is trained on.
  A record on the locked lane never gets that far.
* **Held-out means unseen.** The gate compares the candidate with the version
  it was built from, on records that version never trained on. On records it
  did train on it would look good for the wrong reason, so those are never
  held out; when a held-out group has such records, they sit the run out, so
  nothing of the group is trained on in that run.
* **Whole groups.** Records of one enzyme stay together. The split is over
  groups joined by a family id, an identical sequence, a construct id, a
  UniProt entry, or a gene in one organism, and no group is ever cut. A
  campaign is not a group: one construct is often measured on several
  substrates, and grouping by campaign would fuse the whole panel.
* **Label-independent.** Which groups are held out follows a hash of the
  record ids, never a kcat, and the ids are written to the event log before
  any training starts.
* **A fixed anchor.** The candidate must not drift on the public validation
  partition the prior was validated on, or it has traded what the model knew
  for what it just learned. It is held to that bar against its parent *and*
  against the prior: against the parent alone every version could give up the
  tolerance once more, and many small steps would add up to forgetting.
* **A replay sample** from the prior's training partition is trained on
  alongside, against forgetting.

A run that passes becomes the next version and scores records from then on.
A run that does not is kept as a candidate with everything measured, and the
previous version carries on. Either way the error that matters is still the
prequential one in the error ledger: this gate is a safety check on a handful
of records, not a measurement of how good a version is.

The gate's constants and the training recipe live here and are not settings:
they change only through a code change that anyone can read. Nothing in this
module writes to the frozen prior, to ``configs/``, or to a checkpoint it did
not create. The arithmetic runs without torch; the model itself sits behind
the :class:`Engine` protocol.

中文：工作模型的持续重训：划分、微调、验收门、激活或搁置。一次重训从当前生效版本的
权重出发，在「先打过分」的实验记录上微调，再由事先写在本文件里的验收门判定。
留出集只取当前版本没训练过的记录（否则比较不公平），被留出的组里已训练过的旧记录
本轮不参加训练；同一家族 / 相同序列 / 同一构建体 / 同一 UniProt / 同物种同基因的
记录整组同侧，绝不拆开；campaign 不是组（一个构建体常测多个底物，按 campaign 合并
会把整个 panel 粘成一组）。留出哪些组只取决于记录编号的哈希，与 kcat 无关，且在训练
开始前写入事件日志。候选还必须在一个固定的公开语料锚点上不漂移——对照父版本、也对照
先验，避免逐版各让出一点、累积成遗忘——并与一份回放样本一同训练以防遗忘。验收门的
常数与训练配方写死在代码里，不是设置。本模块不写冻结的先验、不写 configs/、不写不是
自己创建的检查点；算术部分不依赖 torch。
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import threading
import time
import uuid
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Protocol, Sequence

from .scoring import Scorer, ScoringUnavailable, candidate
from .store import LabStore, StoreError, file_sha256, payload_sha256

TASK = "log10_kcat"
VERSION_DIR = "working-model-v{:03d}"
#: The acceptance gate, fixed here before any run. A candidate passes when its
#: RMSE on the held-out records is not worse than the version it was built
#: from, and its RMSE on the anchor has not risen by more than the tolerance.
MIN_HELDOUT = 4
HELDOUT_SHARE = 0.25
MIN_TRAIN = 12
ANCHOR_TOLERANCE_LOG10 = 0.05
#: How many rows of the prior's training partition are trained on alongside
#: the laboratory records, so that learning the new does not unlearn the old.
REPLAY_SIZE = 400
#: The fine-tune recipe: a low learning rate (the prior was trained at 2e-4)
#: for a few epochs, with the frozen cosine scheduler.
HYPERPARAMETERS: dict[str, Any] = {
    "learning_rate": 3e-5, "weight_decay": 0.01, "batch_size": 32, "epochs": 3,
    "scheduler": "cosine", "loss": "heteroscedastic Gaussian NLL (frozen training.run_epoch)",
}
GATE = {
    "min_heldout": MIN_HELDOUT, "heldout_share": HELDOUT_SHARE, "min_train": MIN_TRAIN,
    "anchor_tolerance_log10": ANCHOR_TOLERANCE_LOG10,
    "heldout_rule": "候选版本在留出记录上的 RMSE 不高于当前版本（同一批记录）",
    "anchor_rule": "候选版本的锚点 RMSE，相对当前版本、也相对先验，都不超出容差",
    "finite_rule": "所有预测与指标均为有限数",
}
SPLIT_RULE = ("同一 family_id、相同序列、相同构建体编号、相同 UniProt、同物种同基因名的记录整组同侧；"
              "留出组只贡献当前版本没训练过的记录")
DEFAULT_SETTINGS: dict[str, Any] = {"mode": "auto", "min_total": 30, "min_new": 10}
SETTING_LIMITS = {"min_total": (10, 1_000_000), "min_new": (4, 1_000_000)}
STAGE_LABELS = {
    "corpus": "准备回放语料", "train": "微调", "heldout_previous": "当前版本在留出记录上的预测",
    "anchor_previous": "当前版本的锚点评估", "anchor_baseline": "先验的锚点评估",
    "heldout_candidate": "候选版本在留出记录上的预测",
    "anchor_candidate": "候选版本的锚点评估", "finish": "写档",
}
#: Where each stage begins on the progress bar. Training reports its own
#: position inside its stretch; the other stages are too short to bother.
STAGE_FRACTIONS = {
    "corpus": 0.02, "train": 0.05, "heldout_previous": 0.70, "heldout_candidate": 0.74,
    "anchor_previous": 0.76, "anchor_baseline": 0.82, "anchor_candidate": 0.88, "finish": 0.99,
}
BOUNDARY = (
    "验收门是一项安全检查：它在几条留出记录和一个固定的公开语料锚点上比较候选版本与当前版本，"
    "通过只说明候选没有明显变差，不说明它更好。衡量一个版本好坏的，仍然是误差账本里版本生效"
    "之后新入库记录的前序残差。重训指标不进入任何受冻结协议约束的结论。"
)

Progress = Callable[[str, str, float | None], None]


class EngineUnavailable(RuntimeError):
    """The model or its corpus cannot be run right now; nothing has been changed.

    中文：当前无法运行模型或开发语料；什么都没有改动。
    """


class Engine(Protocol):
    """What the trainer needs from the model: describe the corpus, predict, score the anchor, fine-tune.

    ``rows`` are what :func:`training_row` returns. The real engine is
    :class:`biocandidate.lab.finetune.TorchEngine`; tests use a fake.

    中文：训练器对模型的需要：描述语料、预测、评估锚点、微调。rows 即 training_row 的结果。
    """

    def describe(self) -> dict[str, Any]: ...

    def train_keys(self) -> list[tuple[str, str]]: ...

    def predict(self, model_path: str, rows: Sequence[dict[str, Any]]) -> list[float]: ...

    def anchor(self, model_path: str) -> dict[str, Any]: ...

    def fine_tune(self, model_path: str, rows: Sequence[dict[str, Any]], replay: Sequence[int],
                  target: Path, *, seed: int, hyperparameters: dict[str, Any],
                  manifest: dict[str, Any], progress: Progress | None = None) -> dict[str, Any]: ...


# --- the pool -----------------------------------------------------------------

def pool(store: LabStore) -> list[dict[str, Any]]:
    """Records that may be trained on now, in the order they were scored.

    Three things have to hold at the same time: the record carries a frozen
    score, its campaign is on the learning lane *now*, and it passes the
    working gates *now*. Both can change after upload (an owner locks a
    campaign; a third batch moves the batch CV), so the pool is read fresh
    for every run and never stored. A locked-lane record is never in it.

    中文：现在可以用于训练的记录，按打分先后排列。三个条件须同时成立：带有冻结的打分、
    所在 campaign 现在处于学习流、现在通过工作模型门槛。后两者在入库后都可能变化，
    因此训练池每次重训时重新读取、从不落库。基准锁定的记录绝不进入。
    """
    out: list[dict[str, Any]] = []
    for view in store.scored_records():
        if view["campaign_lane"] != "learning" or not view["evaluation"]["working_ready"]:
            continue
        label = view["scoring"].get("label_log10")
        if isinstance(label, (int, float)) and not isinstance(label, bool) and math.isfinite(label):
            out.append(view)
    return out


def training_row(view: dict[str, Any]) -> dict[str, Any]:
    """What the trainer receives for one record: the input it was scored with, and its frozen label.

    中文：训练器收到的一条记录：与打分时完全相同的模型输入，连同冻结的标签。
    """
    return {"record_id": view["record_id"], "candidate": candidate(view),
            "label_log10": float(view["scoring"]["label_log10"])}


def _sequence(value: Any) -> str:
    return "".join(str(value or "").split()).upper()


def _atoms(view: dict[str, Any]) -> set[str]:
    """The identities a record shares with the other records of its enzyme.

    中文：一条记录与同一种酶的其他记录共有的身份。
    """
    record = view["record"]
    extra = record.get("extra") or {}
    atoms: set[str] = set()

    def add(name: str, *parts: Any) -> None:
        # every part must be there: a gene without its organism, or an
        # organism without its gene, identifies nothing
        if all(part and str(part).strip() for part in parts):
            atoms.add(f"{name}:" + "|".join(str(part).strip() for part in parts))

    # the family a record was given by the MMseqs2 pre-screen, if it has had one
    screened = [item["payload"].get("family") for item in view.get("annotations") or []
                if item.get("kind") == "homology" and item.get("payload", {}).get("family")]
    add("family", record.get("family_id") or extra.get("family_id") or (screened[-1] if screened else None))
    sequence = _sequence(record.get("sequence"))
    if sequence:
        atoms.add("seq:" + hashlib.sha256(sequence.encode("utf-8")).hexdigest())
    add("construct", record.get("construct_id"))
    add("uniprot", record.get("uniprot"))
    add("gene", record.get("organism"), record.get("gene"))
    return atoms


def group_views(views: Sequence[dict[str, Any]]) -> dict[str, tuple[str, ...]]:
    """Join records that belong to one enzyme; each group is named by its smallest record id.

    中文：把属于同一种酶的记录并成组，组名取组内最小的记录编号。
    """
    parent: dict[str, str] = {view["record_id"]: view["record_id"] for view in views}
    atoms_of = {view["record_id"]: _atoms(view) for view in views}

    def find(item: str) -> str:
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(left: str, right: str) -> None:
        left, right = find(left), find(right)
        if left != right:
            parent[max(left, right)] = min(left, right)

    owners: dict[str, str] = {}
    for record_id in sorted(atoms_of):
        for atom in sorted(atoms_of[record_id]):
            if atom in owners:
                union(owners[atom], record_id)
            else:
                owners[atom] = record_id
    groups: dict[str, list[str]] = {}
    for record_id in atoms_of:
        groups.setdefault(find(record_id), []).append(record_id)
    return {min(members): tuple(sorted(members)) for members in groups.values()}


def trained_ids(runs: Sequence[dict[str, Any]], version: str) -> frozenset[str]:
    """Every record the lineage of ``version`` trained on, back to the prior.

    Each version starts from its parent's weights, so what a version has
    learned is the union along its ancestry. A version that was set aside, or
    activated and later replaced by hand, is not on the path unless it is an
    ancestor, and its training set does not count.

    中文：``version`` 这条脉络（一路回溯到先验）训练过的全部记录。每个版本从父版本的权重
    出发，所以它学到的是祖先训练集的并集；被搁置或被手动换下的版本若不在路径上，其训练集不计。
    """
    by_version = {run["version"]: run for run in runs}
    seen: set[str] = set()
    while version in by_version:
        seen.update(by_version[version]["split"]["train"])
        version = str(by_version[version]["parent"]["version"])
    return frozenset(seen)


def choose_heldout(groups: dict[str, tuple[str, ...]], seen: frozenset[str]
                   ) -> tuple[tuple[str, ...], tuple[str, ...], str | None]:
    """Pick whole groups whose unseen records become the held-out set.

    Returns ``(heldout, dropped, reason)``: the records to hold out, the
    already-trained records of those groups that sit the run out, and why
    nothing could be held out when that is the case.

    Groups are considered in a hash order of the unseen record ids, so the
    split is the same for everyone looking at the same data and depends on
    no label. One order can miss a split another finds: a group with a single
    new measurement may be taken first and leave too little new data to
    train on. So when the hash order comes up short, the groups are tried
    smallest first, and then with the most new records first. All three read
    counts and ids, never a kcat.

    中文：挑出整组记录，其中当前版本没见过的记录构成留出集。返回 (留出, 本轮不参加
    训练的已训练旧记录, 无法留出的原因)。组按未见记录编号的哈希顺序考虑，同一批数据对
    谁都一样，且不依赖任何标签。一种顺序可能漏掉另一种顺序找得到的划分（例如先选了
    只带一条新测量的组，导致剩下的新数据不够训练），所以哈希顺序凑不够时，再依次按
    「小组优先」「新记录多的组优先」各找一遍。三种顺序都只读条数与编号，不读 kcat。
    """
    unseen = sorted(record_id for members in groups.values() for record_id in members
                    if record_id not in seen)
    if not unseen:
        return (), (), "当前版本已经训练过全部合格记录，没有它没见过的记录可以留出"
    if len(groups) <= 1:
        return (), (), "所有新记录全属于同一组（同家族或同序列），无法既训练又留出验证"
    # the canonical JSON of the ids: a separator no record id can contain
    salt = hashlib.sha256(json.dumps(unseen).encode("utf-8")).hexdigest()[:16]

    def place(members: tuple[str, ...]) -> str:
        return hashlib.sha256(f"{salt}:{members[0]}".encode("utf-8")).hexdigest()

    # only groups with something new can be held out; the rest belong in training
    candidates = [
        (members, tuple(record_id for record_id in members if record_id not in seen),
         tuple(record_id for record_id in members if record_id in seen))
        for members in groups.values() if any(record_id not in seen for record_id in members)]
    total = sum(len(members) for members in groups.values())
    target = max(MIN_HELDOUT, math.ceil(HELDOUT_SHARE * len(unseen)))

    def walk(ordered: list[tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]]
             ) -> tuple[tuple[str, ...], tuple[str, ...]] | None:
        heldout: list[str] = []
        dropped: list[str] = []
        remaining = len(unseen)
        for members, fresh, old in ordered:
            # training must still see something new, and still have enough to learn from
            if remaining - len(fresh) < 1:
                continue
            if total - len(heldout) - len(dropped) - len(members) < MIN_TRAIN:
                continue
            heldout.extend(fresh)
            dropped.extend(old)
            remaining -= len(fresh)
            if len(heldout) >= target:
                break
        if len(heldout) < MIN_HELDOUT:
            return None
        return tuple(sorted(heldout)), tuple(sorted(dropped))

    orders = (
        lambda item: place(item[0]),                                   # the hash order
        lambda item: (len(item[0]), place(item[0])),                   # smaller groups first
        lambda item: (-len(item[1]), place(item[0])),                  # more new records first
    )
    for order in orders:
        found = walk(sorted(candidates, key=order))
        if found is not None:
            return found[0], found[1], None
    if len(candidates) == 1:
        return (), (), ("当前版本没见过的记录全属于同一组：留出它作验证，就没有新记录留给训练了。"
                        "再上传别的酶的测量之后可以继续")
    return (), (), (f"当前版本没见过的记录里，留不出 {MIN_HELDOUT} 条完整的独立组作验证"
                    "（独立的新组太少，或某一组占去了几乎全部新记录）")


def choose_replay(keys: Sequence[tuple[str, str]], wanted: set[tuple[str, str]], size: int,
                  seed: int) -> list[int]:
    """Which rows of the prior's training partition to train on alongside.

    Rows whose enzyme-substrate pair is also in the pool always come: the
    version being compared against once saw them, and the candidate should
    not be marked down for having forgotten one. The rest is a hash-ordered
    sample, the same for the same seed.

    中文：从先验的训练分区里取哪些行一同训练。与训练池中酶-底物对相同的行必定入选：
    被比较的当前版本见过它们，不该因为候选忘了其中某一行而扣分。其余按哈希顺序取样，
    同一种子结果相同。
    """
    if len(keys) <= size:
        return list(range(len(keys)))
    forced = [index for index, key in enumerate(keys) if key in wanted]
    taken = set(forced)
    chosen = list(forced)
    order = sorted(range(len(keys)),
                   key=lambda index: hashlib.sha256(f"{seed}\n{index}".encode("utf-8")).hexdigest())
    for index in order:
        if len(chosen) >= size:
            break
        if index not in taken:
            chosen.append(index)
            taken.add(index)
    return sorted(chosen)


def _rmse(errors: Sequence[float]) -> float:
    return math.sqrt(sum(error * error for error in errors) / len(errors))


def judge(labels: Sequence[float], previous: Sequence[float], candidate: Sequence[float], *,
          anchor_previous: dict[str, Any], anchor_candidate: dict[str, Any],
          anchor_baseline: dict[str, Any] | None = None) -> dict[str, Any]:
    """Apply the acceptance gate to one candidate. Pure: numbers in, a verdict out.

    The anchor is checked against the version the candidate was built from
    *and*, when ``anchor_baseline`` is given (the prior on the same records),
    against the prior. Against the parent alone, every version could give up
    the tolerance again, and many small steps would add up to forgetting.

    中文：对一个候选版本执行验收门。纯函数：数字进，结论出。锚点既对照候选出发的那个
    版本，也（在给出 anchor_baseline 即先验在同一批记录上的误差时）对照先验：只对照
    父版本的话，每一版都能再让出一次容差，小步累积起来就是遗忘。
    """
    if not (len(labels) == len(previous) == len(candidate)):
        raise ValueError("预测与标签的数量不一致")
    anchors = (anchor_previous.get("rmse"), anchor_candidate.get("rmse"))
    finite = all(isinstance(value, (int, float)) and not isinstance(value, bool)
                 and math.isfinite(value) for value in (*previous, *candidate, *anchors))
    if not finite or not labels:
        return {"passed": False, "finite": False, "heldout": {"n": len(labels)},
                "anchor": {"n": anchor_candidate.get("n")},
                "heldout_passed": False, "anchor_passed": False,
                "reason": "候选版本给出了 NaN 或无穷值，或留出集为空"}
    before = [label - value for label, value in zip(labels, previous)]
    after = [label - value for label, value in zip(labels, candidate)]
    heldout = {
        "n": len(labels),
        "previous_rmse": round(_rmse(before), 4), "candidate_rmse": round(_rmse(after), 4),
        "previous_mae": round(sum(map(abs, before)) / len(before), 4),
        "candidate_mae": round(sum(map(abs, after)) / len(after), 4),
    }
    anchor = {"n": anchor_candidate.get("n"), "previous_rmse": round(float(anchors[0]), 4),
              "candidate_rmse": round(float(anchors[1]), 4),
              "tolerance_log10": ANCHOR_TOLERANCE_LOG10}
    # the bar is the better of the parent and the prior: a step back from a
    # parent that had improved counts, and so does drift accumulated over versions
    ceiling = anchor["previous_rmse"]
    baseline = None if anchor_baseline is None else anchor_baseline.get("rmse")
    if isinstance(baseline, (int, float)) and not isinstance(baseline, bool) and math.isfinite(baseline):
        anchor["baseline_rmse"] = round(float(baseline), 4)
        ceiling = min(ceiling, anchor["baseline_rmse"])
    heldout_ok = heldout["candidate_rmse"] <= heldout["previous_rmse"]
    anchor_ok = anchor["candidate_rmse"] <= ceiling + ANCHOR_TOLERANCE_LOG10
    reason = None
    if not heldout_ok:
        reason = (f"留出记录上的 RMSE 变差：{heldout['previous_rmse']:.3f} → "
                  f"{heldout['candidate_rmse']:.3f}（log10，n = {heldout['n']}）")
    elif not anchor_ok:
        reason = (f"锚点 RMSE 恶化超过容差 {ANCHOR_TOLERANCE_LOG10}："
                  f"{anchor['previous_rmse']:.3f} → {anchor['candidate_rmse']:.3f}"
                  + (f"（先验为 {anchor['baseline_rmse']:.3f}）" if baseline is not None else ""))
    return {"passed": heldout_ok and anchor_ok, "finite": True, "heldout": heldout,
            "anchor": anchor, "heldout_passed": heldout_ok, "anchor_passed": anchor_ok,
            "reason": reason}


def clean_settings(current: dict[str, Any], changes: dict[str, Any]) -> dict[str, Any]:
    """Apply changes to the trigger settings, refusing what cannot be stored or makes no sense.

    中文：把改动应用到触发设置，拒绝存不进去或不合理的值。
    """
    updated = dict(current)
    for name, value in changes.items():
        if name not in DEFAULT_SETTINGS:
            raise ValueError(f"未知的重训设置 {name!r}；可选 {sorted(DEFAULT_SETTINGS)}")
        if name == "mode":
            if value not in ("auto", "manual"):
                raise ValueError("mode 只能是 auto（达到条件自动重训）或 manual（手动启动）")
        else:
            low, high = SETTING_LIMITS[name]
            if isinstance(value, bool) or not isinstance(value, int) or not low <= value <= high:
                raise ValueError(f"{name} 必须是 {low} 到 {high} 之间的整数")
        updated[name] = value
    return updated


# --- the plan -----------------------------------------------------------------

@dataclass(frozen=True)
class Plan:
    """What the next run would train on and hold out, before anything runs.

    ``views`` is the pool by record id, ``groups`` maps each group name to
    its record ids, ``heldout`` and ``dropped`` are the records that do not
    train in this run, ``reason`` is why no split was possible, when one
    was not, and ``repeat`` names the version that already failed its gate
    on exactly this plan, when one did.

    中文：下一次重训将用哪些记录训练、留出哪些，在任何训练开始之前。views 是按编号索引的
    训练池，groups 是组名到记录编号的映射，heldout 与 dropped 是本轮不参加训练的记录，
    reason 是无法划分时的原因，repeat 是已经用同一份计划训练过却没有通过验收门的版本号。
    """

    views: dict[str, dict[str, Any]]
    groups: dict[str, tuple[str, ...]]
    seen: frozenset[str]
    heldout: tuple[str, ...]
    dropped: tuple[str, ...]
    reason: str | None
    settings: dict[str, Any]
    repeat: str | None = None

    @property
    def unseen(self) -> list[str]:
        return [record_id for record_id in self.views if record_id not in self.seen]

    @property
    def train(self) -> list[str]:
        aside = set(self.heldout) | set(self.dropped)
        return [record_id for record_id in self.views if record_id not in aside]

    def summary(self) -> dict[str, Any]:
        """The plan as the page and the trigger read it.

        中文：供页面与触发条件读取的计划摘要。``feasible`` 只说能否划分，``ready``
        还要求达到启动阈值。
        """
        reasons = []
        eligible = len(self.views)
        unseen = len(self.unseen)
        if eligible < self.settings["min_total"]:
            reasons.append(f"合格且已打分的学习流记录 {eligible} 条，满 "
                           f"{self.settings['min_total']} 条才会重训")
        if unseen < self.settings["min_new"]:
            reasons.append(f"当前版本没训练过的新记录 {unseen} 条，满 "
                           f"{self.settings['min_new']} 条才会重训")
        if self.reason:
            reasons.append(self.reason)
        if self.repeat:
            reasons.append(f"这份计划（同一父版本、同一批训练与留出记录）已在 {self.repeat} 上训练过，"
                           "没有通过验收门；数据没有变化，不会自动重试")
        return {"eligible": eligible, "unseen": unseen, "seen": eligible - unseen,
                "groups": len(self.groups), "train": len(self.train),
                "heldout": len(self.heldout), "dropped": len(self.dropped),
                "feasible": self.reason is None, "ready": not reasons, "reasons": reasons,
                "repeat": self.repeat}


def make_plan(views: Sequence[dict[str, Any]], seen: frozenset[str],
              settings: dict[str, Any]) -> Plan:
    """Decide the split for a pool and a set of already-trained records. Pure.

    中文：为一个训练池和一组已训练记录决定划分。纯函数。
    """
    by_id = {view["record_id"]: view for view in views}
    groups = group_views(views)
    heldout, dropped, reason = choose_heldout(groups, seen)
    return Plan(views=by_id, groups=groups, seen=seen, heldout=heldout, dropped=dropped,
                reason=reason, settings=dict(settings))


def rejected_repeat(runs: Sequence[dict[str, Any]], parent: str, plan: Plan) -> str | None:
    """The version of an earlier run that failed its gate on exactly this plan.

    A plan is the version it starts from and the records it trains on and
    holds out. Once that plan has been trained and refused, running it again
    is another try at the same gate under a new seed, and a gate that is
    tried until it passes guards nothing. So the automatic trigger leaves a
    refused plan alone: only new data, or the owner by hand, starts it again.

    中文：此前用完全相同的计划（同一父版本、同一批训练与留出记录）训练过却没有通过
    验收门的版本号。同一份计划被拒绝之后再跑一遍，等于换一个随机种子把同一道门再试一次；
    一道可以一直试到通过的门什么也守不住。所以自动触发不再碰被拒绝的计划：只有数据变了，
    或 owner 手动启动，才会再跑。
    """
    fingerprint = payload_sha256({"train": plan.train, "heldout": list(plan.heldout)})
    return next((str(run["version"]) for run in reversed(list(runs))
                 if run.get("decision") == "rejected"
                 and str((run.get("parent") or {}).get("version")) == parent
                 and (run.get("split") or {}).get("sha256") == fingerprint), None)


def next_version_number(runs: Sequence[dict[str, Any]], history: Sequence[dict[str, Any]],
                        directories: Sequence[str]) -> int:
    """One more than any version number the store or the artifact directory already knows.

    中文：比存储或版本目录里已有的最大版本号大 1。
    """
    numbers = [0]
    for item in (*runs, *history):
        version = str(item.get("version") or "")
        if version.startswith("v") and version[1:].isdigit():
            numbers.append(int(version[1:]))
    for name in directories:
        if name.startswith("working-model-v") and name[len("working-model-v"):].isdigit():
            numbers.append(int(name[len("working-model-v"):]))
    return max(numbers) + 1


# --- the trainer --------------------------------------------------------------

def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class Retrainer:
    """Runs retraining in the background and keeps what happened answerable.

    中文：在后台执行重训，并让发生过的事有据可查。
    """

    def __init__(self, store: LabStore, scorer: Scorer, engine: Engine, *,
                 repo_root: Path | str) -> None:
        self.store = store
        self.scorer = scorer
        self.engine = engine
        self.repo_root = Path(repo_root).resolve()
        self._lock = threading.Lock()
        self._running: dict[str, Any] | None = None
        self._thread: threading.Thread | None = None
        #: the prior's anchor error, evaluated on the first run that needs it
        self._baseline: dict[str, Any] | None = None

    # --- settings and state ---------------------------------------------------

    def settings(self) -> dict[str, Any]:
        stored = self.store.get_settings()
        return {**DEFAULT_SETTINGS, **{name: stored[name] for name in DEFAULT_SETTINGS
                                       if name in stored}}

    def set_settings(self, changes: dict[str, Any], actor: str) -> dict[str, Any]:
        """Change when retraining starts. What the gate is does not change with it.

        中文：更改重训的启动条件。验收门本身不随之改变。
        """
        current = self.settings()
        updated = clean_settings(current, changes)
        for name in DEFAULT_SETTINGS:
            if updated[name] != current[name]:
                self.store.set_setting(name, updated[name], actor, default=current[name])
        return self.settings()

    def active(self) -> dict[str, Any]:
        """The version a run would start from; refuses when it cannot be run.

        中文：一次重训将从哪个版本出发；该版本无法运行时拒绝。
        """
        try:
            return self.scorer.active().as_dict()
        except ScoringUnavailable as error:
            raise StoreError(f"工作模型当前不可用，不能重训：{error}") from error

    def _active_version(self) -> str:
        try:
            return self.scorer.active().version
        except ScoringUnavailable:
            event = self.store.active_model()
            return str(event["version"]) if event else str(self.scorer.prior["version"])

    def plan(self, settings: dict[str, Any] | None = None) -> Plan:
        """The split the next run would use, read fresh from the store.

        中文：下一次重训将使用的划分，每次从存储重新读取。
        """
        runs = self.store.model_runs()
        parent = self._active_version()
        plan = make_plan(pool(self.store), trained_ids(runs, parent), settings or self.settings())
        return replace(plan, repeat=rejected_repeat(runs, parent, plan))

    def running(self) -> dict[str, Any] | None:
        with self._lock:
            if self._running is None:
                return None
            return {**self._running, "progress": dict(self._running.get("progress") or {})}

    def status(self) -> dict[str, Any]:
        """Everything the page shows about retraining: settings, plan, progress, history.

        中文：页面展示重训所需的全部信息：设置、计划、进度、历史。
        """
        try:
            active: dict[str, Any] | None = self.scorer.active().as_dict()
            active_error = None
        except ScoringUnavailable as error:
            active, active_error = None, str(error)
        with self._lock:
            thread = self._thread
        runs = self.store.model_runs()
        return {"configured": True, "settings": self.settings(), "active": active,
                "active_error": active_error, "plan": self.plan().summary(),
                "running": self.running(),
                "alive": bool(thread is not None and thread.is_alive()),
                "runs": runs, "gate": GATE,
                # how to name the records the runs mention, for the page
                "records": self.store.record_labels(
                    [record_id for run in runs for key in ("train", "heldout", "dropped")
                     for record_id in run.get("split", {}).get(key, [])]),
                "hyperparameters": HYPERPARAMETERS, "replay_size": REPLAY_SIZE,
                "split_rule": SPLIT_RULE, "corpus": self.engine.describe(),
                "stage_labels": STAGE_LABELS, "boundary": BOUNDARY}

    # --- starting -------------------------------------------------------------

    def start(self, actor: str = "owner", *, manual: bool = True) -> dict[str, Any]:
        """Begin a run in the background and return at once.

        By hand, a run needs only a feasible split: the thresholds are for
        deciding *when* to start automatically, and the owner has decided.
        Nothing about the gate is optional.

        中文：在后台开始一次重训并立即返回。手动启动只要求划分可行：阈值只用于决定
        何时自动启动，owner 已经自己做了决定。验收门没有任何可省的部分。
        """
        if actor not in ("owner", "system"):
            raise StoreError("只有 owner 能启动重训")
        parent = self.active()
        corpus = self.engine.describe()
        if not corpus.get("available"):
            raise StoreError(f"开发语料不可用，不能重训：{corpus.get('error')}")
        plan = self.plan(self.settings())
        if plan.reason:
            raise StoreError(f"现在无法划分训练与验证：{plan.reason}")
        ready = plan.summary()["ready"]
        if not manual and not ready:
            raise StoreError("还没有达到重训条件")
        rows = {record_id: training_row(plan.views[record_id]) for record_id in plan.views}
        with self._lock:
            if self._running is not None:
                raise StoreError("已有一个重训任务在运行")
            number = self._next_number()
            version = f"v{number}"
            directory = self._directory(number)
            run: dict[str, Any] = {
                "run_id": "run-" + uuid.uuid4().hex[:12], "version": version,
                "parent": {"version": parent["version"], "path": parent["path"],
                           "sha256": parent["sha256"]},
                "split": {"train": plan.train, "heldout": list(plan.heldout),
                          "dropped": list(plan.dropped), "groups": len(plan.groups),
                          "rule": SPLIT_RULE,
                          "sha256": payload_sha256({"train": plan.train,
                                                    "heldout": list(plan.heldout)})},
                "pool": {"eligible": len(plan.views), "unseen": len(plan.unseen)},
                "seed": 1000 + number, "manual": bool(manual),
            }
            # logged before any training: the split of this run is now fixed
            self.store.start_model_run(run, actor)
            self._running = {"run_id": run["run_id"], "version": version,
                             "started_at": _now(), "actor": actor,
                             "split": {"train": len(plan.train), "heldout": len(plan.heldout),
                                       "dropped": len(plan.dropped)},
                             "progress": {"stage": "corpus", "detail": "准备回放语料",
                                          "fraction": 0.0}}
            self._thread = threading.Thread(
                target=self._execute, args=(run, rows, plan, parent, directory),
                name=f"retrain-{version}", daemon=True)
            self._thread.start()
        return {"run_id": run["run_id"], "version": version, "started": True,
                "train": len(plan.train), "heldout": len(plan.heldout)}

    def maybe_start(self) -> dict[str, Any]:
        """Start a run when the settings say so and the data has reached the thresholds.

        中文：设置允许且数据达到阈值时启动一次重训。
        """
        with self._lock:
            busy = self._running is not None
        if busy:
            return {"started": False, "reason": "已有一个重训任务在运行"}
        settings = self.settings()
        if settings["mode"] != "auto":
            return {"started": False, "reason": "重训设为手动启动"}
        # a corpus that cannot be found is worth saying whatever the counts are
        corpus = self.engine.describe()
        if not corpus.get("available"):
            return {"started": False, "reason": f"开发语料不可用：{corpus.get('error')}"}
        try:
            summary = self.plan(settings).summary()
        except StoreError as error:
            return {"started": False, "reason": str(error)}
        if not summary["ready"]:
            return {"started": False, "reason": summary["reasons"][0]}
        try:
            return self.start("system", manual=False)
        except StoreError as error:
            return {"started": False, "reason": str(error)}

    def activate(self, version: str, note: str, actor: str) -> dict[str, Any]:
        """Switch the working model to a version that passed its gate, or back to the prior.

        中文：把工作模型切换到一个通过了验收门的版本，或退回先验。
        """
        if actor != "owner":
            raise StoreError("只有 owner 能切换工作模型版本")
        prior = self.scorer.prior
        if version == str(prior["version"]):
            model = {**self.scorer.file_identity(str(prior["path"])), "version": str(prior["version"]),
                     "label": str(prior.get("label") or version)}
        else:
            run = next((item for item in self.store.model_runs() if item["version"] == version), None)
            if run is None or run.get("decision") != "accepted" or not run.get("artifact"):
                raise StoreError(f"版本 {version} 没有通过验收门，不能激活")
            artifact = dict(run["artifact"])
            if self.scorer.file_identity(artifact["path"])["sha256"] != artifact["sha256"]:
                raise StoreError(f"版本 {version} 的文件与验收时的哈希不一致，不能激活")
            model = {"version": version, **artifact, "label": f"工作模型 {version}"}
        return self.store.activate_model(model, note, actor)

    def _directory(self, number: int) -> Path:
        return self.repo_root / "artifacts" / VERSION_DIR.format(number)

    def _next_number(self) -> int:
        artifacts = self.repo_root / "artifacts"
        directories = [path.name for path in artifacts.glob("working-model-v*")] \
            if artifacts.is_dir() else []
        return next_version_number(self.store.model_runs(), self.store.model_history(), directories)

    # --- the run itself -------------------------------------------------------

    def _progress(self, stage: str, detail: str, fraction: float | None = None) -> None:
        with self._lock:
            if self._running is not None:
                self._running["progress"] = {
                    "stage": stage, "detail": detail,
                    "fraction": STAGE_FRACTIONS.get(stage, 0.0) if fraction is None else fraction,
                    "at": _now()}

    def _execute(self, run: dict[str, Any], rows: dict[str, dict[str, Any]], plan: Plan,
                 parent: dict[str, Any], directory: Path) -> None:
        started = time.perf_counter()
        version = run["version"]
        run_id = run["run_id"]
        artifact: dict[str, Any] | None = None
        stage = "corpus"
        try:
            self._progress(stage, "读取开发语料")
            keys = self.engine.train_keys()
            corpus = self.engine.describe()
            if not keys or not corpus.get("available"):
                raise EngineUnavailable(str(corpus.get("error") or "开发语料读不出训练分区"))
            wanted = {(_sequence(row["candidate"]["sequence"]), row["candidate"]["substrate_smiles"])
                      for row in rows.values()}
            replay = choose_replay(keys, wanted, REPLAY_SIZE, run["seed"])
            matched = sum(keys[index] in wanted for index in replay)
            directory.mkdir(parents=True)
            target = directory / "candidate.pt"
            train_rows = [rows[record_id] for record_id in run["split"]["train"]]
            heldout_rows = [rows[record_id] for record_id in run["split"]["heldout"]]
            manifest = {"working_model_run": run_id, "version": version,
                        "parent": {"version": parent["version"], "sha256": parent["sha256"]},
                        "corpus": corpus.get("identity"), "split_sha256": run["split"]["sha256"],
                        "n_train": len(train_rows), "n_heldout": len(heldout_rows),
                        "n_replay": len(replay), "seed": run["seed"],
                        "hyperparameters": HYPERPARAMETERS}
            stage = "train"
            self._progress(stage, f"微调：{len(train_rows)} 条实验记录 + {len(replay)} 条回放，"
                                  f"从 {parent['version']} 出发")
            result = self.engine.fine_tune(
                parent["path"], train_rows, replay, target, seed=run["seed"],
                hyperparameters=HYPERPARAMETERS, manifest=manifest, progress=self._progress)
            # judged as the file it is, loaded back: what is activated is what was gated
            relative = f"{directory.relative_to(self.repo_root).as_posix()}/candidate.pt"
            stage = "heldout_previous"
            self._progress(stage, f"当前版本 {parent['version']} 在留出记录上的预测")
            before = self.engine.predict(parent["path"], heldout_rows)
            stage = "heldout_candidate"
            self._progress(stage, "候选版本在留出记录上的预测")
            after = self.engine.predict(relative, heldout_rows)
            stage = "anchor_previous"
            self._progress(stage, f"当前版本 {parent['version']} 的锚点评估")
            anchor_before = self.engine.anchor(parent["path"])
            anchor_baseline = self._baseline_anchor(parent, anchor_before)
            stage = "anchor_candidate"
            self._progress(stage, "候选版本的锚点评估")
            anchor_after = self.engine.anchor(relative)
            stage = "finish"
            self._progress(stage, "写档")
            gate = judge([row["label_log10"] for row in heldout_rows], before, after,
                         anchor_previous=anchor_before, anchor_candidate=anchor_after,
                         anchor_baseline=anchor_baseline)
            decision = "accepted" if gate["passed"] else "rejected"
            digest = file_sha256(target.read_bytes())
            if decision == "accepted":
                os.replace(target, directory / "best.pt")
                relative = f"{directory.relative_to(self.repo_root).as_posix()}/best.pt"
            artifact = {"path": relative, "sha256": digest,
                        "state": "best" if decision == "accepted" else "candidate"}
            activated = False
            if decision == "accepted":
                activated = self._activate_if_parent_still_active(
                    version, run_id, artifact, parent, gate)
            elapsed = time.perf_counter() - started
            outcome: dict[str, Any] = {
                "decision": decision, "reason": gate["reason"], "gate": gate,
                "replay": {"n": len(replay), "matched": matched, "seed": run["seed"],
                           "indices": replay, "source_rows": result.get("replay_source_rows")},
                "training": {"records": len(train_rows), "epochs": result.get("epochs"),
                             "seconds": result.get("seconds")},
                "artifact": artifact, "activated": activated, "elapsed_s": round(elapsed, 1),
            }
            _write_json(directory / "run.json", {**run, **outcome, "hyperparameters": HYPERPARAMETERS,
                                                 "corpus": corpus.get("identity"),
                                                 "finished_at": _now()})
            self.store.finish_model_run(run_id, outcome, "system")
        except Exception as error:  # noqa: BLE001 - a failed run must be recorded, not lost
            outcome = {"decision": "failed", "stage": stage,
                       "reason": f"{type(error).__name__}: {error}"[:2000],
                       "elapsed_s": round(time.perf_counter() - started, 1), "artifact": None,
                       "activated": False}
            if directory.is_dir():
                # what was not gated is not a model: keep the account, drop the weights
                for name in ("candidate.pt", "best.pt"):
                    (directory / name).unlink(missing_ok=True)
                _write_json(directory / "run.json", {**run, **outcome, "finished_at": _now()})
            try:
                self.store.finish_model_run(run_id, outcome, "system")
            except StoreError:
                pass  # the start event stays, and a run that never ends reads as interrupted
        finally:
            with self._lock:
                self._running = None

    def _baseline_anchor(self, parent: dict[str, Any], anchor_before: dict[str, Any]) -> dict[str, Any]:
        """The prior's error on the anchor: the bar the whole lineage is held to.

        When the candidate was built from the prior, that evaluation already is
        the baseline. Otherwise the prior is evaluated once per process and
        remembered.

        中文：先验在锚点上的误差：整条版本线共同对照的那条线。候选若是从先验出发的，
        这次评估本身就是基准；否则每个进程评估一次先验并记住。
        """
        if parent["version"] == str(self.scorer.prior["version"]):
            self._baseline = anchor_before
            return anchor_before
        if self._baseline is None:
            stage = "anchor_baseline"
            self._progress(stage, "先验在锚点上的评估（整条版本线共同对照的基准）")
            self._baseline = self.engine.anchor(str(self.scorer.prior["path"]))
        return self._baseline

    def _activate_if_parent_still_active(self, version: str, run_id: str,
                                         artifact: dict[str, Any], parent: dict[str, Any],
                                         gate: dict[str, Any]) -> bool:
        """Activate a passed candidate, unless the version it was built from was replaced meanwhile.

        中文：激活通过的候选，除非它出发的那个版本在训练期间已被换掉。
        """
        try:
            current = self.scorer.active()
        except ScoringUnavailable:
            return False
        if current.version != parent["version"] or current.sha256 != parent["sha256"]:
            return False
        heldout, anchor = gate["heldout"], gate["anchor"]
        self.store.activate_model(
            {"version": version, **artifact, "label": f"工作模型 {version}", "run_id": run_id},
            f"重训通过验收门：留出 RMSE {heldout['previous_rmse']:.3f} → "
            f"{heldout['candidate_rmse']:.3f}（n = {heldout['n']}）；锚点 RMSE "
            f"{anchor['previous_rmse']:.3f} → {anchor['candidate_rmse']:.3f}", "system")
        return True


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    """Write a JSON file whole or not at all.

    中文：写 JSON 文件：要么完整写入，要么不写。
    """
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False,
                                    allow_nan=False), encoding="utf-8")
    os.replace(temporary, path)


__all__ = ["ANCHOR_TOLERANCE_LOG10", "BOUNDARY", "DEFAULT_SETTINGS", "Engine", "EngineUnavailable",
           "GATE", "HYPERPARAMETERS", "MIN_HELDOUT", "MIN_TRAIN", "Plan", "REPLAY_SIZE",
           "Retrainer", "SPLIT_RULE", "choose_heldout", "choose_replay", "clean_settings",
           "group_views", "judge", "make_plan", "next_version_number", "pool", "trained_ids",
           "training_row"]
