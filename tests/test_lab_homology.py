"""Tests for the MMseqs2 pre-screen of what the laboratory measures.

The frozen MMseqs2 helpers are stood in for by a fake that answers from a
table and writes the files they write, so these tests say what the pre-screen
does with answers, not how MMseqs2 produces them. The last test runs the real
thing through the frozen helpers, where the machine has MMseqs2.

中文：实验室序列 MMseqs2 预筛的测试。用按表应答、并写出同样文件的假实现代替冻结的
MMseqs2 辅助函数，因此这些测试说的是预筛拿到答案后做什么，而不是 MMseqs2 如何产生
答案。最后一个测试在有 MMseqs2 的机器上通过冻结函数跑真实的预筛。
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from biocandidate.lab import homology, retrain
from biocandidate.lab.api import LabApi
from biocandidate.lab.homology import HomologyUnavailable
from biocandidate.lab.store import LabStore

from test_lab_api import call
from test_lab_checks import SEQUENCE
from test_lab_retrain import sequence
from test_lab_store import _submit

REFERENCE = homology.REFERENCE
ADENYLATE_KINASE = (
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKAL"
    "RPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFL"
    "VGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQS"
    "RLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    entries = []
    lines = Path(path).read_text(encoding="ascii").splitlines()
    for header, residues in zip(lines[0::2], lines[1::2]):
        assert header.startswith(">")
        entries.append((header[1:], residues))
    return entries


class FakeMmseqs:
    """The three frozen helpers and the id function, answering from tables."""

    def __init__(self, hits: dict[str, str] | None = None, families: dict[str, str] | None = None):
        self.hits = hits or {}             # sequence -> name of the reference protein it hits
        self.families = families or {}     # sequence -> sequence of its family's representative
        self.calls: list[tuple] = []

    def make_id(self, residues: str) -> str:
        return "seq_" + hashlib.sha256(residues.encode("ascii")).hexdigest()[:24]

    def search(self, executable, query_fasta, target_fasta, output_dir, *, min_identity,
               coverage, threads=4) -> Path:
        self.calls.append(("search", Path(query_fasta), Path(target_fasta), min_identity, coverage))
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        lines = ["query\ttarget\tfident\tqcov\ttcov\tevalue\tbits"]
        for name, residues in read_fasta(query_fasta):
            if residues in self.hits:
                lines.append(f"{name}\t{self.hits[residues]}\t0.55\t0.9\t0.88\t1e-40\t200.5")
        path = output / "homology_hits.tsv"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def cluster(self, executable, fasta_path, output_dir, *, min_identity, coverage, threads=4) -> Path:
        self.calls.append(("cluster", min_identity, coverage))
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        groups: dict[str, list[str]] = {}
        for name, residues in read_fasta(fasta_path):
            groups.setdefault(self.make_id(self.families.get(residues, residues)), []).append(name)
        path = output / "proteins_cluster.tsv"
        path.write_text("".join(f"{head}\t{member}\n" for head, members in groups.items()
                                for member in members), encoding="utf-8")
        return path

    @staticmethod
    def read_clusters(path) -> dict[str, str]:
        mapping = {}
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            head, member = line.split("\t")
            mapping[member] = head
        return mapping


@pytest.fixture()
def world(tmp_path, monkeypatch):
    """A repository holding the reference, a store with three chains, and MMseqs2 "present"."""
    repo = tmp_path / "repo"
    (repo / REFERENCE).parent.mkdir(parents=True)
    (repo / REFERENCE).write_text(">ref1\nMSTAGKVIKCKAAVLWELKKP\n", encoding="ascii")
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "pilot", "owner")
    real_available = homology.available
    monkeypatch.setattr(homology, "available", lambda executables=(): {
        "available": True, "backend": "fake:mmseqs", "version": "fake-1"})
    yield SimpleNamespace(repo=repo, store=keeper, root=tmp_path / "lab-intake",
                          real_available=real_available)
    keeper.close()


def add(world, count: int, start: int = 0) -> list[dict]:
    return _submit(world.store, [
        {"measurement_id": f"m{start + index}", "construct_id": f"C{start + index}",
         "sequence": sequence(start + index)} for index in range(count)], campaign="LEARN")


def prescreen(world, tool: FakeMmseqs, **options) -> dict:
    return homology.prescreen(
        world.store, repo_root=world.repo, actor="owner", search=tool.search, cluster=tool.cluster,
        read_clusters=tool.read_clusters, make_id=tool.make_id, **options)


def leakage(view: dict) -> dict:
    return next(check for check in view["evaluation"]["checks"] if check["id"] == "leakage.mmseqs")


# --- what is there to run ------------------------------------------------------------------


def test_available_names_the_first_backend_that_answers_and_none_is_not_an_error(monkeypatch):
    monkeypatch.setattr(homology, "version", {"b-second": "3.5"}.get)
    assert homology.available(("b-first", "b-second")) == {
        "available": True, "backend": "b-second", "version": "3.5"}
    assert homology.available(("b-first",)) == {"available": False, "backend": None, "version": None}


def test_a_wsl_backend_is_named_by_distribution_and_command():
    assert homology._argv("wsl:Ubuntu-24.04-D:/home/liubuing/.local/bin/mmseqs") == [
        "wsl", "-d", "Ubuntu-24.04-D", "/home/liubuing/.local/bin/mmseqs"]
    assert homology._argv("mmseqs") == ["mmseqs"]
    with pytest.raises(ValueError, match="wsl:"):
        homology._argv("wsl:only-two")


# --- what the pre-screen does with answers -------------------------------------------------


def test_without_mmseqs_nothing_changes_and_the_reason_says_so(world, monkeypatch):
    add(world, 3)
    monkeypatch.setattr(homology, "available", world.real_available)    # really look, really miss
    with pytest.raises(HomologyUnavailable, match="运行不了 MMseqs2"):
        prescreen(world, FakeMmseqs(), executables=("no-such-binary-for-this-test",))
    assert world.store.annotated("homology") == 0
    assert not (world.root / "homology").exists()
    assert leakage(world.store.list_records()[0])["level"] == "not_run"


def test_a_reference_that_is_missing_is_reported_not_invented(world):
    (world.repo / REFERENCE).unlink()
    add(world, 3)
    with pytest.raises(HomologyUnavailable, match="参考序列库"):
        prescreen(world, FakeMmseqs())
    assert world.store.annotated("homology") == 0


def test_an_empty_store_has_nothing_to_search(world):
    with pytest.raises(HomologyUnavailable, match="没有可检索"):
        prescreen(world, FakeMmseqs())


def test_every_record_is_annotated_and_the_run_keeps_an_account(world):
    first, second, third = sequence(0), sequence(1), sequence(2)
    add(world, 3)
    _submit(world.store, [{"measurement_id": "m10", "construct_id": "C10", "sequence": sequence(10)},
                          {"measurement_id": "m11", "construct_id": "C11", "sequence": sequence(10)}],
            campaign="LEARN")                                # two more of a fourth chain
    tool = FakeMmseqs(hits={first: "ref1"}, families={sequence(10): first, third: first})
    summary = prescreen(world, tool)
    assert summary["records"] == 5 and summary["sequences"] == 4
    assert summary["hit_records"] == 1 and summary["families"] == 2 and summary["unsearchable"] == 0
    assert summary["thresholds"] == {"min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0}
    assert summary["reference"]["sha256"] == hashlib.sha256(
        (world.repo / REFERENCE).read_bytes()).hexdigest()
    views = {view["record"]["sequence"]: view for view in world.store.list_records()}
    hit = views[first]["annotations"][-1]
    assert hit["kind"] == "homology" and hit["actor"] == "owner"
    assert hit["payload"]["status"] == "hit" and hit["payload"]["hits"][0]["target"] == "ref1"
    assert hit["payload"]["hits"][0]["fident"] == 0.55
    assert views[second]["annotations"][-1]["payload"]["status"] == "no_hit"
    # chains screened into one family share its name, whichever construct they were
    assert views[third]["annotations"][-1]["payload"]["family"] == views[first]["annotations"][-1]["payload"]["family"]
    assert views[sequence(10)]["annotations"][-1]["payload"]["family"] == views[first]["annotations"][-1]["payload"]["family"]
    assert views[second]["annotations"][-1]["payload"]["family"] != views[first]["annotations"][-1]["payload"]["family"]
    # the checks read the answer: a hit warns on the 10-HDA line, no hit passes
    assert leakage(views[first])["level"] == "warn" and leakage(views[second])["level"] == "pass"
    # what was compared with what stays on disk
    directory = world.root / "homology" / summary["run_id"]
    assert [residues for _, residues in read_fasta(directory / "queries.fasta")] == sorted(
        {first, second, third, sequence(10)})
    account = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    assert account == summary
    assert (directory / "search" / "homology_hits.tsv").is_file()
    # the thresholds are the governed ones, passed to both frozen helpers
    assert tool.calls[0][0] == "search" and tool.calls[0][3:] == (0.3, 0.8)
    assert tool.calls[1] == ("cluster", 0.3, 0.8)
    assert world.store.verify()["ok"]


def test_running_it_again_appends_and_the_checks_read_the_newest(world):
    first = sequence(0)
    add(world, 2)
    prescreen(world, FakeMmseqs(hits={first: "ref1"}))
    prescreen(world, FakeMmseqs())                           # the reference was rebuilt: no hit now
    view = world.store.get(world.store.list_records()[0]["record_id"])
    assert [item["payload"]["status"] for item in view["annotations"]] == ["hit", "no_hit"]
    assert leakage(view)["level"] == "pass"
    assert world.store.annotated("homology") == 2            # counted once each
    assert len(list((world.root / "homology").iterdir())) == 2


def test_a_campaign_can_be_screened_on_its_own(world):
    world.store.create_campaign("OTHER", "temporal_pool", None, "", "owner")
    _submit(world.store, [{"measurement_id": "p1", "sequence": sequence(7)}], campaign="OTHER")
    add(world, 2)
    summary = prescreen(world, FakeMmseqs(), campaign_id="LEARN")
    assert summary["records"] == 2 and summary["campaign_id"] == "LEARN"
    other = world.store.list_records(campaign_id="OTHER")[0]
    assert other["annotations"] == []
    assert world.store.annotated("homology") == 2


# --- the retraining split uses the screened family ----------------------------------------


def test_the_split_keeps_a_screened_family_on_one_side_whatever_the_record_says():
    screened = {"kind": "homology", "payload": {"status": "no_hit", "hits": [], "family": "seq_family_1"}}
    views = [_make_view(index) for index in range(8)]
    for item in views[:4]:
        item["annotations"] = [screened]                 # four chains the screen put in one family
    # the newest annotation is the one read
    views[3]["annotations"] = [{"kind": "homology", "payload": {"family": "seq_old"}}, screened]
    # a family written on the record itself counts too
    views[4]["record"]["family_id"] = "written-in"
    views[5]["record"]["family_id"] = "written-in"
    sizes = sorted(len(members) for members in retrain.group_views(views).values())
    assert sizes == [1, 1, 2, 4]


def _make_view(index: int) -> dict:
    return {"record_id": f"r{index:03d}", "campaign_id": "LEARN", "campaign_lane": "learning",
            "evaluation": {"working_ready": True},
            "scoring": {"status": "scored", "label_log10": 0.7},
            "record": {"sequence": sequence(index), "construct_id": f"C{index}"}}


# --- the API ------------------------------------------------------------------------------


def api_of(world) -> LabApi:
    api = LabApi(world.root, store=world.store, repo_root=world.repo)
    api._tool = {"available": True, "backend": "fake:mmseqs", "version": "fake-1"}
    return api


def test_the_api_reports_the_tool_and_lets_only_the_owner_run_the_screen(world, monkeypatch):
    add(world, 2)
    tool = FakeMmseqs(hits={sequence(0): "ref1"})
    real_prescreen = homology.prescreen

    def with_the_fake(store, **options):
        return real_prescreen(store, **{key: value for key, value in options.items() if key != "actor"},
                              search=tool.search, cluster=tool.cluster,
                              read_clusters=tool.read_clusters, make_id=tool.make_id)

    monkeypatch.setattr(homology, "prescreen", with_the_fake)
    api = api_of(world)
    status, payload = call(api, "GET", "/api/lab/homology", actor="lab")
    assert status == 200 and payload["homology"]["tool"]["available"] is True
    assert payload["homology"]["reference_present"] is True and payload["homology"]["annotated"] == 0
    status, payload = call(api, "POST", "/api/lab/homology", {}, actor="lab")
    assert status == 403 and world.store.annotated("homology") == 0
    status, payload = call(api, "POST", "/api/lab/homology", {})
    assert status == 200 and payload["homology"]["records"] == 2 and payload["homology"]["hit_records"] == 1
    status, payload = call(api, "GET", "/api/lab/homology")
    assert payload["homology"]["annotated"] == 2


def test_an_api_without_the_tool_says_so_instead_of_failing(world, monkeypatch):
    monkeypatch.setattr(homology, "available", lambda executables=(): {
        "available": False, "backend": None, "version": None})
    api = LabApi(world.root, store=world.store, repo_root=world.repo)
    status, payload = call(api, "GET", "/api/lab/homology")
    assert status == 200 and payload["homology"]["tool"]["available"] is False
    status, payload = call(api, "POST", "/api/lab/homology", {})
    assert status == 409 and "运行不了 MMseqs2" in payload["error"]


# --- the real thing ------------------------------------------------------------------------

needs_mmseqs = pytest.mark.skipif(importlib.util.find_spec("torch") is None,
                                  reason="the frozen homology helpers import the data package, which needs torch")


@pytest.fixture(scope="module")
def real_tool():
    tool = homology.available()
    if not tool["available"]:
        pytest.skip("MMseqs2 is not on this machine: no WSL distribution with it and none on the PATH")
    return tool


@needs_mmseqs
def test_the_real_helpers_find_a_homolog_and_put_mutants_in_one_family(tmp_path, real_tool):
    repo = tmp_path / "repo"
    (repo / REFERENCE).parent.mkdir(parents=True)
    (repo / REFERENCE).write_text(f">ref_short\n{SEQUENCE}\n>ref_adk\n{ADENYLATE_KINASE}\n",
                                  encoding="ascii")
    keeper = LabStore(tmp_path / "lab-intake")
    keeper.create_campaign("LEARN", "hda_specialist", "learning", "pilot", "owner")
    mutant = SEQUENCE[:-1] + "A"                       # one residue apart: one family
    fragment = ADENYLATE_KINASE[:40]                   # too short to cover the kinase: no hit
    views = _submit(keeper, [
        {"measurement_id": "m1", "construct_id": "C1", "sequence": SEQUENCE},
        {"measurement_id": "m2", "construct_id": "C2", "sequence": mutant},
        {"measurement_id": "m3", "construct_id": "C3", "sequence": fragment},
        {"measurement_id": "m4", "construct_id": "C4", "sequence": ADENYLATE_KINASE}],
        campaign="LEARN")
    summary = homology.prescreen(keeper, repo_root=repo, actor="owner")
    assert summary["sequences"] == 4 and summary["records"] == 4
    by_sequence = {view["record"]["sequence"]: keeper.get(view["record_id"]) for view in views}
    screened = {residues: item["annotations"][-1]["payload"] for residues, item in by_sequence.items()}
    assert screened[SEQUENCE]["status"] == "hit" and screened[SEQUENCE]["hits"][0]["target"] == "ref_short"
    assert screened[ADENYLATE_KINASE]["hits"][0]["target"] == "ref_adk"
    assert screened[mutant]["status"] == "hit" and screened[fragment]["status"] == "no_hit"
    # the mutant and its parent are one family; the fragment, the kinase and they are three
    assert screened[mutant]["family"] == screened[SEQUENCE]["family"]
    assert summary["families"] == 3
    assert screened[fragment]["family"] != screened[SEQUENCE]["family"]
    assert leakage(by_sequence[SEQUENCE])["level"] == "warn"
    assert leakage(by_sequence[fragment])["level"] == "pass"
    assert summary["backend"] == real_tool["backend"] and summary["mmseqs_version"]
    keeper.close()
