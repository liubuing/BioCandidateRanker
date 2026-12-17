"""Optional MMseqs2 pre-screen of what the laboratory measures.

Two questions are asked of the sequences in the store, at the governed
thresholds (30% identity, 80% coverage, coverage mode 0) and through the
frozen MMseqs2 helpers:

* is a measured chain homologous to anything in the development corpus the
  working model was trained on? A hit does not stop the working model, but
  the temporal pool requires zero homology, and a residual measured on a
  homolog of a training sequence reads better than it is;
* which measured chains are homologous to each other? That is the family
  the retraining split keeps on one side.

The answers are attached to every record as a ``homology`` annotation.
Like everything in the store that is append-only, and the checks read the
newest. Nothing here holds up an upload: without MMseqs2, or until someone
runs this, the homology check simply says "not run". Each run keeps its
query file, its hit table and an account under the store's own
``homology/`` directory, so a later reader can see what was compared.

中文：对实验室测定的序列做可选的 MMseqs2 预筛，用受治理的阈值（30% 一致性、80% 覆盖度、
cov-mode 0）与冻结的 MMseqs2 辅助函数问两个问题：测定链与工作模型训练用的开发语料是否
同源（命中不妨碍工作模型，但时间池要求零同源，且在训练序列的同源体上测得的残差偏乐观）；
测定链彼此是否同源（即重训划分整组同侧的家族）。结果作为 homology 注释附在每条记录上，
只追加，检查读取最新一条。本模块不阻塞上传：没有 MMseqs2 或尚未运行时，同源检查显示
「未运行」。每次运行的查询文件、命中表与说明都保存在存储自己的 homology/ 目录下。
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

from .store import LabStore

#: Where MMseqs2 is looked for, in order: the project's WSL distribution, then the PATH.
BACKENDS = ("wsl:Ubuntu-24.04-D:/home/liubuing/.local/bin/mmseqs", "mmseqs")
#: The unique proteins of the development corpus, as the frozen split was built from.
REFERENCE = "artifacts/homology-final/unique_proteins.fasta"
MIN_IDENTITY = 0.3
COVERAGE = 0.8
THRESHOLDS = {"min_identity": MIN_IDENTITY, "coverage": COVERAGE, "coverage_mode": 0}
#: The columns the frozen search writes, in the order it writes them.
COLUMNS = ("query", "target", "fident", "qcov", "tcov", "evalue", "bits")


class HomologyUnavailable(RuntimeError):
    """MMseqs2 or its reference cannot be run here; the checks keep saying "not run".

    中文：这里运行不了 MMseqs2 或找不到参考库；同源检查继续显示「未运行」。
    """


def _argv(executable: str) -> list[str]:
    """The command that runs MMseqs2: inside a WSL distribution, or a plain executable.

    中文：运行 MMseqs2 的命令：WSL 发行版内，或普通可执行文件。
    """
    if executable.startswith("wsl:"):
        parts = executable.split(":", 2)
        if len(parts) != 3:
            raise ValueError("WSL 里的 MMseqs2 要写成 wsl:<发行版>:<命令>")
        return ["wsl", "-d", parts[1], parts[2]]
    return [executable]


def version(executable: str) -> str | None:
    """What MMseqs2 answers to ``version``, or ``None`` when it cannot be run.

    中文：MMseqs2 对 version 的回答；运行不了时为 None。
    """
    try:
        done = subprocess.run(_argv(executable) + ["version"], check=False, capture_output=True,
                              text=True, errors="replace", timeout=180)
    except (OSError, ValueError, subprocess.SubprocessError):
        return None
    reported = (done.stdout or "").strip()
    return reported if done.returncode == 0 and reported else None


def available(executables: Sequence[str] = BACKENDS) -> dict[str, Any]:
    """The first MMseqs2 that answers, and what it says. None being found is not an error.

    中文：第一个应答的 MMseqs2 及其版本；找不到不算错误。
    """
    for executable in executables:
        reported = version(executable)
        if reported:
            return {"available": True, "backend": executable, "version": reported}
    return {"available": False, "backend": None, "version": None}


def _sequence(value: Any) -> str:
    return "".join(str(value or "").split()).upper()


def _frozen(name: str) -> Callable:
    """A helper from the frozen homology module, imported where it is used.

    中文：冻结的同源模块里的辅助函数，在用到的地方才导入。
    """
    import biocandidate.data.homology as module

    return getattr(module, name)


def _read_hits(path: Path) -> dict[str, dict[str, Any]]:
    """The top hit of each query, by query id.

    中文：每个查询的最佳命中，按查询编号索引。
    """
    hits: dict[str, dict[str, Any]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < len(COLUMNS) or parts[0] == "query":
            continue
        row = dict(zip(COLUMNS, (part.strip() for part in parts)))
        for name in ("fident", "qcov", "tcov", "evalue", "bits"):
            row[name] = float(row[name])
        hits.setdefault(row["query"], row)
    return hits


def _write_queries(sequences: Sequence[str], path: Path, make_id: Callable) -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    named = {}
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for sequence in sorted(sequences):
            try:
                identifier = make_id(sequence)
            except (UnicodeEncodeError, ValueError):
                continue          # a chain that cannot be named cannot be searched
            named[identifier] = sequence
            handle.write(f">{identifier}\n{sequence}\n")
    return named


def prescreen(store: LabStore, *, repo_root: Path | str, campaign_id: str | None = None,
              executables: Sequence[str] = BACKENDS, reference: str = REFERENCE,
              actor: str = "system", search: Callable | None = None,
              cluster: Callable | None = None, read_clusters: Callable | None = None,
              make_id: Callable | None = None) -> dict[str, Any]:
    """Search and cluster every sequence in the store, and attach the result to its records.

    The callables default to the frozen MMseqs2 helpers; tests pass fakes.
    Returns what was done. Raises :class:`HomologyUnavailable` when nothing
    can be run, and then nothing in the store has changed.

    中文：检索并聚类库中全部序列，把结果附到对应记录上。这些可调用对象默认是冻结的
    MMseqs2 辅助函数，测试传入假实现。返回做了什么。什么都运行不了时抛出
    HomologyUnavailable，此时存储没有任何改动。
    """
    tool = available(executables)
    if not tool["available"]:
        raise HomologyUnavailable("这台机器上运行不了 MMseqs2：同源检查继续显示「未运行」，"
                                  "不影响上传和反馈")
    reference_path = Path(repo_root) / reference
    if not reference_path.is_file():
        raise HomologyUnavailable(f"找不到参考序列库 {reference}（开发语料的唯一蛋白序列）")
    views = store.list_records(campaign_id=campaign_id)
    by_sequence: dict[str, list[str]] = {}
    for view in views:
        sequence = _sequence(view["record"].get("sequence"))
        if sequence:
            by_sequence.setdefault(sequence, []).append(view["record_id"])
    if not by_sequence:
        raise HomologyUnavailable("库里还没有带序列的记录，没有可检索的内容")

    search = search or _frozen("run_mmseqs_easy_search")
    cluster = cluster or _frozen("run_mmseqs_easy_cluster")
    read_clusters = read_clusters or _frozen("read_mmseqs_clusters")
    make_id = make_id or _frozen("sequence_id")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"{stamp}-{uuid.uuid4().hex[:8]}"
    directory = store.root / "homology" / run_id
    named = _write_queries(by_sequence, directory / "queries.fasta", make_id)
    if not named:
        raise HomologyUnavailable("库中的序列都无法写成检索用的 FASTA")
    hits = _read_hits(Path(search(
        tool["backend"], directory / "queries.fasta", reference_path, directory / "search",
        min_identity=MIN_IDENTITY, coverage=COVERAGE)))
    families = read_clusters(cluster(
        tool["backend"], directory / "queries.fasta", directory / "cluster",
        min_identity=MIN_IDENTITY, coverage=COVERAGE))
    reference_digest = hashlib.sha256(reference_path.read_bytes()).hexdigest()

    summary: dict[str, Any] = {"run_id": run_id, "backend": tool["backend"],
                               "mmseqs_version": tool["version"],
                               "reference": {"path": reference, "sha256": reference_digest},
                               "thresholds": dict(THRESHOLDS), "campaign_id": campaign_id,
                               "sequences": len(named), "records": 0, "hit_records": 0,
                               "families": 0, "unsearchable": 0}
    family_of: dict[str, str] = {}
    for identifier, sequence in named.items():
        hit = hits.get(identifier)
        family = str(families.get(identifier) or identifier)
        family_of[identifier] = family
        payload = {"status": "hit" if hit else "no_hit", "hits": [] if hit is None else [hit],
                   "family": family, "run_id": run_id, "backend": tool["backend"],
                   "reference": dict(summary["reference"]), "thresholds": dict(THRESHOLDS)}
        for record_id in by_sequence[sequence]:
            store.annotation(record_id, "homology", payload, actor)
            summary["records"] += 1
            summary["hit_records"] += bool(hit)
    searched = set(named.values())
    summary["unsearchable"] = sum(len(ids) for sequence, ids in by_sequence.items()
                                  if sequence not in searched)
    summary["families"] = len(set(family_of.values()))
    (directory / "run.json").write_text(json.dumps(summary, indent=2, sort_keys=True,
                                                   ensure_ascii=False), encoding="utf-8")
    return summary


def annotated(store: LabStore) -> int:
    """How many records carry a homology annotation.

    中文：带有同源注释的记录数。
    """
    return store.annotated("homology")


__all__ = ["BACKENDS", "HomologyUnavailable", "MIN_IDENTITY", "REFERENCE", "THRESHOLDS",
           "annotated", "available", "prescreen", "version"]
