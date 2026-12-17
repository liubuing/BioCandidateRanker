"""Small, strict identity and JSON helpers shared by the public research workflows.

Every consumed file is bound to a SHA256 and byte size. JSONL is the canonical
interchange format because it streams, diffs cleanly, and keeps one record per
line for audit. Writers replace files atomically so an interrupted run does not
leave a half-written manifest.

中文：公开研究工作流共享的严格身份与 JSON 工具。每个被消费文件都绑定 SHA256 与
字节数；JSONL 作为规范交换格式，便于流式处理、审查和逐行定位。写入采用原子替换，
避免中断留下半份清单。
"""

from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator


def utc_now() -> str:
    """Return an ISO-8601 UTC timestamp with seconds precision.

    中文：返回秒级精度的 ISO-8601 UTC 时间戳。
    """
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: str | Path) -> str:
    """Hash a file in bounded memory.

    中文：用有界内存计算文件 SHA256。
    """
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_json(payload: Any) -> str:
    """Serialize JSON deterministically for hashing and comparison.

    中文：为哈希与比较生成确定性 JSON 序列化。
    """
    return json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
                      allow_nan=False)


def file_identity(path: str | Path, *, root: str | Path | None = None,
                  role: str | None = None, license_id: str | None = None,
                  url: str | None = None) -> dict[str, Any]:
    """Describe one source or artifact without reading it into memory.

    中文：描述一个来源或工件的身份，不把文件读入内存。
    """
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(source)
    base = Path(root).resolve() if root is not None else None
    try:
        shown = source.resolve().relative_to(base).as_posix() if base is not None else str(source)
    except ValueError:
        shown = str(source.resolve())
    identity: dict[str, Any] = {
        "path": shown,
        "sha256": sha256_file(source),
        "size_bytes": source.stat().st_size,
    }
    if role is not None:
        identity["role"] = role
    if license_id is not None:
        identity["license"] = license_id
    if url is not None:
        identity["url"] = url
    return identity


def verify_identity(identity: dict[str, Any], *, root: str | Path | None = None) -> None:
    """Raise unless a recorded file identity still matches the file on disk.

    中文：文件当前身份与记录不符即抛错。
    """
    shown = identity["path"]
    path = Path(shown)
    if root is not None and not path.is_absolute():
        path = Path(root) / path
    actual = file_identity(path)
    if actual["sha256"] != identity["sha256"] or actual["size_bytes"] != identity["size_bytes"]:
        raise ValueError(f"source identity mismatch: {shown}")


def read_json(path: str | Path) -> Any:
    """Read one UTF-8 JSON file.

    中文：读取一个 UTF-8 JSON 文件。
    """
    with Path(path).open("r", encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: str | Path, payload: Any) -> None:
    """Atomically write one human-readable UTF-8 JSON file.

    中文：原子写入一个可读的 UTF-8 JSON 文件。
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(target.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    os.replace(temporary, target)


def read_jsonl(path: str | Path) -> Iterator[dict[str, Any]]:
    """Yield non-blank JSONL rows, rejecting non-object rows.

    中文：逐行产出非空 JSONL 对象，拒绝非对象行。
    """
    with Path(path).open("r", encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            row = json.loads(line)
            if not isinstance(row, dict):
                raise ValueError(f"{path}:{number}: JSONL row must be an object")
            yield row


def write_jsonl(path: str | Path, rows: Iterable[dict[str, Any]]) -> int:
    """Atomically write JSONL and return the number of rows written.

    中文：原子写入 JSONL 并返回写入行数。
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(target.name + ".tmp")
    count = 0
    with temporary.open("w", encoding="utf-8", newline="\n") as handle:
        for row in rows:
            if not isinstance(row, dict):
                raise TypeError("JSONL rows must be objects")
            handle.write(canonical_json(row))
            handle.write("\n")
            count += 1
    os.replace(temporary, target)
    return count


def ensure_output_root(path: str | Path) -> Path:
    """Create and return a research output root.

    中文：创建并返回研究输出根目录。
    """
    target = Path(path)
    target.mkdir(parents=True, exist_ok=True)
    return target


__all__ = ["canonical_json", "ensure_output_root", "file_identity", "read_json",
           "read_jsonl", "sha256_file", "utc_now", "verify_identity", "write_json",
           "write_jsonl"]
