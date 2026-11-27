"""Acquire official public kinetics metadata with byte hashes and bounded requests."""
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/external/public-database-pilot-20261118"


def fetch(url: str, name: str, limit: int = 120 * 1024**2,
          form: dict | None = None, timeout: int = 35) -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    target = OUT / name
    receipt_path = target.with_name(target.name + ".receipt.json")
    if target.exists() and receipt_path.exists():
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        if hashlib.sha256(target.read_bytes()).hexdigest() != receipt["sha256"]:
            raise ValueError(f"cached file changed: {target}")
        return receipt
    receipt = {"url": url, "retrieved_at_utc": datetime.now(timezone.utc).isoformat()}
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "BioCandidateRanker-data-audit/1.0"},
                                     data=urllib.parse.urlencode(form).encode() if form else None)
        with urllib.request.urlopen(req, timeout=timeout) as response:
            payload = response.read(limit + 1)
            if len(payload) > limit:
                raise ValueError("download exceeds byte limit")
            if name.endswith(".tar.gz") and not payload.startswith(b"\x1f\x8b"):
                raise ValueError("content mismatch: expected gzip, received a non-gzip response")
            receipt.update(final_url=response.url, content_type=response.headers.get("Content-Type"),
                           status=response.status, bytes=len(payload),
                           sha256=hashlib.sha256(payload).hexdigest())
        target.write_bytes(payload)
    except Exception as exc:
        receipt.update(error=f"{type(exc).__name__}: {exc}")
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url")
    parser.add_argument("--name")
    parser.add_argument("--timeout", type=int, default=35,
                        help="Per-socket timeout in seconds (1-120)")
    parser.add_argument("--manifest", type=Path,
                        help="JSON list of public URL/name pairs; bounded to two concurrent downloads")
    parser.add_argument("--download-brenda", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.timeout <= 120:
        parser.error("timeout must be between 1 and 120 seconds")
    if args.manifest:
        entries = json.loads(args.manifest.read_text(encoding="utf-8"))
        if not isinstance(entries, list) or any(
            not isinstance(entry, dict)
            or not isinstance(entry.get("name"), str)
            or Path(entry["name"]).name != entry["name"]
            or urllib.parse.urlparse(entry.get("url", "")).scheme != "https"
            for entry in entries
        ):
            parser.error("manifest must contain HTTPS URLs and simple filenames")
        with ThreadPoolExecutor(max_workers=2) as pool:
            for receipt in pool.map(lambda entry: fetch(entry["url"], entry["name"], timeout=args.timeout), entries):
                print(json.dumps(receipt), flush=True)
        return
    if args.download_brenda:
        print(json.dumps(fetch("https://www.brenda-enzymes.org/download.php",
                               "brenda_2026_1.official.json.tar.gz",
                               form={"dlfile": "dl-json", "accept-license": "1"}),
                         indent=2))
        return
    if args.url:
        if not args.name or Path(args.name).name != args.name:
            parser.error("provide a simple output filename")
        print(json.dumps(fetch(args.url, args.name, timeout=args.timeout), indent=2))
        return
    for url, name in (
        ("https://www.brenda-enzymes.org/download.php", "brenda-download.html"),
        ("https://www.brenda-enzymes.org/license.php", "brenda-license.html"),
        ("https://www.beilstein-strenda-db.org/strenda/public/query.xhtml", "strenda-query.html"),
        ("https://www.beilstein-strenda-db.org/strenda/termsConditions.xhtml", "strenda-terms.html"),
    ):
        print(json.dumps(fetch(url, name)), flush=True)


if __name__ == "__main__":
    main()
