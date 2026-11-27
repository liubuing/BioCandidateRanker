"""Inspect a published Zenodo ZIP via bounded byte ranges; do not download the full archive."""
import argparse
import hashlib
import io
import json
import re
import urllib.request
import zipfile
from pathlib import Path

from acquire_public_kinetics import OUT

MAX_RANGE = 32 * 1024 * 1024
MAX_TOTAL = 64 * 1024 * 1024
MAX_MEMBER = 8 * 1024 * 1024


class RangeReader(io.RawIOBase):
    def __init__(self, url, size):
        if not url.startswith("https://zenodo.org/api/records/") or not url.endswith("/content"):
            raise ValueError("only explicit public Zenodo file URLs are supported")
        self.url, self.size, self.position = url, size, 0
        self.ranges, self.total, self.etag = [], 0, None

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        target = offset + (self.position if whence == io.SEEK_CUR else self.size if whence == io.SEEK_END else 0)
        if target < 0:
            raise ValueError("negative seek")
        self.position = target
        return self.position

    def read(self, size=-1):
        size = max(0, min(self.size - self.position, self.size if size < 0 else size))
        if not size:
            return b""
        if size > MAX_RANGE or self.total + size > MAX_TOTAL:
            raise ValueError("bounded inspection byte budget exceeded")
        start, end = self.position, self.position + size - 1
        headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity",
                   "User-Agent": "BioCandidateRanker public evidence review"}
        if self.etag:
            headers["If-Match"] = self.etag
        request = urllib.request.Request(self.url, headers=headers)
        with urllib.request.urlopen(request, timeout=60) as response:
            match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
            if response.status != 206 or match is None or tuple(map(int, match.groups())) != (start, end, self.size):
                raise ValueError("server did not honor the exact byte range; full response will not be read")
            etag = response.headers.get("ETag")
            if self.etag and etag != self.etag:
                raise ValueError("archive ETag changed during inspection")
            self.etag = etag
            data = response.read(size + 1)
            if len(data) != size:
                raise ValueError("byte-range response length mismatch")
        self.position += size
        self.total += size
        self.ranges.append({"start": start, "end": end, "sha256": hashlib.sha256(data).hexdigest()})
        return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--record", type=int, required=True)
    parser.add_argument("--file", required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--member", help="Read one explicit member, at most 8 MiB, into the output basename")
    args = parser.parse_args()
    if Path(args.name).name != args.name:
        raise ValueError("output name must be a basename within the public pilot")
    metadata = json.loads(args.metadata.read_text(encoding="utf-8"))
    record = next(r for r in metadata["hits"]["hits"] if int(r["id"]) == args.record)
    entry = next(f for f in record["files"] if f["key"] == args.file)
    reader = RangeReader(entry["links"]["self"], entry["size"])
    try:
        with zipfile.ZipFile(reader) as archive:
            files = [{"member": info.filename, "size": info.file_size,
                      "compressed_size": info.compress_size, "crc32": f"{info.CRC:08x}",
                      "compression": info.compress_type, "header_offset": info.header_offset}
                     for info in archive.infolist()]
            data = None
            if args.member:
                info = archive.getinfo(args.member)
                if info.file_size > MAX_MEMBER or info.is_dir():
                    raise ValueError("selected member exceeds the bounded read limit or is a directory")
                with archive.open(info) as handle:
                    data = handle.read(MAX_MEMBER + 1)
                if len(data) != info.file_size:
                    raise ValueError("selected member size mismatch")
                files = [f for f in files if f["member"] == args.member]
        report = {"record_id": args.record, "archive": args.file, "url": reader.url,
                  "declared_size": reader.size, "declared_checksum": entry.get("checksum"),
                  "whole_archive_checksum_verified": False,
                  "metadata_sha256": hashlib.sha256(args.metadata.read_bytes()).hexdigest(),
                  "server_etag": reader.etag, "retrieved_bytes": reader.total,
                  "retrieved_ranges": reader.ranges, "members": files,
                  "scope": "Bounded public archive access; no measurement admission"}
        if data is None:
            (OUT / args.name).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        else:
            report.update(member_crc32_verified=True, file_sha256=hashlib.sha256(data).hexdigest())
            (OUT / args.name).write_bytes(data)
            (OUT / (args.name + ".receipt.json")).write_text(
                json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        relevant = [f for f in files if f["member"].lower().endswith(
            (".csv", ".tsv", ".xlsx", ".pdf", ".docx", ".fasta", ".fa", ".txt", ".gb"))]
        print(json.dumps({"members": len(files), "retrieved_bytes": reader.total,
                          "potential_evidence_members": relevant[:15]}, ensure_ascii=False))
    finally:
        reader.close()


if __name__ == "__main__":
    main()
