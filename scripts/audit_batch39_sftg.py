"""Read-only fixed-protocol search of the original SI SftG assayed chain."""
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"
QUERY_SHA = "6a625277716916544090cc74320406ec92663c0580b8f29b88f2dc1df56867d3"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def linux(path):
    return "/mnt/d/" + path.relative_to(Path("D:/")).as_posix()


def main():
    query = PILOT / "batch39-SftG-assayed-chain.fasta"
    target = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
    hits = PILOT / "batch39-SftG-development-hits.tsv"
    log = PILOT / "batch39-SftG-development.log"
    audit = PILOT / "batch39-SftG-homology-readonly-audit.json"
    if sha(target) != TARGET_SHA or sha(query) != QUERY_SHA:
        raise ValueError("Pinned actual query or development target changed")
    if any(path.exists() for path in (hits, log, audit)):
        raise ValueError("Preserve existing audit outputs")
    exe = ["wsl", "-d", "Ubuntu-24.04-D", "--", "/home/liubuing/.local/bin/mmseqs"]
    version = subprocess.check_output(exe + ["version"]).decode("utf-8").strip()
    if version != VERSION:
        raise ValueError("Pinned MMseqs version changed")
    command = exe + ["easy-search", linux(query), linux(target), linux(hits),
        linux(PILOT / "batch39-SftG-mmseqs-tmp"), "--min-seq-id", "0.3", "-c", "0.8",
        "--cov-mode", "0", "-s", "7.5", "--threads", "2", "--format-output",
        "query,target,fident,alnlen,qlen,tlen,qcov,tcov,evalue,bits"]
    with log.open("wb") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    rows = [line.split("\t") for line in hits.read_text().splitlines() if line.strip()]
    qualifying = [row for row in rows if float(row[2]) >= .3
                  and float(row[6]) >= .8 and float(row[7]) >= .8]
    if sha(target) != TARGET_SHA or sha(query) != QUERY_SHA:
        raise ValueError("Pinned read-only inputs changed during search")
    result = {"method": "Pinned actual-assayed-chain MMseqs search", "mmseqs_version": version,
        "command": command, "query": {"path": query.relative_to(ROOT).as_posix(), "sha256": sha(query)},
        "target": {"path": target.relative_to(ROOT).as_posix(), "sha256": sha(target)},
        "hits": {"path": hits.relative_to(ROOT).as_posix(), "sha256": sha(hits)},
        "log": {"path": log.relative_to(ROOT).as_posix(), "sha256": sha(log)},
        "raw_hit_count": len(rows), "qualifying_hit_count": len(qualifying), "raw_hits": rows,
        "cold_gate": "pass" if not qualifying else "fail_development_homology",
        "canonical_writes": False}
    audit.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"audit_sha256": sha(audit), "qualifying_hits": len(qualifying), "top": rows[:3]}))


if __name__ == "__main__":
    main()
