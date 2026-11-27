"""Protect frozen source evidence and unfinalized record identities from overwrite."""
import csv
import json
from pathlib import Path


def guard_source_destination(source: Path, expected_ids: set[str]) -> None:
    source = source.resolve()
    if source.parent.name == "temporal-absolute-kinetics":
        root = source.parents[3]
        protected = (
            root / "configs/public_kinetics_admissions.json",
            root / "artifacts/external/pool-quality-register-20261005/records.json",
        )
        for register in protected:
            if register.exists():
                payload = json.loads(register.read_text(encoding="utf-8"))
                records = payload if isinstance(payload, list) else payload["records"]
                if any(record["source_id"] == source.name for record in records):
                    raise ValueError(
                        f"source is already finalized; preserve its evidence and use a new reviewed version: {source.name}"
                    )
    table = source / "candidate_records.csv"
    if table.exists():
        with table.open(encoding="utf-8-sig", newline="") as handle:
            ids = [row["candidate_id"] for row in csv.DictReader(handle)]
        if len(ids) != len(set(ids)) or set(ids) != expected_ids:
            raise ValueError(f"source already contains other records; preserve and re-review it: {source.name}")
