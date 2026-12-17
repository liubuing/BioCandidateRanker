"""Orchestrate the read-only public full-text literature evidence workflow.

中文：编排只读公开全文文献证据工作流。仅写入 output_root/literature/ 下四个
交付文件，不修改正式账本、配置或任何来源资产。
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from biocandidate.public_research.evidence import (
    SCHEMA_VERSION,
    EvidenceVerifier,
    build_annotation_disposition,
    build_bias_report,
    build_gold_seed,
    build_measurement_review,
    mark_duplicate_measurements,
    read_article_metadata,
    read_fasta_sequences,
)
from biocandidate.public_research.identity import (
    file_identity,
    read_json,
    utc_now,
    write_json,
    write_jsonl,
)

SOURCE_REVIEW_PATH = "artifacts/external/public-database-pilot-20261118/source-review.json"
LEDGER_PATH = "artifacts/external/public-database-pilot-20261118/public-primary-source-review-ledger.json"
FINAL85_PATH = "configs/public_kinetics_quality_reviews_20261202_inherited_final85.json"
ROUTE3_PLAN_PATH = "artifacts/external/public-database-pilot-20261118/ROUTE3-SELF-RUN-PILOT-PLAN-CN.md"
ROUTE3_RECEIPT_PATH = (
    "artifacts/external/public-database-pilot-20261118/route3-execution-package-20261202/"
    "route3-execution-package-receipt.json"
)


def _load_csv(path: Path) -> dict[str, tuple[dict[str, str], int]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        rows: dict[str, tuple[dict[str, str], int]] = {}
        for index, row in enumerate(reader):
            candidate_id = (row.get("candidate_id") or "").strip()
            if not candidate_id:
                raise ValueError(f"{path}: data row {index} has no candidate_id")
            if candidate_id in rows:
                raise ValueError(f"{path}: duplicate candidate_id {candidate_id}")
            rows[candidate_id] = (row, index)
    return rows


def _unique_bindings(bindings: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen: set[str] = set()
    unique: list[dict[str, Any]] = []
    for binding in bindings:
        path = binding["path"]
        if path not in seen:
            seen.add(path)
            unique.append(binding)
    return unique


def _select_article(
    bindings: list[dict[str, Any]],
    candidate: dict[str, str],
    source_id: str,
    metadata_cache: dict[str, dict[str, Any]],
    repo_root: Path,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    xml_bindings = [binding for binding in bindings if binding["path"].lower().endswith(".xml")]
    if not xml_bindings:
        return {}, None
    for binding in xml_bindings:
        path = binding["path"]
        if path not in metadata_cache:
            metadata_cache[path] = read_article_metadata(
                repo_root / path, repo_root=repo_root, identity=binding,
            )
    doi = (candidate.get("article_doi") or "").strip().lower()
    for binding in xml_bindings:
        metadata = metadata_cache[binding["path"]]
        if doi and (metadata.get("doi") or "").lower() == doi:
            return metadata, binding
    pmcid = source_id.rsplit("-", 1)[-1].upper()
    for binding in xml_bindings:
        if pmcid and pmcid.lower() in binding["path"].lower():
            return metadata_cache[binding["path"]], binding
    binding = xml_bindings[0]
    return metadata_cache[binding["path"]], binding


def _report_record(report_path: Path, review: dict[str, Any]) -> dict[str, Any]:
    report = read_json(report_path)
    matches = [row for row in report.get("records", [])
               if row.get("candidate_id") == review.get("candidate_id")]
    if len(matches) != 1:
        raise ValueError(f"{report_path}: expected one record for {review.get('candidate_id')}")
    record = matches[0]
    if record.get("conclusion") != review.get("conclusion"):
        raise ValueError(f"{report_path}: conclusion mismatch for {review.get('candidate_id')}")
    return record


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Run workflow 2 and return a summary dictionary.

    ``output_root`` is ``artifacts/public-research-20261216``; all writes stay in
    its ``literature/`` child.  The function is intentionally read-only with
    respect to source evidence, configs, ledgers, and frozen files.

    中文：运行工作流2并返回摘要。output_root 为 artifacts/public-research-20261216，
    所有写入均限定于其 literature/ 子目录；来源证据、配置、账本与冻结文件只读。
    """
    repo_root = Path(repo_root).resolve()
    output_root = Path(output_root).resolve()
    output_dir = output_root / "literature"
    verifier = EvidenceVerifier(repo_root)

    source_review_identity = verifier.identity(SOURCE_REVIEW_PATH, role="source_review_408")
    ledger_identity = verifier.identity(LEDGER_PATH, role="primary_source_review_ledger")
    final85_identity = verifier.identity(FINAL85_PATH, role="inherited_final85_quality_review")
    source_review = read_json(repo_root / SOURCE_REVIEW_PATH)
    final85 = read_json(repo_root / FINAL85_PATH)

    annotations_input = source_review.get("dispositions") or []
    reviews_input = final85.get("records") or []
    if len(annotations_input) != source_review.get("annotation_count"):
        raise ValueError("source-review annotation count does not match dispositions")
    if len(reviews_input) != final85.get("counts", {}).get("reviewed"):
        raise ValueError("final85 reviewed count does not match records")
    if source_review.get("newly_admitted_records") != 0 or final85.get("newly_admitted_records") != 0:
        raise ValueError("input unexpectedly declares new admissions")

    source_reviews = {
        annotation_id: review
        for review in source_review.get("source_reviews", [])
        for annotation_id in review.get("annotation_ids", [])
    }
    reviewed_ids = set(source_reviews)
    disposition_ids = {row["candidate_id"] for row in annotations_input}
    if reviewed_ids != disposition_ids.intersection(reviewed_ids):
        raise ValueError("source-review annotation ids do not match dispositions")
    if len(source_reviews) != source_review.get("source_reviewed_annotations"):
        raise ValueError("source-reviewed annotation count mismatch")

    article_cache: dict[str, dict[str, Any]] = {}
    annotations: list[dict[str, Any]] = []
    for disposition in annotations_input:
        review = source_reviews.get(disposition["candidate_id"])
        article: dict[str, Any] = {}
        primary_identity = None
        if review is not None:
            source_file = review.get("source_file")
            if not source_file:
                raise ValueError(f"source review {review.get('pmcid')} has no source_file")
            relative = (Path("artifacts/external/public-database-pilot-20261118") / source_file).as_posix()
            primary_identity = verifier.identity(
                relative, expected_sha256=review.get("source_sha256"), role="reviewed_primary_article",
            )
            article = read_article_metadata(
                repo_root / relative, repo_root=repo_root, identity=primary_identity,
            )
            article_cache[relative] = article
        annotations.append(build_annotation_disposition(
            disposition,
            source_review=review,
            article=article,
            primary_identity=primary_identity,
            source_review_identity=source_review_identity,
            ledger_identity=ledger_identity,
        ))

    csv_cache: dict[str, dict[str, tuple[dict[str, str], int]]] = {}
    fasta_cache: dict[str, list[dict[str, Any]]] = {}
    measurements: list[dict[str, Any]] = []
    for review in reviews_input:
        original_bindings = review.get("evidence_bindings") or []
        if not original_bindings:
            raise ValueError(f"{review.get('candidate_id')}: no evidence bindings")
        bindings = _unique_bindings(verifier.bindings(original_bindings))
        candidate_binding = next(
            (binding for binding in bindings if binding["role"] == "candidate_measurement_table"),
            None,
        )
        if candidate_binding is None:
            raise ValueError(f"{review.get('candidate_id')}: no candidate_records.csv binding")
        candidate_path = candidate_binding["path"]
        if candidate_path not in csv_cache:
            csv_cache[candidate_path] = _load_csv(repo_root / candidate_path)
        candidate_row = csv_cache[candidate_path].get(review["candidate_id"])
        if candidate_row is None:
            raise ValueError(f"{candidate_path}: missing {review['candidate_id']}")
        candidate, source_row_index = candidate_row

        report_identity = verifier.identity(review["file"], role="inherited_final85_source_report")
        _report_record(repo_root / review["file"], review)
        article, primary_identity = _select_article(
            bindings, candidate, review["source_id"], article_cache, repo_root,
        )

        sequence_record = None
        fasta_binding = next(
            (binding for binding in bindings if binding["role"] == "construct_sequence_fasta"),
            None,
        )
        if fasta_binding is not None:
            fasta_path = fasta_binding["path"]
            if fasta_path not in fasta_cache:
                fasta_cache[fasta_path] = read_fasta_sequences(repo_root / fasta_path)
            matches = [record for record in fasta_cache[fasta_path]
                       if record["sha256"] == review.get("sequence_sha256")]
            if len(matches) != 1:
                raise ValueError(f"{fasta_path}: expected one sequence hash match for "
                                 f"{review['candidate_id']}")
            sequence_record = matches[0]

        measurements.append(build_measurement_review(
            review,
            candidate,
            source_row_index,
            candidate_path=candidate_path,
            article=article,
            primary_identity=primary_identity,
            bindings=bindings,
            final85_identity=final85_identity,
            report_identity=report_identity,
            sequence_record=sequence_record,
        ))

    mark_duplicate_measurements(measurements)
    gold_seed = build_gold_seed(measurements)

    route3_plan_identity = verifier.identity(ROUTE3_PLAN_PATH, role="route3_planning_only")
    route3_receipt_identity = verifier.identity(
        ROUTE3_RECEIPT_PATH, role="route3_planning_receipt",
    )
    route3_receipt = read_json(repo_root / ROUTE3_RECEIPT_PATH)
    route3 = {
        "status": route3_receipt.get("status"),
        "wet_experiment_performed": route3_receipt.get("wet_experiment_performed"),
        "measurements_created": 0,
        "measurement_reviews_created": 0,
        "plan": route3_plan_identity,
        "receipt": route3_receipt_identity,
        "policy": "Planning assumptions, procurement checklists, and historical reported values are not "
        "new measurements; route3 remains unchanged and contributes no rows",
    }
    input_identities = {
        "source_review": {
            **source_review_identity,
            "annotation_count": source_review["annotation_count"],
            "source_reviewed_annotations": source_review["source_reviewed_annotations"],
        },
        "ledger": ledger_identity,
        "final85": {
            **final85_identity,
            "reviewed": final85["counts"]["reviewed"],
            "passed": final85["counts"]["passed"],
            "pending": final85["counts"]["pending"],
        },
    }
    bias_report = build_bias_report(
        annotations,
        measurements,
        gold_seed,
        input_identities=input_identities,
        route3=route3,
        generated_at=utc_now(),
    )

    annotation_count = write_jsonl(output_dir / "annotations.jsonl", annotations)
    measurement_count = write_jsonl(output_dir / "measurements.jsonl", measurements)
    gold_count = write_jsonl(output_dir / "gold_seed.jsonl", gold_seed)
    write_json(output_dir / "bias_report.json", bias_report)

    files = {}
    for name, count in (
        ("annotations.jsonl", annotation_count),
        ("measurements.jsonl", measurement_count),
        ("gold_seed.jsonl", gold_count),
        ("bias_report.json", None),
    ):
        identity = file_identity(output_dir / name, root=repo_root)
        identity["rows"] = count
        files[name] = identity
    return {
        "schema_version": SCHEMA_VERSION,
        "output_dir": output_dir.relative_to(repo_root).as_posix()
        if output_dir.is_relative_to(repo_root) else output_dir.as_posix(),
        "counts": bias_report["counts"],
        "files": files,
        "new_admissions": 0,
        "claim_boundary": "Read-only evidence conversion; no finalize, no canonical ledger write, no commit",
    }


__all__ = [
    "FINAL85_PATH",
    "LEDGER_PATH",
    "ROUTE3_PLAN_PATH",
    "ROUTE3_RECEIPT_PATH",
    "SOURCE_REVIEW_PATH",
    "run",
]
