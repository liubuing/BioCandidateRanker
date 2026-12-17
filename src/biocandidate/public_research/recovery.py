"""Deterministic, non-admitting recovery tickets for pending public evidence.

The workflow consumes the read-only literature outputs and writes only
``output_root/next``.  Recovered sequences, parsed-document metadata, homology
reruns and author-request drafts are local recovery artifacts.  Proposed gate
deltas are advisory: conclusions, admission state and canonical ledgers are never
changed here.

中文：为待恢复公开证据生成确定性 recovery ticket。只写 output_root/next；
序列恢复、文献解析、同源重跑和作者请求草稿均为本地工件。proposed_gate_deltas
仅供人工复核，绝不自动改变结论、准入或正式账本。
"""

from __future__ import annotations

import csv
import hashlib
import os
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable

from biocandidate.data.homology import run_mmseqs_easy_search
from biocandidate.data.variants import apply_substitutions
from biocandidate.public_research.evidence import (
    EvidenceVerifier,
    binding_role,
    compute_evidence_hash,
    read_article_metadata,
    read_fasta_sequences,
)
from biocandidate.public_research.identity import (
    canonical_json,
    file_identity,
    read_json,
    read_jsonl,
    utc_now,
    write_json,
    write_jsonl,
)

SCHEMA_VERSION = "public-evidence-recovery/1"
MEASUREMENT_LAYER = "measurement_reviews"
ANNOTATION_LAYER = "annotation_dispositions"
MMSEQS_EXECUTABLE = "wsl:Ubuntu-24.04-D:/home/liubuing/.local/bin/mmseqs"
MMSEQS_VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
MMSEQS_TARGET = "artifacts/external/absolute-kinetics-screen/dryad-4964723/homology/unikp_reference.fasta"
MMSEQS_TARGET_SHA256 = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"
CM_STAGING = "artifacts/external/public-database-pilot-20261118/batch60-inherited-setB-CM-processing-staging.json"
CM_RECEIPT = "artifacts/external/public-database-pilot-20261118/batch60-CM-processing-development-search-receipt.json"
CM_QUERY = "artifacts/external/public-database-pilot-20261118/batch60-inherited-setB-CM-processing-queries.fasta"
CM_HITS = "artifacts/external/public-database-pilot-20261118/batch60-CM-processing-development-hits.tsv"
CM_LOG = "artifacts/external/public-database-pilot-20261118/batch60-CM-processing-development.log"
PET28A_MAP = "artifacts/external/public-database-pilot-20261118/pet28a-published-map.pdf"
PET28A_N_TAG = "MGSSHHHHHHSSGLVPRGSH"
PET28A_C_TAG = "LEHHHHHH"
DOCUMENT_SUFFIXES = {".xml", ".pdf", ".docx", ".xlsx", ".zip"}
RAW_SUFFIXES = DOCUMENT_SUFFIXES | {".json", ".csv", ".fasta", ".gb", ".txt", ".tsv", ".cif"}
PRIORITY_ORDER = {"P0": 0, "P1": 1, "P2": 2, None: 3}

_CODON_TABLE = {
    codon: amino_acid
    for amino_acid, codons in {
        "F": "TTT TTC", "L": "TTA TTG CTT CTC CTA CTG", "I": "ATT ATC ATA",
        "M": "ATG", "V": "GTT GTC GTA GTG", "S": "TCT TCC TCA TCG AGT AGC",
        "P": "CCT CCC CCA CCG", "T": "ACT ACC ACA ACG", "A": "GCT GCC GCA GCG",
        "Y": "TAT TAC", "H": "CAT CAC", "Q": "CAA CAG", "N": "AAT AAC",
        "K": "AAA AAG", "D": "GAT GAC", "E": "GAA GAG", "C": "TGT TGC",
        "W": "TGG", "R": "CGT CGC CGA CGG AGA AGG", "G": "GGT GGC GGA GGG",
        "*": "TAA TAG TGA",
    }.items()
    for codon in codons.split()
}
_EXCERPT_TERMS = (
    "his", "tag", "primer", "vector", "pET", "initial rate", "kcat", "r446a",
    "normalization", "processing", "met residue", "supporting", "junction",
)


def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _sha256_text(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def _stable_id(prefix: str, payload: Any) -> str:
    return prefix + hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()[:20]


def _relative(path: Path, repo_root: Path) -> str:
    try:
        return path.resolve().relative_to(repo_root).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def _write_fasta(path: Path, records: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for record in records:
            handle.write(f">{record['sequence_id']}\n")
            sequence = record["sequence"]
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def _read_csv(path: Path) -> dict[str, dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return {row["candidate_id"]: row for row in csv.DictReader(handle)}


def _gate_delta(gate: str, current: str, proposed: str, basis: str,
                evidence: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "gate": gate,
        "current_status": current,
        "proposed_status": proposed,
        "basis": basis,
        "evidence": evidence,
        "auto_apply": False,
        "applied": False,
    }


def _measurement_priority(candidate_id: str) -> tuple[str, str]:
    if candidate_id.startswith("cm-cdt-"):
        return "P0", "cm_cdt_minus_m_versioning"
    if candidate_id.startswith("f3-sulfoglycosidase-"):
        return "P0", "f3_conflict_or_normalization_review"
    if candidate_id.startswith(("fern-hct-", "racx-")):
        return "P1", "full_chain_tag_junction_reconstruction_and_mmseqs"
    if candidate_id.startswith(("ttphos-", "gfus-", "phok-", "plltn3d-")):
        return "P2", "author_request_or_new_experiment"
    raise ValueError(f"no recovery priority mapping for pending candidate {candidate_id}")


def _annotation_class(status: str) -> tuple[str, str, bool, bool, list[str]]:
    if status == "before_temporal_cutoff" or status.startswith("excluded_"):
        return (
            "annotation_terminal", "terminal_no_recovery", False, True, [],
        )
    if "source_rights" in status:
        return (
            "annotation_source_rights", "deferred_source_rights", False, False,
            ["Keep the source-rights hold; reassess only if independent rights evidence changes."],
        )
    if status.startswith("citation_"):
        return (
            "annotation_citation_identity", "deferred_citation_identity_audit", False, False,
            ["Resolve citation identity separately before any scientific evidence recovery."],
        )
    if status == "primary_evidence_review_pending":
        return (
            "annotation_primary_review", "queued_primary_evidence_review", True, False,
            [
                "Resolve the source citation and inventory local primary/supplementary evidence.",
                "Parse bound XML/SI/PDF/DOCX/XLSX without creating a measurement.",
                "Record source locators and hashes; keep annotation disposition unchanged.",
            ],
        )
    if status.startswith("held_"):
        return (
            "annotation_construct_condition_recovery",
            "queued_construct_condition_recovery", True, False,
            [
                "Re-read bound primary and supplementary evidence for exact construct and conditions.",
                "Recover primers, tag/junction context and fixed-partner saturation only when explicit.",
                "Keep annotation-level status and zero-measurement boundary unchanged.",
            ],
        )
    raise ValueError(f"unclassified annotation status: {status}")


def _load_inputs(output_root: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    measurement_path = output_root / "literature" / "measurements.jsonl"
    annotation_path = output_root / "literature" / "annotations.jsonl"
    measurements = list(read_jsonl(measurement_path))
    annotations = list(read_jsonl(annotation_path))
    for row in measurements + annotations:
        if compute_evidence_hash(row) != row.get("evidence_hash"):
            raise ValueError(f"input evidence hash mismatch: {row.get('candidate_id')}")
    pending = [row for row in measurements if row.get("conclusion") == "pending"]
    skipped = [row for row in measurements if row.get("conclusion") != "pending"]
    if any(row.get("conclusion") != "passed" for row in skipped):
        raise ValueError("measurements input contains a non-pending, non-passed conclusion")
    if len({row["candidate_id"] for row in pending}) != len(pending):
        raise ValueError("duplicate pending candidate_id")
    if len({row["annotation_id"] for row in annotations}) != len(annotations):
        raise ValueError("duplicate annotation_id")
    return pending, skipped, annotations


def _discover_local_evidence(repo_root: Path, pending: list[dict[str, Any]]) -> set[str]:
    discovered: set[str] = set()
    source_root = repo_root / "artifacts" / "external" / "temporal-absolute-kinetics"
    for source_id in sorted({row["source_id"] for row in pending}):
        source_dir = source_root / source_id
        if not source_dir.is_dir():
            continue
        for current, directories, files in os.walk(source_dir):
            directories[:] = [name for name in directories if name != "homology"]
            for name in files:
                path = Path(current) / name
                if path.suffix.lower() not in RAW_SUFFIXES:
                    continue
                if path.parent == source_dir or "raw" in path.parts:
                    discovered.add(_relative(path, repo_root))
    for name in (CM_STAGING, CM_RECEIPT, CM_QUERY, CM_HITS, CM_LOG, PET28A_MAP):
        if (repo_root / name).is_file():
            discovered.add(name)
    return discovered


def _build_inventory(
    repo_root: Path,
    pending: list[dict[str, Any]],
    annotations: list[dict[str, Any]],
    input_paths: list[Path],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    verifier = EvidenceVerifier(repo_root)
    inventory: dict[str, dict[str, Any]] = {}

    def add(identity: dict[str, Any], *, bound: bool) -> None:
        shown = identity["path"]
        if shown not in inventory:
            inventory[shown] = {
                **identity,
                "format": Path(shown).suffix.lower() or "<none>",
                "bound_by_input": False,
                "discovered_local": False,
            }
        inventory[shown]["bound_by_input"] |= bound
        inventory[shown]["discovered_local"] |= not bound

    for path in input_paths:
        add(file_identity(path, root=repo_root, role="recovery_input"), bound=True)
    for row in pending + annotations:
        for identity in verifier.bindings(row.get("evidence_bindings") or []):
            add(identity, bound=True)
    for shown in sorted(_discover_local_evidence(repo_root, pending)):
        add(verifier.identity(shown, role=binding_role(shown)), bound=False)
    return [inventory[key] for key in sorted(inventory)], inventory


def _xml_text(path: Path) -> tuple[dict[str, Any], str]:
    metadata = read_article_metadata(path)
    root = ET.parse(path).getroot()
    for element in root.iter():
        if isinstance(element.tag, str):
            element.tag = element.tag.rsplit("}", 1)[-1]
    text = " ".join("".join(root.itertext()).split())
    return metadata, text


def _pdf_text(path: Path) -> tuple[int, str]:
    import fitz

    with fitz.open(path) as document:
        return len(document), "\n".join(page.get_text() for page in document)


def _docx_text(path: Path) -> tuple[dict[str, Any], str]:
    from docx import Document

    document = Document(path)
    parts = [paragraph.text for paragraph in document.paragraphs]
    table_rows = 0
    for table in document.tables:
        table_rows += len(table.rows)
        parts.extend(" | ".join(cell.text for cell in row.cells) for row in table.rows)
    return {"paragraphs": len(document.paragraphs), "tables": len(document.tables),
            "table_rows": table_rows}, "\n".join(parts)


def _xlsx_summary(path: Path) -> tuple[dict[str, Any], str]:
    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)
    sheets: dict[str, Any] = {}
    previews: list[str] = []
    try:
        for sheet in workbook.worksheets:
            rows = list(sheet.iter_rows(values_only=True))
            sheets[sheet.title] = {"rows": len(rows), "columns": sheet.max_column}
            for row in rows[:5]:
                previews.append(sheet.title + ": " + " | ".join("" if v is None else str(v) for v in row))
    finally:
        workbook.close()
    return {"sheets": sheets}, "\n".join(previews)


def _excerpts(text: str) -> list[str]:
    compact = " ".join(text.split())
    excerpts: list[str] = []
    for term in _EXCERPT_TERMS:
        match = re.search(re.escape(term), compact, re.IGNORECASE)
        if match is not None:
            excerpts.append(compact[max(0, match.start() - 180):match.end() + 320])
        if len(excerpts) >= 12:
            break
    return excerpts


def _parse_document(path: Path, identity: dict[str, Any]) -> dict[str, Any]:
    suffix = path.suffix.lower()
    row: dict[str, Any] = {
        "path": identity["path"], "sha256": identity["sha256"],
        "size_bytes": identity["size_bytes"], "format": suffix,
        "status": "parsed",
    }
    text = ""
    try:
        if suffix == ".xml":
            metadata, text = _xml_text(path)
            row["metadata"] = metadata
        elif suffix == ".pdf":
            pages, text = _pdf_text(path)
            row["pages"] = pages
        elif suffix == ".docx":
            metadata, text = _docx_text(path)
            row["metadata"] = metadata
        elif suffix == ".xlsx":
            metadata, text = _xlsx_summary(path)
            row["metadata"] = metadata
        elif suffix == ".zip":
            with zipfile.ZipFile(path) as archive:
                row["members"] = archive.namelist()[:100]
                row["member_count"] = len(archive.namelist())
        else:
            row["status"] = "unsupported"
        row["text_chars"] = len(text)
        if text:
            row["excerpts"] = _excerpts(text)
    except Exception as exc:  # Parsing failure is evidence status, never a scientific conclusion.
        row["status"] = "unavailable"
        row["error"] = f"{type(exc).__name__}: {exc}"
    row["evidence_hash"] = compute_evidence_hash(row)
    return row


def _parse_inventory(repo_root: Path, inventory: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for identity in inventory:
        if identity["format"] in DOCUMENT_SUFFIXES and identity["size_bytes"]:
            rows.append(_parse_document(repo_root / identity["path"], identity))
    return rows


def translate_dna(dna: str) -> str:
    """Translate a complete CDS, requiring one terminal stop and no internal stop."""
    sequence = "".join(dna.split()).upper()
    if not sequence or re.fullmatch(r"[ACGT]+", sequence) is None:
        raise ValueError("DNA must contain only A/C/G/T")
    if len(sequence) % 3:
        raise ValueError("DNA length is not divisible by three")
    residues: list[str] = []
    for start in range(0, len(sequence), 3):
        residue = _CODON_TABLE[sequence[start:start + 3]]
        if residue == "*":
            if start != len(sequence) - 3:
                raise ValueError("DNA contains an internal stop codon")
            return "".join(residues)
        residues.append(residue)
    raise ValueError("DNA lacks a terminal stop codon")


def _extract_racx_dna(text: str) -> str:
    marker = "RacX gene sequence"
    if marker not in text:
        raise ValueError("RacX SI DNA marker is missing")
    block = text.split(marker, 1)[1]
    lines: list[str] = []
    for line in block.splitlines():
        compact = "".join(line.split()).upper()
        if re.fullmatch(r"[ACGT]{10,}", compact):
            lines.append(compact)
        elif lines:
            break
    dna = "".join(lines)
    if len(dna) != 684:
        raise ValueError(f"unexpected RacX SI DNA length: {len(dna)}")
    return dna


def _recover_cm_cdt(
    repo_root: Path,
    output_dir: Path,
    pending: list[dict[str, Any]],
    verifier: EvidenceVerifier,
) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    selected = [row for row in pending if row["candidate_id"].startswith("cm-cdt-")]
    staging_identity = verifier.identity(CM_STAGING, role="cm_processing_staging")
    receipt_identity = verifier.identity(CM_RECEIPT, role="cm_processing_search_receipt",
                                        expected_sha256=None)
    staging = read_json(repo_root / CM_STAGING)
    receipt = read_json(repo_root / CM_RECEIPT)
    if receipt.get("returncode") != 0 or receipt.get("development_hit_rows") != 0:
        raise ValueError("CM processing receipt does not document a successful zero-hit search")
    if receipt.get("mmseqs_version") != MMSEQS_VERSION:
        raise ValueError("CM processing receipt MMseqs version changed")
    for key, shown in (("query_sha256", CM_QUERY), ("hits_sha256", CM_HITS),
                       ("log_sha256", CM_LOG)):
        verifier.identity(shown, expected_sha256=receipt.get(key), role="cm_processing_search_evidence")
    if (repo_root / CM_HITS).stat().st_size:
        raise ValueError("CM processing hits file is not empty")

    source_dir = repo_root / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC10520331"
    old_records = read_fasta_sequences(source_dir / "construct_sequences.fasta")
    old = {record["header"].split()[0]: record for record in old_records}
    _, si_text = _pdf_text(source_dir / "raw" / "mmc1.pdf")
    compact_si = " ".join(si_text.split())
    for phrase in ("*ScCMCDT 45825.5 45694.7b", "*DsCDTCM 44157.9 44026.0b",
                   "*MpCDTCM 44530.4 44399.7b", "cleavage of the N- terminal Met residue (-131.0 Da)"):
        if phrase not in compact_si:
            raise ValueError(f"CM processing evidence phrase missing: {phrase}")

    by_candidate: dict[str, dict[str, Any]] = {}
    versions: list[dict[str, Any]] = []
    affected: set[str] = set()
    for record in staging["records"]:
        ids = list(record["affected_candidate_ids"])
        if not set(ids).intersection(row["candidate_id"] for row in selected):
            continue
        old_id = record["old_sequence_id"]
        new_id = record["new_query_sequence_id"]
        old_record = old[old_id]
        sequence = record["new_sequence"]
        if not old_record["sequence"].startswith("M") or sequence != old_record["sequence"][1:]:
            raise ValueError(f"CM recovery is not exactly one initiator-M removal: {old_id}")
        if record["old_sequence_sha256"] != old_record["sha256"]:
            raise ValueError(f"CM old sequence hash mismatch: {old_id}")
        if record["new_sequence_sha256"] != _sha256_text(sequence):
            raise ValueError(f"CM recovered sequence hash mismatch: {old_id}")
        if set(ids) != set(ids).intersection(row["candidate_id"] for row in selected):
            raise ValueError("CM staging mixes pending and non-pending candidate ids")
        affected.update(ids)
        version = {
            "schema_version": SCHEMA_VERSION,
            "sequence_id": new_id,
            "parent_sequence_id": old_id,
            "candidate_ids": ids,
            "sequence": sequence,
            "sequence_sha256": _sha256_text(sequence),
            "length_aa": len(sequence),
            "resolution_status": "source_observed_minus_m_version",
            "operation": record["operation"],
            "evidence": [staging_identity, receipt_identity],
            "reference_sequence_used_as_exact": False,
            "new_measurement_created": False,
        }
        versions.append(version)
        for candidate_id in ids:
            by_candidate[candidate_id] = version
    if affected != {row["candidate_id"] for row in selected} or len(versions) != 3:
        raise ValueError("CM staging does not cover exactly six pending rows and three chains")
    fasta_path = output_dir / "recovery" / "cm_cdt_minus_m.fasta"
    _write_fasta(fasta_path, versions)
    fasta_identity = file_identity(fasta_path, root=repo_root, role="cm_cdt_minus_m_fasta")
    for version in versions:
        version["evidence"].append(fasta_identity)
        version["evidence_hash"] = compute_evidence_hash(version)
    return by_candidate, versions, fasta_identity


def _recover_f3(
    repo_root: Path,
    pending: list[dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    source_dir = repo_root / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC11659886"
    records = read_fasta_sequences(source_dir / "construct_sequences.fasta")
    sequences = {record["header"].split()[0]: record["sequence"] for record in records}
    wt = sequences["yg-wt"]
    mutant = sequences["yg-r446a"]
    differences = [index for index, pair in enumerate(zip(wt, mutant)) if pair[0] != pair[1]]
    if len(wt) != len(mutant) or len(differences) != 1:
        raise ValueError("YG R446A stored chains do not differ by exactly one residue")
    position = differences[0] + 1
    if wt[position - 1] != "R" or mutant[position - 1] != "A":
        raise ValueError("YG R446A stored substitution is not R->A")
    if apply_substitutions(wt, f"R{position}A") != mutant:
        raise ValueError("YG R446A point-mutation reconstruction failed")
    _, si_text = _pdf_text(source_dir / "raw" / "bg4c00088_si_001.pdf")
    if "R446A" not in si_text:
        raise ValueError("F3 SI does not contain the R446A label")
    csv_rows = _read_csv(source_dir / "candidate_records.csv")
    row_018 = csv_rows["f3-sulfoglycosidase-018"]
    kcat = float(row_018["kcat_s-1"])
    enzyme_nm = float(row_018["enzyme_concentration_nM"])
    return {
        "f3-sulfoglycosidase-016": {
            "status": "pending_printed_chain_primer_conflict",
            "construct_position": position,
            "native_notation": "R446A",
            "construct_notation": f"R{position}A",
            "stored_sequence_sha256": _sha256_text(mutant),
            "unresolved_reasons": [
                "Printed WT-plus-R446A chain and forward-primer interpretation remain conflicting; "
                "the point mutation is reproducible but the actual assayed chain is not uniquely reconciled.",
            ],
        },
        "f3-sulfoglycosidase-018": {
            "status": "pending_rate_enzyme_normalization_review",
            "reported_kcat_s-1": kcat,
            "enzyme_concentration_nM": enzyme_nm,
            "arithmetic_implied_saturating_rate_uM_s-1": kcat * enzyme_nm / 1000.0,
            "unresolved_reasons": [
                "Displayed rate/enzyme normalization and reported direct kcat are not uniquely reconciled; "
                "arithmetic is recorded only as a review aid and does not replace the source value.",
            ],
        },
    }


def _mmseqs_version(executable: str) -> str:
    if executable.startswith("wsl:"):
        parts = executable.split(":", 2)
        if len(parts) != 3:
            raise ValueError("WSL MMseqs spec must be wsl:<distribution>:<command>")
        command = ["wsl", "-d", parts[1], parts[2], "version"]
    else:
        command = [executable, "version"]
    completed = subprocess.run(command, check=False, capture_output=True, text=True, errors="replace")
    if completed.returncode:
        raise RuntimeError(f"MMseqs version failed: {completed.stderr[-1000:]}")
    return completed.stdout.strip()


def _run_full_chain_mmseqs(
    repo_root: Path,
    output_dir: Path,
    query_fasta: Path,
) -> dict[str, Any]:
    target = repo_root / MMSEQS_TARGET
    target_identity = file_identity(target, root=repo_root, role="frozen_development_target")
    if target_identity["sha256"] != MMSEQS_TARGET_SHA256:
        raise ValueError("frozen MMseqs target hash changed")
    search_dir = output_dir / "recovery" / "racx_full_chain_mmseqs"
    version = _mmseqs_version(MMSEQS_EXECUTABLE)
    if version != MMSEQS_VERSION:
        raise ValueError(f"unexpected MMseqs version: {version}")
    hits_path = run_mmseqs_easy_search(
        MMSEQS_EXECUTABLE, query_fasta, target, search_dir,
        min_identity=0.3, coverage=0.8, threads=4,
    )
    hit_rows = [line for line in hits_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    return {
        "status": "executed",
        "executable": MMSEQS_EXECUTABLE,
        "version": version,
        "parameters": {"min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0,
                       "max_seqs": 1, "threads": 4},
        "query": file_identity(query_fasta, root=repo_root, role="full_chain_query"),
        "target": target_identity,
        "hits": file_identity(hits_path, root=repo_root, role="full_chain_homology_results"),
        "hit_rows": len(hit_rows),
        "hit_queries": sorted({line.split("\t", 1)[0] for line in hit_rows}),
        "old_native_only_search_reused": False,
    }


def _recover_racx(
    repo_root: Path,
    output_dir: Path,
    pending: list[dict[str, Any]],
    verifier: EvidenceVerifier,
) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    selected = [row for row in pending if row["candidate_id"].startswith("racx-")]
    source_dir = repo_root / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC12838360"
    _, si_text = _pdf_text(source_dir / "raw" / "aem.02015-25-s0001.pdf")
    dna = _extract_racx_dna(si_text)
    native = translate_dna(dna)
    reference_records = read_fasta_sequences(source_dir / "reference_sequence.fasta")
    if len(reference_records) != 1 or reference_records[0]["sequence"] != native:
        raise ValueError("RacX SI DNA translation does not match the bound reference FASTA")
    _, article_text = _xml_text(source_dir / "raw" / "PMC12838360-fullText.xml")
    for phrase in ("linearized pET28a vector", "BamHI and XhoI",
                   "tagged with histidine at both the N-terminal and C-terminal",
                   "N-/C-terminal His-tag was retained"):
        if phrase not in article_text:
            raise ValueError(f"RacX article construct evidence missing: {phrase}")
    map_identity = verifier.identity(PET28A_MAP, role="pet28a_published_vector_map")
    _, map_text = _pdf_text(repo_root / PET28A_MAP)
    for phrase in ("pET-28a(+)", "6xHis", "thrombin site"):
        if phrase not in map_text:
            raise ValueError(f"pET28a map evidence missing: {phrase}")
    if "CTCGAGCACCACCACCACCACCACTGA" not in map_text.replace("\n", ""):
        raise ValueError("pET28a C-terminal LE-His6 coding evidence is missing")

    chains = {
        "racx-full-wt": native,
        "racx-full-c193s": apply_substitutions(native, "C193S"),
    }
    versions: list[dict[str, Any]] = []
    by_candidate: dict[str, dict[str, Any]] = {}
    for sequence_id, chain_native in chains.items():
        candidate_ids = sorted(
            row["candidate_id"] for row in selected
            if row["enzyme"]["sequence_id"] == ("racx-c193s" if sequence_id.endswith("c193s") else "racx-wt")
        )
        full_chain = PET28A_N_TAG + chain_native + PET28A_C_TAG
        version = {
            "schema_version": SCHEMA_VERSION,
            "sequence_id": sequence_id,
            "candidate_ids": candidate_ids,
            "sequence": full_chain,
            "sequence_sha256": _sha256_text(full_chain),
            "length_aa": len(full_chain),
            "native_sequence_sha256": _sha256_text(chain_native),
            "resolution_status": "source_specific_full_nc_his_chain_reconstructed",
            "assembly": {
                "n_terminal_vector_tag": PET28A_N_TAG,
                "native_chain": chain_native,
                "c_terminal_vector_tag": PET28A_C_TAG,
                "junction_basis": "Article pET28a BamHI/XhoI cloning, retained N/C His tags, "
                                  "SI primers/native CDS and published pET28a map",
            },
            "evidence": [map_identity],
            "reference_sequence_used_as_exact": False,
            "new_measurement_created": False,
        }
        versions.append(version)
        for candidate_id in candidate_ids:
            by_candidate[candidate_id] = version
    if set(by_candidate) != {row["candidate_id"] for row in selected}:
        raise ValueError("RacX chain reconstruction does not cover every pending row")
    fasta_path = output_dir / "recovery" / "racx_full_chains.fasta"
    _write_fasta(fasta_path, versions)
    fasta_identity = file_identity(fasta_path, root=repo_root, role="racx_full_chain_query")
    for version in versions:
        version["evidence"].append(fasta_identity)
        version["evidence_hash"] = compute_evidence_hash(version)
    try:
        mmseqs = _run_full_chain_mmseqs(repo_root, output_dir, fasta_path)
    except Exception as exc:
        mmseqs = {"status": "failed", "error": f"{type(exc).__name__}: {exc}",
                  "old_native_only_search_reused": False}
    return by_candidate, versions, mmseqs


def _author_request(candidate_id: str, source_id: str, pending_reasons: list[str]) -> dict[str, str]:
    if candidate_id.startswith("ttphos-"):
        request = (
            "Please provide PPase-specific initial-rate evidence for the 5-minute endpoint, "
            "including raw time courses, linear-window selection, enzyme amount and any "
            "time/amount-linearity controls."
        )
    elif candidate_id.startswith("gfus-"):
        request = (
            "Please provide the matching mutant's NADPH Km or quantitative saturation evidence "
            "at 100 uM NADPH, with raw rates/curves and the fixed cosubstrate rationale."
        )
    elif candidate_id.startswith("phok-"):
        request = (
            "Please provide the actual assayed PhoK N terminus and construct map or N-terminal "
            "sequence/MS evidence, including any processing and confirmation that no C-His tag was present."
        )
    elif candidate_id.startswith("plltn3d-"):
        request = (
            "Please provide matching-condition NAD+ saturation evidence for the D-xylonate reaction, "
            "including Km, fixed NAD+ concentration, raw curves and assay conditions."
        )
    else:
        raise ValueError(f"no author-request template for {candidate_id}")
    return {
        "subject": f"Evidence request for {candidate_id} ({source_id})",
        "request": request,
        "pending_reasons": "; ".join(pending_reasons),
    }


def _base_ticket(
    row: dict[str, Any],
    layer: str,
    input_id: str,
    priority: str | None,
    workstream: str,
    recovery_state: str,
    recoverable: bool,
    terminal: bool,
    actions: list[str],
    bindings: list[dict[str, Any]],
) -> dict[str, Any]:
    ticket_id = _stable_id("rec-", [layer, input_id, row.get("evidence_hash")])
    return {
        "schema_version": SCHEMA_VERSION,
        "ticket_id": ticket_id,
        "layer": layer,
        "input_id": input_id,
        "candidate_id": row.get("candidate_id"),
        "source_key": row.get("source_key"),
        "source_id": row.get("source_id"),
        "input_evidence_hash": row.get("evidence_hash"),
        "priority": priority,
        "workstream": workstream,
        "recovery_state": recovery_state,
        "recoverable": recoverable,
        "terminal": terminal,
        "input_conclusion": row.get("conclusion"),
        "input_admission_state": row.get("admission_state"),
        "actions": actions,
        "unresolved_reasons": list(row.get("pending_reasons") or []),
        "evidence_bindings": bindings,
        "proposed_gate_deltas": [],
        "author_request_draft_id": None,
        "automatic_application": False,
        "conclusion_changed": False,
        "admission_changed": False,
        "new_measurement_created": False,
    }


def _finalize_ticket(ticket: dict[str, Any]) -> dict[str, Any]:
    ticket["evidence_hash"] = compute_evidence_hash(ticket)
    return ticket


def run(output_root: Path, repo_root: Path) -> dict[str, Any]:
    """Build the complete recovery queue and local evidence artifacts.

    All writes are confined to ``output_root/next``.  The function never sends an
    author request, applies a gate delta, changes a conclusion, admits a record,
    calls finalize, or writes a canonical ledger.
    """
    repo_root = Path(repo_root).resolve()
    output_root = Path(output_root).resolve()
    output_dir = output_root / "next"
    recovery_dir = output_dir / "recovery"
    recovery_dir.mkdir(parents=True, exist_ok=True)
    pending, skipped, annotations = _load_inputs(output_root)
    input_paths = [output_root / "literature" / "measurements.jsonl",
                   output_root / "literature" / "annotations.jsonl"]
    inventory, _ = _build_inventory(repo_root, pending, annotations, input_paths)
    parsed = _parse_inventory(repo_root, inventory)
    verifier = EvidenceVerifier(repo_root)

    cm_by_candidate, cm_versions, cm_fasta = _recover_cm_cdt(
        repo_root, output_dir, pending, verifier,
    )
    f3_recovery = _recover_f3(repo_root, pending)
    racx_by_candidate, racx_versions, racx_mmseqs = _recover_racx(
        repo_root, output_dir, pending, verifier,
    )
    sequence_versions = cm_versions + racx_versions

    tickets: list[dict[str, Any]] = []
    drafts: list[dict[str, Any]] = []
    for row in pending:
        candidate_id = row["candidate_id"]
        priority, workstream = _measurement_priority(candidate_id)
        bindings = verifier.bindings(row.get("evidence_bindings") or [])
        ticket = _base_ticket(
            row, MEASUREMENT_LAYER, candidate_id, priority, workstream,
            "queued", True, False,
            ["Inventory and parse local evidence.", "Recover only source-supported evidence.",
             "Keep conclusion and admission unchanged pending human review."],
            bindings,
        )
        if candidate_id in cm_by_candidate:
            version = cm_by_candidate[candidate_id]
            ticket["recovery_state"] = "local_recovery_complete_pending_human_review"
            ticket["recovered_sequence_id"] = version["sequence_id"]
            ticket["proposed_gate_deltas"] = [
                _gate_delta("sequence_or_accession", "remain", "pass",
                            "Separately versioned source-observed minus-M chain; old +M remains bound.",
                            version["evidence"]),
                _gate_delta("processed_chain_boundary", "remain", "pass",
                            "Exactly one initiator M removed; all other residues and LE-His6 retained.",
                            version["evidence"]),
                _gate_delta("leakage_mmseqs", "remain", "pass",
                            "Existing actual full-chain search receipt has zero development hits.",
                            version["evidence"]),
            ]
        elif candidate_id in f3_recovery:
            recovery = f3_recovery[candidate_id]
            ticket["recovery_state"] = recovery["status"]
            ticket["unresolved_reasons"].extend(recovery["unresolved_reasons"])
            ticket["local_recovery"] = {
                key: value for key, value in recovery.items() if key != "unresolved_reasons"
            }
        elif candidate_id.startswith("fern-hct-"):
            ticket["recovery_state"] = "unresolved_vector_tag_junction"
            ticket["unresolved_reasons"].append(
                "Local article/SI confirm pET-15b and a 6xHis-tagged protein, but do not uniquely "
                "establish the complete vector-derived tag/junction chain for every construct; "
                "no generic tag was substituted and MMseqs was not run."
            )
        elif candidate_id in racx_by_candidate:
            version = racx_by_candidate[candidate_id]
            ticket["recovered_sequence_id"] = version["sequence_id"]
            if racx_mmseqs.get("status") == "executed":
                hit = version["sequence_id"] in racx_mmseqs["hit_queries"]
                ticket["recovery_state"] = "full_chain_recovered_mmseqs_rerun_pending_human_review"
                ticket["proposed_gate_deltas"] = [
                    _gate_delta("sequence_or_accession", "remain", "pass",
                                "SI DNA translation, primers, article and pET28a map support the full chain.",
                                version["evidence"]),
                    _gate_delta("processed_chain_boundary", "remain", "pass",
                                "Retained N/C His tags and junctions assembled without guessed residues.",
                                version["evidence"]),
                    _gate_delta("leakage_mmseqs", "remain", "remain" if hit else "pass",
                                "Actual full-chain MMseqs rerun; native-only search was not reused.",
                                version["evidence"] + [racx_mmseqs["hits"]]),
                ]
            else:
                ticket["recovery_state"] = "full_chain_recovered_mmseqs_failed_pending"
                ticket["unresolved_reasons"].append(str(racx_mmseqs.get("error")))
        else:
            ticket["recovery_state"] = "author_request_draft_only"
            request = _author_request(candidate_id, row["source_id"], ticket["unresolved_reasons"])
            draft_id = _stable_id("draft-", [ticket["ticket_id"], "author-request-v1"])
            ticket["author_request_draft_id"] = draft_id
            drafts.append({
                "schema_version": SCHEMA_VERSION,
                "draft_id": draft_id,
                "ticket_id": ticket["ticket_id"],
                "candidate_id": candidate_id,
                "source_id": row["source_id"],
                "source_doi": row["source"].get("doi"),
                "recipient": None,
                "recipient_status": "corresponding_author_not_resolved_no_send",
                "subject": request["subject"],
                "body": request["request"] + " Current unresolved reason: " + request["pending_reasons"],
                "status": "draft",
                "sent": False,
                "sent_at": None,
                "response_received": False,
                "response_received_at": None,
                "attachments": [],
                "automatic_send": False,
            })
        tickets.append(_finalize_ticket(ticket))

    for row in annotations:
        status = row["status"]
        workstream, state, recoverable, terminal, actions = _annotation_class(status)
        ticket = _base_ticket(
            row, ANNOTATION_LAYER, row["annotation_id"], None, workstream,
            state, recoverable, terminal, actions,
            verifier.bindings(row.get("evidence_bindings") or []),
        )
        ticket["annotation_status"] = status
        tickets.append(_finalize_ticket(ticket))

    tickets.sort(key=lambda row: (
        PRIORITY_ORDER[row["priority"]], row["layer"], row["input_id"], row["ticket_id"],
    ))
    keys = [(row["layer"], row["input_id"]) for row in tickets]
    if len(keys) != len(set(keys)) or len(tickets) != len(pending) + len(annotations):
        raise ValueError("recovery queue is not one-ticket-per-input")

    write_jsonl(recovery_dir / "evidence_inventory.jsonl", inventory)
    write_jsonl(recovery_dir / "parsed_evidence.jsonl", parsed)
    write_jsonl(recovery_dir / "versioned_sequences.jsonl", sequence_versions)
    write_jsonl(recovery_dir / "proposed_gate_deltas.jsonl", [
        {"ticket_id": ticket["ticket_id"], "candidate_id": ticket["candidate_id"], **delta}
        for ticket in tickets for delta in ticket["proposed_gate_deltas"]
    ])
    write_jsonl(output_dir / "author_request_drafts.jsonl", drafts)
    draft_path_identity = file_identity(output_dir / "author_request_drafts.jsonl", root=repo_root,
                                       role="author_request_drafts")
    draft_counts = Counter(draft["status"] for draft in drafts)
    ledger = {
        "schema_version": SCHEMA_VERSION,
        "policy": "Drafts are local only. No message is sent and no response is inferred.",
        "counts": {"total": len(drafts), "draft": draft_counts.get("draft", 0),
                   "sent": sum(draft["sent"] for draft in drafts),
                   "replied": sum(draft["response_received"] for draft in drafts)},
        "draft_file": draft_path_identity,
        "draft_ids": [draft["draft_id"] for draft in drafts],
        "sent_draft_ids": [],
        "replied_draft_ids": [],
    }
    write_json(recovery_dir / "author_request_ledger.json", ledger)
    queue_path = output_dir / "recovery_queue.jsonl"
    write_jsonl(queue_path, tickets)

    priority_counts = Counter(
        ticket["priority"] for ticket in tickets if ticket["layer"] == MEASUREMENT_LAYER
    )
    annotation_states = Counter(
        ticket["recovery_state"] for ticket in tickets if ticket["layer"] == ANNOTATION_LAYER
    )
    input_identities = {
        "measurements": file_identity(input_paths[0], root=repo_root, role="measurement_reviews_input"),
        "annotations": file_identity(input_paths[1], root=repo_root, role="annotation_dispositions_input"),
    }
    owned_outputs = [
        output_dir / "recovery_queue.jsonl",
        output_dir / "author_request_drafts.jsonl",
        recovery_dir / "evidence_inventory.jsonl",
        recovery_dir / "parsed_evidence.jsonl",
        recovery_dir / "versioned_sequences.jsonl",
        recovery_dir / "proposed_gate_deltas.jsonl",
        recovery_dir / "author_request_ledger.json",
        recovery_dir / "cm_cdt_minus_m.fasta",
        recovery_dir / "racx_full_chains.fasta",
        recovery_dir / "racx_full_chain_mmseqs" / "homology_hits.tsv",
    ]
    output_files = {
        _relative(path, repo_root): file_identity(path, root=repo_root)
        for path in owned_outputs if path.is_file()
    }
    summary = {
        "schema_version": SCHEMA_VERSION,
        "generated_at_utc": utc_now(),
        "output_dir": _relative(output_dir, repo_root),
        "inputs": input_identities,
        "counts": {
            "measurement_input": len(pending) + len(skipped),
            "pending_measurements": len(pending),
            "passed_measurements_skipped": len(skipped),
            "annotation_input": len(annotations),
            "tickets": len(tickets),
            "measurement_priority": {key: priority_counts.get(key, 0) for key in ("P0", "P1", "P2")},
            "annotation_status": dict(sorted(Counter(row["status"] for row in annotations).items())),
            "annotation_recovery_state": dict(sorted(annotation_states.items())),
            "terminal_tickets": sum(ticket["terminal"] for ticket in tickets),
            "recoverable_tickets": sum(ticket["recoverable"] for ticket in tickets),
            "proposed_gate_deltas": sum(len(ticket["proposed_gate_deltas"]) for ticket in tickets),
            "applied_gate_deltas": 0,
            "conclusion_changes": 0,
            "admission_changes": 0,
            "new_measurements": 0,
            "new_admissions": 0,
        },
        "queue_completeness": {
            "one_ticket_per_pending_measurement": len(pending) == sum(
                ticket["layer"] == MEASUREMENT_LAYER for ticket in tickets
            ),
            "one_ticket_per_annotation": len(annotations) == sum(
                ticket["layer"] == ANNOTATION_LAYER for ticket in tickets
            ),
            "unique_input_keys": len(keys) == len(set(keys)),
            "ok": len(keys) == len(set(keys)) == len(pending) + len(annotations),
        },
        "local_recovery": {
            "cm_cdt_minus_m_sequences": len(cm_versions),
            "cm_cdt_minus_m_fasta": cm_fasta,
            "racx_full_chain_sequences": len(racx_versions),
            "racx_full_chain_fasta": file_identity(
                recovery_dir / "racx_full_chains.fasta", root=repo_root,
                role="racx_full_chain_query",
            ),
            "f3_conflicts_kept_pending": sorted(f3_recovery),
            "fern_hct_unresolved": sum(
                ticket["recovery_state"] == "unresolved_vector_tag_junction" for ticket in tickets
            ),
            "mmseqs": racx_mmseqs,
        },
        "evidence": {
            "inventory_files": len(inventory),
            "all_input_binding_hashes_verified": True,
            "parsed_documents": len(parsed),
            "parsed_format_counts": dict(sorted(Counter(row["format"] for row in parsed).items())),
            "parsed_status_counts": dict(sorted(Counter(row["status"] for row in parsed).items())),
            "row_hash_algorithm": "sha256(canonical JSON excluding evidence_hash)",
        },
        "author_requests": ledger["counts"],
        "files": output_files,
        "policy": {
            "proposed_gate_deltas_auto_apply": False,
            "author_requests_sent": 0,
            "canonical_ledger_written": False,
            "finalize_called": False,
            "commit_created": False,
            "claim_boundary": "Local recovery only; no conclusion, admission or measurement is changed.",
        },
    }
    summary_path = output_dir / "recovery_summary.json"
    write_json(summary_path, summary)
    summary["summary_file"] = file_identity(summary_path, root=repo_root)
    return summary


__all__ = ["SCHEMA_VERSION", "run", "translate_dna"]
