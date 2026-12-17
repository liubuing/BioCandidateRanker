"""Focused governance and recovery tests for the public evidence queue."""

from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import pytest

from biocandidate.public_research import recovery
from biocandidate.public_research.evidence import compute_evidence_hash
from biocandidate.public_research.identity import file_identity, read_json, read_jsonl, sha256_file

REPO_ROOT = Path(__file__).resolve().parents[1]


def _rows(path: Path) -> list[dict]:
    return list(read_jsonl(path))


@pytest.fixture(scope="module")
def recovered(tmp_path_factory: pytest.TempPathFactory):
    output_root = tmp_path_factory.mktemp("recovery")
    literature = output_root / "literature"
    literature.mkdir()
    for name in ("measurements.jsonl", "annotations.jsonl"):
        shutil.copyfile(
            REPO_ROOT / "artifacts" / "public-research-20261216" / "literature" / name,
            literature / name,
        )
    before = {name: sha256_file(literature / name) for name in (
        "measurements.jsonl", "annotations.jsonl",
    )}
    calls: list[Path] = []

    def fake_mmseqs(repo_root: Path, output_dir: Path, query_fasta: Path) -> dict:
        calls.append(query_fasta)
        search_dir = output_dir / "recovery" / "racx_full_chain_mmseqs"
        search_dir.mkdir(parents=True, exist_ok=True)
        hits = search_dir / "homology_hits.tsv"
        hits.write_text("", encoding="utf-8")
        return {
            "status": "executed",
            "executable": recovery.MMSEQS_EXECUTABLE,
            "version": recovery.MMSEQS_VERSION,
            "parameters": {"min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0},
            "query": file_identity(query_fasta, root=repo_root),
            "target": file_identity(repo_root / recovery.MMSEQS_TARGET, root=repo_root),
            "hits": file_identity(hits, root=repo_root),
            "hit_rows": 0,
            "hit_queries": [],
            "old_native_only_search_reused": False,
        }

    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.setattr(recovery, "_run_full_chain_mmseqs", fake_mmseqs)
        summary = recovery.run(output_root=output_root, repo_root=REPO_ROOT)
    after = {name: sha256_file(literature / name) for name in before}
    assert before == after
    return summary, output_root / "next", calls


def test_queue_is_complete_unique_and_has_exact_priority_distribution(recovered):
    summary, output_dir, _ = recovered
    tickets = _rows(output_dir / "recovery_queue.jsonl")
    measurements = [row for row in tickets if row["layer"] == recovery.MEASUREMENT_LAYER]
    annotations = [row for row in tickets if row["layer"] == recovery.ANNOTATION_LAYER]
    assert len(tickets) == 457
    assert len(measurements) == 49
    assert len(annotations) == 408
    assert len({(row["layer"], row["input_id"]) for row in tickets}) == 457
    assert {priority: sum(row["priority"] == priority for row in measurements)
            for priority in ("P0", "P1", "P2")} == {"P0": 8, "P1": 33, "P2": 8}
    assert summary["queue_completeness"]["ok"] is True
    assert summary["counts"]["passed_measurements_skipped"] == 36


def test_annotation_active_deferred_and_terminal_accounting(recovered):
    _, output_dir, _ = recovered
    tickets = [row for row in _rows(output_dir / "recovery_queue.jsonl")
               if row["layer"] == recovery.ANNOTATION_LAYER]
    states = {}
    for row in tickets:
        states[row["recovery_state"]] = states.get(row["recovery_state"], 0) + 1
    assert states == {
        "queued_primary_evidence_review": 262,
        "queued_construct_condition_recovery": 60,
        "deferred_source_rights": 18,
        "deferred_citation_identity_audit": 36,
        "terminal_no_recovery": 32,
    }
    terminal = [row for row in tickets if row["terminal"]]
    assert len(terminal) == 32
    assert all(not row["recoverable"] and not row["actions"] for row in terminal)
    assert sum(row["annotation_status"] == "before_temporal_cutoff" for row in terminal) == 19
    assert sum(row["annotation_status"].startswith("excluded_") for row in terminal) == 13


def test_ticket_inventory_and_sequence_hashes_are_recomputable(recovered):
    _, output_dir, _ = recovered
    for row in _rows(output_dir / "recovery_queue.jsonl"):
        assert compute_evidence_hash(row) == row["evidence_hash"]
    for row in _rows(output_dir / "recovery" / "versioned_sequences.jsonl"):
        assert compute_evidence_hash(row) == row["evidence_hash"]
        assert hashlib.sha256(row["sequence"].encode("ascii")).hexdigest() == row["sequence_sha256"]
    for row in _rows(output_dir / "recovery" / "parsed_evidence.jsonl"):
        assert compute_evidence_hash(row) == row["evidence_hash"]
    for row in _rows(output_dir / "recovery" / "evidence_inventory.jsonl"):
        path = REPO_ROOT / row["path"]
        assert sha256_file(path) == row["sha256"]
        assert path.stat().st_size == row["size_bytes"]


def test_cm_cdt_recovers_three_minus_m_chains_without_applying_deltas(recovered):
    summary, output_dir, _ = recovered
    tickets = {row["candidate_id"]: row for row in _rows(output_dir / "recovery_queue.jsonl")
               if row["layer"] == recovery.MEASUREMENT_LAYER}
    cm = [tickets[f"cm-cdt-{index:03d}"] for index in (3, 4, 9, 10, 11, 12)]
    assert len({row["recovered_sequence_id"] for row in cm}) == 3
    assert all(row["recovery_state"] == "local_recovery_complete_pending_human_review" for row in cm)
    assert all(row["input_conclusion"] == "pending" for row in cm)
    assert all(not row["conclusion_changed"] and not row["admission_changed"] for row in cm)
    assert all(len(row["proposed_gate_deltas"]) == 3 for row in cm)
    assert all(not delta["auto_apply"] and not delta["applied"] for row in cm
               for delta in row["proposed_gate_deltas"])
    assert summary["counts"]["applied_gate_deltas"] == 0
    assert summary["counts"]["new_admissions"] == 0


def test_f3_conflicts_and_normalization_stay_pending(recovered):
    _, output_dir, _ = recovered
    tickets = {row["candidate_id"]: row for row in _rows(output_dir / "recovery_queue.jsonl")
               if row["layer"] == recovery.MEASUREMENT_LAYER}
    conflict = tickets["f3-sulfoglycosidase-016"]
    normalization = tickets["f3-sulfoglycosidase-018"]
    assert conflict["recovery_state"] == "pending_printed_chain_primer_conflict"
    assert conflict["local_recovery"]["construct_notation"] == "R425A"
    assert conflict["proposed_gate_deltas"] == []
    assert normalization["recovery_state"] == "pending_rate_enzyme_normalization_review"
    assert normalization["local_recovery"]["reported_kcat_s-1"] == 6.9
    assert normalization["proposed_gate_deltas"] == []


def test_p1_runs_only_reconstructed_racx_full_chains(recovered):
    summary, output_dir, calls = recovered
    tickets = _rows(output_dir / "recovery_queue.jsonl")
    racx = [row for row in tickets if (row["candidate_id"] or "").startswith("racx-")]
    fern = [row for row in tickets if (row["candidate_id"] or "").startswith("fern-hct-")]
    assert len(racx) == 15 and len(fern) == 18
    assert len(calls) == 1
    assert all(row["recovery_state"] == "full_chain_recovered_mmseqs_rerun_pending_human_review"
               for row in racx)
    assert len({row["recovered_sequence_id"] for row in racx}) == 2
    assert all(row["recovery_state"] == "unresolved_vector_tag_junction" for row in fern)
    assert all("recovered_sequence_id" not in row for row in fern)
    assert summary["local_recovery"]["mmseqs"]["status"] == "executed"
    assert summary["local_recovery"]["mmseqs"]["hit_rows"] == 0
    assert summary["local_recovery"]["mmseqs"]["old_native_only_search_reused"] is False


def test_author_requests_are_drafts_only_and_separately_accounted(recovered):
    summary, output_dir, _ = recovered
    drafts = _rows(output_dir / "author_request_drafts.jsonl")
    ledger = read_json(output_dir / "recovery" / "author_request_ledger.json")
    assert len(drafts) == 8
    assert all(row["status"] == "draft" for row in drafts)
    assert all(row["sent"] is False and row["sent_at"] is None for row in drafts)
    assert all(row["response_received"] is False and row["automatic_send"] is False for row in drafts)
    assert ledger["counts"] == {"total": 8, "draft": 8, "sent": 0, "replied": 0}
    assert ledger["sent_draft_ids"] == [] and ledger["replied_draft_ids"] == []
    assert summary["author_requests"] == ledger["counts"]
    assert summary["policy"]["author_requests_sent"] == 0


def test_document_parsers_cover_xml_si_pdf_docx_and_xlsx(recovered):
    _, output_dir, _ = recovered
    parsed = _rows(output_dir / "recovery" / "parsed_evidence.jsonl")
    formats = {row["format"] for row in parsed if row["status"] == "parsed"}
    assert {".xml", ".pdf", ".docx", ".xlsx", ".zip"} <= formats
    assert all(row["text_chars"] >= 0 for row in parsed)


def test_translate_dna_and_substitution_fail_closed():
    assert recovery.translate_dna("ATGGCTTGTTAA") == "MAC"
    with pytest.raises(ValueError, match="internal stop"):
        recovery.translate_dna("ATGTGATTTTAA")
    with pytest.raises(ValueError, match="terminal stop"):
        recovery.translate_dna("ATGGCTTTT")
    with pytest.raises(ValueError, match="divisible"):
        recovery.translate_dna("ATGGCTT")
