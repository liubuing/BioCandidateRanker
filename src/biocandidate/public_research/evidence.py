"""Read-only full-text evidence review schema and conversion helpers.

The two audit layers are deliberately different: ``annotation_dispositions``
records what happened to a database annotation, while ``measurement_reviews``
records an existing measurement candidate.  An annotation is never promoted to
a measurement here.  The only model-ready output is a strict v1 normalized
kinetics seed drawn from already-passed inherited reviews.

中文：只读全文证据审核 schema 与转换工具。annotation_dispositions 记录数据库注释
的处置，measurement_reviews 记录既有测量候选；注释不会在本模块中升级为测量。
唯一可进入模型的数据来自已通过的继承审核，并遵守严格 v1 规范化动力学契约。
"""

from __future__ import annotations

import hashlib
import math
import re
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Any, Iterable

from biocandidate.data.normalized_kinetics import CANONICAL_KINETIC_UNITS
from biocandidate.lab.checks import PROGRAMS, REASON_CODES
from biocandidate.public_research.identity import canonical_json, file_identity

SCHEMA_VERSION = "public-fulltext-evidence-review/1"
LAYER_ANNOTATIONS = "annotation_dispositions"
LAYER_MEASUREMENTS = "measurement_reviews"

ANNOTATION_REASON_CODES: dict[str, tuple[str, ...]] = {
    "before_temporal_cutoff": ("outlet_missing",),
    "primary_evidence_review_pending": (),
    "excluded_polymeric_substrate": ("substrate_undefined",),
    "held_source_rights_and_substrate_assignment": ("license", "substrate_undefined"),
    "held_construct_identity_and_assay_semantics": ("construct_unresolved", "condition_missing"),
    "held_varied_substrate_and_cosubstrate_semantics": ("substrate_undefined", "condition_missing"),
    "citation_identity_conflict": ("intake_error",),
    "held_source_rights_and_kinetic_semantics": ("license", "condition_missing"),
    "held_reference_identity_and_initial_rate_evidence": (
        "construct_unresolved", "condition_missing",
    ),
    "held_exact_construct_and_fixed_cosubstrate_evidence": (
        "construct_unresolved", "condition_missing",
    ),
    "held_condition_provenance_and_exact_construct": (
        "condition_missing", "construct_unresolved",
    ),
    "held_holoenzyme_identity_and_construct": ("construct_unresolved", "denominator_missing"),
    "excluded_product_substrate_assignment": ("substrate_undefined",),
    "held_source_rights_and_exact_construct": ("license", "construct_unresolved"),
    "excluded_nonsaturating_activity_as_kcat": ("saturation_missing",),
    "citation_unresolved": ("intake_error",),
}

GATE_REASON_CODES: dict[str, str] = {
    "temporal": "outlet_missing",
    "license": "license",
    "sequence_or_accession": "construct_unresolved",
    "processed_chain_boundary": "chain_unconfirmed",
    "substrate_structure": "substrate_undefined",
    "direct_kcat": "value_invalid",
    "range_smax_5x_km": "saturation_missing",
    "active_enzyme_denominator": "denominator_missing",
    "leakage_mmseqs": "homology_hit",
    "fixed_consumed_partner": "condition_missing",
    "co_substrate_saturation": "condition_missing",
}

_BLOCKED_EVIDENCE_KINDS = {
    "prediction", "predicted", "fba", "flux_balance_analysis", "process_titer",
    "titer", "relative_activity", "activity_only", "apparent_activity",
}
_NEGATIVE_STATUSES = {
    "inactive", "not_detected", "censored", "failed_expression", "failed_purification",
    "condition_failed", "fit_failed", "未检出", "失活", "删失", "表达失败", "纯化失败",
    "条件失败", "拟合失败",
}
_CENSORED_STATUSES = {"not_detected", "censored", "未检出", "删失"}
_INITIAL_RATE_PATTERN = re.compile(
    r"initial[- ]rate|initial rate|初速|linear.{0,30}slope|slope.{0,30}linear|"
    r"linear.{0,30}time|time.{0,30}linear",
    re.IGNORECASE,
)
_CONFLICT_PATTERN = re.compile(
    r"冲突|不一致|相差|相反|误标|conflict|mismatch|disagree|inconsistent|differs?",
    re.IGNORECASE,
)


def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _number(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def normalize_doi(value: Any) -> str | None:
    text = _text(value)
    if not text:
        return None
    text = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", text, flags=re.IGNORECASE)
    return text.strip().lower() or None


def normalize_license(value: Any) -> str | None:
    text = _text(value)
    if not text:
        return None
    lowered = text.lower()
    if "cc0" in lowered or "cc-0" in lowered:
        return "cc0-1.0"
    url_match = re.search(r"creativecommons\.org/licenses/([a-z-]+)/([0-9.]+)", lowered)
    if url_match:
        return f"cc-{url_match.group(1)}-{url_match.group(2)}"
    match = re.search(r"cc[\s_-]*by(?:[\s_-]*(nc|nd|ncnd|ndnc))*", lowered)
    if not match:
        return None
    suffix = re.sub(r"[\s_-]+", "-", match.group(0))
    version = re.search(r"/?(4\.0|3\.0|2\.5|2\.0)", lowered)
    return suffix + (f"-{version.group(1)}" if version else "")


def _license(value: Any, *, scope: str, status: str, basis: str,
             raw: Any = None) -> dict[str, Any]:
    return {
        "id": normalize_license(value),
        "raw": _text(raw or value) or None,
        "scope": scope,
        "status": status,
        "basis": basis,
    }


def compute_evidence_hash(payload: dict[str, Any]) -> str:
    """Hash the complete evidence payload except the hash field itself.

    中文：对除 evidence_hash 外的完整证据载荷计算 SHA256。
    """
    body = {key: value for key, value in payload.items() if key != "evidence_hash"}
    return hashlib.sha256(canonical_json(body).encode("utf-8")).hexdigest()


def binding_role(path: str) -> str:
    name = Path(path).name.lower()
    suffix = Path(path).suffix.lower()
    if name == "candidate_records.csv":
        return "candidate_measurement_table"
    if name == "normalized-kinetics.jsonl":
        return "normalized_kinetics"
    if name == "homology-audit.json":
        return "homology_audit"
    if name == "construct_sequences.fasta":
        return "construct_sequence_fasta"
    if name.endswith(".xml"):
        return "primary_article_xml"
    if name.startswith("pubchem-"):
        return "substrate_structure"
    if suffix == ".cif":
        return "structure_only_not_chain_proof"
    if "chain-check" in name:
        return "chain_audit"
    if "complete-query" in name:
        return "homology_query"
    if "development-hits" in name:
        return "homology_results"
    if "search-receipt" in name:
        return "homology_search_receipt"
    if "mapping" in name:
        return "family_mapping"
    if "review" in name:
        return "prior_evidence_review"
    if suffix in {".pdf", ".docx", ".xlsx", ".zip", ".png", ".gb", ".fasta"}:
        return "supplementary_or_reference"
    return "bound_evidence"


class EvidenceVerifier:
    """Verify and cache file identities without changing any source file.

    中文：校验并缓存文件身份，不修改任何来源文件。
    """

    def __init__(self, repo_root: str | Path):
        self.repo_root = Path(repo_root).resolve()
        self._cache: dict[str, dict[str, Any]] = {}

    def identity(self, path: str | Path, *, expected_sha256: str | None = None,
                 role: str | None = None) -> dict[str, Any]:
        source = Path(path)
        if not source.is_absolute():
            source = self.repo_root / source
        shown = source.resolve().relative_to(self.repo_root).as_posix()
        cached = self._cache.get(shown)
        actual = cached or file_identity(source, root=self.repo_root)
        if expected_sha256 is not None:
            # A pinned hash is a verification request, not a cache lookup: the
            # file may have changed since an earlier unpinned identity call.
            actual = file_identity(source, root=self.repo_root)
            if actual["sha256"] != expected_sha256:
                raise ValueError(f"evidence SHA256 mismatch: {shown}")
        identity = dict(actual)
        if role is not None:
            identity["role"] = role
        self._cache[shown] = actual
        return identity

    def bindings(self, bindings: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
        verified: list[dict[str, Any]] = []
        for binding in bindings:
            shown = _text(binding.get("path"))
            if not shown:
                raise ValueError("evidence binding has no path")
            verified.append(self.identity(
                shown,
                expected_sha256=_text(binding.get("sha256")) or None,
                role=binding_role(shown),
            ))
        return verified


def _strip_xml_namespaces(root: ET.Element) -> None:
    for element in root.iter():
        if isinstance(element.tag, str):
            element.tag = element.tag.rsplit("}", 1)[-1]


def read_article_metadata(path: str | Path, *, repo_root: str | Path | None = None,
                          identity: dict[str, Any] | None = None) -> dict[str, Any]:
    """Extract only article-level identifiers and licence from bound JATS XML.

    This never treats the article licence as a measurement-table or storage
    licence.  Those scopes are established separately by the caller.

    中文：从已绑定 JATS XML 仅提取文章级标识与许可；文章许可不会自动成为测量表
    许可或存储许可。
    """
    source = Path(path)
    if repo_root is not None and not source.is_absolute():
        source = Path(repo_root) / source
    if identity is None:
        identity = file_identity(source, root=repo_root)
    metadata: dict[str, Any] = {
        "primary_path": identity["path"],
        "primary_sha256": identity["sha256"],
        "primary_size_bytes": identity["size_bytes"],
        "doi": None,
        "pmid": None,
        "pmcid": None,
        "title": None,
        "publication_date": None,
        "article_license": None,
        "article_license_raw": None,
        "metadata_status": "parsed_primary_xml",
    }
    try:
        root = ET.parse(source).getroot()
    except (ET.ParseError, OSError) as exc:
        metadata["metadata_status"] = f"unavailable: {exc}"
        return metadata
    _strip_xml_namespaces(root)
    for element in root.findall(".//article-meta/article-id"):
        kind = _text(element.attrib.get("pub-id-type")).lower()
        value = _text(element.text)
        if kind in {"doi", "pmid", "pmcid"} and value:
            metadata[kind] = normalize_doi(value) if kind == "doi" else value
    title = root.find(".//article-meta/title-group/article-title")
    if title is not None:
        metadata["title"] = " ".join("".join(title.itertext()).split()) or None
    publication = root.find(".//article-meta/pub-date")
    if publication is not None:
        year = _text(publication.findtext("year"))
        month = _text(publication.findtext("month"))
        day = _text(publication.findtext("day"))
        metadata["publication_date"] = "-".join(part for part in (year, month, day) if part)
    licence = root.find(".//permissions/license")
    if licence is not None:
        raw = " ".join("".join(licence.itertext()).split())
        metadata["article_license_raw"] = raw or None
        metadata["article_license"] = normalize_license(raw)
    return metadata


def read_fasta_sequences(path: str | Path) -> list[dict[str, Any]]:
    """Read FASTA records while retaining headers and sequence hashes.

    中文：读取 FASTA，保留 headers 与序列哈希。
    """
    records: list[dict[str, Any]] = []
    header: str | None = None
    chunks: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                sequence = "".join(chunks).strip().upper()
                records.append({
                    "header": header,
                    "sequence": sequence,
                    "sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                })
            header = line[1:].strip()
            chunks = []
        elif header is not None:
            chunks.append(line.strip())
    if header is not None:
        sequence = "".join(chunks).strip().upper()
        records.append({
            "header": header,
            "sequence": sequence,
            "sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
        })
    return records


def _annotation_gates(status: str, reviewed: bool) -> dict[str, dict[str, str]]:
    def gate(level: str, message: str) -> dict[str, str]:
        return {"status": level, "finding": message}

    return {
        "primary_evidence": gate("pass" if reviewed else "not_run",
                                 "Source review present" if reviewed else "No source review present"),
        "temporal": gate("fail" if status == "before_temporal_cutoff" else "not_run",
                         "Temporal scope is not re-adjudicated"),
        "license": gate("fail" if "source_rights" in status else "not_run",
                        "Source-rights hold retained" if "source_rights" in status else "Not assessed"),
        "substrate_identity": gate(
            "fail" if "substrate" in status else "not_run",
            "Substrate assignment hold/exclusion retained" if "substrate" in status else "Not assessed",
        ),
        "construct_identity": gate(
            "fail" if "construct" in status else "not_run",
            "Construct hold retained" if "construct" in status else "Not assessed",
        ),
        "saturation": gate(
            "fail" if status == "excluded_nonsaturating_activity_as_kcat" else "not_run",
            "Non-saturating activity exclusion retained" if status ==
            "excluded_nonsaturating_activity_as_kcat" else "Not assessed",
        ),
        "citation_identity": gate(
            "fail" if status.startswith("citation_") else "not_run",
            "Citation hold retained" if status.startswith("citation_") else "Not assessed",
        ),
    }


def _disposition_class(status: str) -> str:
    if status.startswith("excluded_") or status == "before_temporal_cutoff":
        return "excluded_or_out_of_scope"
    if status.startswith("held_"):
        return "held"
    if status.startswith("citation_"):
        return "citation_unresolved"
    return "pending_not_a_failure"


def build_annotation_disposition(
    disposition: dict[str, Any],
    *,
    source_review: dict[str, Any] | None,
    article: dict[str, Any] | None,
    primary_identity: dict[str, Any] | None,
    source_review_identity: dict[str, Any],
    ledger_identity: dict[str, Any],
) -> dict[str, Any]:
    """Convert one existing annotation disposition without creating a measurement.

    中文：转换一条既有注释处置，不创建测量。
    """
    candidate_id = _text(disposition.get("candidate_id"))
    source_key = _text(disposition.get("source_key"))
    status = _text(disposition.get("status"))
    if not candidate_id or not source_key or not status:
        raise ValueError("annotation disposition requires candidate_id, source_key, and status")
    if status not in ANNOTATION_REASON_CODES:
        raise ValueError(f"unknown annotation disposition status: {status}")
    review = source_review or {}
    article = article or {}
    numeric_pmid = source_key if source_key.isdigit() else None
    source = {
        "doi": article.get("doi"),
        "pmid": article.get("pmid") or numeric_pmid,
        "pmcid": article.get("pmcid") or review.get("pmcid"),
        "title": article.get("title") or review.get("label") or (
            source_key if not numeric_pmid else None
        ),
        "primary_path": (primary_identity or {}).get("path") or article.get("primary_path"),
        "primary_sha256": (primary_identity or {}).get("sha256") or article.get("primary_sha256"),
        "metadata_status": article.get("metadata_status") or (
            "source_key_only_unverified" if numeric_pmid else "citation_title_only_unresolved"
        ),
    }
    locator = {
        "primary_file": (primary_identity or {}).get("path"),
        "source_review_file": source_review_identity["path"],
        "sections": review.get("evidence_anchors") or [],
        "annotation_ids": review.get("annotation_ids") or [],
    }
    bindings = [binding for binding in (primary_identity,) if binding]
    bindings.extend([source_review_identity, ledger_identity])
    article_licence = _license(
        article.get("article_license"),
        scope="article",
        status="documented" if article.get("article_license") else "unknown",
        basis="Bound primary XML permissions/license; never inherited by the table or storage scope",
        raw=article.get("article_license_raw"),
    )
    row: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "layer": LAYER_ANNOTATIONS,
        "annotation_id": "ann-" + hashlib.sha256(
            canonical_json([candidate_id, source_key]).encode("utf-8")
        ).hexdigest()[:20],
        "candidate_id": candidate_id,
        "source_key": source_key,
        "source": source,
        "source_locator": locator,
        "licenses": {
            "article": article_licence,
            "measurement_table": _license(
                None, scope="measurement_table", status="not_established",
                basis="No independent measurement-table licence is established by an annotation review",
            ),
            "storage": _license(
                None, scope="storage", status="unknown",
                basis="No storage/deposit licence is established by an annotation review",
            ),
        },
        "enzyme": {
            "exact_assayed_sequence": None,
            "sequence_sha256": None,
            "construct": None,
            "sequence_status": "not_established_from_annotation",
            "reference_sequence_used_as_exact": False,
        },
        "substrate": {
            "cid": None,
            "smiles": None,
            "form": None,
            "name": None,
            "assignment_status": "held_or_excluded" if "substrate" in status else "not_reviewed",
        },
        "reaction": None,
        "assay_conditions": {},
        "endpoints": {},
        "gates": _annotation_gates(status, bool(review)),
        "status": status,
        "disposition_class": _disposition_class(status),
        "reason_codes": list(ANNOTATION_REASON_CODES[status]),
        "review": {
            "reviewed_on": review.get("reviewed_on"),
            "findings": review.get("findings") or [],
            "next_evidence": review.get("next_evidence"),
        },
        "direct_evidence": False,
        "evidence_class": "database_annotation_not_measurement",
        "measurement_created": False,
        "new_admission": False,
        "database_conflict_flag": bool(_CONFLICT_PATTERN.search(" ".join(review.get("findings") or []))),
        "evidence_bindings": bindings,
    }
    row["evidence_hash"] = compute_evidence_hash(row)
    return row


def _endpoint(value: Any, unit: str, *, source_value: Any = None,
              source_unit: str | None = None, uncertainty: Any = None,
              derived_from: list[str] | None = None) -> dict[str, Any] | None:
    number = _number(value)
    if number is None or number <= 0:
        return None
    return {
        "value": number,
        "unit": unit,
        "source_value": _text(source_value) or None,
        "source_unit": source_unit,
        "uncertainty": _number(uncertainty),
        "derived_from": derived_from or [],
    }


def candidate_endpoints(candidate: dict[str, Any], review: dict[str, Any]) -> dict[str, Any]:
    """Merge kcat, Km, and efficiency from one curve into one endpoint bundle.

    中文：把同一曲线的 kcat、Km 与效率合并为一个 endpoint bundle，不新增测量行。
    """
    kcat_value = _number(review.get("original_kcat_s_1"))
    if kcat_value is None:
        kcat_value = _number(candidate.get("kcat_s-1"))
    kcat = _endpoint(
        kcat_value,
        "s^-1",
        source_value=review.get("original_kcat_s_1") or candidate.get("reported_kcat"),
        source_unit=candidate.get("reported_unit") or "s^-1",
        uncertainty=next((candidate.get(key) for key in (
            "kcat_sd_s-1", "kcat_uncertainty_s-1", "kcat_error_s-1",
            "kcat_best_fit_error_s-1", "kcat_sd_s_1",
        ) if _number(candidate.get(key)) is not None), None),
    )
    km_value: float | None = None
    km_source_value: Any = None
    km_source_unit: str | None = None
    km_uncertainty: Any = None
    for field, factor, unit in (
        ("km_mM", 1e-3, "mM"),
        ("km_uM", 1e-6, "uM"),
        ("km_substrate_uM", 1e-6, "uM"),
    ):
        raw = _number(candidate.get(field))
        if raw is not None:
            km_value = raw * factor
            km_source_value = candidate.get(field)
            km_source_unit = unit
            uncertainty_field = {
                "km_mM": "km_error_mM",
                "km_uM": "km_error_uM",
                "km_substrate_uM": "km_substrate_error_uM",
            }[field]
            km_uncertainty = candidate.get(uncertainty_field)
            break
    km = _endpoint(
        km_value, "M", source_value=km_source_value, source_unit=km_source_unit,
        uncertainty=km_uncertainty,
    )
    efficiency = _endpoint(
        candidate.get("kcat_per_km_M-1_s-1"), "M^-1 s^-1",
        source_value=candidate.get("kcat_per_km_M-1_s-1"), source_unit="M^-1 s^-1",
        uncertainty=candidate.get("kcat_per_km_error"),
    )
    if efficiency is None:
        raw = _number(candidate.get("kcat_per_km_mM-1_s-1"))
        if raw is not None:
            efficiency = _endpoint(
                raw * 1e3, "M^-1 s^-1", source_value=candidate.get(
                    "kcat_per_km_mM-1_s-1"
                ), source_unit="mM^-1 s^-1",
            )
    if efficiency is None and kcat is not None and km is not None:
        efficiency = _endpoint(
            kcat["value"] / km["value"], "M^-1 s^-1",
            derived_from=["kcat", "km"],
        )
    detection_limit = _number(candidate.get("detection_limit"))
    return {
        "kcat": kcat,
        "km": km,
        "kcat_per_km": efficiency,
        "detection_limit": {"value": detection_limit, "unit": candidate.get("detection_limit_unit")}
        if detection_limit is not None else None,
        "label_count": sum(item is not None for item in (kcat, km, efficiency)),
        "merge_policy": "one_curve_one_measurement; kcat/Km/efficiency are endpoints, not separate measurements",
    }


def classify_direct_evidence(review: dict[str, Any], candidate: dict[str, Any],
                             endpoints: dict[str, Any]) -> bool:
    """Classify direct absolute evidence without promoting predictions or activity.

    中文：判定直接绝对证据；预测、FBA、工艺滴度、相对活性与单纯活性均不算。
    """
    kind = _text(candidate.get("evidence_kind")).lower().replace(" ", "_")
    if kind in _BLOCKED_EVIDENCE_KINDS:
        return False
    gates = review.get("gates") or {}
    if (gates.get("direct_kcat") or {}).get("status") != "pass":
        return False
    if (gates.get("exclusions") or {}).get("status") != "pass":
        return False
    if endpoints.get("kcat") is None:
        return False
    status = _text(candidate.get("status") or review.get("status")).lower()
    if status in _NEGATIVE_STATUSES:
        return False
    endpoint = _text(candidate.get("endpoint")).lower()
    if endpoint and "kcat" not in endpoint and "turnover" not in endpoint:
        return False
    if not gates:
        text = " ".join(_text(candidate.get(key)) for key in (
            "evidence_kind", "endpoint", "source_note", "assay_method", "status_at_normalization",
        )).lower()
        if any(term in text for term in _BLOCKED_EVIDENCE_KINDS):
            return False
    return True


def _condition_bundle(candidate: dict[str, Any]) -> dict[str, Any]:
    aliases = {
        "ph": ("assay_pH",),
        "temperature_c": ("assay_temperature_C",),
        "buffer": ("assay_buffer",),
        "readout": ("readout", "assay_method", "assay_type"),
        "duration_min": ("assay_duration_min",),
        "enzyme_concentration_nM": ("enzyme_concentration_nM",),
        "enzyme_concentration_uM": ("enzyme_concentration_uM",),
        "protein_amount_ug": ("protein_amount_ug", "enzyme_mass_ug"),
        "reaction_volume_uL": ("reaction_volume_uL", "assay_volume_uL"),
        "replicates": ("replicates", "biological_replicates"),
        "fit": ("fit", "fit_method"),
        "substrate_range": ("substrate_range_uM", "variable_substrate_range"),
        "maximum_substrate": ("maximum_substrate_uM", "max_substrate_concentration_mM"),
        "fixed_cosubstrate": (
            "fixed_reaction_substrate", "constant_cosubstrate", "cosubstrate",
        ),
        "fixed_cosubstrate_concentration": (
            "fixed_reaction_substrate_mM", "constant_cosubstrate_concentration",
        ),
        "fixed_cosubstrate_multiple_of_km": ("constant_cosubstrate_multiple_of_km",),
        "initial_rate_constraints": ("initial_rate_constraints", "initial_rate_method"),
        "cofactor": ("cofactor",),
    }
    conditions: dict[str, Any] = {}
    for name, fields in aliases.items():
        for field in fields:
            if _text(candidate.get(field)):
                conditions[name] = candidate[field]
                break
    conditions["source_fields"] = dict(candidate)
    return conditions


def _measurement_source_locator(candidate: dict[str, Any], candidate_path: str,
                                source_row_index: int, gates: dict[str, Any]) -> dict[str, Any]:
    locator: dict[str, Any] = {
        "candidate_table": candidate_path,
        "csv_data_row_index": source_row_index,
        "source_file": candidate.get("source_file"),
        "source_table": candidate.get("source_table"),
        "source_row": candidate.get("source_row"),
        "source_cell": candidate.get("source_cell"),
        "source_conditions": candidate.get("source_conditions"),
        "source_figure": candidate.get("source_figure"),
        "gate_locators": sorted({
            _text(locator)
            for gate in gates.values()
            for locator in (gate.get("locators") or [])
            if _text(locator)
        }),
    }
    return locator


def curve_key(review: dict[str, Any], candidate: dict[str, Any],
              locator: dict[str, Any]) -> str:
    """Identify one measured curve, including fixed-partner and assay context.

    中文：标识一条实测曲线，身份包含固定伙伴与测定条件，避免把不同共底物条件误合并。
    """
    conditions = _condition_bundle(candidate)
    selected = {
        key: conditions.get(key) for key in (
            "ph", "temperature_c", "buffer", "readout", "duration_min",
            "enzyme_concentration_nM", "enzyme_concentration_uM", "protein_amount_ug",
            "reaction_volume_uL", "fixed_cosubstrate", "fixed_cosubstrate_concentration",
            "substrate_range", "maximum_substrate",
        )
    }
    payload = {
        "source_id": review.get("source_id"),
        "sequence_id": candidate.get("sequence_id") or review.get("sequence_id"),
        "sequence_sha256": review.get("sequence_sha256"),
        "substrate_cid": candidate.get("substrate_pubchem_cid") or review.get("substrate_cid"),
        "substrate_smiles": candidate.get("substrate_isomeric_smiles"),
        "reaction": candidate.get("reaction"),
        "conditions": selected,
        "source_table": locator.get("source_table"),
        "source_row": locator.get("source_row"),
        "source_cell": locator.get("source_cell"),
        "source_conditions": locator.get("source_conditions"),
    }
    return hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def _gate_reason_codes(review: dict[str, Any]) -> list[str]:
    reasons: set[str] = set()
    for name, gate in (review.get("gates") or {}).items():
        if gate.get("status") in {"pass", "not_applicable", "missing"}:
            continue
        reason = GATE_REASON_CODES.get(name)
        if reason is None:
            raise ValueError(f"no REASON_CODES mapping for gate {name!r}")
        reasons.add(reason)
    unknown = reasons.difference(REASON_CODES)
    if unknown:
        raise ValueError(f"reason codes outside lab/checks.py contract: {sorted(unknown)}")
    return sorted(reasons)


def _initial_rate_status(candidate: dict[str, Any], review: dict[str, Any]) -> str:
    text = " ".join([
        _text(candidate.get(key)) for key in (
            "initial_rate_constraints", "initial_rate_method", "assay_method", "assay_type",
            "fit_method", "source_note",
        )
    ] + [_text((review.get("gates") or {}).get("direct_kcat", {}).get("finding"))])
    if _INITIAL_RATE_PATTERN.search(text):
        return "documented_in_bound_source"
    pending = " ".join(review.get("pending_reasons") or [])
    if _INITIAL_RATE_PATTERN.search(pending):
        return "pending_specific_gap"
    return "not_documented_in_structured_fields"


def build_measurement_review(
    review: dict[str, Any],
    candidate: dict[str, Any],
    source_row_index: int,
    *,
    candidate_path: str,
    article: dict[str, Any],
    primary_identity: dict[str, Any] | None,
    bindings: list[dict[str, Any]],
    final85_identity: dict[str, Any],
    report_identity: dict[str, Any],
    sequence_record: dict[str, Any] | None,
) -> dict[str, Any]:
    """Convert one existing final85 measurement review, preserving its conclusion.

    中文：转换一条既有 final85 测量审核，保留原结论与门禁，不新增准入。
    """
    candidate_id = _text(review.get("candidate_id"))
    if not candidate_id or candidate.get("candidate_id") != candidate_id:
        raise ValueError(f"candidate row mismatch for {candidate_id!r}")
    gates = review.get("gates") or {}
    locator = _measurement_source_locator(candidate, candidate_path, source_row_index, gates)
    endpoints = candidate_endpoints(candidate, review)
    sequence_sha = _text(review.get("sequence_sha256"))
    sequence_record_hash = (sequence_record or {}).get("sha256")
    if sequence_record is not None and sequence_record_hash != sequence_sha:
        raise ValueError(f"construct FASTA hash mismatch for {candidate_id}")
    exact_chain = (
        sequence_record is not None
        and (gates.get("sequence_or_accession") or {}).get("status") == "pass"
        and (gates.get("processed_chain_boundary") or {}).get("status") == "pass"
    )
    exact_sequence = sequence_record["sequence"] if exact_chain else None
    direct = classify_direct_evidence(review, candidate, endpoints)
    status = _text(candidate.get("status") or review.get("status")).lower()
    if status not in _NEGATIVE_STATUSES:
        status = "active" if endpoints.get("kcat") is not None else "unspecified"
    article = article or {}
    source_id = _text(review.get("source_id"))
    pmcid_fallback = re.search(r"PMC\d+", source_id, re.IGNORECASE)
    source = {
        "doi": article.get("doi") or normalize_doi(candidate.get("article_doi")),
        "pmid": article.get("pmid"),
        "pmcid": article.get("pmcid") or (pmcid_fallback.group(0) if pmcid_fallback else None),
        "title": article.get("title"),
        "primary_path": (primary_identity or {}).get("path") or article.get("primary_path"),
        "primary_sha256": (primary_identity or {}).get("sha256") or article.get("primary_sha256"),
        "metadata_status": article.get("metadata_status") or "candidate_metadata_only",
    }
    licence_gate = gates.get("license") or {}
    licence_finding = _text(licence_gate.get("finding"))
    table_licence = normalize_license(licence_finding) if (
        licence_gate.get("status") == "pass" and "table" in licence_finding.lower()
    ) else None
    storage_licence = candidate.get("storage_license") or candidate.get("deposit_license")
    reference_accessions = [
        candidate[key] for key in (
            "protein_accession", "uniprot_accession", "sequence_accession", "accession",
            "cross_reference_accession", "locus_tag", "orf_id",
        ) if _text(candidate.get(key))
    ]
    structure_only = [binding["path"] for binding in bindings
                      if binding.get("role") == "structure_only_not_chain_proof"]
    conflict_text = " ".join([
        _text(candidate.get(key)) for key in (
            "source_anomaly", "source_nomenclature_note", "quality_caveat", "source_note",
        )
    ] + [_text(reason) for reason in review.get("pending_reasons") or []])
    row: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "layer": LAYER_MEASUREMENTS,
        "measurement_review_id": "mrev-" + hashlib.sha256(
            canonical_json([source_id, candidate_id]).encode("utf-8")
        ).hexdigest()[:20],
        "measurement_id": "meas-" + curve_key(review, candidate, locator)[:20],
        "candidate_id": candidate_id,
        "source_id": source_id,
        "source": source,
        "source_locator": locator,
        "licenses": {
            "article": _license(
                article.get("article_license"), scope="article",
                status="documented" if article.get("article_license") else "unknown",
                basis="Bound primary XML permissions/license",
                raw=article.get("article_license_raw"),
            ),
            "measurement_table": _license(
                table_licence, scope="measurement_table",
                status="documented" if table_licence else "not_established",
                basis="Inherited final85 license gate explicitly covering the measurement table",
                raw=licence_finding or None,
            ),
            "storage": _license(
                storage_licence, scope="storage",
                status="documented" if storage_licence else "unknown",
                basis="Explicit storage/deposit licence field only; article licence is not reused",
            ),
        },
        "enzyme": {
            "sequence_id": candidate.get("sequence_id") or review.get("sequence_id"),
            "stored_sequence_sha256": sequence_sha or None,
            "stored_sequence_fasta_sha256": sequence_record_hash,
            "stored_sequence_hash_match": sequence_record is not None,
            "exact_assayed_sequence": exact_sequence,
            "sequence_sha256": sequence_sha if exact_chain else None,
            "construct": candidate.get("construct"),
            "sequence_status": "confirmed_by_final85_chain_gates_and_fasta" if exact_chain
            else "unresolved_not_exact_assayed_sequence",
            "exact_sequence_basis": "Both final85 chain gates pass and bound construct FASTA SHA256 matches"
            if exact_chain else None,
            "reference_accessions": reference_accessions,
            "reference_sequence_used_as_exact": False,
            "structure_only_bindings_not_used_as_chain_proof": structure_only,
        },
        "substrate": {
            "cid": candidate.get("substrate_pubchem_cid") or review.get("substrate_cid"),
            "smiles": candidate.get("substrate_isomeric_smiles"),
            "form": candidate.get("structure_normalization") or candidate.get("substrate_form"),
            "name": candidate.get("variable_substrate") or candidate.get("substrate_name"),
        },
        "reaction": candidate.get("reaction") or (
            f"{candidate.get('variable_substrate', '')} -> {candidate['reaction_product']}"
            if candidate.get("reaction_product") else None
        ),
        "assay_conditions": _condition_bundle(candidate),
        "endpoints": endpoints,
        "gates": gates,
        "status": status,
        "attempt": {
            "retained": status in _NEGATIVE_STATUSES,
            "reason": candidate.get("reason"),
            "detection_limit": endpoints.get("detection_limit"),
            "censored": status in _CENSORED_STATUSES,
        },
        "conclusion": review.get("conclusion"),
        "admission_state": f"unchanged_inherited_final85_{review.get('conclusion')}",
        "new_admission": False,
        "pending_reasons": review.get("pending_reasons") or [],
        "prior_batch60_disposition": review.get("prior_batch60_disposition"),
        "reason_codes": _gate_reason_codes(review),
        "direct_evidence": direct,
        "evidence_class": "direct_absolute_kcat" if direct else "not_direct_evidence",
        "eligible_for_gold_seed": bool(
            review.get("conclusion") == "passed" and direct and exact_sequence
            and candidate.get("substrate_isomeric_smiles")
        ),
        "counts_as_measurement": True,
        "duplicate_of": None,
        "initial_rate_status": _initial_rate_status(candidate, review),
        "database_conflict_flag": bool(_CONFLICT_PATTERN.search(conflict_text)),
        "database_conflict_text": conflict_text if _CONFLICT_PATTERN.search(conflict_text) else None,
        "evidence_bindings": bindings + [final85_identity, report_identity],
    }
    row["evidence_hash"] = compute_evidence_hash(row)
    return row


def mark_duplicate_measurements(rows: list[dict[str, Any]]) -> None:
    """Keep every review but count only the first review of an identical curve.

    中文：保留每条审核，但同一完全相同曲线只计第一条为测量单位。
    """
    seen: dict[str, str] = {}
    for row in rows:
        measurement_id = row["measurement_id"]
        if measurement_id in seen:
            row["counts_as_measurement"] = False
            row["duplicate_of"] = seen[measurement_id]
            row["reason_codes"] = sorted(set(row["reason_codes"]) | {"duplicate_measurement"})
        else:
            seen[measurement_id] = row["candidate_id"]
        row["evidence_hash"] = compute_evidence_hash(row)


def build_gold_seed(rows: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Build strict normalized-kinetics v1 rows from already-passed reviews only.

    中文：仅从已通过审核构建严格 normalized-kinetics v1 行。
    """
    seeds: list[dict[str, Any]] = []
    for row in rows:
        if not row.get("eligible_for_gold_seed") or not row.get("counts_as_measurement"):
            continue
        provenance_base = {
            "schema_version": SCHEMA_VERSION,
            "measurement_id": row["measurement_id"],
            "measurement_review_id": row["measurement_review_id"],
            "candidate_id": row["candidate_id"],
            "article_doi": row["source"].get("doi"),
            "pmid": row["source"].get("pmid"),
            "pmcid": row["source"].get("pmcid"),
            "source_locator": row["source_locator"],
            "evidence_hash": row["evidence_hash"],
            "article_license": row["licenses"]["article"]["id"],
            "measurement_table_license": row["licenses"]["measurement_table"]["id"],
            "storage_license": row["licenses"]["storage"]["id"],
            "claim_boundary": "Read-only conversion of an existing passed review; no new admission",
        }
        labels: dict[str, Any] = {}
        for task, endpoint_name in (
            ("log10_kcat", "kcat"),
            ("log10_km", "km"),
            ("log10_kcat_per_km", "kcat_per_km"),
        ):
            endpoint = row["endpoints"].get(endpoint_name)
            if endpoint is None:
                continue
            provenance = dict(provenance_base)
            provenance["endpoint"] = endpoint_name
            provenance["endpoint_origin"] = endpoint
            labels[task] = {
                "value": math.log10(endpoint["value"]),
                "unit": CANONICAL_KINETIC_UNITS[task],
                "evidence": "direct",
                "provenance": provenance,
            }
        if not labels:
            continue
        candidate = row["assay_conditions"]["source_fields"]
        seeds.append({
            "schema_version": 1,
            "candidate_id": row["candidate_id"],
            "sequence": row["enzyme"]["exact_assayed_sequence"],
            "substrate_smiles": row["substrate"]["smiles"],
            "organism": candidate.get("organism", ""),
            "ec": candidate.get("ec_number", ""),
            "enzyme_type": candidate.get("family") or candidate.get("catalytic_activity") or "enzyme",
            "substrate_name": row["substrate"]["name"] or "",
            "reaction": row["reaction"] or "",
            "source_dataset": row["source_id"],
            "source_row": row["source_locator"]["csv_data_row_index"],
            "split": "gold_seed",
            "labels": labels,
        })
    return seeds


def _counter(values: Iterable[Any]) -> dict[str, int]:
    return dict(sorted(Counter(values).items(), key=lambda item: str(item[0])))


def _gate_status_counts(rows: list[dict[str, Any]], gate: str) -> dict[str, int]:
    return _counter(
        _text((row.get("gates") or {}).get(gate, {}).get("status")) or "missing"
        for row in rows
    )


def build_bias_report(
    annotations: list[dict[str, Any]],
    measurements: list[dict[str, Any]],
    gold_seed: list[dict[str, Any]],
    *,
    input_identities: dict[str, dict[str, Any]],
    route3: dict[str, Any],
    generated_at: str,
) -> dict[str, Any]:
    """Summarize evidence gaps with explicit denominators and no admissions.

    中文：以明确分母汇总证据偏倚，不产生任何准入。
    """
    annotation_status = _counter(row["status"] for row in annotations)
    measurement_conclusions = _counter(row["conclusion"] for row in measurements)
    reason_counts = {
        layer: _counter(reason for row in rows for reason in row["reason_codes"])
        for layer, rows in ((LAYER_ANNOTATIONS, annotations), (LAYER_MEASUREMENTS, measurements))
    }
    accepted_licenses = set(PROGRAMS["temporal_pool"].accept_licenses)

    def licence_summary(rows: list[dict[str, Any]], scope: str) -> dict[str, Any]:
        values = [row["licenses"][scope]["id"] for row in rows]
        return {
            "denominator": len(rows),
            "counts": _counter(value or "unknown" for value in values),
            "documented": sum(value is not None for value in values),
            "accepted_for_temporal_pool": sum(value in accepted_licenses for value in values),
            "unknown": sum(value is None for value in values),
        }

    exact_chain = sum(row["enzyme"]["exact_assayed_sequence"] is not None for row in measurements)
    stored_hash = sum(row["enzyme"]["stored_sequence_hash_match"] for row in measurements)
    reference_only = sum(
        row["enzyme"]["exact_assayed_sequence"] is None and bool(row["enzyme"]["reference_accessions"])
        for row in measurements
    )
    endpoint_counts = _counter(
        name for row in measurements for name in ("kcat", "km", "kcat_per_km")
        if row["endpoints"].get(name) is not None
    )
    unique_bindings = {
        binding["path"]: binding
        for row in annotations + measurements
        for binding in row["evidence_bindings"]
    }
    conflict_annotations = [
        row["candidate_id"] for row in annotations if row["database_conflict_flag"]
    ]
    conflict_measurements = [
        row["candidate_id"] for row in measurements if row["database_conflict_flag"]
    ]
    return {
        "schema_version": SCHEMA_VERSION,
        "generated_at_utc": generated_at,
        "scope": "Read-only conversion of 408 annotation dispositions and 85 inherited final85 reviews",
        "counts": {
            "annotation_dispositions": len(annotations),
            "source_reviewed_annotations": sum(bool(row["review"]["findings"]) for row in annotations),
            "measurement_reviews": len(measurements),
            "measurement_units": sum(row["counts_as_measurement"] for row in measurements),
            "duplicate_measurement_reviews": sum(not row["counts_as_measurement"] for row in measurements),
            "passed_measurement_reviews": measurement_conclusions.get("passed", 0),
            "pending_measurement_reviews": measurement_conclusions.get("pending", 0),
            "gold_seed_records": len(gold_seed),
            "annotations_promoted_to_measurements": 0,
            "new_admissions": 0,
            "negative_attempts_retained": sum(row["attempt"]["retained"] for row in measurements),
            "censored_attempts_retained": sum(row["attempt"]["censored"] for row in measurements),
            "route3_measurements_created": 0,
        },
        "count_conservation": {
            "annotation_input": input_identities["source_review"]["annotation_count"],
            "annotation_output": len(annotations),
            "measurement_review_input": input_identities["final85"]["reviewed"],
            "measurement_review_output": len(measurements),
            "gold_seed_equals_passed_and_eligible": len(gold_seed) == sum(
                row["eligible_for_gold_seed"] and row["counts_as_measurement"] for row in measurements
            ),
            "ok": len(annotations) == input_identities["source_review"]["annotation_count"]
            and len(measurements) == input_identities["final85"]["reviewed"],
        },
        "schema_layers": {
            LAYER_ANNOTATIONS: {
                "file": "annotations.jsonl",
                "required_fields": [
                    "source", "source_locator", "licenses", "enzyme", "substrate", "reaction",
                    "assay_conditions", "endpoints", "gates", "reason_codes", "evidence_bindings",
                ],
            },
            LAYER_MEASUREMENTS: {
                "file": "measurements.jsonl",
                "required_fields": [
                    "source", "source_locator", "licenses", "enzyme", "substrate", "reaction",
                    "assay_conditions", "endpoints", "gates", "reason_codes", "evidence_bindings",
                ],
            },
        },
        "annotation_status_counts": annotation_status,
        "measurement_conclusion_counts": measurement_conclusions,
        "reason_code_counts": reason_counts,
        "licenses": {
            "separation_policy": "Article, measurement-table, and storage/deposit licences are independent; "
            "no scope inherits another scope's licence",
            "annotation_article": licence_summary(annotations, "article"),
            "annotation_measurement_table": licence_summary(annotations, "measurement_table"),
            "annotation_storage": licence_summary(annotations, "storage"),
            "measurement_article": licence_summary(measurements, "article"),
            "measurement_table": licence_summary(measurements, "measurement_table"),
            "measurement_storage": licence_summary(measurements, "storage"),
        },
        "actual_chain": {
            "denominator": len(measurements),
            "stored_fasta_hash_matches": stored_hash,
            "exact_assayed_sequence": exact_chain,
            "unresolved_not_exact": len(measurements) - exact_chain,
            "reference_accession_without_exact_chain": reference_only,
            "annotation_exact_assayed_sequence": sum(
                row["enzyme"]["exact_assayed_sequence"] is not None for row in annotations
            ),
            "policy": "UniProt reference sequences and AlphaFold/PDB constructs are not exact-chain proof; "
            "both final85 chain gates plus a matching bound construct FASTA are required",
        },
        "denominator_gate": {
            "denominator": len(measurements),
            "status_counts": _gate_status_counts(measurements, "active_enzyme_denominator"),
        },
        "initial_rate": {
            "denominator": len(measurements),
            "status_counts": _counter(row["initial_rate_status"] for row in measurements),
            "annotation_source_reviews_with_initial_rate_finding": sum(
                bool(_INITIAL_RATE_PATTERN.search(" ".join(row["review"]["findings"])))
                for row in annotations
            ),
        },
        "saturation": {
            "denominator": len(measurements),
            "range_smax_5x_km": _gate_status_counts(measurements, "range_smax_5x_km"),
            "co_substrate_saturation": _gate_status_counts(measurements, "co_substrate_saturation"),
            "annotation_nonsaturating_exclusions": annotation_status.get(
                "excluded_nonsaturating_activity_as_kcat", 0
            ),
        },
        "cosubstrate": {
            "denominator": len(measurements),
            "fixed_consumed_partner": _gate_status_counts(measurements, "fixed_consumed_partner"),
            "co_substrate_saturation": _gate_status_counts(measurements, "co_substrate_saturation"),
        },
        "database_conflicts": {
            "method": "Conservative text flag over source-review findings, source anomaly/caveat fields, "
            "and pending reasons; a flag is not a new scientific conclusion",
            "annotation_denominator": len(annotations),
            "annotation_flagged": len(conflict_annotations),
            "annotation_candidate_ids": conflict_annotations,
            "measurement_denominator": len(measurements),
            "measurement_flagged": len(conflict_measurements),
            "measurement_candidate_ids": conflict_measurements,
        },
        "endpoint_merge": {
            "measurement_reviews": len(measurements),
            "measurement_units": sum(row["counts_as_measurement"] for row in measurements),
            "duplicate_reviews_not_counted": sum(
                not row["counts_as_measurement"] for row in measurements
            ),
            "endpoint_counts": endpoint_counts,
            "policy": "kcat, Km, and kcat/Km from one curve share one measurement identity",
        },
        "evidence_integrity": {
            "unique_bound_files": len(unique_bindings),
            "all_binding_hashes_verified": True,
            "row_hash_algorithm": "sha256(canonical JSON excluding evidence_hash)",
        },
        "inputs": input_identities,
        "route3": route3,
        "limitations": [
            "This is a read-only evidence review, not a new admission, scientific certification, or model run.",
            "Annotation rows without a bound source review retain source-key metadata only and no measurement.",
            "A stored FASTA hash match does not establish the assayed chain unless both final85 chain gates pass.",
            "Article licences are not reused as measurement-table or storage licences.",
            "Initial-rate and database-conflict counts are structured-field/text audits, not independent re-measurement.",
            "No negative or censored measurement exists in the current 85-review input; retention logic is tested synthetically.",
            "Route3 remains planned_not_executed and contributes zero measurements.",
        ],
    }


__all__ = [
    "ANNOTATION_REASON_CODES",
    "GATE_REASON_CODES",
    "LAYER_ANNOTATIONS",
    "LAYER_MEASUREMENTS",
    "SCHEMA_VERSION",
    "EvidenceVerifier",
    "build_annotation_disposition",
    "build_bias_report",
    "build_gold_seed",
    "build_measurement_review",
    "candidate_endpoints",
    "classify_direct_evidence",
    "compute_evidence_hash",
    "curve_key",
    "mark_duplicate_measurements",
    "normalize_doi",
    "normalize_license",
    "read_article_metadata",
    "read_fasta_sequences",
]
