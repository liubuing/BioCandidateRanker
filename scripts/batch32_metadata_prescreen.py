"""Metadata-only worker for the parent-locked batch32 queue slice [0:102]."""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import re
import time
import urllib.parse
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

from acquire_public_kinetics import fetch

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
SNAPSHOT = PILOT / "metadata-prescreen-20261121-queue-50efbbb6.json"
EXPECTED_SHA = "50efbbb6ee67277de8a0bd3b8531a3ea9dff5d47a2828310cbaddb7f9f3361d3"
START, END, EXPECTED_TOTAL = 0, 102, 306
FINAL = PILOT / "batch32-metadata-prescreen.json"
PROGRESS = PILOT / "batch32-metadata-progress.json"
CC_URI = re.compile(r"https?://(?:www\.)?creativecommons\.org/(?:licenses/[a-z-]+/[0-9.]+/?|publicdomain/zero/[0-9.]+/?)", re.I)
DEPOSIT = re.compile(r"zenodo\.org|figshare\.com|osf\.io|datadryad\.org|dataverse\.|data\.mendeley\.com|github\.com|gitlab\.com|10\.5281/zenodo|10\.6084/m9\.figshare|10\.17605/OSF|10\.5061/dryad|10\.7910/DVN|10\.17632/", re.I)
DATA_TITLE = re.compile(r"data.{0,20}availab|availab.{0,20}data|source\s*data|data.{0,12}(?:materials|software)|accession", re.I)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tag(element):
    return element.tag.rsplit("}", 1)[-1]


def text(element):
    return " ".join(" ".join(element.itertext()).split())


def rel(path):
    return Path(path).resolve().relative_to(ROOT).as_posix()


def norm_doi(value):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", str(value or "").strip()).lower()


def artifact(path):
    result = {"path": rel(path), "sha256": sha(path), "bytes": Path(path).stat().st_size}
    receipt_path = Path(str(path) + ".receipt.json")
    if receipt_path.exists():
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        result["receipt"] = {"path": rel(receipt_path), "sha256": sha(receipt_path)}
        if receipt.get("sha256") and receipt["sha256"] != result["sha256"]:
            raise ValueError("original cache bytes disagree with receipt: " + str(path))
    return result


def license_fields(licenses):
    uris, blocks = [], []
    for node in licenses:
        if isinstance(node, dict):
            raw = str(node.get("URL", ""))
            blocks.append({"text": raw, "attributes": node, "kind": "official_bibliographic_license"})
            # A text-mining license, or a future license start, is not current
            # experimental-measurement reuse permission even if its URL is CC.
            start = node.get("start", {}).get("date-parts", [[]])[0]
            future = bool(start and tuple(start + [1] * (3 - len(start))) > (2026, 11, 21))
            if str(node.get("content-version", "")).lower() in ("tdm", "text-mining") or future:
                blocks[-1]["not_article_reuse_basis"] = "TDM_only_or_future_license_start"
                continue
            uris.extend(CC_URI.findall(raw))
        else:
            raw = text(node)
            blocks.append({"text": raw, "attributes": dict(node.attrib), "kind": "article_meta_permissions"})
            uris.extend(CC_URI.findall(raw))
            uris.extend(value for child in node.iter() for key, value in child.attrib.items()
                        if key.rsplit("}", 1)[-1] == "href")
    uris = list(dict.fromkeys(uri.rstrip(".,);]") for uri in uris))
    normalized = [uri.lower().replace("http://", "https://").rstrip("/") for uri in uris]
    combined = " ".join(block["text"] for block in blocks if not block.get("not_article_reuse_basis"))
    explicit_by4 = bool(re.search(r"\bCC[- ]?BY[- ]?4\.0\b|Creative Commons Attribution 4\.0", combined, re.I))
    explicit_cc0 = bool(re.search(r"\bCC0\b", combined, re.I))
    good = [uri for uri in normalized if uri in (
        "https://creativecommons.org/licenses/by/4.0",
        "https://creativecommons.org/publicdomain/zero/1.0")]
    bad = [uri for uri in normalized if "creativecommons.org/" in uri and uri not in good]
    text_bad = bool(re.search(r"CC[- ]?BY[- ]?(?:NC|ND|SA)|Attribution[- ](?:NonCommercial|NoDeriv)|all rights reserved|exclusive licen[cs]e", combined, re.I))
    if (good or explicit_by4 or explicit_cc0) and not (bad or text_bad):
        gate = "pass_CC_BY_4_or_CC0"
        if not good:
            uris.append("https://creativecommons.org/publicdomain/zero/1.0/" if explicit_cc0 else "https://creativecommons.org/licenses/by/4.0/")
    elif (bad or text_bad) and not (good or explicit_by4 or explicit_cc0):
        gate = "explicit_nonconforming_license"
    else:
        gate = "unknown"
    return {"license_uri": list(dict.fromkeys(uris)), "license_gate": gate, "license_evidence": blocks,
            "license_verdict_scope": "Article license only; no assertion that every independent measurement deposit lacks a separate license."}


def dates_from_xml(meta):
    out = []
    for node in meta.iter():
        if tag(node) != "pub-date":
            continue
        parts = {tag(child): text(child) for child in node}
        out.append({"attributes": dict(node.attrib), "components": parts,
                    "precision": "day" if parts.get("day") else "month" if parts.get("month") else "year"})
    return out


def temporal_fields(dates, source):
    candidates = []
    for row in dates:
        # A collection year/month is not an earlier publication event. Preserve
        # its original precision below, but never invent January 1 from it.
        if any(str(value).lower() == "collection" for value in row.get("attributes", {}).values()):
            continue
        parts = row.get("components", {})
        year = parts.get("year")
        if year and str(year).isdigit():
            month, day = parts.get("month"), parts.get("day")
            try:
                lower_bound = date(int(year), int(month or 1), int(day or 1)).isoformat()
            except (ValueError, TypeError):
                continue
            precision = "day" if day else "month" if month else "year"
            display = lower_bound if precision == "day" else lower_bound[:7] if precision == "month" else lower_bound[:4]
            candidates.append((lower_bound, display, precision, "original_pub_date_metadata"))
    inherited = source.get("first_publication_date")
    if inherited and re.fullmatch(r"\d{4}-\d{2}-\d{2}", inherited):
        candidates.append((inherited, inherited, "day", "inherited_queue_bibliographic_metadata"))
    selected = min(candidates) if candidates else None
    first = selected[1] if selected else None
    gate = "unknown"
    if selected and selected[0] <= "2026-11-21":
        gate = "first_known_publication_2023_or_later" if int(first[:4]) >= 2023 else "first_known_publication_before_2023"
    return {"publication_dates": dates, "inherited_queue_first_publication_date": inherited,
            "first_known_publication_date": first,
            "first_known_publication_date_precision": selected[2] if selected else None,
            "first_known_publication_date_basis": selected[3] if selected else None,
            "temporal_gate": gate,
            "date_scope": "Original publication events and inherited bibliographic firstdate only; collection/received/accepted dates excluded from firstdate. Original components and precision retained. Does not establish first appearance of any measurement."}


def title_scope(title):
    clean = re.sub(r"<[^>]+>", "", html.unescape(title or ""))
    patterns = [
        ("explicit_AMR", r"antimicrobial resistance|antibiotic resistance|aminoglycoside resistance"),
        ("explicit_virulence", r"virulence|pathogenicity|capsul(?:ar|e) biosynth"),
        ("viral_replication", r"(?:viral|virus|bacteriophage).{0,90}replicat|replicat.{0,90}(?:viral|virus|bacteriophage)"),
        ("toxin_enhancement_or_synthesis", r"(?:toxin|toxic).{0,60}(?:enhanc|biosynth)|(?:enhanc|biosynth).{0,60}toxin"),
    ]
    for reason, pattern in patterns:
        hit = re.search(pattern, clean, re.I)
        if hit:
            return {"status": "metadata_scope_exit", "basis": "explicit_title", "reason": reason,
                    "evidence_text": clean, "matched_text": hit.group(0)}
    return {"status": "not_excluded_by_title_metadata", "basis": "title_only",
            "note": "No exclusion based solely on organism or natural protein name; biological scope still needs later review."}


def deposit_refs(root):
    refs = {node.get("id"): node for node in root.iter() if tag(node) == "ref" and node.get("id")}
    meta = next((n for n in root.iter() if tag(n) == "article-meta"), None)
    article_dois = {norm_doi(text(n)) for n in meta.iter() if tag(n) == "article-id" and n.get("pub-id-type") == "doi"} if meta is not None else set()
    matches = []
    for node in root.iter():
        kind = tag(node)
        own_title = next((text(c) for c in node if tag(c) in ("title", "meta-name", "label", "caption")), "")
        attrs = " ".join(node.attrib.values())
        is_data = kind in ("data-availability", "data-availability-statement") or (
            kind in ("sec", "fn", "notes", "custom-meta", "supplementary-material") and (
                DATA_TITLE.search(own_title) or re.search(r"data.availability|data-access|data-and-material", attrs, re.I)))
        if not is_data:
            continue
        candidates = [node]
        for child in node.iter():
            if tag(child) == "xref" and child.get("ref-type") == "bibr":
                candidates.extend(refs[rid] for rid in child.get("rid", "").split() if rid in refs)
        for candidate in candidates:
            dataset_reference = candidate is not node and bool(re.search(r"dataset|data-set|data set", text(candidate) + " " + str(candidate.attrib), re.I))
            for link in candidate.iter():
                vals = [value for key, value in link.attrib.items() if key.rsplit("}", 1)[-1] == "href"]
                if tag(link) in ("pub-id", "object-id") and "doi" in str(link.attrib).lower():
                    vals.append("https://doi.org/" + text(link))
                for uri in vals:
                    if norm_doi(uri) in article_dois:
                        continue  # NLM may append the article DOI to a dataset citation.
                    if DEPOSIT.search(uri) or (dataset_reference and re.search(r"doi\.org/10\.", uri, re.I)):
                        matches.append({"uri": uri, "metadata_section": own_title or attrs,
                                        "license_status": "not_checked", "measurement_reuse_established": False,
                                        "uri_status": "source_uri_appears_to_contain_local_download_path" if re.search(r"https?://users/|/Downloads/", uri, re.I) else "as_reported_not_access_checked",
                                        "repository_role": "data_availability_reference_not_content_audited"})
            # Some original JATS availability statements contain literal URLs,
            # without an ext-link wrapper. Preserve these references as metadata.
            for uri in re.findall(r"https?://[^\s<>]+", text(candidate)):
                uri = uri.rstrip(".,;:)]}")
                if DEPOSIT.search(uri):
                    matches.append({"uri": uri, "metadata_section": own_title or attrs,
                                    "license_status": "not_checked", "measurement_reuse_established": False,
                                    "repository_role": "data_availability_reference_not_content_audited"})
            # Dataset identifiers are often literal text rather than linked DOIs.
            # Keep the exact identifier; this does not validate its deposit role.
            for raw_doi in re.findall(r"\b10\.\d{4,9}/[^\s<>\"{}]+", text(candidate)):
                raw_doi = raw_doi.rstrip(".,;:)]}")
                if norm_doi(raw_doi) in article_dois:
                    continue
                if candidate is node or dataset_reference or DEPOSIT.search(raw_doi):
                    matches.append({"uri": "https://doi.org/" + raw_doi, "source_literal_doi": raw_doi,
                                    "metadata_section": own_title or attrs, "license_status": "not_checked",
                                    "measurement_reuse_established": False,
                                    "repository_role": "availability_dataset_identifier_not_content_audited"})
    return list({row["uri"]: row for row in matches}.values())


def read_xml(path, source):
    root = ET.parse(path).getroot()
    meta = next((node for node in root.iter() if tag(node) == "article-meta"), None)
    if meta is None:
        raise ValueError("not an original article XML with article-meta")
    dois = [norm_doi(text(n)) for n in meta.iter() if tag(n) == "article-id" and n.get("pub-id-type") == "doi"]
    pmcs = [text(n) for n in meta.iter() if tag(n) == "article-id" and n.get("pub-id-type") in ("pmc", "pmcid")]
    expected_doi = norm_doi(source.get("doi"))
    if expected_doi and expected_doi not in dois:
        raise ValueError("cached XML DOI mismatch")
    if pmcs and source.get("pmcid") not in pmcs:
        # Some NLM records represent the same PMCID as digits only.
        if source.get("pmcid", "").removeprefix("PMC") not in pmcs:
            raise ValueError("cached XML PMCID mismatch")
    permissions = [n for n in meta.iter() if tag(n) == "permissions"]
    licenses = [n for parent in permissions for n in parent.iter() if tag(n) == "license"]
    article = next((n for n in root.iter() if tag(n) == "article"), root)
    result = license_fields(licenses)
    result.update(temporal_fields(dates_from_xml(meta), source))
    result.update(article_type=article.get("article-type"), actual_article_dois=dois,
                  actual_article_pmcids=pmcs, primary_artifact=artifact(path),
                  independent_measurement_deposit_refs=deposit_refs(root))
    return result


def make_indexes():
    xmls = defaultdict(list)
    crossref = {}
    failures_pmc, failures_doi = defaultdict(list), defaultdict(list)
    bases = [PILOT, ROOT / "artifacts/external/temporal-absolute-kinetics"]
    for base in bases:
        for path in base.rglob("*.xml"):
            for pmcid in set(re.findall(r"PMC\d+", str(path), re.I)):
                xmls[pmcid.upper()].append(path)
        for path in base.rglob("*.receipt.json"):
            try:
                row = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            uri = urllib.parse.unquote(str(row.get("url", "")))
            error = row.get("error")
            if error:
                item = {"receipt": rel(path), "sha256": sha(path), "url": row.get("url"), "error": error}
                for pmcid in set(re.findall(r"PMC\d+", uri + " " + path.name, re.I)):
                    failures_pmc[pmcid.upper()].append(item)
                doi_match = re.search(r"(?:works/|DOI[:=])(10\.[^&\s]+)", uri, re.I)
                if doi_match:
                    failures_doi[norm_doi(doi_match.group(1))].append(item)
            if "api.crossref.org/works/" in uri and not error:
                raw = Path(str(path).removesuffix(".receipt.json"))
                if raw.exists():
                    try:
                        data = json.loads(raw.read_text(encoding="utf-8"))["message"]
                        crossref[norm_doi(data["DOI"])] = raw
                    except (ValueError, KeyError, OSError):
                        pass
    # Prior web-only CAPTCHA/403/500 evidence may live in the cumulative ledger,
    # not an acquisition receipt. Carry it forward without requesting a new route.
    ledger_path = PILOT / "public-primary-source-review-ledger.json"
    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    def collect_prior_failures(node):
        if isinstance(node, dict):
            note = " ".join(str(node.get(key, "")) for key in (
                "status", "access_status", "note", "reason", "error", "acquisition_error"))
            if re.search(r"HTTP.{0,20}(?:403|500)\b|CAPTCHA|access[_ -]blocked", note, re.I):
                pmc = node.get("pmcid")
                doi = norm_doi(node.get("doi") or node.get("article_doi"))
                failure = {"ledger": rel(ledger_path), "sha256": sha(ledger_path), "prior_note": note}
                if pmc:
                    failures_pmc[pmc].append(failure)
                if doi:
                    failures_doi[doi].append(failure)
            for value in node.values():
                collect_prior_failures(value)
        elif isinstance(node, list):
            for value in node:
                collect_prior_failures(value)
    collect_prior_failures(ledger)
    return xmls, crossref, failures_pmc, failures_doi


def crossref_fields(path, source):
    data = json.loads(path.read_text(encoding="utf-8"))["message"]
    if norm_doi(data.get("DOI")) != norm_doi(source.get("doi")):
        raise ValueError("official metadata DOI mismatch")
    result = license_fields(data.get("license", []))
    dates = []
    for key in ("published-online", "published-print", "published", "posted"):
        parts = data.get(key, {}).get("date-parts", [[]])[0]
        if parts:
            dates.append({"attributes": {"type": key}, "components": dict(zip(("year", "month", "day"), map(str, parts))),
                          "precision": ("year", "month", "day")[min(len(parts), 3) - 1]})
    result.update(temporal_fields(dates, source))
    result.update(article_type=data.get("type"), primary_artifact=None,
                  bibliographic_artifact=artifact(path), independent_measurement_deposit_refs=[])
    return result


def finalize_payload(payload):
    """Validate and finalize metadata derivations before parent binds this report."""
    if sha(SNAPSHOT) != EXPECTED_SHA:
        raise ValueError("locked snapshot changed")
    sources = json.loads(SNAPSHOT.read_text(encoding="utf-8"))["source_groups"]
    rows = payload["records"]
    if len(rows) != END - START or payload["half_open_slice"] != [START, END]:
        raise ValueError("incomplete or wrong metadata slice")
    checked = set()

    def verify_refs(node):
        if isinstance(node, dict):
            digest = node.get("sha256")
            reference = node.get("path") or node.get("receipt") or node.get("ledger")
            if digest and isinstance(reference, str):
                local = (ROOT / reference).resolve()
                local.relative_to(ROOT)
                if sha(local) != digest:
                    raise ValueError("evidence bytes changed: " + reference)
                checked.add(reference)
            for value in node.values():
                verify_refs(value)
        elif isinstance(node, list):
            for value in node:
                verify_refs(value)

    for index, row in enumerate(rows, START):
        if row["queue_index"] != index or row["source_group"] != sources[index]:
            raise ValueError("original queue identity or order changed")
        if row["measurement_admitted"] is not False:
            raise ValueError("metadata cannot admit a measurement")
        if row.get("primary_artifact"):
            row["independent_measurement_deposit_refs"] = deposit_refs(
                ET.parse(ROOT / row["primary_artifact"]["path"]).getroot())
        row.update(temporal_fields(row["publication_dates"], row["source_group"]))
        row["metadata_candidate_pass"] = (row["license_gate"] == "pass_CC_BY_4_or_CC0"
            and row["temporal_gate"] == "first_known_publication_2023_or_later"
            and row["article_type_gate"] != "explicit_non_original_article_type"
            and row["scope_flag"]["status"] != "metadata_scope_exit")
        for ref in row["independent_measurement_deposit_refs"]:
            if ref["license_status"] != "not_checked" or ref["measurement_reuse_established"] is not False:
                raise ValueError("deposit reference was incorrectly treated as checked")
    payload["metadata_derivation_code"] = artifact(__file__)
    verify_refs(payload)
    payload["summary"] = {name: dict(Counter(str(row.get(name)) for row in rows)) for name in (
        "license_gate", "temporal_gate", "evidence_level", "access_status", "metadata_candidate_pass")}
    payload["final_metadata_validation"] = {"exact_queue_order_and_source_groups": True,
        "records": len(rows), "evidence_files_sha256_verified": len(checked),
        "all_measurement_admitted_false": True, "deposit_licenses_not_checked": True,
        "publication_precision_preserved": True, "collection_dates_not_firstdate_events": True}
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--timeout", type=int, default=25)
    parser.add_argument("--interval", type=float, default=.65)
    args = parser.parse_args()
    if args.interval < .5 or not 1 <= args.timeout <= 60:
        parser.error("interval>=0.5seconds and timeout1-60seconds required")
    if sha(SNAPSHOT) != EXPECTED_SHA:
        raise ValueError("parent-locked queue snapshot changed")
    sources = json.loads(SNAPSHOT.read_text(encoding="utf-8"))["source_groups"]
    if len(sources) != EXPECTED_TOTAL:
        raise ValueError("parent-confirmed queue length changed")
    if FINAL.exists():
        raise ValueError("final metadata report already exists; preserve immutable output")
    xmls, crossref, old_pmc_fail, old_doi_fail = make_indexes()
    header = {"schema_version": 1, "batch": "batch32", "worker": "/root/new_public_sources",
              "input_snapshot": artifact(SNAPSHOT), "input_source_groups_count": EXPECTED_TOTAL,
              "half_open_slice": [START, END], "expected_records": END - START,
              "scope": "Metadata-only article-meta/permissions/publication dates and availability-reference extraction. Not completed primary kinetics reviews.",
              "network_concurrency": 1, "minimum_request_interval_seconds": args.interval,
              "measurement_admitted": False, "primary_kinetic_reviews_completed": 0,
              "independent_deposit_license_scope": "References only; deposit licenses/content not checked. ArticleNC is not a conclusion about every separate data deposit."}
    rows = []
    if PROGRESS.exists():
        prior = json.loads(PROGRESS.read_text(encoding="utf-8"))
        if prior["input_snapshot"]["sha256"] != EXPECTED_SHA or prior["half_open_slice"] != [START, END]:
            raise ValueError("checkpoint belongs to another slice")
        rows = prior["records"]
        for index, row in enumerate(rows):
            if row["queue_index"] != START + index or row["source_group"] != sources[START + index]:
                raise ValueError("checkpoint queue identity changed")
    for index in range(START + len(rows), END):
        source = sources[index]
        doi, pmcid = norm_doi(source.get("doi")), source.get("pmcid")
        if (pmcid and not re.fullmatch(r"PMC\d+", pmcid)) or not re.fullmatch(r"10\.\d{4,9}/\S+", doi):
            raise ValueError("queue contains a nonstandard public source identity")
        row = {"queue_index": index, "source_group": source, "doi": doi, "pmcid": pmcid,
               "evidence_level": "unavailable", "primary_artifact": None,
               "license_gate": "unknown", "license_uri": [], "license_evidence": [],
               "article_type": None, "independent_measurement_deposit_refs": [],
               "scope_flag": title_scope(source.get("title")), "measurement_admitted": False}
        row.update(temporal_fields([], source))
        errors = []
        for candidate in sorted(xmls.get(pmcid, []), key=lambda p: p.stat().st_mtime, reverse=True):
            try:
                row.update(read_xml(candidate, source))
                row.update(evidence_level="cached_original_XML_article_meta", access_status="cached_success")
                break
            except (ValueError, ET.ParseError, OSError) as error:
                errors.append({"path": rel(candidate), "error": str(error)})
        else:
            prior_failures = old_pmc_fail.get(pmcid, []) + old_doi_fail.get(doi, [])
            if doi in crossref:
                try:
                    row.update(crossref_fields(crossref[doi], source))
                    row.update(evidence_level="official_bibliographic_metadata", access_status="cached_bibliographic_metadata")
                except (ValueError, KeyError, OSError) as error:
                    errors.append({"path": rel(crossref[doi]), "error": str(error)})
            if prior_failures:
                row.update(access_status="old_unchanged_failure_skipped", prior_failure_evidence=prior_failures)
            elif row["scope_flag"]["status"] == "metadata_scope_exit":
                row["access_status"] = "title_scope_exit_no_new_request"
            elif args.acquire and row["evidence_level"] == "unavailable":
                if pmcid:
                    uri = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
                    name = f"batch32-meta-{pmcid}-primary.xml"
                else:
                    uri = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
                    name = "batch32-meta-doi-" + hashlib.sha256(doi.encode()).hexdigest()[:16] + ".json"
                receipt = fetch(uri, name, limit=2 * 1024**2, timeout=args.timeout)
                time.sleep(args.interval)
                receipt_path = PILOT / (name + ".receipt.json")
                row["new_request_receipt"] = {"path": rel(receipt_path), "sha256": sha(receipt_path), "result": receipt}
                if receipt.get("error"):
                    row.update(access_status="new_bounded_failure", acquisition_error=receipt["error"])
                    item = {"receipt": rel(receipt_path), "sha256": sha(receipt_path), "url": uri, "error": receipt["error"]}
                    (old_pmc_fail[pmcid] if pmcid else old_doi_fail[doi]).append(item)
                else:
                    try:
                        row.update(read_xml(PILOT / name, source) if pmcid else crossref_fields(PILOT / name, source))
                        row.update(evidence_level="new_original_XML_article_meta" if pmcid else "official_bibliographic_metadata", access_status="ordinary_bounded_success")
                        if pmcid:
                            xmls[pmcid].append(PILOT / name)
                    except (ValueError, KeyError, ET.ParseError, OSError) as error:
                        row.update(access_status="new_payload_metadata_parse_failure", acquisition_error=str(error))
            else:
                row.setdefault("access_status", "missing_no_request")
        if errors:
            row["cache_identity_or_parse_errors"] = errors
        kind = str(row.get("article_type") or "").lower()
        type_ok = not any(token in kind for token in ("review", "correction", "retract", "editorial", "erratum"))
        row["article_type_gate"] = "metadata_compatible_not_experimental_proof" if type_ok else "explicit_non_original_article_type"
        row["metadata_candidate_pass"] = (row["license_gate"] == "pass_CC_BY_4_or_CC0"
            and row["temporal_gate"] == "first_known_publication_2023_or_later"
            and type_ok and row["scope_flag"]["status"] != "metadata_scope_exit")
        row["measurement_admission_scope"] = "Alwaysfalse. Original directmeasurement, reuse/dedup, complete assayedchain, saturation andSI/data-license qualification remain future work."
        rows.append(row)
        payload = dict(header, execution_status="running", records=rows)
        PROGRESS.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({"queue_index": index, "completed": len(rows), "license_gate": row["license_gate"],
                          "candidate": row["metadata_candidate_pass"], "access": row["access_status"]}), flush=True)
    summary = {name: dict(Counter(str(row.get(name)) for row in rows)) for name in ("license_gate", "temporal_gate", "evidence_level", "access_status", "metadata_candidate_pass")}
    final = finalize_payload(dict(header, execution_status="complete", records=rows, summary=summary))
    FINAL.write_text(json.dumps(final, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"final": rel(FINAL), "sha256": sha(FINAL), "records": len(rows), "summary": summary}), flush=True)


if __name__ == "__main__":
    main()
