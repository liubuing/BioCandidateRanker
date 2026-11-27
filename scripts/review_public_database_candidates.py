"""Reconcile candidate citations before source review; no records are admitted here."""
import argparse
import json
import re
from collections import defaultdict, Counter
from difflib import SequenceMatcher
from html import unescape

if __package__:
    from .acquire_public_kinetics import OUT, fetch
else:
    from acquire_public_kinetics import OUT, fetch


def title_key(text):
    return re.sub(r"[^a-z0-9]+", "", unescape(re.sub(r"<[^>]*>", "", text)).lower())


def citation_status(reference, article):
    similarity = SequenceMatcher(None, title_key(reference["title"]),
                                 title_key(article.get("title", ""))).ratio()
    if not article:
        return "citation_unresolved", similarity
    if similarity < 0.8:
        return "citation_identity_conflict", similarity
    date = article.get("firstPublicationDate")
    if not date:
        return "publication_date_unresolved", similarity
    if date < "2023-01-01":
        return "before_temporal_cutoff", similarity
    return "primary_evidence_review_pending", similarity


def review():
    rows = json.loads((OUT / "priority-reference-no-hit.json").read_text(encoding="utf-8"))
    articles = {}
    for path in OUT.glob("europepmc-reference-batch-*.json"):
        if ".receipt." in path.name:
            continue
        for item in json.loads(path.read_text(encoding="utf-8"))["resultList"]["result"]:
            articles[str(item["id"])] = item
    groups = defaultdict(list)
    for row in rows:
        for reference in row["references"]:
            groups[str(reference.get("pmid") or reference["title"])].append((reference, row))
    results = []
    for key, entries in sorted(groups.items()):
        reference = entries[0][0]
        article = articles.get(key, {})
        status, similarity = citation_status(reference, article)
        date = article.get("firstPublicationDate")
        results.append({"key": key, "brenda_reference": reference,
                        "resolved_title": article.get("title"), "title_similarity": similarity,
                        "first_publication_date": date, "doi": article.get("doi"),
                        "pmcid": article.get("pmcid"), "is_open_access": article.get("isOpenAccess"),
                        "annotation_ids": sorted({r["candidate_id"] for _, r in entries}),
                        "annotation_count": len({r["candidate_id"] for _, r in entries}),
                        "metadata_status": status,
                        "claim_boundary": "Citation/temporal metadata screen only, not measurement review"})
    report = {"source_groups": results, "group_status_counts": dict(Counter(
        r["metadata_status"] for r in results)), "annotation_status_counts": dict(Counter({
            status: sum(r["annotation_count"] for r in results if r["metadata_status"] == status)
            for status in {r["metadata_status"] for r in results}})), "newly_admitted_records": 0}
    (OUT / "citation-review.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "source_groups"}, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch-primary", action="store_true")
    args = parser.parse_args()
    review()
    if args.fetch_primary:
        for pmcid in ("PMC10011514", "PMC10917881", "PMC9922994"):
            print(json.dumps(fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/"
                                   + pmcid + "/fullTextXML", pmcid + "-primary.xml")), flush=True)


if __name__ == "__main__":
    main()
