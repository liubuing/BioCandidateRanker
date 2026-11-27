"""Resolve DOI-only publication metadata from Crossref without inferring dates from DOI strings."""
import hashlib
import json
import urllib.parse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

from acquire_public_kinetics import OUT, fetch


def resolve(doi):
    name = "strenda-crossref-" + hashlib.sha256(doi.encode()).hexdigest()[:12] + ".json"
    receipt = fetch("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe=""), name)
    if receipt.get("error"):
        return doi, {"error": receipt["error"]}
    article = json.loads((OUT / name).read_text(encoding="utf-8"))["message"]
    if article["DOI"].lower() != doi.lower():
        raise ValueError("Crossref DOI identity mismatch")
    dates = []
    for key in ("published-online", "published-print", "published", "issued"):
        parts = article.get(key, {}).get("date-parts", [[]])[0]
        if parts:
            dates.append((tuple(parts + [1] * (3-len(parts))), parts, key))
    if not dates:
        return doi, {"error": "no publication date; created/deposited timestamps not substituted"}
    _, parts, field = min(dates)
    return doi, {"first_publication_date": "-".join(f"{v:04d}" if i == 0 else f"{v:02d}" for i, v in enumerate(parts)),
                 "date_precision": len(parts), "date_field": field,
                 "temporal_status": "recent_publication_metadata" if parts[0] >= 2023 else "before_temporal_cutoff",
                 "resolved_title": " ".join(article.get("title", [])), "metadata_file": name,
                 "metadata_sha256": receipt["sha256"], "date_source": "Crossref"}


def main():
    source = OUT / "strenda-temporal-review.json"
    report = json.loads(source.read_text(encoding="utf-8"))
    dois = sorted({r["publication_doi"] for r in report["rows"] if r["temporal_status"] == "date_unresolved" and r["publication_doi"]})
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = dict(pool.map(resolve, dois))
    for row in report["rows"]:
        if row["temporal_status"] != "date_unresolved":
            continue
        result = results.get(row["publication_doi"], {})
        if "error" not in result:
            row.update(result)
    report.update(status_counts=dict(Counter(r["temporal_status"] for r in report["rows"])),
                  doi_resolution=results, original_metadata_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    (OUT / "strenda-temporal-resolved.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status_counts": report["status_counts"], "resolved_dois": len(results),
                      "errors": {d: r for d, r in results.items() if "error" in r}}, indent=2))


if __name__ == "__main__":
    main()
