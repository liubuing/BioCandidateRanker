"""Resolve recent BRENDA PubMed citations through Europe PMC; identify pool source overlap."""
import json
import urllib.parse

from acquire_public_kinetics import OUT, ROOT, fetch


def main():
    report = json.loads((OUT / "brenda-screen.json").read_text(encoding="utf-8"))
    pmids = sorted({str(g["reference"]["pmid"]) for g in report["source_groups"]
                    if g["reference"].get("pmid")})
    articles = {}
    errors = []
    for offset in range(0, len(pmids), 100):
        query = "(" + " OR ".join("EXT_ID:" + p for p in pmids[offset:offset + 100]) + ") AND SRC:MED"
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
            "query": query, "format": "json", "pageSize": 1000, "resultType": "core"})
        name = f"europepmc-reference-batch-{offset // 100}.json"
        receipt = fetch(url, name)
        if receipt.get("error"):
            errors.append(receipt)
            continue
        payload = json.loads((OUT / name).read_text(encoding="utf-8"))
        for item in payload.get("resultList", {}).get("result", []):
            articles[str(item["id"])] = item
    pool = json.loads((ROOT / "artifacts/external/pool-quality-register-20261005/records.json").read_text(encoding="utf-8"))
    known_dois = {r["article_doi"].lower().strip() for r in pool}
    sources = []
    for group in report["source_groups"]:
        article = articles.get(str(group["reference"].get("pmid")), {})
        doi = article.get("doi", "").lower().strip()
        sources.append({**group, "doi": doi or None, "pmcid": article.get("pmcid"),
                        "europepmc_publication_year": article.get("pubYear"),
                        "already_in_historical_pool_by_doi": bool(doi and doi in known_dois),
                        "source_priority": "existing_source_review" if doi in known_dois
                        else "new_source_metadata_review"})
    output = {"source_groups": sources, "pmids_requested": len(pmids), "pmids_resolved": len(articles),
              "dois_resolved": sum(bool(s["doi"]) for s in sources),
              "existing_pool_source_groups": sum(s["already_in_historical_pool_by_doi"] for s in sources),
              "new_source_groups_with_doi": sum(bool(s["doi"]) and not s["already_in_historical_pool_by_doi"] for s in sources),
              "errors": errors, "newly_admitted_records": 0,
              "scope": "Publication metadata and DOI overlap only; no exact-sequence or family eligibility established"}
    (OUT / "reference-enrichment.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in output.items() if k not in ("source_groups", "errors")}, indent=2))


if __name__ == "__main__":
    main()
