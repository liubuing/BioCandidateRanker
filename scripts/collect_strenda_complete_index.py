"""Collect all public index pages and publication dates; no kinetics are admitted."""
import hashlib
import http.cookiejar
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from html import unescape
from html.parser import HTMLParser

if __package__:
    from .acquire_public_kinetics import OUT, fetch
else:
    from acquire_public_kinetics import OUT, fetch


class Form(HTMLParser):
    def __init__(self, name):
        super().__init__()
        self.name, self.inside, self.action, self.fields = name, False, None, {}

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "form":
            self.inside = attrs.get("id") == self.name
            if self.inside:
                self.action = attrs["action"]
        if self.inside and tag == "input" and attrs.get("name"):
            self.fields[attrs["name"]] = attrs.get("value", "")

    def handle_endtag(self, tag):
        if tag == "form":
            self.inside = False


def rows_from_html(html, fragment=False, expected_first=None):
    table = re.search(r'<tbody id="form:resultTable_data"[^>]*>(.*?)</tbody>', html, re.S)
    if table:
        body = table[1]
    elif fragment and html.lstrip().startswith("<tr "):
        body = html
    else:
        raise ValueError("missing public result table")
    if expected_first is not None:
        indices = [int(n) for n in re.findall(r'<tr\b[^>]*data-ri="(\d+)"', body)]
        if not indices or indices != list(range(expected_first, expected_first + len(indices))):
            raise ValueError("unexpected public index row positions")
    rows = []
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr>", body, re.S):
        cells = [unescape(re.sub(r"<[^>]+>", " ", c)).strip()
                 for c in re.findall(r"<td\b[^>]*>(.*?)</td>", row, re.S)]
        if len(cells) != 10:
            raise ValueError("public index column contract changed")
        rows.append(dict(zip(["protein", "uniprot", "modified", "organism", "expression",
                              "srn", "publication_doi", "pmid", "dataset_doi", "actions"], cells)))
    return rows


def save(payload, name, url, metadata=None):
    (OUT / name).write_bytes(payload)
    receipt = {"url": url, "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
               "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest(), **(metadata or {})}
    (OUT / (name + ".receipt.json")).write_text(json.dumps(receipt, indent=2), encoding="utf-8")


def main():
    url = "https://www.beilstein-strenda-db.org/strenda/public/query.xhtml"
    opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
    with opener.open(url, timeout=35) as handle:
        initial = handle.read().decode("utf-8")
    form = Form("searchForm")
    form.feed(initial)
    if not form.action or "javax.faces.ViewState" not in form.fields:
        raise ValueError("search form changed")
    form.fields.update({"searchForm:searchField": "", "searchForm:searchButton": ""})
    request = urllib.request.Request(urllib.parse.urljoin(url, form.action),
                                     data=urllib.parse.urlencode(form.fields).encode())
    with opener.open(request, timeout=35) as handle:
        payload = handle.read()
    save(payload, "strenda-all-page-0.html", url)
    html = payload.decode("utf-8")
    total = int(re.search(r"rowCount:(\d+)", html)[1])
    rows = rows_from_html(html, expected_first=0)
    state = Form("form")
    state.feed(html)
    signatures = {tuple(r["dataset_doi"] for r in rows)}
    for first in range(25, total, 25):
        fields = {**state.fields, "javax.faces.partial.ajax": "true", "javax.faces.source": "form:resultTable",
                  "javax.faces.partial.execute": "form:resultTable", "javax.faces.partial.render": "form:resultTable",
                  "form:resultTable_pagination": "true", "form:resultTable_first": first,
                  "form:resultTable_rows": 25, "form:resultTable_encodeFeature": "true"}
        request = urllib.request.Request(urllib.parse.urljoin(url, state.action),
                                         data=urllib.parse.urlencode(fields).encode(),
                                         headers={"Faces-Request": "partial/ajax"})
        with opener.open(request, timeout=35) as handle:
            payload = handle.read()
        save(payload, f"strenda-all-page-{first // 25}.xml", url, {"first_row": first, "page_size": 25})
        root = ET.fromstring(payload)
        updates = {n.get("id"): n.text or "" for n in root.findall(".//update")}
        page = rows_from_html(updates["form:resultTable"], fragment=True, expected_first=first)
        signature = tuple(r["dataset_doi"] for r in page)
        if signature in signatures or len(page) != min(25, total - first):
            raise ValueError("pagination repeated or returned unexpected row count")
        signatures.add(signature)
        rows.extend(page)
        for key, value in updates.items():
            if "javax.faces.ViewState" in key:
                state.fields["javax.faces.ViewState"] = value
    if len(rows) != total:
        raise ValueError("incomplete index")
    index = {"reported_total": total, "collected_rows": len(rows), "page_count": len(signatures),
             "scope": "Complete search index only; not kinetic measurements", "rows": rows}
    (OUT / "strenda-complete-index.json").write_text(json.dumps(index, ensure_ascii=False, indent=2), encoding="utf-8")
    pmids = sorted({r["pmid"] for r in rows if r["pmid"].isdigit()})
    articles = {}
    for offset in range(0, len(pmids), 100):
        query = "(" + " OR ".join("EXT_ID:" + p for p in pmids[offset:offset+100]) + ") AND SRC:MED"
        endpoint = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
            "query": query, "format": "json", "resultType": "core", "pageSize": 1000})
        name = f"strenda-publications-{offset // 100}.json"
        receipt = fetch(endpoint, name)
        if receipt.get("error"):
            raise RuntimeError(receipt["error"])
        data = json.loads((OUT / name).read_text(encoding="utf-8"))
        articles.update({str(r["id"]): r for r in data["resultList"]["result"]})
    temporal = []
    for row in rows:
        article = articles.get(row["pmid"], {})
        date = article.get("firstPublicationDate")
        status = "date_unresolved" if not date else ("recent_publication_metadata" if date >= "2023-01-01" else "before_temporal_cutoff")
        temporal.append({**row, "first_publication_date": date, "resolved_title": article.get("title"), "temporal_status": status})
    from collections import Counter
    report = {"index_rows": len(rows), "unique_pmids": len(pmids), "resolved_pmids": len(articles),
              "status_counts": dict(Counter(r["temporal_status"] for r in temporal)),
              "rows": temporal, "newly_admitted_records": 0,
              "scope": "Publication date triage only; citation identity and exact measurements still require review"}
    (OUT / "strenda-temporal-review.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
