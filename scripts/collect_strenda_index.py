"""Submit the public STRENDA search form; retain the first result page and metadata only."""
import hashlib
import http.cookiejar
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from html import unescape
from html.parser import HTMLParser

from acquire_public_kinetics import OUT


class SearchForm(HTMLParser):
    def __init__(self):
        super().__init__()
        self.inside = False
        self.fields = {}
        self.action = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "form":
            self.inside = attrs.get("id") == "searchForm"
            if self.inside:
                self.action = attrs["action"]
        if self.inside and tag == "input" and attrs.get("name"):
            self.fields[attrs["name"]] = attrs.get("value", "")

    def handle_endtag(self, tag):
        if tag == "form":
            self.inside = False


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    url = "https://www.beilstein-strenda-db.org/strenda/public/query.xhtml"
    opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
    with opener.open(url, timeout=35) as handle:
        initial = handle.read().decode("utf-8")
    form = SearchForm()
    form.feed(initial)
    if not form.action or "javax.faces.ViewState" not in form.fields:
        raise ValueError("public search form contract changed")
    form.fields.update({"searchForm:searchField": "", "searchForm:searchButton": ""})
    request = urllib.request.Request(urllib.parse.urljoin(url, form.action),
                                     data=urllib.parse.urlencode(form.fields).encode())
    with opener.open(request, timeout=35) as handle:
        payload = handle.read()
    (OUT / "strenda-results-first-page.html").write_bytes(payload)
    html = payload.decode("utf-8")
    table = re.search(r'<tbody id="form:resultTable_data"[^>]*>(.*?)</tbody>', html, re.S)
    if not table:
        raise ValueError("missing result table")
    rows = []
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr>", table[1], re.S):
        cells = [unescape(re.sub(r"<[^>]+>", " ", c)).strip()
                 for c in re.findall(r"<td\b[^>]*>(.*?)</td>", row, re.S)]
        if len(cells) == 10:
            rows.append(dict(zip(["protein", "uniprot", "modified", "organism", "expression",
                                  "srn", "publication_doi", "pmid", "dataset_doi", "actions"], cells)))
    count = re.search(r"rowCount:(\d+)", html)
    report = {"source": url, "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
              "sha256": hashlib.sha256(payload).hexdigest(), "rows_on_page": len(rows),
              "reported_total": int(count[1]) if count else None, "rows": rows,
              "scope": "First-page search metadata only; not kinetic rows or admission evidence"}
    (OUT / "strenda-index.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                           encoding="utf-8")
    print(json.dumps({k: report[k] for k in ["rows_on_page", "reported_total", "scope"]}))


if __name__ == "__main__":
    main()
