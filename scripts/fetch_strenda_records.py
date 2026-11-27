"""Download explicitly selected public STRENDA XML records via their observed forms."""
import argparse
import http.cookiejar
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from html.parser import HTMLParser

from collect_strenda_complete_index import Form, save


class ExportButton(HTMLParser):
    def __init__(self):
        super().__init__()
        self.current_form = None
        self.form = self.button = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "form":
            self.current_form = attrs.get("id")
        if tag == "button" and attrs.get("title") == "Export XML":
            self.form, self.button = self.current_form, attrs.get("name")

    def handle_endtag(self, tag):
        if tag == "form":
            self.current_form = None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--srn", nargs="+", required=True)
    args = parser.parse_args()
    for srn in args.srn:
        if not re.fullmatch(r"[A-Z0-9]{6}", srn):
            raise ValueError("unexpected SRN")
        url = "https://www.beilstein-strenda-db.org/strenda/public/doiQuery.xhtml?" + urllib.parse.urlencode({"doi": "10.22011/strenda_db." + srn})
        opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
        with opener.open(url, timeout=35) as handle:
            landing = handle.read()
        save(landing, f"strenda-{srn}-export-landing.html", url)
        buttons = ExportButton()
        buttons.feed(landing.decode("utf-8"))
        if not buttons.form or not buttons.button:
            raise ValueError("XML export action not found")
        form = Form(buttons.form)
        form.feed(landing.decode("utf-8"))
        form.fields[buttons.button] = ""
        request = urllib.request.Request(urllib.parse.urljoin(url, form.action), data=urllib.parse.urlencode(form.fields).encode())
        with opener.open(request, timeout=35) as handle:
            payload = handle.read(20 * 1024**2 + 1)
            metadata = {"final_url": handle.url, "content_type": handle.headers.get("Content-Type"),
                        "content_disposition": handle.headers.get("Content-Disposition"), "action": "public XML export"}
        if len(payload) > 20 * 1024**2:
            raise ValueError("record export exceeds size limit")
        name = f"strenda-{srn}-record.xml"
        save(payload, name, url, metadata)
        root = ET.fromstring(payload)
        if root.tag.lower().endswith("html"):
            raise ValueError("export returned HTML rather than a dataset")
        print(json.dumps({"srn": srn, "xml_root": root.tag, "bytes": len(payload), "admitted": False}), flush=True)


if __name__ == "__main__":
    main()
