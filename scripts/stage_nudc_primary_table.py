"""Preserve four source-table candidates without claiming sequence or assay eligibility."""
import hashlib
import io
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "artifacts/external/public-database-pilot-20261118"


def main():
    source = OUT / "PMC10110983-primary.xml"
    root = ET.parse(source).getroot()
    table = root.find(".//table-wrap[@id='T1']")
    header = "".join(table.find(".//thead").itertext())
    if "kcat (s−1)" not in header:
        raise ValueError("unexpected kcat unit")
    rows = []
    for index, row in enumerate(table.findall(".//tbody/tr"), 1):
        cells = ["".join(c.itertext()).strip() for c in row]
        rows.append({"candidate_id": f"nudc-primary-T1-{index}",
                     "measurement_article_doi": "10.3389/fbioe.2023.1159965",
                     "stable_record_url": "https://europepmc.org/articles/PMC10110983",
                     "source_cell": f"T1/tbody/tr[{index}]/td[2]",
                     "protein_label": cells[0], "substrate": "NADH", "kcat_s-1": float(cells[1]),
                     "original_value": cells[1], "original_unit": "s^-1",
                     "reported_Km_mM": cells[2], "standard_error": None,
                     "license": "CC-BY-4.0", "admitted": False,
                     "sequence_accession_in_article": "NEY29540.1",
                     "sequence_accession_in_database": "P32664",
                     "unresolved": ["complete measured chain and accession reconciliation",
                                    "initial-rate window, coupling nonlimitation, kinetic fit evidence",
                                    "exact-construct homology and substrate structure audit"]})
    if [r["kcat_s-1"] for r in rows] != [59.5, 150.3, 159.0, 208.7]:
        raise ValueError("primary table changed")
    supplement = OUT / "PMC10110983-supplementary.zip"
    archive = zipfile.ZipFile(supplement)
    docx = archive.read("Table1.DOCX")
    document = zipfile.ZipFile(io.BytesIO(docx))
    texts = ET.fromstring(document.read("word/document.xml"))
    text = "\n".join(t.text or "" for t in texts.findall(".//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}t"))
    (OUT / "nudc-supplement-text.txt").write_text(text, encoding="utf-8")
    output = {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "supplement_zip_sha256": hashlib.sha256(supplement.read_bytes()).hexdigest(),
              "supplement_member": "Table1.DOCX", "supplement_member_sha256": hashlib.sha256(docx).hexdigest(),
              "primary_table_candidates": len(rows), "newly_admitted_records": 0,
              "overlap_note": "These four source rows correspond to four database annotations; do not add both counts",
              "rows": rows}
    (OUT / "nudc-primary-staging.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"primary_table_candidates": len(rows), "admitted": 0}))


if __name__ == "__main__":
    main()
