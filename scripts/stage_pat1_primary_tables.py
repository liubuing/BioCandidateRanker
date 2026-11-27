"""Extract licensed primary-table candidates; never admit or infer assay sequences."""
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "artifacts/external/public-database-pilot-20261118"


def stage(root):
    rows, reused = [], []
    wild_types = {}
    for table_id in ("tbl1", "tbl2", "tbl3", "tbl4"):
        table = root.find(f".//table-wrap[@id='{table_id}']")
        if table is None:
            raise ValueError(f"missing primary table {table_id}")
        header = "".join(table.find(".//thead").itertext())
        if "kcat" not in header or "min−1" not in header:
            raise ValueError("unexpected endpoint or unit")
        for index, row in enumerate(table.findall(".//tbody/tr"), 1):
            cells = ["".join(c.itertext()).strip() for c in row]
            pointer = f"{table_id}/tbody/tr[{index}]/td[3]"
            if table_id in ("tbl1", "tbl2") and index == 1:
                wild_types[table_id] = cells
            if table_id in ("tbl3", "tbl4") and index == 1:
                original_table = "tbl1" if table_id == "tbl3" else "tbl2"
                if cells[0] not in ("AtPAT1", "Arabidopsis thaliana", "WT") or cells[1:4] != wild_types[original_table][1:4]:
                    raise ValueError("expected reused WT row differs from original table")
                reused.append({"source_cell": pointer,
                               "reuses": f"{'tbl1' if table_id == 'tbl3' else 'tbl2'}/tbody/tr[1]/td[3]"})
                continue
            value = float(cells[2].split("±")[0].strip())
            error = float(cells[2].split("±")[1].strip())
            rows.append({"candidate_id": f"pat1-primary-{table_id}-{index}",
                         "measurement_article_doi": "10.1016/j.jbc.2023.105197",
                         "stable_record_url": "https://europepmc.org/articles/PMC10520873",
                         "source_cell": pointer, "protein_label": cells[0],
                         "substrate": "anthranilate" if table_id in ("tbl1", "tbl3") else "3-hydroxyanthranilate",
                         "source_value": value, "source_error_SE_n3": error, "source_unit": "min^-1",
                         "kcat_s-1": value / 60, "kcat_error_SE_s-1": error / 60,
                         "unit_conversion": "source min^-1 / 60 = s^-1",
                         "pH": 7.4, "temperature_C": 30, "fixed_PRPP_mM": 1,
                         "license": "CC-BY-4.0", "admitted": False,
                         "unresolved": ["exact measured full chain including retained tag/linker",
                                        "fixed PRPP saturation evidence",
                                        "substrate structure identity and full-construct homology audit"],
                         "claim_boundary": "Primary evidence staging only; no new qualified record or family"})
    return rows, reused


def main():
    source = OUT / "PMC10520873-primary.xml"
    rows, reused = stage(ET.parse(source).getroot())
    if len(rows) != 18 or len(reused) != 2:
        raise ValueError("primary table dimensions changed")
    payload = {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
               "primary_table_candidates": len(rows), "reused_rows": reused,
               "newly_admitted_records": 0, "rows": rows,
               "supplement_review": "mmc1.docx contains mutagenesis primers and short active-site alignments, not complete measured chains"}
    (OUT / "pat1-primary-staging.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"primary_table_candidates": len(rows), "reused_rows": len(reused), "admitted": 0}))


if __name__ == "__main__":
    main()
