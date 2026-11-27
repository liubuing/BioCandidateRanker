"""Bind one primary NAT16 measurement to deposited exact constructs and frozen searches."""
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/external/public-database-pilot-20261118"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def kcat_nodes(root):
    """Collapse identical nodes within a parameter block; conflicting duplicates fail."""
    entries, duplicates = [], 0
    for index, dataset in enumerate(root.findall("./datasets/dataset"), 1):
        for parameter in dataset.findall("./resultSet/kineticParameter"):
            values = parameter.findall("./value[@name='kcat']")
            if not values:
                continue
            signatures = {tuple(sorted(value.attrib.items())) for value in values}
            if len(signatures) != 1:
                raise ValueError("conflicting repeated kcat nodes")
            value = values[0]
            if value.get("unit") != "s-1":
                raise ValueError("unexpected source kcat unit")
            entries.append({"dataset_index": index, "dataset_name": dataset.get("name"),
                            "substance_id": parameter.get("substanceId"),
                            "value": float(value.get("value")), "source_error": value.get("se"),
                            "source_error_attribute": "se"})
            duplicates += len(values) - 1
    return entries, duplicates


def main():
    source = OUT / "PMC12219266-primary.xml"
    article = ET.parse(source).getroot()
    files = [source, OUT / "nat16-exact-constructs.fasta", OUT / "pubchem-6274.json"]
    records, duplicate_nodes = {}, 0
    sequences = {}
    for srn in ("HYQ0CA", "ZT1UDP"):
        path = OUT / f"strenda-{srn}-record.xml"
        root = ET.parse(path).getroot()
        if root.get("strendaId") != srn:
            raise ValueError("deposited record identity mismatch")
        entries, duplicates = kcat_nodes(root)
        duplicate_nodes += duplicates
        sequence = "".join(root.findtext(".//modifiedSequence").split())
        if set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"):
            raise ValueError("invalid measured sequence")
        records[srn] = entries
        sequences[srn] = sequence
        files.append(path)
    wt_root = ET.parse(OUT / "strenda-HYQ0CA-record.xml").getroot()
    original = "".join(wt_root.findtext(".//originalSequence").split())
    if sequences["HYQ0CA"] != original + "HHHHHH":
        raise ValueError("WT deposited construct is not the reported full chain plus tag")
    if len(sequences["HYQ0CA"]) != len(sequences["ZT1UDP"]) or [
        i for i, (a, b) in enumerate(zip(sequences["HYQ0CA"], sequences["ZT1UDP"]), 1) if a != b
    ] != [63]:
        raise ValueError("deposited WT/variant relationship changed")
    selected_name = "Three series with variable Histidine and Ac-CoA"
    selected = [entry for entry in records["HYQ0CA"] if entry["dataset_name"] == selected_name]
    if len(selected) != 2 or any(r["value"] != 36.5 for r in selected):
        raise ValueError("shared primary fit changed")
    cells = article.findall(".//table-wrap[@id='Tab1']//tbody/tr")[0]
    if ["".join(c.itertext()) for c in cells][1:] != ["36.5", "4.6"]:
        raise ValueError("primary kcat/error table changed")
    dataset = next(d for d in wt_root.findall("./datasets/dataset") if d.get("name") == selected_name)
    histidine = next(c for c in dataset.findall("./assayConditions/smallCompound") if c.findtext("cid") == "6274")
    pubchem = json.loads((OUT / "pubchem-6274.json").read_text(encoding="utf-8"))["PropertyTable"]["Properties"][0]
    if pubchem["CID"] != 6274 or pubchem["InChI"] != histidine.findtext("inchi"):
        raise ValueError("deposited substrate differs from official PubChem structure")
    target = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
    if digest(target) != "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9":
        raise ValueError("development target identity changed")
    homology = []
    for stem, reference in (("nat16", target), ("nat16-existing-pool", ROOT / "artifacts/external/temporal-global-family-audit/global-accepted-components.fasta")):
        log = OUT / ("nat16-homology.log" if stem == "nat16" else "nat16-existing-pool-homology.log")
        hits = OUT / (stem + "-homology-hits.tsv" if stem == "nat16" else stem + "-hits.tsv")
        match = re.search(r"MMseqs Version:\s+(\S+)", log.read_text(encoding="utf-8-sig"))
        if not match or match[1] != VERSION:
            raise ValueError("frozen MMseqs version mismatch")
        hit_queries = sorted({line.split("\t")[0] for line in hits.read_text().splitlines() if line})
        homology.append({"target": str(reference.relative_to(ROOT)), "target_sha256": digest(reference),
                         "hit_queries": hit_queries, "hits_sha256": digest(hits),
                         "version": VERSION, "min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0,
                         "sensitivity": 7.5, "threads": 2})
        files.extend([log, hits])
    no_development_hit = "NAT16_WT" not in homology[0]["hit_queries"]
    candidate = {"candidate_id": "nat16-WT-table1-histidine-mean3", "article_doi": "10.1038/s41467-025-61145-x",
                 "primary_source_cell": "PMC12219266/Tab1/tbody/tr[1]", "dataset_doi": "10.22011/strenda_db.HYQ0CA",
                 "source_measurement": "One shared two-substrate kinetic estimate; do not duplicate across both substrate parameters or three series",
                 "license": "CC-BY-4.0", "first_publication_date": "2025-07-01",
                 "sequence": sequences["HYQ0CA"], "sequence_sha256": hashlib.sha256(sequences["HYQ0CA"].encode()).hexdigest(),
                 "substrate_pubchem_cid": 6274, "substrate_inchi": pubchem["InChI"], "substrate_inchikey": pubchem["InChIKey"],
                 "kcat_s-1": 36.5, "reported_uncertainty": 4.6, "uncertainty_type": "SD, three independent series, primary Table 1",
                 "xml_uncertainty_caveat": "STRENDA uses the attribute se for the same number; preserve primary SD interpretation",
                 "assay_pH": 7.5, "assay_temperature_C": 37, "enzyme_concentration_nM": 20,
                 "kinetic_model": "Secondary-plot estimate of limiting Vmax from two-substrate initial-rate data, divided by enzyme concentration; primary Methods Sec12",
                 "cosubstrate_cid": 444493, "cosubstrate_note": "Multiple fixed acetyl-CoA concentrations; high-concentration inhibition explicitly treated in primary fit",
                 "PTM_status": "not studied, as reported by depositor", "admitted": False,
                 "status": "source_evidence_ready_pending_global_integration" if no_development_hit else "excluded_development_homology_hit"}
    report = {"scope": "New source outside the 408 BRENDA annotations; evidence audit, not formal pool admission",
              "evidence_sha256": {str(f.relative_to(OUT)): digest(f) for f in files},
              "raw_kcat_parameter_blocks_after_duplicate_nodes_removed": sum(len(v) for v in records.values()),
              "identical_xml_kcat_nodes_removed": duplicate_nodes, "parameter_blocks": records,
              "primary_measurement_candidates": 1, "homology": homology, "candidate": candidate,
              "newly_admitted_records": 0, "new_global_families": None, "predictions_run": False,
              "remaining": ["Explicit source registration in global audit and normalized contract",
                            "Global family clustering/cap audit with quality-held rows handled explicitly",
                            "Final protocol readiness and evidence freeze before predictions"],
              "apparent_parameters": "Other WT/variant fixed-cosubstrate fits remain separate and are not promoted to absolute kcat"}
    (OUT / "nat16-source-audit.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"candidate_status": candidate["status"], "duplicate_xml_nodes": duplicate_nodes,
                      "primary_candidates": 1, "hit_queries": [h["hit_queries"] for h in homology], "admitted": 0}, indent=2))


if __name__ == "__main__":
    main()
