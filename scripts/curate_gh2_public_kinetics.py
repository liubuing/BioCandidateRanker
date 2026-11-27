"""Bind a new environmental GH2 measurement to primary sequence and assay evidence."""
import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC12243196"
TAG = "MGSSHHHHHHSSGPQQGLR"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
DOI = "10.1186/s13068-025-02669-8"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta(path):
    sequences, key = {}, None
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in sequences:
                raise ValueError("duplicate sequence identity")
            sequences[key] = ""
        elif key:
            sequences[key] += line.strip()
    return sequences


def text(element):
    return "".join(element.itertext())


def table_rows(article):
    rows = {}
    for row in article.findall(".//table-wrap[@id='Tab3']/table/tbody/tr"):
        cells = [text(cell) for cell in row.findall("td")]
        rows[cells[0]] = cells
    return rows


def reported_pair(value):
    # Preserve the original min^-1 number; convert once when normalizing.
    match = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)\s*", value)
    if not match:
        raise ValueError("missing or non-numeric primary parameter")
    return tuple(float(v) for v in match.groups())


def main():
    article = ET.parse(PILOT / "PMC12243196-primary.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("primary DOI mismatch")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("source license not qualified")
    if TAG not in text(article.find(".//sec[@id='Sec9']")):
        raise ValueError("explicit primary construct tag changed")
    if "less than 5%" not in text(article.find(".//sec[@id='Sec15']")):
        raise ValueError("initial-rate evidence changed")
    native = fasta(PILOT / "gh2-selected-genbank.fasta")
    queries = fasta(PILOT / "gh2-exact-constructs.fasta")
    if queries != {key: TAG + sequence for key, sequence in native.items()}:
        raise ValueError("exact query chains differ from reported tag plus referenced genes")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "gh2-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version mismatch")
    hits = {line.split("\t")[0] for line in (PILOT / "gh2-development-hits.tsv").read_text().splitlines() if line}
    prop = json.loads((PILOT / "gh2-pubchem-pnp-beta-d-galactopyranoside.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 65115 or prop["InChIKey"] != "IFBHRQDFSNCLOZ-YBXAARCKSA-N":
        raise ValueError("substrate identity changed")
    primary = table_rows(article)
    reviewed = [
        ("ZgGH2_7", "CAZ97737.1", .8, .01, 67, "6-8", "held_construct_boundary_unresolved"),
        ("SsGH2_7", "WP_020606987.1", 4.6, .12, 93, "7-8", "held_construct_mass_and_curve_conflicts"),
        ("SdGH2_14", "ABD79433.1", 1.2, .05, 64, "8", "accepted_homology_cold_pool"),
        ("CtGH2_23", "EMS73711.1", 1.4, .02, 40, "8", "held_table_curve_enzyme_concentration_conflict"),
    ]
    rows = []
    for name, accession, kcat, error, km, ph, status in reviewed:
        observed, uncertainty = reported_pair(primary[name][4])
        if (observed, uncertainty) != (kcat, error) or reported_pair(primary[name][5])[0] != km:
            raise ValueError("primary table values changed")
        sequence = queries[accession]
        if accession in hits:
            status = "excluded_development_homology"
        maximum = 500 if name == "SsGH2_7" else 2000
        rows.append({
            "candidate_id": "gh2-" + name + "-table3", "sequence_id": accession,
            "article_doi": DOI, "publication_date": "2025-07-09",
            "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12243196/",
            "source_file": "raw/PMC12243196-primary.xml", "source_table": "Table 3 / Tab3",
            "source_row": name, "accession": accession,
            "organism": {"CAZ97737.1": "Zobellia galactanivorans", "WP_020606987.1": "Spirosoma spitsbergense",
                         "ABD79433.1": "Saccharophagus degradans 2-40", "EMS73711.1": "Ruminiclostridium cellobioparum subsp. termitidis CT1112"}[accession],
            "substrate_name": "4-nitrophenyl beta-D-galactopyranoside", "substrate_pubchem_cid": prop["CID"],
            "substrate_isomeric_smiles": prop["SMILES"], "endpoint": "kcat_s-1",
            "original_kcat_min-1": kcat, "original_kcat_error_min-1": error,
            "kcat_s-1": kcat / 60, "kcat_error_s-1": error / 60,
            "error_type": "reported +/-; statistical type unspecified", "km_uM": km,
            "maximum_substrate_uM": maximum, "maximum_substrate_multiple_of_km": maximum / km,
            "saturation_evidence": "Additional File 1, Figure S6: panels A/F/G maximum 2000 uM, panel B maximum 500 uM; not generic 14 mM assay envelope",
            "assay_pH": ph, "assay_temperature_C": 40, "enzyme_concentration_uM": 1,
            "native_chain_length": len(native[accession]), "construct_chain_length": len(sequence),
            "calculated_construct_mass_kDa": ProteinAnalysis(sequence).molecular_weight()/1000,
            "license": "CC-BY-4.0", "status_at_normalization": status,
        })
    selected = [row for row in rows if row["status_at_normalization"] == "accepted_homology_cold_pool"]
    if len(selected) != 1 or selected[0]["sequence_id"] != "ABD79433.1":
        raise ValueError("reviewed source selection changed")
    if abs(selected[0]["calculated_construct_mass_kDa"] - 93.86) > .005:
        raise ValueError("Sd construct mass differs from independent SI Figure S3 caption")
    evidence_names = ["PMC12243196-primary.xml", "gh2-additional-file1.docx", "gh2-selected-genbank.fasta",
                      "gh2-pubchem-pnp-beta-d-galactopyranoside.json", "gh2-exact-constructs.fasta",
                      "gh2-development-hits.tsv", "gh2-development.log", "gh2-SI-image9.png", "gh2-SI-image11.png"]
    (SOURCE / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence_names:
        shutil.copyfile(PILOT / name, SOURCE / "raw" / name)
    with (SOURCE / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    # Only the validated measured chain enters canonical component clustering.
    (SOURCE / "construct_sequences.fasta").write_text(
        ">ABD79433.1\n" + queries["ABD79433.1"] + "\n", encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": queries[row["sequence_id"]],
                   "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
                   "substrate_name": row["substrate_name"], "source_dataset": SOURCE.name,
                   "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
                              "provenance": {"article_doi": DOI, "source_table": row["source_table"],
                                             "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
                  for row in selected]
    norm = SOURCE / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(row)+"\n" for row in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized contract rejected the direct measurement")
    audit = {"source_id": SOURCE.name, "audited_on": "2026-11-20", "method": "Primary-table, explicit-tag, mass and visually checked SI S3/S6 reconciliation; pinned MMseqs2 easy-search",
             "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
             "development_target_sha256": TARGET_SHA,
             "candidate_records": {"count": len(rows), "sha256": sha(SOURCE / "candidate_records.csv")},
             "accepted_records": len(selected), "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
             "homology_hits_sha256": sha(PILOT / "gh2-development-hits.tsv"),
             "search_query_sha256": sha(PILOT / "gh2-exact-constructs.fasta"),
             "evidence_sha256": {name: sha(PILOT / name) for name in evidence_names},
             "review_notes": {"Zg": "SI names a ZgGH2_7A construct without boundaries; reference full chain not validated",
                              "Ss": "Full native plus explicit tag calculates 79.148 kDa vs SI 77.26 kDa; Figure S6 B plateau also inconsistent with table kcat and stated 1 uM enzyme",
                              "Ct": "SI S6 G plateau about 0.6 uM/min vs Table 3 1.4 min^-1 and Methods 1 uM enzyme; no correction invented",
                              "Sd": "Explicit tag plus untruncated accession gives 93.860 kDa, matching SI; Figure S6 F plateau about 1.2 uM/min agrees with 1.2 min^-1 at 1 uM enzyme",
                              "other_rows": "Two rows report only efficiency, not kcat; a further row used an incompletely defined proteolyzed fragment. None are admitted."},
             "predictions_permitted": False}
    (SOURCE / "homology-audit.json").write_text(json.dumps(audit, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE.name, "accepted": len(selected), "held": len(rows)-len(selected)}, indent=2))


if __name__ == "__main__":
    main()
