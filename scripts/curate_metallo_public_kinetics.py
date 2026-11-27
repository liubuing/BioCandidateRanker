"""Curate experimental ester hydrolysis, with source-DNA and measured-chain checks."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import openpyxl
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC12727532"
DOI = "10.1038/s41586-025-09746-w"
WORKBOOK = "metallo-41586_2025_9746_MOESM9_ESM.xlsx"
REVIEWED = {
    4: ("ZETA_1 (A1)", .51, 32, 72, .1, 4, 18397),
    5: ("A8", .012, 85, 144, 2, 20, 25170),
    6: ("B9", .014, 200, 144, 2, 20, 20071),
    7: ("C4", .0028, 27, 144, 3, 10, 18593),
    8: ("F7", .0035, 100, 144, 2, 20, 20892),
    12: ("A1 H130A", .020, 16, 72, .5, 20, 18331),
    15: ("A1 N17A", .031, 16, 72, .5, 20, 18354),
    16: ("A1 D67A", .17, 12, 72, .1, 4, 18353),
}


def validated_chain(dna, design, expressed, observed_mass):
    if str(Seq(dna).translate(to_stop=True)) != expressed:
        raise ValueError("source DNA does not encode the deposited expressed sequence")
    if expressed != "MSG" + design + "GSAWSHPQFEK":
        raise ValueError("expression sequence differs from the explicit primary cloning product")
    # SI Table S1 resolves initiator methionine removal for each first-campaign hit/mutant.
    sequence = expressed[1:]
    mass = ProteinAnalysis(sequence).molecular_weight()
    if abs(mass - observed_mass) > 1:
        raise ValueError("processed chain does not agree with source ESI-MS within stated 1-Da error")
    return sequence, mass


def main():
    article = ET.parse(PILOT / "PMC12727532-primary.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("primary identity changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("primary license not qualified")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "metallo-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    queries = fasta(PILOT / "metallo-exact-constructs.fasta")
    hits = {line.split("\t")[0] for line in (PILOT / "metallo-development-hits.tsv").read_text().splitlines() if line}
    prop = json.loads((PILOT / "metallo-pubchem-4mu-pa-structure.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 782581 or prop["InChIKey"] != "YKSVDLVFMGOMAD-UHFFFAOYSA-N":
        raise ValueError("structure lookup differs from primary 4MU phenylacetate")
    book = openpyxl.load_workbook(PILOT / WORKBOOK, read_only=True, data_only=True)
    sheet = book["Summary_All_Characterized_Hits"]
    rows = []
    for number, values in REVIEWED.items():
        name, expected_kcat, expected_km, maximum, enzyme, zinc, observed_mass = values
        cells = next(sheet.iter_rows(min_row=number, max_row=number, values_only=True))
        if cells[0] != name or cells[1] != 1:
            raise ValueError("source row identity changed")
        kcat, error = reported_pair(cells[6])
        km, km_error = reported_pair(cells[7])
        if (kcat, km) != (expected_kcat, expected_km):
            raise ValueError("primary values differ from visually checked Extended Data Table 1")
        sequence, mass = validated_chain(cells[2], cells[3], cells[4], observed_mass)
        key = "metallo-" + str(number)
        if queries[key] != sequence:
            raise ValueError("homology query differs from processed measured chain")
        status = "accepted_homology_cold_pool" if maximum / km >= 5 else "excluded_substrate_maximum_below_5x_km"
        if key in hits:
            status = "excluded_development_homology"
        rows.append({"candidate_id": key + "-4mu-pa", "sequence_id": key,
            "article_doi": DOI, "publication_date": "2025-12-03",
            "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12727532/",
            "source_file": "raw/" + WORKBOOK, "source_table": "Extended Data Table 1 / Supplementary Data 2",
            "source_row": name, "source_workbook_sheet": sheet.title, "source_kcat_cell": f"G{number}",
            "source_sequence_cell": f"E{number}", "organism": "de novo designed protein; expressed in Escherichia coli",
            "substrate_name": "4-methylumbelliferyl phenylacetate", "substrate_pubchem_cid": prop["CID"],
            "substrate_isomeric_smiles": prop["SMILES"], "endpoint": "kcat_s-1", "kcat_s-1": kcat,
            "kcat_error_s-1": error, "error_type": "source: SD calculated from standard error of nonlinear fit of triplicate points",
            "km_uM": km, "km_error_uM": km_error, "maximum_substrate_uM": maximum,
            "maximum_substrate_multiple_of_km": maximum / km,
            "saturation_evidence": "SI printed pp38-39: row-specific titration maximum, not generic assay envelope",
            "assay_pH": 8, "assay_temperature_C": 25, "enzyme_concentration_uM": enzyme,
            "zinc_sulfate_uM": zinc, "DMSO_percent_v_v": 5,
            "construct_processing": "Source expressed sequence minus initiator M, explicitly confirmed in SI Table S1 ESI-MS",
            "observed_mass_Da": observed_mass, "calculated_processed_chain_mass_Da": mass,
            "license": "CC-BY-4.0", "status_at_normalization": status})
    book.close()
    accepted = [row for row in rows if row["status_at_normalization"] == "accepted_homology_cold_pool"]
    if {row["source_row"] for row in accepted} != {"C4", "A1 D67A"}:
        raise ValueError("reviewed source acceptance changed")
    evidence_names = ["PMC12727532-primary.xml", WORKBOOK, "metallo-41586_2025_9746_MOESM1_ESM.pdf",
        "metallo-41586_2025_9746_Tab1_ESM.webp", "metallo-pubchem-4mu-pa-structure.json",
        "metallohydrolases-primary-metadata.json", "metallo-exact-constructs.fasta", "metallo-development-hits.tsv", "metallo-development.log"]
    (SOURCE / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence_names:
        shutil.copyfile(PILOT / name, SOURCE / "raw" / name)
    with (SOURCE / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (SOURCE / "construct_sequences.fasta").write_text("".join(
        ">"+row["sequence_id"]+"\n"+queries[row["sequence_id"]]+"\n" for row in accepted), encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": queries[row["sequence_id"]],
        "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": SOURCE.name,
        "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"],
                "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
        for row in accepted]
    norm = SOURCE / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(row)+"\n" for row in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 2:
        raise ValueError("normalized experimental measurement count changed")
    audit = {"source_id": SOURCE.name, "audited_on": "2026-11-20",
        "method": "Visually verified primary table, source DNA translation, explicit processing and ESI-MS reconciliation; pinned MMseqs2 easy-search",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(SOURCE / "candidate_records.csv")},
        "accepted_records": len(accepted), "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
        "homology_hits_sha256": sha(PILOT / "metallo-development-hits.tsv"),
        "search_query_sha256": sha(PILOT / "metallo-exact-constructs.fasta"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence_names},
        "independence": "Representative nonlinear fit counted once; biological duplicates and three replicate points are not separate labels",
        "unadmitted_second_campaign": "Eleven published fits staged separately; row-specific assay ranges and terminal processing unresolved for most. ZETA_3/4 have mixed terminal proteolysis. No admission from generic 144 uM method envelope.",
        "predictions_permitted": False}
    (SOURCE / "homology-audit.json").write_text(json.dumps(audit, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE.name, "accepted": len(accepted), "range_excluded": len(rows)-len(accepted)}, indent=2))


if __name__ == "__main__":
    main()
