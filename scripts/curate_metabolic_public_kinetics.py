"""Curate two bounded primary metabolic measurements with distinct reaction identities."""
import argparse
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

TAG = "MGSSHHHHHHSSGLVPRGSH"


def source_chains():
    references = {r.id: str(r.seq) for r in SeqIO.parse(PILOT / "lgu-primary-referenced-proteins.gb", "genbank")}
    core = references["BCU78127.1"]
    forward = "GCGCCATATGATCGACCGCATTCTCGCC"
    reverse = "GCGCCTCGAGTCAGACCTCCGCGGCGGC"
    coding = forward[forward.index("ATATG") + 2:]
    if not core.startswith(str(Seq(coding[:len(coding) // 3 * 3]).translate())):
        raise ValueError("LguE NdeI initiation does not match referenced protein")
    terminal = str(Seq(reverse[reverse.index("CTCGAG") + 6:]).reverse_complement().translate())
    if not (core + "*").endswith(terminal):
        raise ValueError("LguE reverse primer does not retain its native stop")
    pdb = MMCIF2Dict(PILOT / "9IBE-source-construct.cif")
    d2hdh = "".join(pdb["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
    if pdb["_struct_ref.pdbx_db_accession"] != ["Q2VEQ7"] or len(d2hdh) != 308:
        raise ValueError("D2HDH deposited construct identity changed")
    if abs(ProteinAnalysis(d2hdh).molecular_weight() - 33335.71) > .1:
        raise ValueError("D2HDH deposited construct mass changed")
    # Table 2's 83 min^-1 and 2.5 U/mg imply a 33.2-kDa denominator,
    # agreeing with the complete deposited chain, not a His/SUMO fusion.
    if abs(83 * 1000 / 2.5 - ProteinAnalysis(d2hdh).molecular_weight()) > 500:
        raise ValueError("reported kcat denominator conflicts with deposited chain")
    return {"lgu-LguE": TAG + core, "d2hdh-Q2VEQ7": d2hdh}


def prepare():
    chains = source_chains()
    path = PILOT / "batch4-metabolic-final-constructs.fasta"
    path.write_text("".join(">" + k + "\n" + v + "\n" for k, v in chains.items()), encoding="ascii")
    return {"query_chains": len(chains)}


def emit(pmc, doi, date, rows, chains, evidence, notes):
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + pmc)
    article = ET.parse(PILOT / (pmc + "-primary.xml")).getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != doi:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("primary measurement license not qualified")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "batch4-metabolic-final-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    if source_chains() != fasta(PILOT / "batch4-metabolic-final-constructs.fasta"):
        raise ValueError("homology queries differ from validated source chains")
    hits = {line.split("\t")[0] for line in (PILOT / "batch4-metabolic-final-development-hits.tsv").read_text().splitlines() if line}
    for row in rows:
        row.update(article_doi=doi, publication_date=date, license="CC-BY-4.0",
                   stable_record_url=f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/", endpoint="kcat_s-1",
                   source_file="raw/" + pmc + "-primary.xml")
        if row["status_at_normalization"] == "accepted_homology_cold_pool" and row["sequence_id"] in hits:
            row["status_at_normalization"] = "excluded_development_homology"
    accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
    if len(accepted) != 1:
        raise ValueError("reviewed source selection changed")
    evidence = [pmc + "-primary.xml", "batch4-metabolic-final-constructs.fasta",
                "batch4-metabolic-final-development-hits.tsv", "batch4-metabolic-final-development.log"] + evidence
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (source / "construct_sequences.fasta").write_text("".join(
        ">" + key + "\n" + sequence + "\n" for key, sequence in chains.items()), encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": chains[row["sequence_id"]],
        "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": source.name,
        "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": doi, "source_table": row["source_table"], "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}} for row in accepted]
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized source contract rejected the measurement")
    audit = {"source_id": source.name, "audited_on": "2026-11-20", "method": notes,
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 1, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "batch4-metabolic-final-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "batch4-metabolic-final-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence}, "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return {"source": source.name, "accepted": 1}


def main():
    chains = source_chains()
    prop = json.loads((PILOT / "lgu-pubchem-kdpg.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 3080745 or prop["InChIKey"] != "OVPRPPOVAXRCED-WVZVXSGGSA-N":
        raise ValueError("KDPG structure identity changed")
    article = ET.parse(PILOT / "PMC12632266-primary.xml").getroot()
    table = [list("".join(c.itertext()) for c in tr) for tr in article.findall(".//table-wrap[@id='T1']//tbody/tr")]
    primary = next(row for row in table if row[0].startswith("LguE"))
    if reported_pair(primary[-2])[0] != 24.3 or reported_pair(primary[-3])[0] != .137:
        raise ValueError("LguE primary measurement changed")
    row = {"candidate_id": "lgu-LguE-kdpg-table1", "sequence_id": "lgu-LguE", "source_table": "Table 1 / T1",
        "source_row": "LguE / KDPG", "organism": "Luteolibacter sp. strain LG18", "substrate_name": "2-keto-3-deoxy-6-phospho-D-gluconate",
        "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"], "kcat_s-1": 24.3,
        "kcat_error_s-1": .5, "km_mM": .137, "maximum_substrate_mM": 2.5,
        "maximum_substrate_multiple_of_km": 2.5 / .137, "assay_pH": 7, "assay_temperature_C": 25,
        "enzyme_amount_ug": .1, "assay_volume_uL": 100,
        "saturation_evidence": "Primary s2-9: 0-2.5 mM KDPG; LDH coupling explicitly non-rate-limiting",
        "construct_evidence": "BCU78127.1 plus complete retained pET-28a NdeI tag; S1 forward primer and reverse native stop verified",
        "status_at_normalization": "accepted_homology_cold_pool"}
    lgu = emit("PMC12632266", "10.1128/jb.00115-24", "2025-10-16", [row], {"lgu-LguE": chains["lgu-LguE"]},
        ["PMC12632266-jb.00115-24-s0001.pdf", "lgu-primary-referenced-proteins.gb", "pet28a-published-map.pdf", "lgu-pubchem-kdpg.json"],
        "Primary table and continuous excess-coupling assay; exact restriction-junction/native-stop reconstruction; pinned MMseqs2. Other source Table 1 rows remain on explicit review hold; no promoting them from discovery annotations.")
    review = json.loads((PILOT / "d2hdh-reviewed-web-evidence.json").read_text())
    prop = review["pubchem"]
    if prop["CID"] != 159664 or prop["InChIKey"] != "XNIHZNNZJHYHLC-UHFFFAOYSA-N":
        raise ValueError("2-ketohexanoic acid identity changed")
    article = ET.parse(PILOT / "PMC12328707-primary.xml").getroot()
    table = [list("".join(c.itertext()) for c in tr) for tr in article.findall(".//table-wrap[@id='Tab2']//tbody/tr")]
    rows = []
    for number, primary in enumerate(table, 1):
        kcat, error = reported_pair(primary[3])
        km = reported_pair(primary[1])[0]
        accepted = number == 3
        row = {"candidate_id": f"d2hdh-table2-{number}", "sequence_id": "d2hdh-Q2VEQ7", "source_table": "Table 2 / Tab2",
            "source_row": primary[0], "organism": "Haloferax mediterranei", "substrate_name": "2-oxohexanoic acid" if number > 2 else primary[0],
            "substrate_pubchem_cid": prop["CID"] if accepted else None, "substrate_isomeric_smiles": prop["SMILES"] if accepted else "",
            "original_kcat_min-1": kcat, "kcat_s-1": kcat / 60, "kcat_error_s-1": error / 60, "km_mM": km,
            "maximum_substrate_mM": [None, .3, .3, 4, 20][number], "fixed_cosubstrate_mM": [None, 4, 20, .25, .25][number],
            "fixed_cosubstrate": [None, "2-oxohexanoic acid", "2-oxohexanoic acid", "NADPH", "NADH"][number],
            "assay_pH": 8, "assay_temperature_C": 22, "KCl_molar": 4,
            "maximum_substrate_multiple_of_km": [None, .3, .3, 4, 20][number] / km,
            "fixed_cosubstrate_multiple_of_km": [None, 4 / .46, 20 / 1.48, .25 / .014, .25 / .097][number],
            "construct_evidence": "Full 308-aa Q2VEQ7 construct in primary 9IBE deposition; source construction reference pET3a; 33.3357-kDa chain agrees with Table 2 physical denominator",
            "status_at_normalization": "accepted_homology_cold_pool" if accepted else (
                "supporting_same_reaction_parameterization_not_additional_label" if number == 1 else "excluded_substrate_or_cosubstrate_below_5x_km")}
        rows.append(row)
    if (rows[2]["original_kcat_min-1"], rows[2]["km_mM"]) != (83, .46):
        raise ValueError("D2HDH reviewed primary values changed")
    d2hdh = emit("PMC12328707", "10.1038/s42003-025-08587-7", "2025-08-06", rows,
        {"d2hdh-Q2VEQ7": chains["d2hdh-Q2VEQ7"]},
        ["9IBE-source-construct.cif", "d2hdh-reviewed-web-evidence.json", "PMC12328707-42003_2025_8587_MOESM3_ESM.xlsx"],
        "New primary measurements and original raw kinetics workbook; full deposited untagged chain and physical denominator; pinned MMseqs2. NADPH/carbon parameter blocks represent one reaction label, not two records. NADH conditions fail range gates. Web evidence is explicitly a reviewer transcription, not a downloaded raw API response.")
    print(json.dumps([lgu, d2hdh], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    print(json.dumps(prepare())) if args.prepare else main()
