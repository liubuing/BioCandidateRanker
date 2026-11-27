"""Bind three HHHT reaction estimates to complete cloned DNA and original slopes."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import openpyxl
from Bio import SeqIO

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

PMC = "PMC11847488"
DOI = "10.7717/peerj.19037"
DATE = "2025-02-20"
KEY = "hhht-WT-N20-ON240067"
TAG = "MGSSHHHHHHSSGLVPRGSH"


def text(element):
    return " ".join(" ".join(element.itertext()).split())


def chain(article):
    record = SeqIO.read(PILOT / "hhht-ON240067.gb", "genbank")
    cds = next(f for f in record.features if f.type == "CDS")
    coding = cds.extract(record.seq)
    native = cds.qualifiers["translation"][0]
    primary = text(article)
    if (record.id != "ON240067.1" or len(native) != 449
            or str(coding.translate(to_stop=True)) != native or str(coding)[-3:] != "TAA"):
        raise ValueError("source deposited CDS/stop changed")
    if not all(s in primary for s in ("Nde I- Xho I", "TAA stop codon", "pET28a(+)")):
        raise ValueError("source clone sites/native stop no longer explicit")
    # NdeI joins the documented pET28a N20 to the native initiator;
    # the explicitly added TAA excludes a downstream vector tail.
    return TAG + native


def main():
    article = ET.parse(PILOT / (PMC + "-primary.xml")).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("primary measurement license changed")
    sequence = chain(article)
    if fasta(PILOT / "hhht-exact-constructs.fasta") != {KEY: sequence}:
        raise ValueError("searched construct differs from source cloned DNA")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "hhht-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    if (PILOT / "hhht-development-hits.tsv").read_text().strip():
        raise ValueError("complete HHHT construct has development hits")
    table = article.find('.//table-wrap[@id="table-4"]')
    cells = [["".join(c.itertext()) for c in r] for r in table.findall(".//tbody/tr")]
    if len(cells) != 12:
        raise ValueError("primary kinetic table changed")
    wb = openpyxl.load_workbook(PILOT / "PMC11847488-peerj-13-19037-s007.xlsx", read_only=True, data_only=True)
    chemicals = {}
    for name, cid in (("trans-caffeoyl-CoA", 11966126), ("trans-feruloyl-CoA", 11966129),
                      ("D-glucaric-acid", 33037), ("mucic-acid", 3037582)):
        prop = json.loads((PILOT / ("hhht-pubchem-" + name + ".json")).read_text())["PropertyTable"]["Properties"][0]
        if prop["CID"] != cid:
            raise ValueError("source chemical identity changed")
        if name.startswith("trans-") and "/C=C/" not in prop["SMILES"]:
            raise ValueError("source Figure1 trans donor stereochemistry unresolved")
        chemicals[name] = prop
    rows = []
    for i, c in enumerate(cells):
        donor_row = i < 6
        pair = i if donor_row else i - 6
        donor = cells[pair][0]
        acid = "Saccharic acid" if pair < 3 else "Mucic acid"
        partner = cells[pair + 6] if donor_row else cells[pair]
        km = reported_pair(c[2].replace(",", ""))[0]
        kcat = reported_pair(c[3])[0]
        partner_km = reported_pair(partner[2].replace(",", ""))[0]
        varied_max, fixed = (100, 20000) if donor_row else (20000, 100)
        status = "excluded_shared_reaction_parameter_block"
        if donor_row:
            status = ("accepted_homology_cold_pool" if varied_max / km >= 5 and fixed / partner_km >= 5
                      else "excluded_fixed_acceptor_below_5x_km")
        chemical_name = {"CA-CoA": "trans-caffeoyl-CoA", "FA-CoA": "trans-feruloyl-CoA"}.get(donor)
        prop = chemicals.get(chemical_name, {})
        acceptor = chemicals["D-glucaric-acid" if acid == "Saccharic acid" else "mucic-acid"]
        sheet_name = (donor.split("-")[0] + " with " + ("Sacch" if pair < 3 else "Mucic")
                      if donor_row else ("Sacch" if pair < 3 else "Mucic") + " with " + donor.split("-")[0])
        slopes = [r for r in list(wb[sheet_name].values)[1:] if isinstance(r[0], (int, float))]
        actual_max = max(r[0] for r in slopes) * (1 if donor_row else 1000)
        if actual_max != varied_max or any(not isinstance(v, (int, float)) for r in slopes for v in r[1:3]):
            raise ValueError("original duplicate initial-slope ranges/data changed")
        rows.append({"candidate_id": f"hhht-table4-row{i + 1}", "sequence_id": KEY,
            "article_doi": DOI, "publication_date": DATE,
            "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
            "source_file": "raw/" + PMC + "-primary.xml", "source_table": "Table4",
            "source_row": f"{i + 1}: varied {c[0]}, fixed {c[1]}",
            "organism": "Phaseolus vulgaris; expressed in Escherichia coli",
            "enzyme_identity": "HHHT WT; full N20-tagged ON240067.1 / UUH55908.1",
            "substrate_name": chemical_name or "trans-p-coumaroyl-CoA",
            "substrate_pubchem_cid": prop.get("CID", ""), "substrate_isomeric_smiles": prop.get("SMILES", ""),
            "substrate_inchikey": prop.get("InChIKey", ""),
            "reaction_acceptor": acid, "acceptor_pubchem_cid": acceptor["CID"],
            "acceptor_isomeric_smiles": acceptor["SMILES"],
            "endpoint": "kcat_s-1", "kcat_s-1": kcat, "original_kcat_and_uncertainty": c[3],
            "varied_substrate": c[0], "km_uM": km, "original_km_and_uncertainty": c[2],
            "maximum_substrate_uM": varied_max, "maximum_substrate_multiple_of_km": varied_max / km,
            "fixed_cosubstrate_uM": fixed, "fixed_cosubstrate_km_uM": partner_km,
            "fixed_cosubstrate_multiple_of_km": fixed / partner_km,
            "source_initial_slope_sheet": sheet_name, "actual_concentration_levels": len(slopes),
            "assay_temperature_C": 25, "assay_pH": 7.5,
            "assay_buffer": "100mM sodium phosphate,1mM EDTA,0.2mM DTNB;1mL",
            "initial_rate_method": "Original near-real-time initial CoA-release slopes; original technical duplicates in s007.xlsx",
            "enzyme_denominator": "Source estimates purified target protein against BSA on SDS-PAGE; DnaK copurification disclosed. No total-protein/purity correction invented.",
            "construct_evidence": "Source NdeI/XhoI,pET28a,TAA stop; deposited complete CDS ON240067.1; retained N20; published vector map",
            "deduplication": "Retain donor-titration estimate once per donor/acceptor reaction; paired acceptor block only corroborates saturation, not another label",
            "license": "CC-BY-4.0", "status_at_normalization": status})
    wb.close()
    accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
    if {r["candidate_id"] for r in accepted} != {"hhht-table4-row2", "hhht-table4-row3", "hhht-table4-row5"}:
        raise ValueError("reviewed source eligibility changed")
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    evidence = [PMC + "-primary.xml", "hhht-ON240067.gb", "pet28a-published-map.pdf",
                "hhht-exact-constructs.fasta", "hhht-development-hits.tsv", "hhht-development.log",
                "PMC11847488-peerj-13-19037-s007.xlsx", "PMC11847488-peerj-13-19037-g001.jpg"]
    evidence += ["hhht-pubchem-" + n + ".json" for n in chemicals]
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": r["candidate_id"], "sequence": sequence,
        "substrate_smiles": r["substrate_isomeric_smiles"], "organism": r["organism"],
        "substrate_name": r["substrate_name"], "source_dataset": source.name,
        "labels": {"log10_kcat": {"value": r["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": "Table4", "source_row": r["source_row"],
                "dataset_url": r["stable_record_url"], "license": r["license"]}}}} for r in accepted]
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 3:
        raise ValueError("normalized source contract rejected HHHT records")
    audit = {"source_id": source.name, "audited_on": "2026-11-21",
        "method": "Source complete cloned CDS/stop, original duplicate initial slopes, both-substrate5Km checks, trans donor structures, pinned exact-chain MMseqs2",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 3, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "hhht-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "hhht-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {"original_level_count": "CA/FA donor with saccharic acid have12 actual levels in source workbook, although Table1 states11; maximum100uM is independently verified and unchanged. No silent count correction to source table.",
            "three_failed_reactions": "20mM acceptor is below5Km for pCA/saccharic,pCA/mucic,FA/mucic. Do not rescue them by picking the paired block.",
            "paired_fits": "Donor-titration chosen consistently before labels. Paired acceptor estimates not counted twice; both ranges and fixed levels must meet5Km.",
            "chemistry": "Figure1 explicitly depicts trans-hydroxycinnamoyl-CoA, meso-mucic and D-glucaric acid. Unspecified-geometry name-query hits retained only as rejected lookups.",
            "mass": "Primary52.6kDa is approximate; no construct trimming chosen to force rounding."},
        "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 3, "reviewed_rows": len(rows)}))


if __name__ == "__main__":
    main()
