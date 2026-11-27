"""Curate the first-listed compound3-varied 5THNAT fit, without averaging axes."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import fitz
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC12631010"
DOI = "10.1002/cbic.202400439"
KEY = "5THNAT-source-explicit-full-chain"
CANDIDATE = "5THNAT-Figure4-compound3-varied"
PRIMARY = "batch21-PMC12631010-primary.xml"
SI = "batch21-PMC12631010-SI.pdf"
FIGURE = "batch21-5THNAT-kinetic-figure.jpg"
CHECK = "batch24-5THNAT-substrate-unit-independent-check.json"
CHEMICAL = "batch24-pubchem-5-mercaptohistidine.json"
QUERY = "batch21-5THNAT-complete-constructs.fasta"
SEARCH_QUERY = "batch21-complete-constructs.fasta"
HITS = "batch21-development-hits.tsv"
LOG = "batch21-development.log"
CROSSREF = "batch21-5THNAT-crossref.json"
STAGING = "batch21-5THNAT-staging.json"
PINNED = {
    PRIMARY: "8774f2a47177cf0b6d3b483c38eb83138b8c17e507ee3e821ded618f2cfaf519",
    SI: "56e9550e881611618b074d16722fc709bfa9b702436653e9dad2315c6aaeae3b",
    FIGURE: "f20a23dd6f7d7ef0491b77f559db459a50aa1947c581b62e251af1077bdb7fa5",
    "batch24-5THNAT-Figure1-structure-check.jpg": "059efbd8af93f75333463f0aa0ab54d807b03a18d8c62e00adadf4152083d1e7",
    CHECK: "e601462c2c603fa417889d97f1e01afced97a115e6de98ace2a92b5f7d7ef7ae",
    CHEMICAL: "4b8d83b166caa72774a8ffafbdc7f613fc472223391060efc6aba70f4331dbc3",
    QUERY: "72e9328218d309f3f5eeba3ca46508069919b94a6de77124b2d4b9f689048801",
}
LIMITS = (
    "Original MM prose reports compound3-varied2.2±0.1s^-1 and AcCoA-varied1.8±0.1s^-1; "
    "comparativeTable1 separately prints2.0s^-1, with no stated summarization rule. Preserve all three; "
    "do not average or infer author rounding. Fixed preselection is the first-listed compound3-varied block. "
    "MM time window and temperature are not separately stated. General activity text26C and Figure4caption25C "
    "belong to activity assays and are not assigned to the0.2uM-enzyme MM fit. "
    "Main prose omits unit after58±3 and prints73±7M; Table1 explicitly gives0.058/0.073mM and original "
    "Figure4axes areuM, resolving meanKm58/73uM while retaining the typography conflict."
)


def text(node):
    return " ".join("".join(node.itertext()).split())


def validated_source():
    """Validate source paragraphs, complete chain, graphic/structure and cold audit."""
    for name, digest in PINNED.items():
        if sha(PILOT / name) != digest:
            raise ValueError("original source evidence changed: " + name)
    article = ET.parse(PILOT / PRIMARY).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original measurement license changed")
    metadata = json.loads((PILOT / CROSSREF).read_text())["message"]
    if metadata["DOI"] != DOI or metadata["published-online"]["date-parts"] != [[2025, 10, 7]]:
        raise ValueError("official first online publication changed")
    body = text(article)
    for phrase in ("0.2 μM enzyme", "500 μM acetyl‐CoA", "1000 μM", "2.2 ± 0.1 s−1",
                   "1.8 ± 0.1 s−1", "73 ± 7 M", "rate of product formation"):
        if phrase not in body:
            raise ValueError("original direct MM fit/condition/typography changed: " + phrase)
    table = article.find('.//table-wrap[@id="cbic202400439-tbl-0001"]')
    rows = [[text(c) for c in r.findall("td")] for r in table.findall(".//tr")]
    row = next(r for r in rows if r and r[0] == "5THNAT")
    if row[:5] != ["5THNAT", "3", "2.0", "0.073", "0.058"] or "mM" not in text(table):
        raise ValueError("source comparative value or meanKm unit evidence changed")
    with fitz.open(PILOT / SI) as document:
        page = document[3].get_text()
        all_si = " ".join(p.get_text() for p in document)
    match = re.search(r">5THNAT \(A0A1R3T2J6\)\s+([A-Z\s]+)\*", page)
    if match is None:
        raise ValueError("source complete recombinant chain not found")
    sequence = "".join(match[1].split())
    if (len(sequence) != 222 or not sequence.startswith("MGSSHHHHHHSSGLVPAGSHM")
            or not sequence.endswith("FVMNKLYLAVKIIDN")):
        raise ValueError("source complete retained-tag chain changed; do not correct LVPA to LVPR")
    if "eluted in lysis buffer supplemented with 250 mM imidazole" not in " ".join(page.split()):
        raise ValueError("retained-tag purification evidence changed")
    if re.search(r"\b(?:tag removal|thrombin digestion|TEV cleavage)\b", all_si, re.I):
        raise ValueError("source now describes processing needing full-chain re-review")
    if fasta(PILOT / QUERY) != {KEY: sequence} or fasta(PILOT / SEARCH_QUERY).get(KEY) != sequence:
        raise ValueError("searched chain differs from the complete measured source sequence")
    prop = json.loads((PILOT / CHEMICAL).read_text())["PropertyTable"]["Properties"][0]
    reading = json.loads((PILOT / CHECK).read_text())["compound3"]
    if prop["CID"] != 90658849 or prop["InChIKey"] != "WBSBVAGWUGLYEZ-VKHMYHEASA-N":
        raise ValueError("source compound3 structure identity changed")
    source_mol = Chem.MolFromSmiles(reading["source_as_drawn_smiles"])
    official_mol = Chem.MolFromSmiles(prop["SMILES"])
    if (source_mol is None or official_mol is None
            or Chem.MolToInchi(source_mol) != prop["InChI"]
            or Chem.MolToInchi(official_mol) != prop["InChI"]
            or rdMolDescriptors.CalcMolFormula(source_mol) != "C6H9N3O2S"
            or [code for _, code in Chem.FindMolChiralCenters(source_mol)] != ["S"]):
        raise ValueError("original depicted charged compound3 and official L-stereoisomer differ")
    if 600 / 58 < 5 or 500 / 73 < 5:
        raise ValueError("actual varied/fixed chemical partner fails5meanKm")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / LOG).read_text(encoding="utf-8-sig")
    version = re.search(r"MMseqs Version:\s+(\S+)", log)
    if (version is None or version[1] != VERSION or SEARCH_QUERY not in log
            or "--min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --threads 2" not in log
            or (PILOT / HITS).read_text().strip()):
        raise ValueError("actual full-chain pinned homology audit failed")
    return sequence, prop


def main():
    sequence, prop = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {CANDIDATE})
    row = {"candidate_id": CANDIDATE, "sequence_id": KEY, "article_doi": DOI,
        "publication_date": "2025-10-07", "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/" + PRIMARY, "source_table": "Figure4 / first MM prose block", "source_row": "compound3-varied, fixed acetyl-CoA500uM",
        "organism": "Proteiniphilum saccharofermentans", "enzyme_identity": "5THNAT; original SI complete222aa with retained N-terminal MGSSHHHHHHSSGLVPAGSH as printed",
        "substrate_name": "5-thio-L-histidine (original compound3)", "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
        "substrate_evidence": "Original Fig1compound3 charged imidazolium/thiolate and ammonium/carboxylate graph has exactly the official neutral-thiol standardInChI and alphaCIP S; not compound1ovothiolA, product6, or2-thio positional isomer.",
        "endpoint": "kcat_s-1", "kcat_s-1": "2.2", "kcat_unit": "s^-1", "original_kcat_and_uncertainty": "2.2 ± 0.1 s^-1",
        "kcat_uncertainty_s-1": "0.1", "error_type_as_reported": "Uncertainty given; SEM/SD or replicate definition not specified for the MM parameter",
        "km_mean_uM": 58, "km_prose_as_reported": "58 ±3, no unit printed; paired Ac-CoA73±7M as printed", "mean_Km_unit_evidence": "Table1compound3 .058mM and Ac-CoA .073mM; Figure4both axesµM",
        "maximum_substrate_uM": 600, "maximum_substrate_multiple_of_km": 600 / 58, "fixed_substrate": "acetyl-CoA", "fixed_substrate_concentration_uM": 500,
        "fixed_partner_meanKm_uM": 73, "fixed_partner_multiple_of_km": 500 / 73, "assay_enzyme_concentration_uM": 0.2,
        "source_rate_method": "Authors explicitly measure product-formation rate and fit Michaelis-Menten; Figure4bottomleft v(uM/s). General product assay uses HPLC after coumarin derivatization; no curator rate refit.",
        "assay_temperature_as_reported": "MM fit temperature not separately stated; general activity text26C and activityFigure4caption25C retained without transfer to MM fit",
        "assay_buffer_as_reported": "General activity assay50mM phosphate pH8,20mMNaCl,2mMTCEP; MM paragraph does not separately restate buffer",
        "source_limitations": LIMITS, "source_comparative_table_kcat_as_reported": "2.0 s^-1; summarization rule unspecified",
        "construct_evidence": "Original SI p4 prints complete222aa recombinant sequence with retained LVPA tag spelling; NiNTA elution/dialysis, no cleavage described. No generic vector correction or initiator processing inferred.",
        "deduplication": "One original enzyme+compound3+acetylCoA reaction. Preselected first-listed3-varied block2.2; Ac-varied1.8 and comparativeTable1 2.0 preserved as evidence only, not extra labels or averaged values.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
    evidence = [*PINNED, SEARCH_QUERY, HITS, LOG, CROSSREF, STAGING]
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    record = {"schema_version": 1, "candidate_id": CANDIDATE, "sequence": sequence,
        "substrate_smiles": prop["SMILES"], "organism": row["organism"], "substrate_name": row["substrate_name"], "source_dataset": source.name,
        "labels": {"log10_kcat": {"value": 2.2, "unit": "s^-1", "evidence": "direct", "provenance": {
            "article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text(json.dumps(record) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized source contract rejected direct label")
    audit = {"source_id": source.name, "audited_on": "2026-11-21", "method": "OriginalCCBY direct author first-listed MM fit, source-complete222aa chain, exact compound3 stereochemical graph, numerical both-partner5meanKm, pinned actual-chain homology",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0, "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")}, "accepted_records": 1,
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"), "search_query_sha256": sha(PILOT / SEARCH_QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {"limits": LIMITS, "deduplication": row["deduplication"], "structure": row["substrate_evidence"], "global_admission": "Root performs global family-cap/dedup and formal admission."}, "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()
