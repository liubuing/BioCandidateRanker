"""Bind one original ThdF FAD-varied fit to its complete post-TEV chain."""

import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET
import zipfile

from Bio.Seq import Seq
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC11795597"
DOI = "10.1016/j.jbc.2024.108128"
KEY = "ThdF-source-TEV-GA-full195"
CANDIDATE = "ThdF-Table1-FAD-varied"
PRIMARY = "batch42-oai-full-PMC11795597.xml"
SI = "batch41-ThdF-SI.docx"
QUERY = "batch41-ThdF-complete-assayed-chain.fasta"
HITS = "batch41-ThdF-development-hits.tsv"
LOG = "batch41-ThdF-development.log"
SEARCH_RECEIPT = "batch41-ThdF-development-search-receipt.json"
FAD = "batch41-pubchem-FAD.json"
NADH = "batch41-pubchem-NADH.json"
STAGING = "batch41-ThdF-single-source-staging.json"
CHECK = "batch43-ThdF-independent-check.json"
PINNED = {
    PRIMARY: "1ec77d9130554bc8b908ee49a7d383494f28bbd6c4934811acd50f9147bc9d06",
    PRIMARY + ".receipt.json": "4bbfee821bb777fb2e8f3912ce5872cd94cc201e879da8a6c91b3316bd703be0",
    SI: "c4977416f9293f08aeaefaeeed50d1b8665539dbd1ed595a5d8d65a1fb2cec68",
    "batch41-PMC11795597-supplementary.zip.receipt.json": "9e4a42ea6a94061cf44a1a8ad710bdd02913be428385bf7a42d3cf1d5d17a644",
    QUERY: "a0519b2b05d0b0c34b9e9e0f12202c77ee4b61e25b455f8e5a5c4128938e35c7",
    HITS: "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    LOG: "6434a98b622a6b0fb659a642e2ac0bfc12996a642c53691c2a741599d60e14ba",
    SEARCH_RECEIPT: "5e311681b7c775dc62bf25607358f657aef3e795541dd4c29c476616df7d3b62",
    FAD: "8604f53f14c711b8b7fd3ecfdc80b20fac7cc666ce1dee066036dd60c9422ec9",
    NADH: "d74e0b8a462cbf9f0b26da4da158f18f854f7de90781ce3c7483e22b9b85b1cc",
    "batch41-ThdF-chain-and-gate-staging.json": "f89a4963e04a00e8d32ae23ec432b35931905a30419a9427fb5b06ad7ed64b50",
    STAGING: "48dbd3a5ad464f4322cdc6715f3133279c73271f390a805514af56f0d20e6fb9",
    CHECK: "eb3f4ba807cf32d59a86d1cfecbb56c800256b4c1e86cf242c2827d12e90223a",
}
LIMITS = (
    "Preselected Table1 first FAD-varied MM block0.21±0.08s^-1 at fixedNADH100uM. "
    "Reciprocal NADH-varied0.26±0.02s^-1 is not averaged or counted again. "
    "Table1 reciprocal fixedFAD10uM and mechanistic Methods0.5-2uM FAD are separately preserved; "
    "Fig6A at25uM NADH is another display condition, not the selected100uM fit. "
    "Kinetic buffer/pH is not separately specified; do not borrow purification pH. "
    "Assay is aerobic with spontaneous NADH oxidation background subtracted. "
    "Target enzyme reaction consumes FAD and NADH; source does not describe an enzyme oxygenase reaction. "
    "Full195aa postTEV chain has GA scar; elastase fragments and1-168 construct are separate structural work."
)


def text(node):
    return " ".join("".join(node.itertext()).split())


def primary_article():
    """Read the untouched original OAI envelope, normalizing namespaces in memory."""
    envelope = ET.parse(PILOT / PRIMARY).getroot()
    for node in envelope.iter():
        node.tag = node.tag.rsplit("}", 1)[-1]
    articles = envelope.findall(".//article")
    if len(articles) != 1 or articles[0].find("body") is None:
        raise ValueError("original OAI envelope lacks one complete article body")
    article = articles[0]
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("original primary DOI changed")
    ids = [node.text for node in article.findall(".//article-id")
           if node.get("pub-id-type") in {"pmc", "pmcid"}]
    if not any(str(value).removeprefix("PMC") == PMC.removeprefix("PMC") for value in ids):
        raise ValueError("original PMCID changed")
    return article


def validated_source():
    """Validate original measurements, exact cleavage chain, structures and frozen search."""
    for name, digest in PINNED.items():
        if sha(PILOT / name) != digest:
            raise ValueError("pinned source evidence changed: " + name)
    article = primary_article()
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(
        article.find(".//permissions"), encoding="unicode"
    ):
        raise ValueError("original measurement license changed")
    epub = article.find('.//article-meta/pub-date[@pub-type="epub"]')
    if epub is None or [epub.findtext(k) for k in ("year", "month", "day")] != ["2024", "12", "24"]:
        raise ValueError("original first electronic publication changed")
    table = article.find('.//table-wrap[@id="tbl1"]')
    rows = [[text(cell) for cell in row.findall("td")] for row in table.findall(".//tr")]
    fad_row = next(row for row in rows if row and row[0] == "FAD")
    nadh_row = next(row for row in rows if row and row[0] == "NADH")
    if fad_row[:4] != ["FAD", "NADH (100 μM)", "0.34 ± 0.09", "0.21 ± 0.08"]:
        raise ValueError("selected author FAD fit changed")
    if nadh_row[:4] != ["NADH", "FAD (10 μM)", "19.5 ± 5.6", "0.26 ± 0.02"]:
        raise ValueError("same-reaction reciprocal NADH Km or contextual fit changed")
    if "standard deviation" not in text(table) or "three independent measurements" not in text(table):
        raise ValueError("source parameter uncertainty scope changed")
    rate = text(article.find('.//sec[@id="sec3.5"]'))
    for phrase in ("initial velocity method", "25 °C", "50 nM", "0.125 to 8 μM",
                   "25, 50, 75, 100 μM", "0.5, 0.75, 1, 2 μM",
                   "spontaneous NADH oxidation", "aerobic conditions"):
        if phrase not in rate:
            raise ValueError("original kinetic method changed: " + phrase)
    mechanism = text(article.find('.//sec[@id="sec1.3"]'))
    if "25 μM NADH" not in mechanism or "FADH2" not in mechanism:
        raise ValueError("separate mechanistic display/product scope changed")
    purification = text(article.find('.//sec[@id="sec3.2"]'))
    if "TEV protease" not in purification or "to remove the His6-tag" not in purification:
        raise ValueError("actual source TEV removal changed")
    with zipfile.ZipFile(PILOT / SI) as package:
        document = ET.fromstring(package.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    paragraphs = ["".join(node.text or "" for node in paragraph.findall(".//w:t", ns))
                  for paragraph in document.findall(".//w:p", ns)]
    dna = next(value for value in paragraphs if re.fullmatch("[ACGT]{600,}", value))
    encoded = str(Seq(dna).translate())
    if len(dna) != 660 or encoded.count("ENLYFQ") != 1 or not encoded.endswith("*"):
        raise ValueError("complete original construct DNA or cleavage site changed")
    sequence = encoded.split("ENLYFQ", 1)[1][:-1]
    author_sequence = next(value for value in paragraphs
                           if value.startswith("GAMAGAA") and re.fullmatch("[A-Z]{195}", value))
    note = next(value for value in paragraphs if "Sequence of full-length ThdF after TEV" in value)
    if (sequence != author_sequence or len(sequence) != 195
            or "first two residues GA" not in note
            or "do not belong to the native ThdF sequence" not in note
            or not sequence.endswith("ESARQGSEAAPRGSEPAYGARSSRG")):
        raise ValueError("original complete postTEV chain differs from DNA or author sequence")
    if fasta(PILOT / QUERY) != {KEY: sequence}:
        raise ValueError("searched chain differs from actual complete measured source chain")
    chemicals = {}
    for name, file, cid, key in (
        ("FAD", FAD, 643975, "VWWQXMAJTJZDQX-UYBVJOGSSA-N"),
        ("NADH", NADH, 439153, "BOPGDPNILDQYTO-NNYOXOHSSA-N"),
    ):
        prop = json.loads((PILOT / file).read_text(encoding="utf-8"))["PropertyTable"]["Properties"][0]
        mol = Chem.MolFromSmiles(prop["SMILES"])
        if (prop["CID"] != cid or prop["InChIKey"] != key or mol is None
                or Chem.MolToInchiKey(mol) != key or Chem.MolToInchi(mol) != prop["InChI"]
                or rdMolDescriptors.CalcMolFormula(mol) != prop["MolecularFormula"]):
            raise ValueError("official substrate/consumed-partner structure changed: " + name)
        chemicals[name] = prop
    if 8 / 0.34 < 5 or 100 / 19.5 < 5:
        raise ValueError("actual varied/fixed substrate fails5meanKm")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("frozen development reference changed")
    # WSL may prepend a UTF-16 startup warning to the ASCII MMseqs output.
    # Preserve the pinned raw log; inspect its exact ASCII command/version bytes.
    log = (PILOT / LOG).read_bytes()
    version = re.search(rb"MMseqs Version:\s+(\S+)", log)
    receipt = json.loads((PILOT / SEARCH_RECEIPT).read_text(encoding="utf-8"))
    if (version is None or version[1].decode("ascii") != VERSION or QUERY.encode("ascii") not in log
            or b"--min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --threads 2" not in log
            or (PILOT / HITS).read_text().strip()
            or receipt["returncode"] != 0 or receipt["target_sha256"] != TARGET_SHA
            or receipt["query_sha256"] != sha(PILOT / QUERY)):
        raise ValueError("actual full-chain pinned cold homology audit failed")
    check = json.loads((PILOT / CHECK).read_text(encoding="utf-8"))
    if (check["source"] != {"pmcid": PMC, "doi": DOI}
            or check["supported_candidate_id"] != CANDIDATE
            or check["supported_source_candidate_records"] != 1
            or not check["independent_checks"]["assayed_full_chain"]["pass"]
            or not check["independent_checks"]["consumed_cosubstrate_saturation"]["pass"]):
        raise ValueError("independent source review no longer supports this single candidate")
    return sequence, chemicals


def main():
    sequence, chemicals = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {CANDIDATE})
    fad = chemicals["FAD"]
    row = {
        "candidate_id": CANDIDATE, "sequence_id": KEY, "article_doi": DOI,
        "publication_date": "2024-12-24",
        "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/" + PRIMARY, "source_table": "Table1",
        "source_row": "first FAD-varied MM block; fixed NADH100uM",
        "organism": "Streptomyces albogriseolus", "enzyme_identity": "ThdF NADH-dependent flavin reductase",
        "substrate_name": "flavin adenine dinucleotide", "substrate_pubchem_cid": fad["CID"],
        "substrate_isomeric_smiles": fad["SMILES"], "substrate_inchikey": fad["InChIKey"],
        "substrate_evidence": "Original FAD/FMN distinction and FAD+NADH ordered reaction; official stereochemical FAD and NADH structures verified independently.",
        "endpoint": "kcat_s-1", "kcat_s-1": "0.21", "kcat_unit": "s^-1",
        "original_kcat_and_uncertainty": "0.21 ± 0.08 s^-1", "kcat_uncertainty_s-1": "0.08",
        "error_type_as_reported": "SD; three independent measurements on different days, each data point in triplicate",
        "km_mean_uM": 0.34, "km_SD_uM": 0.09,
        "maximum_substrate_uM": 8, "maximum_substrate_multiple_of_km": 8 / 0.34,
        "fixed_substrate": "NADH", "fixed_substrate_pubchem_cid": 439153,
        "fixed_substrate_concentration_uM": 100, "fixed_partner_meanKm_uM": 19.5,
        "fixed_partner_Km_SD_uM": 5.6, "fixed_partner_multiple_of_km": 100 / 19.5,
        "assay_enzyme_concentration_uM": 0.05, "assay_temperature_C": 25,
        "assay_buffer_as_reported": "Kinetic buffer/pH not separately specified; purification buffer not substituted",
        "source_rate_method": "Author initial velocities from NADH340nm consumption; spontaneous aerobic NADH oxidation background corrected",
        "source_limitations": LIMITS,
        "construct_evidence": "Original660nt His6-TEV construct DNA translated; actual postTEV195aa equals SI TableS4 full-length sequence, retaining GA scar. Elastase-treated and1-168 chains are separate structural experiments.",
        "deduplication": "One source enzyme+FAD+NADH reaction; first FAD-varied0.21 selected, reciprocal NADH0.26 preserved only. FMN reaction not admitted.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool",
    }
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in PINNED:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    record = {
        "schema_version": 1, "candidate_id": CANDIDATE, "sequence": sequence,
        "substrate_smiles": fad["SMILES"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": source.name,
        "labels": {"log10_kcat": {"value": 0.21, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"],
                "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}},
    }
    normalized = source / "normalized-kinetics.jsonl"
    normalized.write_text(json.dumps(record) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(normalized).records) != 1:
        raise ValueError("normalized source contract rejected direct author label")
    audit = {
        "source_id": source.name, "audited_on": "2026-11-21",
        "method": "OriginalCCBY Table1 first directkcat, full195aa postTEV sourceDNA+authorsequence, bothsame-reaction5meanKm, exact chemicals, actual-chain frozen search",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 1, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": {name: sha(PILOT / name) for name in PINNED},
        "review_notes": {"limits": LIMITS, "deduplication": row["deduplication"],
                         "global_admission": "Root performs global duplicate/family-cap review and formal admission."},
        "predictions_permitted": False,
    }
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()

