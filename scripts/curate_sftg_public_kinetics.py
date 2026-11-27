"""Curate the original 2025 SftG/PNPSQ fit; root alone runs main/admission."""
import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import fitz
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from public_kinetics_source_guard import guard_source_destination

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
PMC = "PMC11968277"
DOI = "10.1016/j.jbc.2025.108320"
KEY = "SftG_Erec_PNPSQ_2025"
CANDIDATE = "SftG-Table1-PNPSQ-2025"
STAGING = "batch39-SftG-staging.json"
STAGING_SHA = "5f14bc3e25434c584d867abde02fd675bd7cfc4d5a8e39949e1b01ffa65b17db"
ROOT_CHECK = "batch43-SftG-root-independent-check.json"
ROOT_CHECK_SHA = "fa09967109b15cf0d6d7818642c714e6421267288c78e14021521401fb323ac0"
PRIMARY = "batch42-oai-full-PMC11968277.xml"
SI = "batch39-SftG-SI.docx"
QUERY = "batch39-SftG-assayed-chain.fasta"
HITS = "batch39-SftG-development-hits.tsv"
LOG = "batch39-SftG-development.log"
SEARCH = "batch39-SftG-homology-readonly-audit.json"
CHEMICAL = "batch39-PNPSQ-PubChem-CID112499962.json"
CHECK = "batch39-PNPSQ-source-structure-check.json"
SYNTHESIS = "batch39-PNPSQ-original-synthesis-reference.pdf"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
INCHIKEY = "JRVQBBIDMNDOQV-ZIQFBCGOSA-N"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def local(node):
    return node.tag.rsplit("}", 1)[-1]


def text(node):
    return " ".join(" ".join(node.itertext()).split())


def compact(value):
    return re.sub(r"\s+", "", value)


def validated_source():
    """Read-only source, exact-chain, structure, range and pinned-search checks."""
    if sha(PILOT / STAGING) != STAGING_SHA:
        raise ValueError("Immutable reviewed staging changed")
    if sha(PILOT / ROOT_CHECK) != ROOT_CHECK_SHA:
        raise ValueError("Root independent scientific/structure/chain check changed")
    stage = json.loads((PILOT / STAGING).read_text(encoding="utf-8"))
    for name, digest in stage["evidence_sha256"].items():
        if Path(name).name != name or sha(PILOT / name) != digest:
            raise ValueError("Original evidence changed: " + name)
    article = ET.parse(PILOT / PRIMARY).getroot()
    meta = next(node for node in article.iter() if local(node) == "article-meta")
    ids = {node.get("pub-id-type"): text(node) for node in meta
           if local(node) == "article-id"}
    if ids.get("doi") != DOI or ids.get("pmcid") != PMC:
        raise ValueError("OAI original article identity changed")
    if not any(local(node) == "body" for node in article.iter()):
        raise ValueError("Front metadata is not a full primary")
    permissions = next(node for node in meta if local(node) == "permissions")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(permissions, encoding="unicode"):
        raise ValueError("Original CC-BY4 measurement license changed")
    dates = [{local(child): text(child) for child in node}
             for node in meta if local(node) == "pub-date" and node.get("pub-type") == "epub"]
    if {"day": "14", "month": "2", "year": "2025"} not in dates:
        raise ValueError("Original electronic publication date changed")
    table = next(node for node in article.iter() if node.get("id") == "tbl1")
    table_rows = [node for node in table.iter() if local(node) == "tr"]
    selected = next(node for node in table_rows if "E.rectaleSftG" in compact(text(node)))
    cells = [compact(text(node)) for node in selected if local(node) == "td"]
    if cells[:4] != ["E.rectaleSftG", "6.5", "78.8±3.9", "0.478±0.03"]:
        raise ValueError("Original direct kcat/meanKm row changed")
    if any(node.get("ref-type") == "bibr" for node in selected.iter()):
        raise ValueError("Selected row now refers to historical measurements")
    if "Errorsarestandarderrormean." not in compact(text(table)):
        raise ValueError("Keep original reported uncertainty definition")
    methods = compact(text(next(node for node in article.iter() if node.get("id") == "sec4.7.1")))
    for phrase in ("0.1,0.2,0.5,0.8,1.0,1.5,2.0,3.0,4.0,and5.0mM",
                   "Initialrateswereextracted", "30°C", "pH6.5", "7.14×10-6mM"):
        if phrase not in methods:
            raise ValueError("Original actual-range/initial-rate conditions changed: " + phrase)
    if 5 / .478 < 5:
        raise ValueError("Actual varied concentration fails five meanKm")
    with zipfile.ZipFile(PILOT / SI) as archive:
        document = ET.fromstring(archive.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    paragraphs = ["".join(node.itertext()).strip() for node in document.findall(".//w:p", ns)]
    index = paragraphs.index("E. rectale SftG")
    if "Amino acid sequence of recombinant" not in paragraphs[index - 1]:
        raise ValueError("SI sequence no longer identifies recombinant measured protein")
    sequence = "".join(paragraphs[index + 1].split())
    if (len(sequence) != 676 or not sequence.startswith("MQIKVNDNEFQLFVG")
            or not sequence.endswith("IFEEIREKYGVKLEHHHHHH")
            or hashlib.sha256(sequence.encode()).hexdigest() != stage["assayed_chain"]["sequence_sha256"]):
        raise ValueError("Source-literal full 676aa retained LE-His6 chain changed")
    query = (PILOT / QUERY).read_text(encoding="ascii").splitlines()
    if query[0] != ">" + KEY or "".join(query[1:]) != sequence:
        raise ValueError("Pinned search did not use the original measured whole chain")
    prop = json.loads((PILOT / CHEMICAL).read_text(encoding="utf-8"))["PropertyTable"]["Properties"][0]
    check = json.loads((PILOT / CHECK).read_text(encoding="utf-8"))
    salt = Chem.MolFromSmiles(check["source_as_drawn_Ksalt_SMILES"])
    parent = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.LargestFragmentChooser().choose(salt))
    if (prop["CID"] != 112499962 or prop["InChIKey"] != INCHIKEY
            or Chem.MolToInchi(parent) != prop["InChI"]
            or Chem.MolToInchiKey(parent) != INCHIKEY
            or rdMolDescriptors.CalcMolFormula(parent) != "C12H15NO10S"):
        raise ValueError("Original PNPSQ source graph/official parent structure mismatch")
    sulfur = [atom for atom in parent.GetAtoms() if atom.GetSymbol() == "S"]
    centers = Chem.FindMolChiralCenters(parent, includeUnassigned=True)
    if (len(sulfur) != 1 or sorted(atom.GetSymbol() for atom in sulfur[0].GetNeighbors()) != ["C", "O", "O", "O"]
            or len(centers) != 5 or any(value == "?" for _, value in centers)):
        raise ValueError("PNPSQ must retain C6-C-S sulfonate and five defined stereocenters")
    with fitz.open(PILOT / SYNTHESIS) as document:
        product = compact(document[27].get_text())
    if "Potassium4-nitrophenyl6-deoxy-6-sulfonato-α-D-glucopyranoside(PNPSQ)" not in product:
        raise ValueError("Original chemical identity/anomer/salt evidence changed")
    audit = json.loads((PILOT / SEARCH).read_text(encoding="utf-8"))
    required = ["--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "0", "-s", "7.5", "--threads", "2"]
    log = (PILOT / LOG).read_bytes().decode("utf-8", errors="replace")
    if (sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA
            or audit["mmseqs_version"] != VERSION or audit["qualifying_hit_count"] != 0
            or not all(value in audit["command"] for value in required)
            or QUERY not in log or VERSION not in log or (PILOT / HITS).read_text().strip()):
        raise ValueError("Fixed actual-whole-chain cold gate changed")
    return sequence, prop, stage


def main():
    sequence, prop, stage = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {CANDIDATE})
    row = {"candidate_id": CANDIDATE, "sequence_id": KEY, "article_doi": DOI,
        "publication_date": "2025-02-14", "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/" + PRIMARY, "source_table": "Table1 E.rectale SftG;Figure3A;sec4.7.1",
        "source_row": "Current SftG row; historical E.coli and A.tumefaciens rows excluded",
        "organism": "Eubacterium rectale", "enzyme_identity": "SftG; complete source recombinant676aa includingLEHHHHHH",
        "substrate_name": "4-nitrophenyl alpha-D-sulfoquinovoside (PNPSQ)",
        "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"],
        "substrate_inchikey": prop["InChIKey"], "endpoint": "kcat_s-1", "kcat_s-1": "78.8",
        "kcat_unit": "s^-1", "original_kcat_and_uncertainty": "78.8 ± 3.9 s^-1",
        "kcat_uncertainty_s-1": "3.9", "error_type_as_reported": "standard error mean (Table1footnote)",
        "km_mean_mM": .478, "maximum_substrate_mM": 5, "maximum_substrate_multiple_of_km": 5 / .478,
        "assay_temperature_C": 30, "assay_pH": 6.5,
        "assay_buffer": "50mM sodiumphosphate,150mMNaCl;800uL;7.14nMSftG",
        "source_kinetic_method": "Authors explicitly extract initial399nm progress rates over ten stated PNPSQ concentrations and fitMM/Lineweaver-Burk; no curator refit.",
        "construct_evidence": "Original SI TableS1 explicitly prints full676aa recombinantSftG includingLEHHHHHH;bodyC-His6/pET29a/IMAC+SEC;no guessed junction or processing.",
        "substrate_evidence": "Current sec4.1 cites ref23 synthesis;original2016authorSI scheme/p28 names potassiumalpha-D6-deoxy6-sulfonato glycoside. Source salt organic parent equals CID112499962 byInChI;C6-C-S,notO-sulfate;five definedstereocenters.",
        "source_limitations": "PNPSQ was synthesized as potassiumsalt;PubChem neutral organicparent is stored, retaining the salt provenance. Raw-time-series refitting not claimed. Early PDBdeposition is not treated as oldkineticmeasurement. Root performsglobaldedup/familycap andformaladmission.",
        "deduplication": "Onecurrentenzyme/onePNPSQreaction;oldcomparisonrows,pHprofileefficiencies,andreplicates are not extra labels.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
    evidence = dict(stage["evidence_sha256"], **{STAGING: STAGING_SHA, ROOT_CHECK: ROOT_CHECK_SHA})
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    record = {"schema_version": 1, "candidate_id": CANDIDATE, "sequence": sequence,
        "substrate_smiles": prop["SMILES"], "organism": row["organism"], "substrate_name": row["substrate_name"],
        "source_dataset": source.name, "labels": {"log10_kcat": {"value": 78.8, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                           "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
    normalized = source / "normalized-kinetics.jsonl"
    normalized.write_text(json.dumps(record) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(normalized).records) != 1:
        raise ValueError("Normalized direct experimental endpoint rejected")
    audit = {"source_id": source.name, "audited_on": "2026-11-21", "accepted_records": 1,
        "method": "OriginalCCBY4 directinitialrate;sourcecomplete676aaC-His6;definedalphaDPNPSQ;actual10.46meanKm;fixedcoldquery",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0, "sensitivity": 7.5,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": evidence, "review_notes": {"limits": row["source_limitations"],
            "structure": row["substrate_evidence"], "deduplication": row["deduplication"]}, "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()
