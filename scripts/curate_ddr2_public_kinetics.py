"""Bind one apparent DDR2-Y740C ATP-varied fit to the complete source chain."""

import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from Bio.Seq import Seq
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from public_kinetics_source_guard import guard_source_destination

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
PMC = "PMC12629418"
DOI = "10.1371/journal.pone.0336895"
KEY = "DDR2-Y740C-source-GP-full340"
CANDIDATE = "DDR2-Y740C-Table1-ATP-varied"
PRIMARY = "batch32-meta-PMC12629418-primary.xml"
S1 = "batch50-DDR2-s001.docx"
S2 = "batch50-DDR2-s002.docx"
REFERENCE = "batch50-DDR2-UniProt-Q16832.json"
REFERENCE_FASTA = "batch50-DDR2-UniProt-Q16832.fasta"
QUERY = "batch50-DDR2-Y740C-complete-assayed-chain.fasta"
QUERY_ID = "DDR2-Y740C-Table1-ATP-varied|Homo_sapiens|Q16832|native518-855|GP_scar"
HITS = "batch50-DDR2-development-hits.tsv"
LOG = "batch50-DDR2-development.log"
SEARCH = "batch50-DDR2-development-search-receipt.json"
ATP = "batch50-DDR2-ATP-PubChem.json"
INDEPENDENT = "batch50-DDR2-independent-sequence-check.json"
CORRECTION = "batch50-DDR2-assayed-chain-correction-card.json"
STAGING = "batch50-DDR2-ATP-single-source-staging.json"
TARGET = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
ATP_KEY = "ZKHQWZAMYRWXGA-KQYNXXCUSA-N"
KCAT_S = 39.5 / 60
PINNED = {
    "batch32-meta-PMC12629418-primary.xml": "da472b27bcb66a95040c2e81924de046bdf6d35c3f36d7328c73ca8b34127def",
    "batch32-meta-PMC12629418-primary.xml.receipt.json": "264a1b97acce1ff4d937620aa1734b5adcc4fd383a8dea85b1408be094871dc7",
    "batch50-DDR2-s001.docx": "3f8d5f7b16ff2bc7565559e5543a292a8ec9302df2a09ca75927637192736a6d",
    "batch50-DDR2-s001.docx.receipt.json": "e6f01801dd2b15429d607117cad54cc01e400a17bd6e04f0ae550de63781f578",
    "batch50-DDR2-s002.docx": "009308e2e4ed244c4fe3b44444147c599394206a6a8e05fbef7da8cf9bdd1bb3",
    "batch50-DDR2-s002.docx.receipt.json": "8e3df4570d6658504733b271565def95b9279b117c9f10e67d9de5dd3f3d602b",
    "batch50-DDR2-pOPIN-author-protocol.pdf": "a717fe98e1b151afa3909a72f7159bffc5ea5e73a4b0658bc01759c91b480bd4",
    "batch50-DDR2-pOPIN-author-protocol.pdf.receipt.json": "12ce15b048c791e3570a723bd0cfc3eab05e343656c6acea293733a11772626e",
    "batch50-DDR2-UniProt-Q16832.json": "ad824e43966d3038c1d8272856eb1bc4eb3ae87fc33c8014a60e7b81f293c13b",
    "batch50-DDR2-UniProt-Q16832.json.receipt.json": "f95f9f476f036bb71932e6fbbfcdac3cdcedc2a4f11c00d58044fe00e622ba0c",
    "batch50-DDR2-UniProt-Q16832.fasta": "bd64e8a7786790b4376f30b00476962977237b7a280a240d4d100ed72c380726",
    "batch50-DDR2-UniProt-Q16832.fasta.receipt.json": "1f110719b38834617653c9727885548391168e077f4378b0e4a96642fcd0d104",
    "batch50-DDR2-reference-and-chain-check.json": "a3a16606dde2008e92b7fc144bceb14c47b9b599a79af7a29eda450afc780e82",
    "batch50-DDR2-Y740C-complete-assayed-chain.fasta": "ae3ac1f3deb8f7f38f142d0f8f9d356eeb3e2e2d6338d92520390c5107ea7060",
    "batch50-DDR2-development-hits.tsv": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "batch50-DDR2-development.log": "ea583f50ac1d53b67c44ea11a30e5aedbc9e361ecc0cbee688b076dba970439b",
    "batch50-DDR2-development-search-receipt.json": "7ae26dd4dc06785020320da887866cc15b6711d982045d19650f0fb6fedfd83e",
    "batch50-DDR2-assayed-chain-correction-card.json": "4a6c63676f53659b7a5b5989bf29531c3b0a81821d85d96d42b865916c45cdcb",
    "batch50-DDR2-ATP-single-source-staging.json": "f9dd2d717fd1da8c89ccd1d4533a031f02409f2df46358c9b539457ce053b10f",
    "batch50-batch12-evidence-review.json": "f4cc5f8538b84a630587da067fac26c0d392087fe1925f717898cd1e6ad6cd8a",
    "batch50-batch12-evidence-review-v2.json": "c315fb34f5104680368b7ebea06c96b1e242ed3863868081c3ece1daed235df8",
    "batch50-DDR2-ATP-PubChem.json": "5fd6ab3e666a39bbb9cd7d6f73eb2be60ded2002d9d5ab4ee225156002f7ba0e",
    "batch50-DDR2-ATP-PubChem.json.receipt.json": "b2259aa3c2b1fc4e80a2e439fd162c80bf48e6ff55b042f104b7218fd421f015",
    "batch50-DDR2-independent-sequence-check.json": "c39922de9e9e48a9b1767affa30b1091fb9c06e033c764923dafa51871a1b6bf",
    "batch50-DDR2-root-independent-source-check.json": "25820b962b66c78e8d8c7778cf1d5cc7ec07b91768a075fc84d21c77621d1c02"
}
LIMITS = (
    "Authors report apparent Michaelis-Menten parameters, means and 95% confidence "
    "intervals from three independent experiments. Preserve39.5min^-1/CI31.6-51.3; "
    "divide by60 only, never replace by rounded vmax3.9uM/min divided by0.1uM. "
    "The reciprocal peptide-varied38.0min^-1 fit fails fixedATP1000/299.3<5 and is "
    "not averaged or counted again. Its own-reaction apparent peptideKm71.6uM "
    "provides the numeric partner check for fixedAxltide520uM. Other DDR2 axes "
    "retain their original5meanKm failures. Source calls Y740C input unphosphorylated; "
    "preserve activation history and do not relabel it WT-FP. Figure6BSEM is not the "
    "uncertainty of Table1kcat. Sec012 specifies22C but no explicit kinetic pH/buffer; "
    "do not transfer lysis/SEC/autophosphorylation buffers. Axltide is the source "
    "defined13aa sequenceKKSRGDYMTMQIG fromGenScript; no unreported terminal "
    "modifications or partnerSMILES are invented. Complete340aa assayed chain "
    "retainsGP scar plus nativeV518-E855/Y740C. Missing reverse primer is not an "
    "extra hard gate given source explicit actual untagged518-855 boundaries."
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text(node):
    return " ".join("".join(node.itertext()).split()).replace("µ", "μ")


def compact(value):
    return re.sub(r"\s+", "", value)


def json_file(name):
    return json.loads((PILOT / name).read_text(encoding="utf-8"))


def read_fasta(name):
    lines = (PILOT / name).read_text(encoding="ascii").splitlines()
    if not lines or not lines[0].startswith(">") or any(line.startswith(">") for line in lines[1:]):
        raise ValueError("Expected one pinned complete-chain FASTA: " + name)
    return lines[0][1:], "".join(lines[1:])


def docx_rows(name):
    with zipfile.ZipFile(PILOT / name) as package:
        doc = ET.fromstring(package.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    return [
        ["".join(n.text or "" for n in cell.findall(".//w:t", ns))
         for cell in row.findall("w:tc", ns)]
        for row in doc.findall(".//w:tr", ns)
    ]


def primary_article():
    envelope = ET.parse(PILOT / PRIMARY).getroot()
    for node in envelope.iter():
        node.tag = node.tag.rsplit("}", 1)[-1]
    articles = [
        article for article in envelope.iter("article")
        if article.find("front/article-meta/article-id[@pub-id-type='doi']") is not None
        and article.findtext("front/article-meta/article-id[@pub-id-type='doi']") == DOI
    ]
    if len(articles) != 1 or len(articles[0].findall("body")) != 1:
        raise ValueError("Expected one main primary article body, not front metadata or peer review")
    article = articles[0]
    if article.findtext("front/article-meta/article-id[@pub-id-type='pmcid']") != PMC:
        raise ValueError("Original primary identity changed")
    return article


def validated_source():
    """Read-only original fit, actual chain, chemistry and frozen-search checks."""
    for name, digest in PINNED.items():
        if Path(name).name != name or sha(PILOT / name) != digest:
            raise ValueError("Pinned original evidence changed: " + name)
    article = primary_article()
    meta = article.find("front/article-meta")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(
        meta.find("permissions"), encoding="unicode"
    ):
        raise ValueError("Original measurement license changed")
    epub = meta.find("pub-date[@pub-type='epub']")
    if [epub.findtext(k) for k in ("year", "month", "day")] != ["2025", "11", "19"]:
        raise ValueError("Original electronic publication changed")
    table = article.find(".//table-wrap[@id='pone.0336895.t001']")
    rows = [[compact(text(cell)) for cell in row if cell.tag in {"td", "th"}]
            for row in table.findall(".//tr")]
    expected = {
        (1, -2): "43.4(21.2to79.4)", (1, -1): "71.6(40.3to122.6",
        (3, -2): "33.4(28.4to39.5)", (3, -1): "38.0(32.2to45.4)",
        (4, -2): "351.5(146.6to892.7)", (4, -1): "299.3(142.0to636.0)",
        (6, -2): "30.3(23.0to43.1)", (6, -1): "39.5(31.6to51.3)",
    }
    if any(rows[i][j] != value for (i, j), value in expected.items()):
        raise ValueError("Original apparent kcat/meanKm/95%CI values changed")
    if ("Apparent" not in text(table) or "95% confidence intervals" not in text(table)
            or "3 independent experiments" not in text(table)):
        raise ValueError("Keep apparent parameters and their original statistical layer")
    rate = text(article.find(".//sec[@id='sec012']"))
    for phrase in ("0.1 μM", "22°C", "0–1667 μM", "520 μM", "10, 20, and 40 minutes",
                   "ADP production was linear with respect to time and enzyme concentrations",
                   "initial rates", "linear regression"):
        if phrase not in rate:
            raise ValueError("Original kinetic conditions changed: " + phrase)
    materials = text(article.find(".//sec[@id='sec003']"))
    if "KKSRGDYMTMQIG" not in materials or "GenScript Biotech" not in materials:
        raise ValueError("Actual fixed peptide identity changed")
    # Selection uses saturation gates, not kcat magnitude; reciprocal fits are one reaction.
    blocks = [
        ("DDR2-K-WT-FP", "peptide", 520, 43.4, 1000, 351.5),
        ("DDR2-K-Y740C", "peptide", 520, 71.6, 1000, 299.3),
        ("DDR2-K-WT-FP", "ATP", 1667, 351.5, 520, 43.4),
        ("DDR2-K-Y740C", "ATP", 1667, 299.3, 520, 71.6),
    ]
    eligible = [(enzyme, varied) for enzyme, varied, maximum, km, fixed, partner_km in blocks
                if maximum / km >= 5 and fixed / partner_km >= 5]
    if eligible != [("DDR2-K-Y740C", "ATP")]:
        raise ValueError("Only the prespecified ATP-varied block may proceed")
    constructs = text(article.find(".//sec[@id='sec004']"))
    removal = text(article.find(".//sec[@id='sec008']"))
    discussion = text(article.find(".//sec[@id='sec019']"))
    if ("residues Val518-Glu855" not in constructs or "N-terminal His6-tag" not in constructs
            or "To remove the His6-tag" not in removal
            or "protein lacking the His6-tag collected in the flow-through" not in removal
            or "untagged construct with amino acid boundaries residues 518–855" not in discussion):
        raise ValueError("Actual measured construct boundaries/removal changed")
    forward = "AAGTTCTGTTTCAGGGCCCGGTGCCCCACTATGCAGAG"
    if ["pOPIN-DDR2", forward, "In-Fusion cloning"] not in docx_rows(S1):
        raise ValueError("Actual N-junction forward primer changed")
    if str(Seq(forward[2:]).translate()) != "VLFQGPVPHYAE":
        raise ValueError("Source N-junction no longer supports the retained GP scar")
    if ["pOPINF-DDR2-Y740C", "His6-tag", "DDR2-K-Y740C"] not in docx_rows(S2):
        raise ValueError("Selected kinase confused with another fusion construct")
    reference = json_file(REFERENCE)
    header, native = read_fasta(REFERENCE_FASTA)
    if (reference["primaryAccession"] != "Q16832"
            or reference["organism"]["taxonId"] != 9606
            or reference["organism"]["scientificName"] != "Homo sapiens"
            or not any(g.get("geneName", {}).get("value") == "DDR2" for g in reference["genes"])
            or reference["entryAudit"]["sequenceVersion"] != 2 or "SV=2" not in header
            or native != reference["sequence"]["value"] or len(native) != 855
            or native[517:523] != "VPHYAE" or native[739] != "Y" or native[854] != "E"):
        raise ValueError("Official reference identity/version or source coordinates changed")
    sequence = "GP" + native[517:739] + "C" + native[740:855]
    if len(sequence) != 340 or read_fasta(QUERY) != (QUERY_ID, sequence):
        raise ValueError("Pinned full assayed chain differs from reference/scar/variant")
    correction = json_file(CORRECTION)
    if (not correction["hypothetical_readthrough_not_used_as_hold"]
            or correction["precise_assayed_chain_architecture"]["complete_length"] != 340
            or correction["newly_admitted_records"] != 0):
        raise ValueError("Original overstrict reverse-primer hold must remain corrected")
    atp = json_file(ATP)["PropertyTable"]["Properties"][0]
    molecule = Chem.MolFromSmiles(atp["SMILES"])
    if (atp["CID"] != 5957 or atp["InChIKey"] != ATP_KEY or molecule is None
            or Chem.MolToInchiKey(molecule) != ATP_KEY
            or Chem.MolToInchi(molecule) != atp["InChI"]
            or rdMolDescriptors.CalcMolFormula(molecule) != "C10H16N5O13P3"
            or atp["MolecularFormula"] != "C10H16N5O13P3"):
        raise ValueError("Official ATP structure/stereochemistry changed")
    search = json_file(SEARCH)
    log = (PILOT / LOG).read_bytes()
    version = re.search(rb"MMseqs Version:\s+(\S+)", log)
    required = ["--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "0",
                "-s", "7.5", "--threads", "2"]
    command = search["command"]
    start = command.index("--min-seq-id")
    if (sha(TARGET) != TARGET_SHA or search["target_sha256"] != TARGET_SHA
            or search["query_sha256"] != sha(PILOT / QUERY)
            or search["hits_sha256"] != sha(PILOT / HITS)
            or search["log_sha256"] != sha(PILOT / LOG)
            or search["returncode"] != 0 or search["development_hit_rows"] != 0
            or search["mmseqs_version"] != VERSION or search["version_returncode"] != 0
            or version is None or version[1].decode("ascii") != VERSION
            or command[start:start + len(required)] != required
            or QUERY.encode("ascii") not in log or (PILOT / HITS).read_bytes()):
        raise ValueError("Actual full-chain frozen search failed")
    independent = json_file(INDEPENDENT)
    chain_check = independent["chain_recalculation"]
    query_check = independent["frozen_query_receipt_check"]
    if (not independent["pass"] or not chain_check["exact_equal_to_existing_assayed_query"]
            or chain_check["length"] != len(sequence)
            or query_check["query_sha256"] != sha(PILOT / QUERY)
            or query_check["target_sha256"] != TARGET_SHA
            or query_check["receipt_sha256"] != sha(PILOT / SEARCH)
            or query_check["version"] != VERSION or query_check["returncode"] != 0
            or query_check["development_hit_rows"] != 0):
        raise ValueError("Independent complete-chain/frozen-query check changed")
    for item in independent["evidence"]:
        path = ROOT / item["path"].replace("\\", "/")
        if sha(path) != item["sha256"]:
            raise ValueError("Independent check evidence changed: " + item["path"])
    return sequence, atp


def main():
    sequence, atp = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {CANDIDATE})
    row = {
        "candidate_id": CANDIDATE, "sequence_id": KEY, "article_doi": DOI,
        "publication_date": "2025-11-19",
        "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/" + PRIMARY, "source_table": "Table1;sec012;Figure6B",
        "source_row": "ATP-varied apparent kcat, DDR2-K-Y740C; fixed Axltide520uM",
        "organism": "Homo sapiens",
        "enzyme_identity": "DDR2-Y740C soluble JM4-kinase; source GP+V518-E855,340aa",
        "substrate_name": "adenosine 5'-triphosphate (ATP)",
        "substrate_pubchem_cid": atp["CID"], "substrate_isomeric_smiles": atp["SMILES"],
        "substrate_inchikey": atp["InChIKey"], "endpoint": "kcat_s-1",
        "kcat_s-1": str(KCAT_S), "kcat_unit": "s^-1",
        "original_kcat_and_uncertainty": "apparent39.5min^-1;95%CI31.6-51.3min^-1",
        "original_kcat_min-1": "39.5", "original_kcat_CI95_min-1": "31.6,51.3",
        "kcat_CI95_s-1": f"{31.6 / 60},{51.3 / 60}",
        "error_type_as_reported": "mean and95%CI;3 independent experiments;not SD/SEM",
        "endpoint_conversion": "Unit conversion only:kcat_s^-1=source39.5min^-1/60",
        "km_mean_uM": 299.3, "km_CI95_uM": "142.0,636.0",
        "maximum_substrate_uM": 1667, "maximum_substrate_multiple_of_km": 1667 / 299.3,
        "fixed_substrate": "Axltide", "fixed_substrate_sequence": "KKSRGDYMTMQIG",
        "fixed_substrate_supplier": "GenScript Biotech",
        "fixed_substrate_concentration_uM": 520, "fixed_partner_meanKm_uM": 71.6,
        "fixed_partner_Km_CI95_uM": "40.3,122.6", "fixed_partner_multiple_of_km": 520 / 71.6,
        "assay_enzyme_concentration_uM": 0.1, "assay_temperature_C": 22,
        "assay_buffer_as_reported": "No explicit MM buffer/pH insec012;other buffers not transferred",
        "source_rate_method": "ADP-Glo/Max initial slopes at10,20,40min;author explicit time/enzyme linearity",
        "source_activation_state": "Input unphosphorylatedY740C,not WT-FP;source activation history retained",
        "construct_evidence": "Source actual untagged518-855 boundaries,His6/3C removal,actual forward+GP scar;officialQ16832SV2 coordinate/variant check",
        "substrate_evidence": "Official stereochemical ATP CID5957 roundtrip;source Axltide13aa fixed-partner identity only,without invented terminal modifications",
        "source_limitations": LIMITS,
        "deduplication": "Oneenzyme/oneATP-dependent Axltide reaction;only hard-gate-eligible ATP axis;reciprocal peptide38.0min^-1 retained solely for partnerKm",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool",
    }
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in PINNED:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    (source / "construct_sequences.fasta").write_text(
        ">" + KEY + "\n" + sequence + "\n", encoding="ascii"
    )
    record = {
        "schema_version": 1, "candidate_id": CANDIDATE, "sequence": sequence,
        "substrate_smiles": atp["SMILES"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": source.name,
        "labels": {"log10_kcat": {"value": KCAT_S, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"],
                "source_row": row["source_row"], "dataset_url": row["stable_record_url"],
                "license": row["license"]}}},
    }
    normalized = source / "normalized-kinetics.jsonl"
    normalized.write_text(json.dumps(record) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(normalized).records) != 1:
        raise ValueError("Normalized direct unit-converted endpoint rejected")
    audit = {
        "source_id": source.name, "audited_on": "2026-11-21", "accepted_records": 1,
        "method": "OriginalCCBY4 apparent39.5min^-1/60;sourceGP-full340;both5meanKm;fixedcoldquery",
        "mmseqs_version": VERSION, "min_identity": 0.3, "coverage": 0.8,
        "coverage_mode": 0, "sensitivity": 7.5, "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": PINNED, "review_notes": {"limits": LIMITS,
            "deduplication": row["deduplication"],
            "correction": "Withdrawreverse-only hypotheticalC-tailhold;actualsourceuntaggedboundaries retained",
            "global_admission": "Root runs global duplicate/family-cap and formal admission."},
        "predictions_permitted": False,
    }
    (source / "homology-audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()

