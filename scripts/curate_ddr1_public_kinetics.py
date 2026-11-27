"""Curate one new2025 DDR1 FP-mixture ATP-varied measurement without rewriting DDR2."""

import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from public_kinetics_source_guard import guard_source_destination

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
REGISTRY = ROOT / "artifacts/external/temporal-absolute-kinetics"
SOURCE_ID = "europepmc-PMC12629418-DDR1-remeasurement-20261123"
OLD_SOURCE_ID = "europepmc-PMC12629418"
DOI = "10.1371/journal.pone.0336895"
PMC = "PMC12629418"
CANDIDATE = "DDR1-WT-FP-Table1-ATP-varied"
KEY = "DDR1-WT-FP-source-GP-full350"
PRIMARY = "batch32-meta-PMC12629418-primary.xml"
REFERENCE = "batch56-DDR1-UniProt-Q08345.json"
CIF = "batch56-DDR1-RCSB-6Y23.cif"
QUERY = "batch56-DDR1-complete-assayed-chain.fasta"
CHECK = "batch56-DDR1-independent-chain-source-check.json"
WEB = "batch56-DDR1-method-reference-web-reader.json"
SEARCH = "batch56-DDR1-development-search-receipt.json"
HITS = "batch56-DDR1-development-hits.tsv"
LOG = "batch56-DDR1-development.log"
ATP = "batch50-DDR2-ATP-PubChem.json"
PRIOR_JOURNAL = "batch56-DDR1-prior-admission-journal.json"
PRIOR_CSV = "batch56-DDR1-prior-DDR2-candidate_records.csv"
PRIOR_AUDIT = "batch56-DDR1-prior-DDR2-homology-audit.json"
TARGET = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
TARGET_SHA = "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
ATP_KEY = "ZKHQWZAMYRWXGA-KQYNXXCUSA-N"
KCAT_S = 21.3 / 60
PINNED = {
    "batch32-meta-PMC12629418-primary.xml": "da472b27bcb66a95040c2e81924de046bdf6d35c3f36d7328c73ca8b34127def",
    "batch32-meta-PMC12629418-primary.xml.receipt.json": "264a1b97acce1ff4d937620aa1734b5adcc4fd383a8dea85b1408be094871dc7",
    "batch56-DDR1-UniProt-Q08345.json": "51f15a0c11e4d350697f2478dd7cc8d687b133c671f06da276c9fcb75bbb9330",
    "batch56-DDR1-UniProt-Q08345.json.receipt.json": "5dd71ccdcb2a124fff8f151629c4f0789e86d4fb2de686cb666d7c09ac365d23",
    "batch56-DDR1-RCSB-6Y23.cif": "48b873ab0c0a6c375c36da932684713bfeeaf99ca4654db43f074d6023d0f4d2",
    "batch56-DDR1-RCSB-6Y23.cif.receipt.json": "db9d8e3505747a04d18e2be0b23d2338165df265ec7a339a5f27425506f889a8",
    "batch56-DDR1-complete-assayed-chain.fasta": "5a11c6d448d4af739e568911f6f8b4429848e1e1ca7d2a0290a1bd7e62708b55",
    "batch56-DDR1-independent-chain-source-check.json": "c09debcb676195b560ff1b005bc5af9a0aec50dcb84f66d40c640265dfb7b9d4",
    "batch56-DDR1-method-reference-web-reader.json": "15aa35087c79d15bdefcfb03201ba59debbb1f2a15170cae8d449b73589a2ff7",
    "batch56-DDR1-development-search-receipt.json": "95cb1f7937cf7ecc8f8180610cb0be3af08af64b7146403571c73a735982c7db",
    "batch56-DDR1-development-hits.tsv": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "batch56-DDR1-development.log": "ae158d2a6246bd2b395cd2c6af75b109774fd8ec77e6bf59ad04e76aa0fbf724",
    "batch50-DDR2-ATP-PubChem.json": "5fd6ab3e666a39bbb9cd7d6f73eb2be60ded2002d9d5ab4ee225156002f7ba0e",
    "batch50-DDR2-ATP-PubChem.json.receipt.json": "b2259aa3c2b1fc4e80a2e439fd162c80bf48e6ff55b042f104b7218fd421f015",
    "batch50-batch12-evidence-review-v2.json": "c315fb34f5104680368b7ebea06c96b1e242ed3863868081c3ece1daed235df8",
    "batch56-DDR1-prior-admission-journal.json": "81b7e04b938f1997b319ffbf88997e843c0449b89f2459dd4e4d566a4f7397e6",
    "batch56-DDR1-prior-DDR2-candidate_records.csv": "0bd81dc3b918d016b84b79236c2a2c87a0471055dca74eb064df019544331ecc",
    "batch56-DDR1-prior-DDR2-homology-audit.json": "c3ff53e01774cc1e75aeb45d3a088f1cedcea67bd582a1629df6c31b41650018"
}
LIMITS = (
    "New2025 apparent DDR1-K-WT-FP ATP-varied measurement; source21.3min^-1 "
    "and95%CI18.4-24.6 are preserved, with division by60 only. Roundedvmax2.1 "
    "is not used to recompute kcat. Both kinetic axes pass numerical gates; "
    "ATP is selected in advance for consistency with this study's existing "
    "ATP-varied record, not because of the magnitude of kcat. Reciprocal "
    "peptide14.4min^-1 is not a second reaction label or averaged with21.3. "
    "Its same-condition meanKm39.3uM is used to check fixedAxltide520uM. "
    "FP is the author's label for a mixture with different phosphorylation "
    "levels; the2025 preparation omitted further IEX separation, unlike the "
    "previous purifiedFP preparation. Preserve this heterogeneity and author "
    "apparent qualification. Do not import2020 kinetic values, buffers or "
    "uncertainty definitions. Table1 reports mean/95%CI of3 independent "
    "experiments; Figure6B SEM is a different statistical layer. Sec012 "
    "provides22C/0.1uM enzyme/10,20,40min initial slopes but no separate MM "
    "buffer or pH assignment. The full350aa chain isGP plus Q08345-1-SV1 "
    "native566-913; deposited6Y23 is a differentY569F/Y586F variant used only "
    "to verify the explicitly shared construction/processing lineage and GP "
    "scar, never copied as the WT chain. Axltide is the reported13aa peptide "
    "KKSRGDYMTMQIG; no unreported terminal chemistry is invented. The2021 "
    "SI-correction contents were inaccessible and are not used as evidence."
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text(node):
    return " ".join("".join(node.itertext()).split()).replace("µ", "μ")


def compact(value):
    return re.sub(r"\s+", "", value)


def json_file(name):
    return json.loads((PILOT / name).read_text(encoding="utf-8"))


def read_query():
    lines = (PILOT / QUERY).read_text(encoding="ascii").splitlines()
    if not lines or not lines[0].startswith(">") or any(x.startswith(">") for x in lines[1:]):
        raise ValueError("Expected one complete assayed-chain query")
    return "".join(lines[1:])


def primary_article():
    envelope = ET.parse(PILOT / PRIMARY).getroot()
    for node in envelope.iter():
        node.tag = node.tag.rsplit("}", 1)[-1]
    found = [a for a in envelope.iter("article")
             if a.findtext("front/article-meta/article-id[@pub-id-type='doi']") == DOI]
    if len(found) != 1 or len(found[0].findall("body")) != 1:
        raise ValueError("Expected the original main article, not peer review or metadata")
    article = found[0]
    if article.findtext("front/article-meta/article-id[@pub-id-type='pmcid']") != PMC:
        raise ValueError("Primary identity changed")
    return article


def validate_doi_lineage():
    """Allow a different new measurement from an already used DOI, with explicit lineage."""
    prior = json_file(PRIOR_JOURNAL)
    same_doi = [r for r in prior["records"] if r["article_doi"] == DOI]
    if [(r["source_id"], r["candidate_id"]) for r in same_doi] != [
        (OLD_SOURCE_ID, "DDR2-Y740C-Table1-ATP-varied")
    ]:
        raise ValueError("Prior same-DOI dispositions need reconciliation")
    old = REGISTRY / OLD_SOURCE_ID
    if (sha(old / "candidate_records.csv") != sha(PILOT / PRIOR_CSV)
            or sha(old / "homology-audit.json") != sha(PILOT / PRIOR_AUDIT)):
        raise ValueError("Preserve the existing DDR2 source byte-for-byte")
    for table in REGISTRY.glob("*/candidate_records.csv"):
        with table.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                if row.get("article_doi") == DOI and table.parent.name not in {
                    OLD_SOURCE_ID, SOURCE_ID
                }:
                    raise ValueError("Additional same-DOI source requires explicit review")
    live = json.loads((ROOT / "configs/public_kinetics_admissions.json").read_text(encoding="utf-8"))
    for row in live["records"]:
        if row["article_doi"] == DOI and row["source_id"] not in {OLD_SOURCE_ID, SOURCE_ID}:
            raise ValueError("Additional same-DOI admission requires explicit review")


def validated_source():
    """Read-only source, construct, chemical, lineage and actual frozen-query checks."""
    if len(PINNED) < 15:
        raise ValueError("Fixed evidence pins were not populated")
    for name, digest in PINNED.items():
        if Path(name).name != name or sha(PILOT / name) != digest:
            raise ValueError("Pinned evidence changed: " + name)
    article = primary_article()
    meta = article.find("front/article-meta")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(
        meta.find("permissions"), encoding="unicode"
    ):
        raise ValueError("Original2025 measurement license changed")
    epub = meta.find("pub-date[@pub-type='epub']")
    if [epub.findtext(k) for k in ("year", "month", "day")] != ["2025", "11", "19"]:
        raise ValueError("Original electronic publication changed")
    table = article.find(".//table-wrap[@id='pone.0336895.t001']")
    rows = [[compact(text(c)) for c in row if c.tag in {"td", "th"}]
            for row in table.findall(".//tr")]
    expected = {
        (0, 3): "DDR1-K-WT-FP", (1, 3): "39.3(14.3to84.5)",
        (3, 2): "14.4(11.7to17.7)", (4, 3): "91.9(46.9to164.8)",
        (5, 3): "2.1", (6, 3): "21.3(18.4to24.6)",
    }
    if any(rows[i][j] != value for (i, j), value in expected.items()):
        raise ValueError("Original DDR1 apparent fit/CI cells changed")
    if ("Apparent" not in text(table) or "95% confidence intervals" not in text(table)
            or "3 independent experiments" not in text(table)):
        raise ValueError("Keep the author apparent and uncertainty qualifications")
    rate = text(article.find(".//sec[@id='sec012']"))
    for phrase in ("0.1 μM", "22°C", "0–1667 μM", "520 μM", "10, 20, and 40 minutes",
                   "ADP production was linear with respect to time and enzyme concentrations",
                   "initial rates", "linear regression"):
        if phrase not in rate:
            raise ValueError("Actual kinetic conditions changed: " + phrase)
    materials = text(article.find(".//sec[@id='sec003']"))
    if "KKSRGDYMTMQIG" not in materials or "GenScript Biotech" not in materials:
        raise ValueError("Actual fixed peptide identity changed")
    production = text(article.find(".//sec[@id='sec009']"))
    current = text(article.find(".//sec[@id='sec018']"))
    for phrase in ("DDR1-K-WT", "generated and purified as described in our previous study"):
        if phrase not in production:
            raise ValueError("Shared DDR1 construct provenance changed")
    for phrase in ("did not purify the FP form further by ion exchange chromatography",
                   "mixture comprising proteins with different levels of phosphorylation",
                   "lower specific activity towards both substrates than we previously determined"):
        if phrase not in current:
            raise ValueError("New2025 measurement and FP mixture must remain explicit")
    for maximum, km, fixed, partner_km in [(1667, 91.9, 520, 39.3), (520, 39.3, 1000, 91.9)]:
        if maximum / km < 5 or fixed / partner_km < 5:
            raise ValueError("DDR1 numerical substrate/partner check failed")
    reference = json_file(REFERENCE)
    native = reference["sequence"]["value"]
    isoforms = next(c for c in reference["comments"]
                    if c["commentType"] == "ALTERNATIVE PRODUCTS")["isoforms"]
    displayed = next(i for i in isoforms if i["isoformSequenceStatus"] == "Displayed")
    if (reference["primaryAccession"] != "Q08345"
            or reference["organism"]["taxonId"] != 9606
            or reference["entryAudit"]["sequenceVersion"] != 1 or len(native) != 913
            or displayed["isoformIds"] != ["Q08345-1"]
            or "DDR1b" not in [v["value"] for v in displayed["synonyms"]]
            or native[565] != "V" or native[912] != "V"):
        raise ValueError("Official human DDR1b sequence/version changed")
    sequence = "GP" + native[565:913]
    cif = MMCIF2Dict(str(PILOT / CIF))
    deposited = "".join(cif["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
    differences = [(i + 566, a, b) for i, (a, b)
                   in enumerate(zip(native[565:913], deposited[2:])) if a != b]
    if (len(sequence) != 350 or read_query() != sequence or len(deposited) != 350
            or deposited[:2] != "GP" or differences != [(569, "Y", "F"), (586, "Y", "F")]
            or cif["_struct_ref_seq.pdbx_db_accession"] != ["Q08345"] * 3
            or cif["_struct_ref_seq.seq_align_beg"] != ["3"] * 3
            or cif["_struct_ref_seq.seq_align_end"] != ["350"] * 3
            or cif["_struct_ref_seq.db_align_beg"] != ["566"] * 3
            or cif["_struct_ref_seq.db_align_end"] != ["913"] * 3):
        raise ValueError("Complete WT chain differs from actual shared-lineage scar/reference")
    check = json_file(CHECK)
    if (check["chain_gate"] != "pass_documented_shared_construct_lineage"
            or check["sequence"]["length_aa"] != 350
            or check["sequence"]["fasta_sha256"] != sha(PILOT / QUERY)
            or check["sequence"]["amino_acid_sha256"] != hashlib.sha256(sequence.encode("ascii")).hexdigest()
            or check["correction_access_boundary"]["contents_used"]):
        raise ValueError("Independent source/chain check changed")
    for item in check["inputs"]:
        if sha(ROOT / item["path"]) != item["sha256"]:
            raise ValueError("Independent evidence pin changed: " + item["path"])
    web = json_file(WEB)
    if (web["source_url"] != "https://pmc.ncbi.nlm.nih.gov/articles/PMC7486717/"
            or web["kind"] != "official_primary_web_reader_tool_response"):
        raise ValueError("Referenced primary Methods evidence changed")
    atp = json_file(ATP)["PropertyTable"]["Properties"][0]
    molecule = Chem.MolFromSmiles(atp["SMILES"])
    if (atp["CID"] != 5957 or atp["InChIKey"] != ATP_KEY or molecule is None
            or Chem.MolToInchiKey(molecule) != ATP_KEY
            or Chem.MolToInchi(molecule) != atp["InChI"]
            or rdMolDescriptors.CalcMolFormula(molecule) != "C10H16N5O13P3"
            or atp["MolecularFormula"] != "C10H16N5O13P3"):
        raise ValueError("Official stereochemical ATP identity changed")
    search = json_file(SEARCH)
    log = (PILOT / LOG).read_bytes()
    version = re.search(rb"MMseqs Version:\s+(\S+)", log)
    required = ["--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "0", "-s", "7.5", "--threads", "2"]
    command = search["command"]
    start = command.index("--min-seq-id")
    if (sha(TARGET) != TARGET_SHA or search["target_sha256"] != TARGET_SHA
            or search["query_sha256"] != sha(PILOT / QUERY)
            or search["hits_sha256"] != sha(PILOT / HITS)
            or search["log_sha256"] != sha(PILOT / LOG)
            or search["returncode"] != 0 or search["development_hit_rows"] != 0
            or search["query_complete_chain_length"] != 350
            or search["mmseqs_version"] != VERSION or search["version_returncode"] != 0
            or version is None or version[1].decode("ascii") != VERSION
            or command[start:start + len(required)] != required
            or QUERY.encode("ascii") not in log or (PILOT / HITS).read_bytes()):
        raise ValueError("Actual full-chain frozen development search failed")
    validate_doi_lineage()
    return sequence, atp


def main():
    sequence, atp = validated_source()
    source = REGISTRY / SOURCE_ID
    guard_source_destination(source, {CANDIDATE})
    row = {
        "candidate_id": CANDIDATE, "sequence_id": KEY, "article_doi": DOI,
        "publication_date": "2025-11-19",
        "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/" + PRIMARY, "source_table": "Table1;sec009;sec012;sec018;Figure6B",
        "source_row": "ATP-varied apparent kcat, DDR1-K-WT-FP; fixed Axltide520uM; new2025 FP mixture",
        "organism": "Homo sapiens",
        "enzyme_identity": "DDR1-WT soluble JM4-kinase FP-mixture; GP+V566-V913,350aa",
        "substrate_name": "adenosine 5'-triphosphate (ATP)",
        "substrate_pubchem_cid": atp["CID"], "substrate_isomeric_smiles": atp["SMILES"],
        "substrate_inchikey": atp["InChIKey"], "endpoint": "kcat_s-1",
        "kcat_s-1": str(KCAT_S), "kcat_unit": "s^-1",
        "original_kcat_and_uncertainty": "apparent21.3min^-1;95%CI18.4-24.6min^-1",
        "original_kcat_min-1": "21.3", "original_kcat_CI95_min-1": "18.4,24.6",
        "kcat_CI95_s-1": f"{18.4 / 60},{24.6 / 60}",
        "error_type_as_reported": "mean and95%CI;3 independent experiments;not SD/SEM",
        "endpoint_conversion": "Unit conversion only:kcat_s^-1=source21.3min^-1/60",
        "km_mean_uM": 91.9, "km_CI95_uM": "46.9,164.8",
        "maximum_substrate_uM": 1667, "maximum_substrate_multiple_of_km": 1667 / 91.9,
        "fixed_substrate": "Axltide", "fixed_substrate_sequence": "KKSRGDYMTMQIG",
        "fixed_substrate_supplier": "GenScript Biotech",
        "fixed_substrate_concentration_uM": 520, "fixed_partner_meanKm_uM": 39.3,
        "fixed_partner_Km_CI95_uM": "14.3,84.5", "fixed_partner_multiple_of_km": 520 / 39.3,
        "assay_enzyme_concentration_uM": 0.1, "assay_temperature_C": 22,
        "assay_buffer_as_reported": "No explicit MM buffer/pH insec012;other buffers not transferred",
        "source_rate_method": "ADP-Glo/Max initial slopes at10,20,40min;author explicit time/enzyme linearity",
        "source_activation_state": "Author FP label;2025 mixed phosphorylation population without further IEX separation",
        "construct_evidence": "2025 explicit reuse of2020 shared WT/double-mutant pOPINF566-913 production/3C removal;actual6Y23 GP scar;officialQ08345-1SV1 WT core",
        "substrate_evidence": "Official stereochemical ATP CID5957 roundtrip;source Axltide13aa identity without inferred terminal modifications",
        "source_limitations": LIMITS,
        "deduplication": "One2025 DDR1-WT-FP ATP-dependent Axltide reaction;ATP axis preselected for consistency;reciprocal peptide14.4min^-1 not separately counted;not reused2020 purifiedFP data",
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
        "substrate_name": row["substrate_name"], "source_dataset": SOURCE_ID,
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
        "source_id": SOURCE_ID, "audited_on": "2026-11-23", "accepted_records": 1,
        "method": "New2025CCBY4 apparentDDR1-FP-mixture21.3min^-1/60;GP-full350;both5meanKm;actualfrozenquery",
        "mmseqs_version": VERSION, "min_identity": 0.3, "coverage": 0.8,
        "coverage_mode": 0, "sensitivity": 7.5, "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": PINNED,
        "review_notes": {"limits": LIMITS, "deduplication": row["deduplication"],
            "lineage": "Same DOI already contributesDDR2;this is newly reviewed2025 DDR1 FP-mixture measurement,not an old CS recovery or a2020 kinetic label.",
            "global_admission": "Root runs global duplicate/family-cap and formal admission."},
        "predictions_permitted": False,
    }
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE_ID, "accepted": 1}))


if __name__ == "__main__":
    main()
