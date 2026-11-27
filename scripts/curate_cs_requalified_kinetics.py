"""Version two existing CS fits with source-complete chains; preserve old records."""
import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import fitz
from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PARENT = "edmond-S0HJ48"
SOURCE_ID = "edmond-S0HJ48-construct-requalified-20261121"
DOI = "10.1038/s41467-024-54408-6"
PRIMARY = "requalification-agent-CS-PMC11615384-primary.xml"
SI = "41467_2024_54408_MOESM1_ESM.pdf"
DNA = "41467_2024_54408_MOESM3_ESM.docx"
QUERY = "requalification-agent-CS-full-constructs.fasta"
HITS = "requalification-agent-CS-full-development-hits.tsv"
LOG = "requalification-agent-CS-full-development.log"
STAGING = "requalification-agent-CS-staging-v2.json"
AXIS_IMAGE = "requalification-agent-CS-SI-page20.png"
AXIS_READING = "requalification-agent-CS-initial-rate-addendum.json"
PARENT_IDS = {f"cs-edmond-{number:03}" for number in range(17, 21)}
SELECTED_IDS = ("cs-edmond-017", "cs-edmond-019")
PARENT_DIR = ROOT / "artifacts/external/temporal-absolute-kinetics" / PARENT
PINNED_INPUTS = {
    PARENT_DIR / "candidate_records.csv": "4a7d4db671069f05a488d12290cf10ae0fcb21034c5ae476dc3e6f67bef3eb9d",
    PARENT_DIR / "construct_sequences.fasta": "bbae67ec0547096320a7d8900e9e735a5a9fa1b5e9c67f30849a1653c5b3224e",
    PARENT_DIR / "raw" / SI: "fe38cae69bb45b74223b064f0222dbd83a5b378aef7fded081120d6178b75474",
    PARENT_DIR / "raw" / DNA: "1e37abb8615dccd7ba00ccf1968a035dec8233955b0156abfcf3628a396d7456",
    PILOT / PRIMARY: "122b65f3207da74ab112e942b012c9d8fed666f54e1722beebd4ae0ee66848f3",
    PILOT / QUERY: "286b9748cfcc62acbd8a280adf7aaca1035507258b2c592ad349027ef254f451",
    PILOT / AXIS_IMAGE: "729b0a82686005a9138f0e6dca1cc78c4e4a266536e8e10ae3c0b99ac3d20ffa",
}
# Exact original parameter strings, including both partner-titration blocks.
EXPECTED = {
    "cs-edmond-017": ("acetyl-CoA", "41.1", "1.5", "13.2", "2.3", "oxaloacetate", "1000"),
    "cs-edmond-018": ("oxaloacetate", "49.2", "2.2", "72.1", "10.1", "acetyl-CoA", "500"),
    "cs-edmond-019": ("acetyl-CoA", "41.8", "1.5", "11.3", "2.0", "oxaloacetate", "1000"),
    "cs-edmond-020": ("oxaloacetate", "58.9", "2.6", "87.2", "11.7", "acetyl-CoA", "500"),
}
PARAMETER_FIELDS = (
    "variable_substrate", "kcat_s-1", "kcat_sem_s-1", "km_uM", "km_sem_uM",
    "fixed_substrate", "fixed_substrate_concentration_uM",
)


def compact(value):
    return " ".join(value.split())


def validated_source():
    """Validate original primary/SI/DNA and actual-chain search, without writing."""
    for path, digest in PINNED_INPUTS.items():
        if sha(path) != digest:
            raise ValueError("source input changed: " + str(path))
    article = ET.parse(PILOT / PRIMARY).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("original primary DOI changed")
    permissions = ET.tostring(article.find(".//permissions"), encoding="unicode")
    if "creativecommons.org/licenses/by/4.0" not in permissions:
        raise ValueError("original measurement CC-BY-4.0 license changed")
    date = article.find(".//article-meta/pub-date")
    published = "-".join((date.findtext("year"), date.findtext("month").zfill(2),
                          date.findtext("day").zfill(2)))
    if published != "2024-12-03":
        raise ValueError("original work publication date changed")
    sections = {section.findtext("title"): compact(" ".join(section.itertext()))
                for section in article.findall(".//sec") if section.find("title") is not None}
    cloning = sections["Molecular cloning"]
    for assertion in ("All CS sequences were tagged", "C-terminal polyhistidine-tag",
                      "LE-HHHHHH-Stop", "All cloned genes were verified by Sanger-sequencing",
                      "DNA sequences of all purified proteins"):
        if assertion not in cloning:
            raise ValueError("original construct evidence changed: " + assertion)
    purification = sections["Protein purification"]
    if "nickel-NTA" not in purification or "PD-10" not in purification:
        raise ValueError("source retained-tag purification evidence changed")
    if re.search(r"\b(?:TEV|thrombin|protease cleavage|tag removal)\b", purification, re.I):
        raise ValueError("source now describes processing requiring actual-chain re-review")
    method = sections["Kinetic enzyme assays"]
    for assertion in ("50 mM Tris pH 7.5", "10 mM KCl", "0.1 mg/mL DTNB",
                      "25 nM protein concentration at 25 °C", "one substrate was saturated",
                      "1 mM oxaloacetate or 0.5 mM acetyl-CoA",
                      "25, 50, 75, 100, 150, 250 and 500 μM", "at 5 and 15 μM",
                      "added last to start the reaction", "412 nm", "GraphPad Prism"):
        if assertion not in method:
            raise ValueError("original numerical assay evidence changed: " + assertion)
    with fitz.open(PARENT_DIR / "raw" / SI) as document:
        parameter_table = compact(document[26].get_text())
        figure12 = compact(document[19].get_text())
    if "Supplementary Table 4" not in parameter_table or "errors = SEM" not in parameter_table:
        raise ValueError("original parameter table/error definition changed")
    for row_text in (
        "A. comosus WT 41.1 ± 1.5 13.2 ± 2.3 49.2 ± 2.2 72.1 ± 10.1",
        "A. comosus Δ487-513 41.8 ± 1.5 11.3 ± 2.0 58.9 ± 2.6 87.2 ± 11.7",
    ):
        if row_text not in parameter_table:
            raise ValueError("source parameter row changed")
    if "(Δ487-513)" not in figure12 or "n = 3 technical replicates" not in figure12:
        raise ValueError("source truncation or replicate definition changed")
    reading = json.loads((PILOT / AXIS_READING).read_text(encoding="utf-8"))
    if (reading["manual_visual_axis_reading"] != "initial velocity (s^-1)"
            or reading["figure"] != "Supplementary Fig.12a" or reading["evidence_page"] != 20
            or reading["source_SI_sha256"] != PINNED_INPUTS[PARENT_DIR / "raw" / SI]
            or reading["axis_image_sha256"] != PINNED_INPUTS[PILOT / AXIS_IMAGE]):
        raise ValueError("explicit original initial-velocity axis reading is not source-bound")
    with ZipFile(PARENT_DIR / "raw" / DNA) as archive:
        word = ET.fromstring(archive.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    paragraphs = ["".join(text.text or "" for text in paragraph.findall(".//w:t", ns))
                  for paragraph in word.findall(".//w:p", ns)]
    if paragraphs[71:73] != ["Ananas comosus", "XP_020089322.1"]:
        raise ValueError("original complete native CDS identity changed")
    dna = "".join(paragraphs[73].split())
    native = str(Seq(dna).translate())
    if len(dna) != 1539 or len(native) != 513 or "*" in native or dna[-3:] != "ATT":
        raise ValueError("source complete in-frame CDS or terminal coding context changed")
    old = fasta(PARENT_DIR / "construct_sequences.fasta")
    if old["cs-ac-wt"] != native or old["cs-ac-delta487-513"] != native[:486]:
        raise ValueError("historical native sequence is not the source CDS translation")
    # Only source-explicit LEHHHHHH is appended. No generic linker or processing guess.
    chains = {"cs-ac-wt-source-C-LEHis6": native + "LEHHHHHH",
              "cs-ac-delta487-513-source-C-LEHis6": native[:486] + "LEHHHHHH"}
    if [len(sequence) for sequence in chains.values()] != [521, 494]:
        raise ValueError("source-complete actual chain lengths changed")
    if fasta(PILOT / QUERY) != chains:
        raise ValueError("homology query is not the source-complete actual construct")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / LOG).read_text(encoding="utf-8-sig")
    version = re.search(r"MMseqs Version:\s+(\S+)", log)
    if version is None or version[1] != VERSION:
        raise ValueError("pinned homology version changed")
    if "--min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --threads 2" not in log:
        raise ValueError("pinned homology parameters changed")
    if (PILOT / HITS).read_text(encoding="utf-8").strip():
        raise ValueError("complete measured CS chains have development hits")
    with (PARENT_DIR / "candidate_records.csv").open(encoding="utf-8-sig", newline="") as handle:
        parent_rows = {row["candidate_id"]: row for row in csv.DictReader(handle)}
    for candidate_id, expected in EXPECTED.items():
        row = parent_rows[candidate_id]
        if tuple(row[field] for field in PARAMETER_FIELDS) != expected:
            raise ValueError("historical source parameter string changed: " + candidate_id)
        if row["article_doi"] != DOI or row["status_at_normalization"] != "accepted_homology_cold_pool":
            raise ValueError("historical parent identity/disposition changed")
    paired_ids = {"cs-edmond-017": "cs-edmond-018", "cs-edmond-019": "cs-edmond-020"}
    rows = []
    normalized = []
    for candidate_id in SELECTED_IDS:
        parent = parent_rows[candidate_id]
        paired = parent_rows[paired_ids[candidate_id]]
        variable_ratio = 500 / float(parent["km_uM"])
        fixed_ratio = float(parent["fixed_substrate_concentration_uM"]) / float(paired["km_uM"])
        if variable_ratio < 5 or fixed_ratio < 5:
            raise ValueError("actual varied/fixed partner concentration fails5meanKm")
        if parent["variable_substrate_pubchem_cid"] != "444493" or paired["variable_substrate_pubchem_cid"] != "970":
            raise ValueError("source reaction participant identity changed")
        key = parent["sequence_id"] + "-source-C-LEHis6"
        # Keep exact original kcat strings/units in the CSV. Only the loader value is numeric.
        row = {
            "candidate_id": candidate_id, "sequence_id": key, "article_doi": DOI,
            "requalifies_source_id": PARENT, "parent_candidate_id": candidate_id,
            "paired_evidence_only_candidate_id": paired["candidate_id"],
            "measurement_identity_scope": "Existing original Table4 measurement requalified with actual full chain; not a new measurement.",
            "publication_date": published, "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11615384/",
            "source_file": "raw/" + SI, "source_table": parent["source_table"], "source_row": parent["source_row"],
            "organism": parent["organism"], "construct": parent["construct"],
            "enzyme_identity": parent["construct"] + "; source-native CDS plus explicit retained C-terminal LEHHHHHH",
            "actual_chain_length_aa": len(chains[key]),
            "substrate_name": parent["variable_substrate"],
            "substrate_pubchem_cid": parent["variable_substrate_pubchem_cid"],
            "substrate_isomeric_smiles": parent["variable_substrate_isomeric_smiles"],
            "fixed_substrate": parent["fixed_substrate"],
            "fixed_substrate_pubchem_cid": parent["fixed_substrate_pubchem_cid"],
            "fixed_substrate_concentration_uM": parent["fixed_substrate_concentration_uM"],
            "endpoint": "kcat_s-1", "kcat_s-1": parent["kcat_s-1"], "kcat_unit": "s^-1",
            "kcat_sem_s-1": parent["kcat_sem_s-1"], "error_type": "SEM",
            "original_kcat_and_uncertainty": parent["kcat_s-1"] + " ± " + parent["kcat_sem_s-1"] + " s^-1",
            "km_uM": parent["km_uM"], "km_sem_uM": parent["km_sem_uM"],
            "maximum_substrate_uM": 500, "maximum_substrate_multiple_of_km": variable_ratio,
            "fixed_partner_km_uM": paired["km_uM"], "fixed_partner_multiple_of_km": fixed_ratio,
            "saturation_evidence": "Primary Methods numerically gives varied25-500uM (optional5/15uM) and fixedOAA1mM; paired original OAA-Km from Table4 verifies the chemical cosubstrate exceeds5meanKm.",
            "assay_pH": parent["assay_pH"], "assay_temperature_C": parent["assay_temperature_C"],
            "enzyme_concentration_nM": parent["enzyme_concentration_nM"],
            "assay_buffer": "50mM Tris pH7.5;10mM KCl;0.1mg/mL DTNB",
            "source_kinetic_method": "Continuous DTNB/TNB progress readout412nm; original Fig12a explicitly labels this AcCoA block initial velocity(s^-1); direct author Michaelis-Menten parameters in Table4, GraphPadPrism8.4.3. Source raw time trajectories and numerical slope window are not provided. No independent curator time-linearity/depletion verification, trace refit or inferred timing.",
            "technical_replicates": 3,
            "construct_evidence": "SupplementaryData1 complete native CDS1539nt/513aa without terminalstop; original Methods specifies C-terminal LE-HHHHHH-Stop on all CS constructs. Published deletion487-513 leaves486aa before same8aa tag. NiNTA then buffer exchange/SEC; no cleavage step. Actual encoded chains521/494aa; no initiator processing inferred.",
            "deduplication_rule": "One label per construct and same acetyl-CoA+oxaloacetate reaction/biological condition; fixed preselection is acetyl-CoA-varied Table4 block for both constructs. Reciprocal OAA block is partner-Km evidence only; no averaging or value-based choice.",
            "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool",
        }
        rows.append(row)
        normalized.append({
            "schema_version": 1, "candidate_id": candidate_id, "sequence": chains[key],
            "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
            "substrate_name": row["substrate_name"], "source_dataset": SOURCE_ID,
            "labels": {"log10_kcat": {"value": float(parent["kcat_s-1"]), "unit": "s^-1", "evidence": "direct",
                "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                    "dataset_url": row["stable_record_url"], "license": row["license"],
                    "requalifies_source_id": PARENT, "parent_candidate_id": candidate_id}}},
        })
    return chains, rows, normalized


def validated_parent_holds():
    """Refuse duplicate activity unless the current manifest holds all four old rows."""
    worklist = ROOT / "artifacts/data-pool-management/worklist.json"
    state = json.loads(worklist.read_text(encoding="utf-8"))
    manifest_path = (ROOT / state["quality_manifest"]).resolve()
    allowed = (ROOT / "artifacts/data-pool-management/quality-manifests").resolve()
    # prepare_pool_worklist hashes the LF JSON payload before Windows text I/O.
    payload_digest = hashlib.sha256(manifest_path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
    if manifest_path.parent != allowed or manifest_path.stem != payload_digest:
        raise ValueError("worklist quality manifest is not its content-addressed current snapshot")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != 1 or manifest.get("predictions_permitted") is not False or "preview_quality_review" in manifest:
        raise ValueError("quality manifest is not an operational non-preview snapshot")
    wanted = {(PARENT, candidate_id) for candidate_id in PARENT_IDS}
    held_rows = [row for row in manifest["held"] if (row["source_id"], row["candidate_id"]) in wanted]
    if (len(held_rows) != 4 or {(row["source_id"], row["candidate_id"]) for row in held_rows} != wanted
            or any(not row.get("reasons") for row in held_rows)):
        raise ValueError("all four historical partner-titration rows must already be pending")
    active = {(row["source_id"], row["candidate_id"]) for row in manifest["carry_forward"]}
    if wanted & active:
        raise ValueError("historical CS labels remain active; refuse duplicate source version")
    parent_path = (PARENT_DIR / "candidate_records.csv").relative_to(ROOT).as_posix()
    bound = [row for row in manifest["source_tables"] if row["path"] == parent_path]
    if len(bound) != 1 or bound[0]["sha256"] != sha(PARENT_DIR / "candidate_records.csv"):
        raise ValueError("quality manifest does not bind the unchanged historical CS source")
    for item in manifest["inputs"]:
        if sha(ROOT / item["path"]) != item["sha256"]:
            raise ValueError("current quality-manifest input changed; regenerate worklist first")
    return worklist, manifest_path


def main():
    chains, rows, normalized = validated_source()
    worklist, manifest = validated_parent_holds()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / SOURCE_ID
    guard_source_destination(source, set(SELECTED_IDS))
    evidence = {
        PRIMARY: PILOT / PRIMARY, SI: PARENT_DIR / "raw" / SI, DNA: PARENT_DIR / "raw" / DNA,
        "Kinetic_Acomosus_and_variant.xlsx": PARENT_DIR / "raw/Kinetic_Acomosus_and_variant.xlsx",
        "historical-candidate_records.csv": PARENT_DIR / "candidate_records.csv",
        "historical-native-construct_sequences.fasta": PARENT_DIR / "construct_sequences.fasta",
        "historical-provenance.json": PARENT_DIR / "provenance.json",
        QUERY: PILOT / QUERY, HITS: PILOT / HITS, LOG: PILOT / LOG, STAGING: PILOT / STAGING,
        AXIS_IMAGE: PILOT / AXIS_IMAGE, AXIS_READING: PILOT / AXIS_READING,
        "parent-worklist.json": worklist, "parent-quality-manifest.json": manifest,
    }
    # Every validation and parent-hold guard above is read-only; writes begin here.
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name, original in evidence.items():
        shutil.copyfile(original, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (source / "construct_sequences.fasta").write_text(
        "".join(">" + key + "\n" + sequence + "\n" for key, sequence in chains.items()), encoding="ascii")
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(record) + "\n" for record in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 2:
        raise ValueError("normalized source contract rejected requalified direct labels")
    audit = {
        "source_id": SOURCE_ID, "audited_on": "2026-11-21",
        "requalifies_source_id": PARENT, "parent_candidate_ids": list(SELECTED_IDS),
        "method": "OriginalCCBY Methods fixed/varied concentrations, Table4 direct existing fits, SupplementaryData1 completeDNA plus explicit retainedLEHis6, pinned actual-chain homology, and operational holds for all four historical rows",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 2, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 2, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": {name: sha(original) for name, original in evidence.items()},
        "parent_quality_manifest": manifest.relative_to(ROOT).as_posix(),
        "parent_quality_manifest_sha256": sha(manifest),
        "review_notes": {
            "measurement_identity": "This version corrects the actual-chain representation of two existing labels; it does not report new original measurements. Historical source is unchanged and remains held.",
            "deduplication": rows[0]["deduplication_rule"],
            "paired_evidence_only": ["cs-edmond-018", "cs-edmond-020"],
            "units": "Exact original CSV kcat strings in s^-1; normalized log10_kcat.value contains the linear s^-1 number and loader applies log10.",
            "conditions": "All populated conditions are original Methods values; no guessed timing, cleavage, processing or linker.",
            "initial_rate_endpoint": rows[0]["source_kinetic_method"],
            "global_admission": "Root must perform global family cap and admission checks before pool use.",
        },
        "predictions_permitted": False,
    }
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE_ID, "accepted": 2, "requalifies": PARENT}))


if __name__ == "__main__":
    main()
