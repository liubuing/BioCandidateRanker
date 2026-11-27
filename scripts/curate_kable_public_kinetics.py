"""Curate one conservative, source-versioned KABLE2.5 initial-rate measurement."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import fitz
from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha

PMC = "PMC11838529"
DOI = "10.1101/2025.01.30.635804"
KEY = "kable2.5-TEV-S127"


def main():
    article = ET.parse(PILOT / (PMC + "-primary.xml")).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original preprint measurement license changed")
    with fitz.open(PILOT / "PMC11838529-media-2.pdf") as doc:
        page = doc[46]
        encoded = "".join(page.get_text(clip=fitz.Rect(140, 524, 340, page.rect.height)).split())
        dna = ("".join(page.get_text(clip=fitz.Rect(342, 524, 520, page.rect.height)).split())
               + "".join(doc[47].get_text().split()))
        methods = " ".join(" ".join(p.get_text() for p in doc[:8]).split())
    if (len(dna) != 423 or not dna.endswith("TAA") or str(Seq(dna).translate()) != encoded + "*"
            or not encoded.startswith("MHHHHHHENLYFQSS")):
        raise ValueError("complete source coding DNA/stop changed")
    sequence = encoded.split("ENLYFQ", 1)[1]
    if len(sequence) != 127 or not sequence.startswith("SS"):
        raise ValueError("source TEV-cleavage scar changed")
    if not all(s in methods for s in ("cleave the N-terminal His6-tag", "un-cleaved KABLE protein", "100 µM to 1 mM", "1:3 ratio", "25 °C")):
        raise ValueError("source processing or kinetic range changed")
    with fitz.open(PILOT / "PMC11838529-media-1.pdf") as doc:
        table = " ".join(" ".join(p.get_text() for p in doc).split())
    if not re.search(r"KABLE2\.5\s+6\.5\s+36\s*±\s*3\s+0\.11\s*±\s*0\.04", table):
        raise ValueError("source direct pH6.5 kinetic row changed")
    metadata = json.loads((PILOT / "kable-biorxiv-doi-metadata.json").read_text(encoding="utf-8"))
    versions = [r for r in metadata["collection"] if r["doi"] == DOI]
    first = min(r["date"] for r in versions)
    if first != "2025-01-31" or not all(r["license"] == "cc_by" for r in versions):
        raise ValueError("original preprint first-publication/license metadata changed")
    if fasta(PILOT / "kable2.5-exact-constructs.fasta") != {KEY: sequence}:
        raise ValueError("searched chain differs from source full DNA and processing")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "kable2.5-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    if (PILOT / "kable2.5-development-hits.tsv").read_text().strip():
        raise ValueError("exact measured chain has development hits")
    prop = json.loads((PILOT / "kable-pubchem-5-nitrobenzisoxazole.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 142385 or prop["InChIKey"] != "TWOYWCWKYDYTIP-UHFFFAOYSA-N":
        raise ValueError("source small-molecule identity changed")
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    row = {"candidate_id": "kable2.5-edtable1-pH6.5", "sequence_id": KEY,
        "article_doi": DOI, "publication_date": first, "original_work_first_publication_date": first,
        "label_evidence_version_date": "2025-07-22",
        "label_first_appearance_scope": "Exact row appearance within Jan31-Jul22 versions unresolved; entire publication window is after2023. No deposit date used.",
        "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/PMC11838529-media-1.pdf", "source_table": "Extended Data Table1",
        "source_row": "KABLE2.5 / pH6.5", "organism": "de novo designed; expressed in Escherichia coli",
        "enzyme_identity": "KABLE2.5, source Table10 complete DNA423nt, TEV processed127aa",
        "substrate_name": "5-nitrobenzisoxazole", "substrate_pubchem_cid": prop["CID"],
        "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
        "endpoint": "kcat_s-1", "kcat_s-1": 36, "original_kcat_and_uncertainty": "36 +/-3 s^-1",
        "km_uM": 110, "original_km_and_uncertainty": "0.11 +/-0.04mM",
        "maximum_substrate_uM_lower_bound": 750,
        "maximum_substrate_multiple_of_km_lower_bound": 750 / 110,
        "saturation_evidence": "Methods nominal100-1000uM series with1:3 enzyme/substrate mixing. Stock/final wording unresolved; worst-case final upper bound floor1000*3/4=750uM remains>=5Km. No guessed exact maximum.",
        "assay_temperature_C": 25, "assay_pH": 6.5, "assay_enzyme_nM": 1,
        "assay_buffer": "20mM MES,100mM NaCl,1.5%acetonitrile",
        "initial_rate_method": "Continuously monitored A380,15800 M^-1cm^-1,initial slopes; background-subtracted; three independent measurements",
        "construct_evidence": "Original Table10 DNA spans PDF pages47-48, contains explicit TAA; translation matches encoded140aa. ENLYFQ|S removes tag, retains leading S of SS. Subtractive Ni-NTA/SEC removes uncleaved material.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
    evidence = [PMC + "-primary.xml", "PMC11838529-media-1.pdf", "PMC11838529-media-2.pdf",
                "kable-biorxiv-doi-metadata.json", "kable2.5-exact-construct-evidence.json",
                "kable2.5-exact-constructs.fasta", "kable2.5-development-hits.tsv", "kable2.5-development.log",
                "kable-pubchem-5-nitrobenzisoxazole.json"]
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    normalized = {"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": sequence,
        "substrate_smiles": prop["SMILES"], "organism": row["organism"], "substrate_name": row["substrate_name"],
        "source_dataset": source.name, "labels": {"log10_kcat": {"value": 36, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text(json.dumps(normalized) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized source contract rejected the measurement")
    audit = {"source_id": source.name, "audited_on": "2026-11-21",
        "method": "Original CC-BY preprint v4, explicit full coding DNA/stop and TEV scar, conservative concentration lower bound, direct initial rates, pinned exact-chain MMseqs2",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 1, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "kable2.5-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "kable2.5-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {"scope": "One fully resolved measurement only; not whole-paper validation.",
            "versions": "Use preprint pH6.5 row36s^-1. Do not import revised journal values or use a code/crystallography license for measurements.",
            "others": "Most other series do not meet5Km; borderline nominal maxima unresolved. Older constructs omit DNA stop in source table; do not infer absent C-terminal vector residues. pH-profile maximum fits and historical comparisons are not new direct labels."},
        "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()
