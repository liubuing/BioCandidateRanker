"""Curate the single AlinE4 measurement passing the frozen concentration gate."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC12720421"
DOI = "10.1002/pro.70402"
KEY = "AlinE4-source-full-CDS"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def main():
    article = ET.parse(PILOT / (PMC + "-primary.xml")).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original measurement license changed")
    text = " ".join(" ".join(article.itertext()).split())
    for assertion in ("final concentrations of 1000, 750, 500, 250, 150, 100, and 50",
                      "first 30–100", "room temperature in 50", "pH 8.0", "5% methanol"):
        if assertion not in text:
            raise ValueError("primary assay evidence changed: " + assertion)
    if not re.search(r"AlinE4 15\.0\s*±\s*1\.4 194\s*±\s*55", text):
        raise ValueError("primary Table3 numbers changed")
    date = article.find(".//article-meta/pub-date")
    first = "-".join((date.findtext("year"), date.findtext("month").zfill(2), date.findtext("day").zfill(2)))
    if first != "2025-12-22":
        raise ValueError("primary online date changed")
    with ZipFile(PILOT / "PMC12720421-PRO-35-e70402-s001.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    matches = []
    for tr in doc.iter(W + "tr"):
        cells = ["".join(t.text or "" for t in c.iter(W + "t")) for c in tr.findall(W + "tc")]
        # Word preserves the complete source CDS in the coding-sequence table.
        if cells and cells[0].strip() == "AlinE4" and len(cells) == 2:
            dna = "".join(c for c in cells[1].upper() if c in "ACGT")
            if dna.startswith("ATG") and dna.endswith("TGA"):
                matches.append(dna)
    if len(matches) != 1:
        raise ValueError("unique complete source AlinE4 coding row not found")
    dna = matches[0]
    translated = str(Seq(dna).translate())
    sequence = translated[:-1]
    if len(sequence) != 198 or "*" in sequence or not translated.endswith("*") or not sequence.endswith("LEHHHHHH"):
        raise ValueError("complete measured chain or explicit stop changed")
    if fasta(PILOT / "aline4-exact-constructs.fasta") != {KEY: sequence}:
        raise ValueError("searched sequence is not the complete source CDS")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "aline4-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("pinned homology version changed")
    if (PILOT / "aline4-development-hits.tsv").read_text().strip():
        raise ValueError("complete measured chain has development hits")
    prop = json.loads((PILOT / "aline4-pubchem-pnp-butyrate.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 75834 or prop["InChIKey"] != "DVDUMIQZEUTAGK-UHFFFAOYSA-N":
        raise ValueError("single-small-molecule structure changed")
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {"aline4-table3-pnp-butyrate"})
    row = {"candidate_id": "aline4-table3-pnp-butyrate", "sequence_id": KEY,
        "article_doi": DOI, "publication_date": first,
        "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/PMC12720421-primary.xml", "source_table": "Table3", "source_row": "AlinE4",
        "organism": "Altererythrobacter indicus", "enzyme_identity": "AlinE4, complete source synthesized CDS198aa including LEHHHHHH",
        "substrate_name": "4-nitrophenyl butyrate", "substrate_pubchem_cid": prop["CID"],
        "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
        "endpoint": "kcat_s-1", "kcat_s-1": 15.0, "original_kcat_and_uncertainty": "15.0 +/-1.4 s^-1",
        "km_uM": 194, "original_km_and_uncertainty": "194 +/-55uM",
        "maximum_substrate_uM": 1000, "maximum_substrate_multiple_of_km": 1000 / 194,
        "saturation_evidence": "Methods2.5 explicitly gives final seven-point series1000,750,500,250,150,100,50uM. Mean-Km criterion, as frozen; uncertainty is retained and not used to change the gate.",
        "assay_temperature_as_reported": "room temperature; numerical Celsius value not reported",
        "assay_pH": 8.0, "assay_enzyme_uM": "0.05-0.1",
        "assay_buffer": "50mM Tris pH8.0;5%methanol",
        "initial_rate_method": "A410 every3-4s; linear first30-100s; pNP standard curve; three experiments with technical duplicates",
        "construct_evidence": "Original SI TableS1 complete synthesized DNA includes explicit TGA stop,198aa including retained LEHHHHHH; no inferred tag removal or signal peptide editing.",
        "measurement_provenance": "Fresh purification and side-by-side kinetic campaign in this article, not reuse of Li2020 numbers for the previously known enzyme.",
        "source_limitations": "Table3 cites FigureS14, but downloaded original Word SI ends at FigureS13; no claim of independent curve verification. Explicit numerical FINAL series is provided in original Methods2.5. Table3 pH8.0 overrides general activity-assay pH8.5.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
    evidence = [PMC + "-primary.xml", "PMC12720421-PRO-35-e70402-s001.docx", "aline4-cloned-CDS.json",
        "aline4-exact-constructs.fasta", "aline4-development-hits.tsv", "aline4-development.log",
        "aline4-pubchem-pnp-butyrate.json"]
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
        "source_dataset": source.name, "labels": {"log10_kcat": {"value": 15.0, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text(json.dumps(normalized) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized source contract rejected the measurement")
    excluded = {"PpEST": 242, "Ct_EST": 791, "shCt_EST": 646, "Mt_EST": 453,
                "shMt_EST": 419, "Rp_EST": 246, "shRp_EST": 257}
    audit = {"source_id": source.name, "audited_on": "2026-11-21",
        "method": "Original CC-BY primary Table3, explicit final seven-point Methods2.5 range and initial linear slopes, complete original SI coding DNA, pinned full-chain homology search",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 1, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "aline4-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "aline4-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {"scope": "One qualified measurement. Whole-paper or polymer-activity validation is not asserted.",
            "range_exclusions": {name: {"km_uM": km, "maximum_multiple": 1000 / km, "reason": "final maximum<5Km"} for name, km in excluded.items()},
            "missing_source_figure": row["source_limitations"],
            "temperature": "Retain room temperature verbatim; no invented25C. Frozen protocol requires temperature if reported, not a guessed numerical conversion."},
        "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()
