"""Curate published retro-aldol measurements; preserve repeats and conflicts as holds."""
import argparse
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from docx import Document

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha

SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC12727513"
DOI = "10.1038/s41586-025-09747-9"
SI = "riff-diff-supplementary.docx"
EXPECTED = {"2", "12", "26", "29", "34", "29 N178A", "32 Y99F"}


def reported_number(value):
    """Read the estimate, retaining malformed uncertainty separately and unchanged."""
    return None if value == "n.d." else float(value.split("±")[0].strip())


def validated_variant(parent, variant, primer):
    match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", variant)
    if not match:
        raise ValueError("unresolved substitution syntax")
    before, position, after = match.groups()
    position = int(position)
    if parent[position - 1] != before:
        raise ValueError("variant's reference residue conflicts with deposited sequence")
    result = parent[:position - 1] + after + parent[position:]
    # Require a translated primer segment spanning the substituted codon and
    # agreeing with this precise region, rather than an unrelated short match.
    edited = re.search(r"[acgt]{3}", primer)
    if edited is None or str(Seq(edited[0]).translate()) != after:
        raise ValueError("no matching source mutagenesis codon")
    for offset in range(3):
        coding = primer[offset:]
        if (edited.start() - offset) % 3:
            continue
        peptide = str(Seq(coding[:len(coding) // 3 * 3]).translate())
        substitution = (edited.start() - offset) // 3
        start = position - 1 - substitution
        if start >= 0 and result[start:start + len(peptide)] == peptide:
            return result
    raise ValueError("source mutagenesis primer does not match the deposited construct")


def source_tables():
    doc = Document(PILOT / SI)
    cores = {row.cells[0].text: "".join(row.cells[1].text.split()) for row in doc.tables[0].rows[1:]
             if row.cells[0].text.isdigit()}
    masses = {row.cells[0].text: [cell.text for cell in row.cells[1:3]] for row in doc.tables[1].rows[1:]}
    primers = {(row.cells[0].text, row.cells[1].text): row.cells[2].text for row in doc.tables[8].rows[1:]}
    queries = {"riff-" + name: "SG" + core for name, core in cores.items()}
    conflicts = {}
    for row in doc.tables[3].rows[37:46]:
        name = row.cells[0].text
        parent, variant = name.split()
        try:
            core = validated_variant(cores[parent], variant, primers.get((parent, variant), ""))
        except ValueError as error:
            conflicts[name] = str(error)
        else:
            queries["riff-" + name.replace(" ", "-")] = "SG" + core
    return doc, cores, masses, queries, conflicts


def prepare():
    _, _, _, queries, conflicts = source_tables()
    (PILOT / "riff-exact-constructs.fasta").write_text("".join(
        ">" + key + "\n" + sequence + "\n" for key, sequence in queries.items()), encoding="ascii")
    return {"query_chains": len(queries), "variant_conflicts": conflicts}


def main():
    article = ET.parse(PILOT / "PMC12727513-primary.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("measurement source license not qualified")
    methods = " ".join("".join(article.find(".//sec[@id='Sec19']").itertext()).split())
    if not all(value in methods for value in ["1 mM", "0.0078 mM", "29 °C", "pH 7.4"]):
        raise ValueError("source assay conditions changed")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    doc, cores, masses, queries, conflicts = source_tables()
    if queries != fasta(PILOT / "riff-exact-constructs.fasta"):
        raise ValueError("homology queries differ from source-validated measured chains")
    log = (PILOT / "riff-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    hits = {line.split("\t")[0] for line in (PILOT / "riff-development-hits.tsv").read_text().splitlines() if line}
    prop = json.loads((PILOT / "riff-pubchem-rac-methodol.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 9816279 or prop["InChIKey"] != "HLOFWGGVFLUZMZ-UHFFFAOYSA-N" or "@" in prop["SMILES"]:
        raise ValueError("racemic assay substrate must not be assigned to one enantiomer")
    rows, first_finite = [], set()
    for number, table_row in enumerate(doc.tables[3].rows[1:], start=1):
        cells = [c.text for c in table_row.cells]
        name = cells[0]
        identity = name.replace(" repl. 2", "")
        key = "riff-" + identity.replace(" ", "-")
        parent = identity.split()[0]
        value, km = reported_number(cells[1]), reported_number(cells[2])
        status = "accepted_homology_cold_pool"
        if value is None:
            status = "excluded_no_kcat_reported"
        elif identity in first_finite:
            status = "excluded_biological_repeat_not_independent_record"
        elif name in conflicts:
            status = "held_variant_sequence_or_primer_conflict"
        elif parent in {"14", "15"}:
            status = "held_incomplete_tev_cleavage"
        elif km is None or 1000 / km < 5:
            status = "excluded_substrate_maximum_below_5x_km"
        elif key in hits:
            status = "excluded_development_homology"
        if value is not None:
            first_finite.add(identity)
        mass = ProteinAnalysis(queries[key]).molecular_weight() if key in queries else None
        mass_evidence = masses.get(parent, ["not reported", "not reported"])
        if status == "accepted_homology_cold_pool":
            # Mutants are resolved from source sequence plus primer; the parent
            # mass independently verifies the shared SG cleavage scar.
            parent_mass = ProteinAnalysis("SG" + cores[parent]).molecular_weight()
            if max(abs(parent_mass - float(mass_evidence[0])), abs(parent_mass - float(mass_evidence[1]))) > 1:
                raise ValueError("processed parent chain does not match intact mass evidence")
        rows.append({"candidate_id": key + "-rac-methodol", "sequence_id": key,
            "article_doi": DOI, "publication_date": "2025-12-03",
            "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12727513/",
            "source_file": "raw/" + SI, "source_table": "Supplementary Table S4",
            "source_row": name, "source_docx_table_index": 3, "source_docx_row_index": number,
            "organism": "de novo designed retro-aldolase; expressed in Escherichia coli",
            "enzyme_identity": "RAD" + identity, "substrate_name": "rac-methodol",
            "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"],
            "substrate_stereochemistry": "source-defined racemic mixture; no individual enantiomer assigned",
            "endpoint": "kcat_s-1", "kcat_s-1": value, "original_kcat_and_95CI": cells[1],
            "km_uM": km, "original_km_and_95CI": cells[2],
            "maximum_substrate_uM": 1000, "maximum_substrate_multiple_of_km": 1000 / km if km else None,
            "assay_pH": 7.4, "assay_temperature_C": 29, "DMSO_percent_v_v": 5,
            "fit_model": "Haldane substrate inhibition" if identity.startswith("29 ") else "Michaelis-Menten",
            "construct_processing": "SG + Table S1 core after TEV; SI S1/S2 and primary Sec14",
            "calculated_measured_chain_mass_Da": mass, "parent_expected_mass_Da": mass_evidence[0],
            "parent_observed_mass_Da": mass_evidence[1], "variant_conflict": conflicts.get(name, ""),
            "license": "CC-BY-4.0", "status_at_normalization": status})
    accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
    if {r["source_row"] for r in accepted} != EXPECTED:
        raise ValueError("reviewed source acceptance changed")
    # Duplicate biological fits retain their own source-row audit identity.
    for row in rows:
        if "repl. 2" in row["source_row"]:
            row["candidate_id"] += "-biological-repeat-2"
    evidence_names = ["PMC12727513-primary.xml", SI, "riff-exact-constructs.fasta",
        "riff-development-hits.tsv", "riff-development.log", "riff-pubchem-rac-methodol.json",
        "riff-image5.png", "riff-image7.png", "riff-diff-zenodo-metadata.json"]
    (SOURCE / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence_names:
        shutil.copyfile(PILOT / name, SOURCE / "raw" / name)
    with (SOURCE / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (SOURCE / "construct_sequences.fasta").write_text("".join(
        ">" + row["sequence_id"] + "\n" + queries[row["sequence_id"]] + "\n" for row in accepted), encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": queries[row["sequence_id"]],
        "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": SOURCE.name,
        "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"],
                "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
        for row in accepted]
    norm = SOURCE / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(row) + "\n" for row in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != len(EXPECTED):
        raise ValueError("normalized direct measurement count changed")
    audit = {"source_id": SOURCE.name, "audited_on": "2026-11-20",
        "method": "Primary DOCX table, translated source mutagenesis primers, explicit TEV scar and intact mass; pinned MMseqs2",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(SOURCE / "candidate_records.csv")},
        "accepted_records": len(accepted), "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
        "homology_hits_sha256": sha(PILOT / "riff-development-hits.tsv"),
        "search_query_sha256": sha(PILOT / "riff-exact-constructs.fasta"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence_names},
        "review_notes": {
            "biological_repeats": "First finite source fit per construct; no selecting the larger label or the passing repeat. RAD17 has no first-batch estimate; its finite repl.2 estimate was reviewed but fails the substrate-range gate.",
            "RAD29_Y120F": "Table S1 residue 120 is D; Table S9 instead lists Y124A. No guessed numbering or amino acid correction.",
            "RAD29_Y23F": "Source Table S9 lists Y23A, not Y23F. Held pending reconciliation.",
            "RAD13_RAD19": "Table/figure minor central-value discrepancies preserved; both already fail substrate-range gate.",
            "MBH": "Two global two-substrate fits are not admitted: maxima 32/6.4 mM do not reach 5x the corresponding reported Km values. They are not duplicated as two independent kcat labels.",
            "labels": "No predicted design activities, screening conversions, historical comparison enzymes or pKa-only efficiencies imported."},
        "predictions_permitted": False}
    (SOURCE / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE.name, "accepted": len(accepted), "reviewed_rows": len(rows)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    if args.prepare:
        print(json.dumps(prepare(), indent=2))
    else:
        main()
