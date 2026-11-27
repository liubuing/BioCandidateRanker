"""Curate new GcL measurements with processed-chain numbering and figure-specific ranges."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC11423328"
DOI = "10.1021/jacsau.4c00404"
VARIANTS = ("D122N", "Y223F", "A157G", "A157S", "I237M", "G156P")
# Highest experimental points, visually checked in SI Figures S3-S8. These are
# not generic solubility limits or the upper border of every plot axis.
MAXIMA = {
    "D122N": (1000, 500, 100, 50, 2000),
    "Y223F": (1000, 1000, 1000, 1000, 1000),
    "A157G": (1000, 300, 500, 200, 2000),
    "A157S": (1000, 300, 500, 200, 2000),
    "I237M": (1000, 300, 500, 200, 2000),
    "G156P": (2000, 1000, 1000, 1000, 2000),
}
EXPECTED = {
    ("D122N", "C4"), ("D122N", "C6"), ("D122N", "C8"), ("D122N", "C10"),
    ("Y223F", "C6"), ("A157G", "C8"), ("A157G", "C10"),
    ("A157S", "C6"), ("A157S", "C8"), ("A157S", "C10"),
    ("I237M", "C6"), ("I237M", "C8"), ("I237M", "C10"),
    ("G156P", "C8"), ("G156P", "C10"),
}
PRIMERS = {
    "D122N": ("CACATCTGCACCTGAACCATGCGGGTTGC", "GCAACCCGCATGGTTCAGGTGCAGATGTG"),
    "Y223F": ("AGTGATGCCATCTTTACGGCCGAA", "TTCGGCCGTAAAGATGGCATCACT"),
}


def text(node):
    return " ".join(" ".join(node.itertext()).split())


def pdb_sequence(code):
    data = MMCIF2Dict(PILOT / f"gcl-{code}.cif")
    if data["_struct_ref.pdbx_db_accession"] != ["A0A023DFE8"]:
        raise ValueError("GcL reference accession changed")
    return "".join(data["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())


def source_chains():
    expressed = pdb_sequence("6N9I")
    prefix = "WSHPQFEKENLYFQ"
    if not expressed.startswith(prefix + "SMANVIKAR") or len(expressed) != 297:
        raise ValueError("source full construct or TEV junction changed")
    parent = expressed[len(prefix):]  # Explicit ENLYFQ|S: retain S before native M.
    queries = {}
    for variant in VARIANTS:
        before, position, after = re.fullmatch(r"([A-Z])(\d+)([A-Z])", variant).groups()
        position = int(position)
        if parent[position - 1] != before:
            raise ValueError("variant reference residue disagrees with the processed chain")
        chain = parent[:position - 1] + after + parent[position:]
        for primer, reverse in zip(PRIMERS.get(variant, ()), (False, True)):
            nucleotide = str(Seq(primer).reverse_complement()) if reverse else primer
            matches = []
            for frame in range(3):
                coding = nucleotide[frame:]
                peptide = str(Seq(coding[:len(coding) // 3 * 3]).translate())
                start = chain.find(peptide)
                matches.append(len(peptide) >= 7 and start >= 0
                               and start <= position - 1 < start + len(peptide))
            if not any(matches):
                raise ValueError("source primer does not span and encode the reported mutation")
        queries["gcl-" + variant] = chain
    for code, variant in (("9B2I", "G156P"), ("9B2J", "I237M")):
        if pdb_sequence(code)[len(prefix):] != queries["gcl-" + variant]:
            raise ValueError("variant disagrees with independently deposited full construct")
    # 9B2L omits the first eight processed residues. It corroborates its
    # overlapping sequence; it must not truncate the full assayed D122N chain.
    if pdb_sequence("9B2L") != queries["gcl-D122N"][8:]:
        raise ValueError("D122N deposited overlap disagrees with primer-validated construct")
    return queries


def main():
    article = ET.parse(PILOT / "PMC11423328-primary.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("source DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("primary measurement license is not qualified")
    if not all(s in text(article.find(".//sec[@id='sec4.4']")) for s in
               ("initial rates", "25 °C", "pH 8.3", "0.2 mM CoCl")):
        raise ValueError("source initial-rate assay conditions changed")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    chains = source_chains()
    if chains != fasta(PILOT / "gcl-exact-constructs.fasta"):
        raise ValueError("homology queries differ from processed source chains")
    log = (PILOT / "gcl-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    hits = {line.split("\t")[0] for line in (PILOT / "gcl-development-hits.tsv").read_text().splitlines() if line}
    properties = {f"C{n}": json.loads((PILOT / f"gcl-pubchem-C{n}-HSL.json").read_text())
                  ["PropertyTable"]["Properties"][0] for n in (4, 6, 8, 10)}
    for n, prop in properties.items():
        carbons = int(n[1:]) + 4
        if prop["MolecularFormula"] != f"C{carbons}H{2 * carbons - 3}NO3" or "@" not in prop["SMILES"]:
            raise ValueError("substrate length or source-defined L stereochemistry changed")
    rows, variant = [], None
    table = article.find(".//table-wrap[@id='tbl1']/table/tbody")
    for index, source_row in enumerate(table.findall("tr"), 1):
        cells = [text(c) for c in source_row.findall("td")]
        if len(cells) == 8:
            variant, cells = cells[0].split()[0], cells[1:]
        if len(cells) != 7 or variant not in {"WT", *VARIANTS}:
            raise ValueError("source Table 1 layout changed")
        substrate, original_kcat, _, original_km = cells[:4]
        kcat = None if original_kcat == "ND" else reported_pair(original_kcat)[0]
        km = None if original_km == "ND" else reported_pair(original_km)[0]
        maximum = MAXIMA[variant][("C4", "C6", "C8", "C10", "Paraoxon").index(substrate)] if variant != "WT" else None
        status = "accepted_homology_cold_pool"
        if variant == "WT":
            status = "excluded_reused_2019_measurements"
        elif kcat is None:
            status = "excluded_efficiency_only_no_limiting_kcat"
        elif km is None or maximum / km < 5:
            status = "excluded_substrate_maximum_below_5x_km"
        elif "gcl-" + variant in hits:
            status = "excluded_development_homology"
        prop = properties.get(substrate, {})
        rows.append({
            "candidate_id": f"gcl-{variant}-{substrate}", "sequence_id": "gcl-" + variant,
            "article_doi": DOI, "publication_date": "2024-08-23",
            "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11423328/",
            "source_file": "raw/PMC11423328-primary.xml", "source_table": "Table 1",
            "source_xml_row_index": index, "source_row": variant + "/" + substrate,
            "organism": "Parageobacillus caldoxylosilyticus; expressed in Escherichia coli",
            "enzyme_identity": "GcL " + variant,
            "substrate_name": ("N-" + {"C4": "butyryl", "C6": "hexanoyl", "C8": "octanoyl", "C10": "decanoyl"}[substrate]
                               + "-L-homoserine lactone") if substrate in properties else "paraoxon-ethyl",
            "substrate_pubchem_cid": prop.get("CID"), "substrate_isomeric_smiles": prop.get("SMILES"),
            "substrate_inchikey": prop.get("InChIKey"), "endpoint": "kcat_s-1",
            "kcat_s-1": kcat, "original_kcat_and_uncertainty": original_kcat,
            "km_uM": km, "original_km_and_uncertainty": original_km,
            "maximum_substrate_uM": maximum,
            "maximum_substrate_multiple_of_km": maximum / km if maximum is not None and km else None,
            "range_evidence": f"SI Figure S{VARIANTS.index(variant) + 3}, PDF p{VARIANTS.index(variant) + 11}; last experimental points visually checked" if variant != "WT" else "historical WT, not reimported",
            "assay_temperature_C": 25, "assay_pH": 8.3 if substrate in properties else 8.0,
            "assay_buffer": "2.5 mM bicine, 150 mM NaCl, 0.2 mM CoCl2, 0.25 mM m-cresol purple, 0.5% DMSO" if substrate in properties else "see primary sec4.4; excluded range",
            "fit_model": "Michaelis-Menten" if kcat is not None else "linear efficiency only",
            "construct_processing": "TEV ENLYFQ|S leaves S + 282-aa native core; variant numbers refer to this 283-aa chain",
            "license": "CC-BY-4.0", "status_at_normalization": status,
        })
    accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
    if {(r["enzyme_identity"].split()[1], r["source_row"].split("/")[1]) for r in accepted} != EXPECTED:
        raise ValueError("reviewed source selection changed")
    evidence = ["PMC11423328-primary.xml", "gcl-au4c00404_si_001.pdf", "gcl-exact-constructs.fasta",
                "gcl-development-hits.tsv", "gcl-development.log"]
    evidence += [f"gcl-{code}.cif" for code in ("6N9I", "9B2I", "9B2J", "9B2L")]
    evidence += [f"gcl-pubchem-C{n}-HSL.json" for n in (4, 6, 8, 10)]
    evidence += [f"gcl-si-p{n}.png" for n in range(11, 17)]
    (SOURCE / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence:
        shutil.copyfile(PILOT / name, SOURCE / "raw" / name)
    with (SOURCE / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (SOURCE / "construct_sequences.fasta").write_text("".join(
        ">" + k + "\n" + v + "\n" for k, v in chains.items()), encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"],
        "sequence": chains[row["sequence_id"]], "substrate_smiles": row["substrate_isomeric_smiles"],
        "organism": row["organism"], "substrate_name": row["substrate_name"], "source_dataset": SOURCE.name,
        "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": "Table 1", "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
        for row in accepted]
    norm = SOURCE / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 15:
        raise ValueError("normalized measurement count changed")
    audit = {"source_id": SOURCE.name, "audited_on": "2026-11-20",
        "method": "Primary Table 1; explicit retained TEV S; full parent and variant PDB chains; source primers; SI S3-S8 ranges; pinned MMseqs2",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(SOURCE / "candidate_records.csv")},
        "accepted_records": len(accepted), "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "gcl-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "gcl-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {
            "numbering": "Retain the TEV S. Applying D122N etc. directly to the 282-aa UniProt sequence would target the wrong residue.",
            "D122N_PDB": "9B2L omits eight N-terminal processed residues; only its overlap corroborates the chain. The full assay chain comes from parent, primers, and shared processing, not trimming to crystal coordinates.",
            "Figure_S8": "Caption names A157G but all five plot titles name G156P and match Table 1's G156P estimates; source caption discrepancy preserved.",
            "actual_maximum": "A157S/C10's last data point is 200 uM; the axis ends at 250 uM. Other points checked individually. Excluded I237M/C4 has 1000/218=4.59, despite being close to five.",
            "historical_and_nonkcat": "WT values explicitly reused from 2019 are not new. Efficiency-only regressions, EVB/MD predictions and fixed-condition activity are not labels."},
        "predictions_permitted": False}
    (SOURCE / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE.name, "reviewed_table_rows": len(rows), "accepted": len(accepted)}))


if __name__ == "__main__":
    main()
