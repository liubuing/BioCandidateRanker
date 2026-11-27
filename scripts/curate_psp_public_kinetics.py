"""Curate PSP measurements, binding clone-site and theoretical-mass evidence across papers."""
import argparse
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

TAG = "MGSSHHHHHHSSGLVPRGSH"
VARIANTS = ("WT", "N133S", "R27S", "D32G", "R27S/D32G")


def text(node):
    return " ".join(" ".join(node.itertext()).split())


def source_chains():
    reference = next(SeqIO.parse(PILOT / "psp-P78330-reference.fasta", "fasta"))
    core = str(reference.seq)
    if reference.id.split("|")[1] != "P78330" or len(core) != 225:
        raise ValueError("source human PSP reference changed")
    construction = ET.parse(PILOT / "psp-construct-reference-PMC8229081.xml").getroot()
    construction_text = text(construction)
    if not all(x in construction_text for x in ("NdeI/BamHI", "pET28a", "N-terminal His")):
        raise ValueError("documented clone sites and retained N-terminal tag changed")
    primary = ET.parse(PILOT / "PMC11139964-primary.xml").getroot()
    if "theoretical mass of 54.3 kDa" not in text(primary) or "contains 225 amino acids" not in text(primary):
        raise ValueError("independent full-length and recombinant theoretical-mass evidence changed")
    result = {}
    for variant in VARIANTS:
        sequence = core
        if variant != "WT":
            for substitution in variant.split("/"):
                before, position, after = re.fullmatch(r"([A-Z])(\d+)([A-Z])", substitution).groups()
                position = int(position)
                if sequence[position - 1] != before:
                    raise ValueError("PSP variant disagrees with source native numbering")
                sequence = sequence[:position - 1] + after + sequence[position:]
        result["psp-" + variant.replace("/", "-")] = TAG + sequence
    # The tag is fixed by the documented NdeI clone, not chosen to fit a mass.
    # Native 225-aa core + this tag reproduces BOTH reported 54.3-kDa dimer
    # masses. Unmodified core or extra downstream vector residues do not.
    for variant in ("WT", "N133S"):
        mass = ProteinAnalysis(result["psp-" + variant]).molecular_weight()
        if round(2 * mass / 1000, 1) != 54.3:
            raise ValueError("declared recombinant theoretical mass does not identify this complete chain")
    return result


def prepare():
    chains = source_chains()
    (PILOT / "psp-exact-constructs.fasta").write_text("".join(
        ">" + k + "\n" + v + "\n" for k, v in chains.items()), encoding="ascii")
    return {"query_chains": len(chains), "lengths": sorted({len(x) for x in chains.values()})}


def main():
    chains = source_chains()
    if chains != fasta(PILOT / "psp-exact-constructs.fasta"):
        raise ValueError("homology queries differ from resolved PSP constructs")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "psp-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    hits = {line.split("\t")[0] for line in (PILOT / "psp-development-hits.tsv").read_text().splitlines() if line}
    prop = json.loads((PILOT / "psp-pubchem-phospho-L-serine.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 68841 or prop["InChIKey"] != "BZQFBWGGLXLEPQ-REOHCLBHSA-N":
        raise ValueError("source L-O-phosphoserine identity changed")
    old_method = ET.parse(PILOT / "psp-construct-reference-PMC8229081.xml").getroot()
    if "L-OPS (L- O -phosphoserine)" not in text(old_method):
        raise ValueError("inherited assay substrate stereochemistry changed")
    cases = (("PMC11139964", "10.1038/s41598-024-63164-y", "2024-05-30"),
             ("PMC12443467", "10.1111/febs.70169", "2025-07-18"))
    for pmc, doi, date in cases:
        article = ET.parse(PILOT / f"{pmc}-primary.xml").getroot()
        if article.findtext(".//article-id[@pub-id-type='doi']") != doi:
            raise ValueError("source DOI changed")
        if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
            raise ValueError("primary measurement license not qualified")
        tables = article.findall(".//table-wrap")
        if pmc == "PMC11139964":
            table = next(t for t in tables if "Kinetic parameters of wild-type and Asn133Ser PSP" in text(t))
            parameters = {}
            for tr in table.findall(".//tr"):
                cells = [text(c) for c in tr if c.tag in {"td", "th"}]
                if cells:
                    parameters[cells[0].replace(" ", "").lower()] = cells[1:]
            kcats = next(v for k, v in parameters.items() if k.startswith("kcat(s"))
            kms = next(v for k, v in parameters.items() if k.startswith("km("))
            measurements = list(zip(("WT", "N133S"), kcats, kms))
            table_name = "Table 1"
        else:
            table = article.find(".//table-wrap[@id='febs70169-tbl-0002']")
            measurements = []
            for tr in table.findall(".//tr"):
                cells = [text(c) for c in tr if c.tag in {"td", "th"}]
                if cells and cells[0] in ("wt", "R27S", "D32G", "R27S/D32G"):
                    measurements.append(("WT" if cells[0] == "wt" else cells[0], cells[2], cells[3]))
            table_name = "Table 2"
        rows = []
        for variant, original_kcat, original_km in measurements:
            value, _ = reported_pair(original_kcat)
            km, _ = reported_pair(original_km)
            key = "psp-" + variant.replace("/", "-")
            status = "accepted_homology_cold_pool"
            if pmc == "PMC12443467" and variant == "WT":
                status = "excluded_earlier_same_condition_WT_estimate_retained"
            elif 600 / km < 5:
                status = "excluded_substrate_maximum_below_5x_km"
            elif key in hits:
                status = "excluded_development_homology"
            rows.append({"candidate_id": key + "-L-OPS-" + date, "sequence_id": key,
                "article_doi": doi, "publication_date": date,
                "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/",
                "source_file": "raw/" + pmc + "-primary.xml", "source_table": table_name,
                "source_row": variant, "organism": "Homo sapiens; expressed in Escherichia coli",
                "enzyme_identity": "Human PSP " + variant, "substrate_name": "L-O-phosphoserine",
                "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"],
                "substrate_inchikey": prop["InChIKey"], "endpoint": "kcat_s-1", "kcat_s-1": value,
                "original_kcat_and_uncertainty": original_kcat, "km_uM": km,
                "original_km_and_uncertainty": original_km, "minimum_substrate_uM": 10,
                "maximum_substrate_uM": 600, "maximum_substrate_multiple_of_km": 600 / km,
                "assay_temperature_C": 37, "assay_pH": 7,
                "assay_buffer": "50 mM HEPES, 100 mM KCl, 3 mM MgCl2",
                "assay_enzyme_nM": 12.5 if pmc == "PMC11139964" else 12 if variant in ("WT", "R27S") else 180,
                "initial_rate_method": "SAT-coupled L-serine consumption; 430 mU SAT, 170 uM acetyl-CoA, 0.5 mM DTNB; eps412=14100 M-1 cm-1",
                "construct_resolution": "Documented NdeI/BamHI pET28a: fixed N20 His-tag + full 225-aa P78330; recombinant 54.3-kDa theoretical dimer excludes extra downstream vector residues",
                "calculated_measured_chain_mass_Da": ProteinAnalysis(chains[key]).molecular_weight(),
                "variant_numbering": "native 225-aa reference, excluding N20 tag", "license": "CC-BY-4.0",
                "status_at_normalization": status})
        accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
        expected = {"WT", "N133S"} if pmc == "PMC11139964" else {"R27S", "D32G", "R27S/D32G"}
        if {r["source_row"] for r in accepted} != expected:
            raise ValueError("reviewed source acceptance changed")
        source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + pmc)
        evidence = [pmc + "-primary.xml", "PMC11139964-primary.xml", "psp-construct-reference-PMC8229081.xml",
                    "psp-P78330-reference.fasta", "psp-pubchem-phospho-L-serine.json", "pet28a-published-map.pdf",
                    "psp-exact-constructs.fasta", "psp-development-hits.tsv", "psp-development.log"]
        evidence = list(dict.fromkeys(evidence))
        (source / "raw").mkdir(parents=True, exist_ok=True)
        for name in evidence:
            shutil.copyfile(PILOT / name, source / "raw" / name)
        with (source / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        keys = dict.fromkeys(r["sequence_id"] for r in accepted)
        (source / "construct_sequences.fasta").write_text("".join(
            ">" + k + "\n" + chains[k] + "\n" for k in keys), encoding="ascii")
        normalized = [{"schema_version": 1, "candidate_id": r["candidate_id"], "sequence": chains[r["sequence_id"]],
            "substrate_smiles": r["substrate_isomeric_smiles"], "organism": r["organism"],
            "substrate_name": r["substrate_name"], "source_dataset": source.name,
            "labels": {"log10_kcat": {"value": r["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
                "provenance": {"article_doi": doi, "source_table": table_name, "source_row": r["source_row"],
                    "dataset_url": r["stable_record_url"], "license": r["license"]}}}} for r in accepted]
        norm = source / "normalized-kinetics.jsonl"
        norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
        if len(read_normalized_kinetics_jsonl(norm).records) != len(expected):
            raise ValueError("normalized PSP count changed")
        audit = {"source_id": source.name, "audited_on": "2026-11-21",
            "method": "Primary tables, NdeI clone sites + native sequence + independently declared recombinant theoretical dimer mass; pinned MMseqs2",
            "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
            "development_target_sha256": TARGET_SHA,
            "candidate_records": {"count": len(rows), "sha256": sha(source / "candidate_records.csv")},
            "accepted_records": len(accepted), "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
            "search_query_sha256": sha(PILOT / "psp-exact-constructs.fasta"),
            "homology_hits_sha256": sha(PILOT / "psp-development-hits.tsv"),
            "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
            "review_notes": {"mass_evidence": "Reported 54.3 kDa is THEORETICAL dimer mass, not an intact-MS observation; source native 225 aa + documented N20 matches for WT and N133S. SEC apparent mass is not used to choose or trim a chain.",
                "WT_overlap": "Retain the earlier 2024 WT estimate once. The 2025 WT reference/repeat is not a new independent entry; its different Km uncertainty remains in its source CSV.",
                "substrate": "L-OPS explicitly defined in the inherited 2021 assay; no 2021 pre-cutoff labels imported.",
                "denominator": "Reported kcat retained; no doubling for a dimer. Specific activity is consistent with a polypeptide denominator."},
            "predictions_permitted": False}
        (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({"source": source.name, "accepted": len(accepted), "reviewed_rows": len(rows)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    print(json.dumps(prepare())) if args.prepare else main()
