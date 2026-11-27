"""Bind NagS kinetics to source cloning primers and the complete retained tag."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, reported_pair, sha

SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics/europepmc-PMC12680351"
DOI = "10.1371/journal.pbio.3003514"
TAG = "MGSSHHHHHHSSGLVPRGSH"


def validated_chains():
    native = str(next(SeqIO.parse(PILOT / "nags-primary-referenced-Q9K3V1.fasta", "fasta")).seq)
    pdb = MMCIF2Dict(PILOT / "9F7O-source-construct.cif")
    if native != "".join(pdb["_entity_poly.pdbx_seq_one_letter_code_can"][0].split()):
        raise ValueError("source PDB and reference sequence disagree")
    record = next(SeqIO.parse(PILOT / "nags-reference-gene-region.gb", "genbank"))
    feature = next(f for f in record.features if f.type == "CDS" and f.qualifiers.get("protein_id") == ["CAB95904.1"])
    gene = str(feature.extract(record.seq))
    if str(Seq(gene).translate()) != native + "*":
        raise ValueError("source coding region does not encode reference chain plus stop")
    # Source S2 reverse primer anneals across the native stop and its downstream
    # noncoding sequence. It preserves the stop, excluding extra C-terminal residues.
    oriented = str(record.seq.reverse_complement())
    start = len(record.seq) - int(feature.location.end)
    primer = "CCGGGGCACCGGGTGCGTTCA"
    if oriented[start + len(gene) - 3:start + len(gene) - 3 + len(primer)] != str(Seq(primer).reverse_complement()):
        raise ValueError("source reverse primer does not preserve the native stop")
    if not gene.startswith("ATGAGCGACCACAAGCCGGCC"):
        raise ValueError("source NdeI forward primer does not match native initiation")
    # The published pET-15b map resolves the 20 aa before the inserted NdeI ATG.
    tag_dna = "ATGGGCAGCAGCCATCATCATCATCATCACAGCAGCGGCCTGGTGCCGCGCGGCAGCCAT"
    if str(Seq(tag_dna).translate()) != TAG:
        raise ValueError("vector N-terminal translation changed")
    chains = {"nags-WT": TAG + native}
    primers = (PILOT / "PMC12680351-pbio.3003514.s016.txt").read_text(encoding="utf-8")
    for variant in ["S54A", "S91A"]:
        position = int(variant[1:-1]) - 1
        if native[position] != variant[0]:
            raise ValueError("variant reference residue mismatch")
        sequence = native[:position] + variant[-1] + native[position + 1:]
        forward = re.search("SCO4393-" + variant + r"-F\s+([ACGT]+)", primers)[1]
        matches = []
        for offset in range(3):
            coding = forward[offset:]
            peptide = str(Seq(coding[:len(coding) // 3 * 3]).translate())
            index = sequence.find(peptide)
            matches.append(index >= 0 and index <= position < index + len(peptide))
        if not any(matches):
            raise ValueError("source mutagenesis primer conflicts with reconstructed variant")
        chains["nags-" + variant] = TAG + sequence
    queries = fasta(PILOT / "batch4-metabolic-exact-constructs.fasta")
    if any(queries.get(key) != value for key, value in chains.items()):
        raise ValueError("homology queries differ from source-validated measured chains")
    return chains


def main():
    article = ET.parse(PILOT / "PMC12680351-primary.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("primary identity changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("primary measurement license not qualified")
    methods = " ".join("".join(article.find(".//sec[@id='sec021']").itertext()).split())
    if not all(s in methods for s in ["30 °C", "pH 7.4", "0–5 mM", "initial rate"]):
        raise ValueError("assay evidence changed")
    chains = validated_chains()
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "batch4-metabolic-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    hits = {line.split("\t")[0] for line in (PILOT / "batch4-metabolic-development-hits.tsv").read_text().splitlines() if line}
    properties = {p["CID"]: p for p in json.loads((PILOT / "nags-pubchem-substrates.json").read_text())["PropertyTable"]["Properties"]}
    substrates = {"GlcNAc-6P": (440996, "N-acetyl-D-glucosamine 6-phosphate"),
                  "ManNAc-6P": (11426583, "N-acetyl-D-mannosamine 6-phosphate")}
    rows = []
    for number, tr in enumerate(article.findall(".//table-wrap[@id='pbio.3003514.t001']//tbody/tr"), 1):
        cells = ["".join(c.itertext()) for c in tr]
        name, substrate = cells[:2]
        no_fit = cells[3] == "–"
        kcat, error = (None, None) if no_fit else reported_pair(cells[3])
        km = None if no_fit else reported_pair(cells[2])[0]
        key = "nags-WT" if name == "NagS" else "nags-" + name.replace("NagS-", "").rstrip("#")
        maximum = 6.67 if name == "NagA" else 5
        status = "excluded_no_kcat_reported" if no_fit else "excluded_substrate_maximum_below_5x_km"
        if not no_fit and maximum / km >= 5:
            if key not in chains:
                raise ValueError("passing measurement has no validated measured chain")
            status = "excluded_development_homology" if key in hits else "accepted_homology_cold_pool"
        cid, substrate_name = substrates.get(substrate, (None, substrate))
        prop = properties.get(cid, {})
        rows.append({"candidate_id": f"nags-table1-{number:02d}", "sequence_id": key,
            "article_doi": DOI, "publication_date": "2025-11-25",
            "stable_record_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12680351/",
            "source_file": "raw/PMC12680351-primary.xml", "source_table": "Table 1 / pbio.3003514.t001",
            "source_row": name + " / " + substrate, "organism": "Streptomyces coelicolor A3(2)",
            "substrate_name": substrate_name, "substrate_pubchem_cid": cid,
            "substrate_isomeric_smiles": prop.get("SMILES", ""), "endpoint": "kcat_s-1",
            "kcat_s-1": kcat, "kcat_error_s-1": error, "km_mM": km,
            "maximum_substrate_mM": maximum, "maximum_substrate_multiple_of_km": maximum / km if km else None,
            "assay_pH": 7.4, "assay_temperature_C": 30, "enzyme_concentration_nM": 220 if name != "NagA" else None,
            "construct_evidence": "Primary sec020; S2 NdeI/BamHI primers; complete retained pET-15b tag; Q9K3V1=CAB95904.1=9F7O core; native stop verified in genomic DNA",
            "license": "CC-BY-4.0", "status_at_normalization": status})
    accepted = [r for r in rows if r["status_at_normalization"] == "accepted_homology_cold_pool"]
    if {r["candidate_id"] for r in accepted} != {"nags-table1-01", "nags-table1-02", "nags-table1-04", "nags-table1-06"}:
        raise ValueError("reviewed measurement selection changed")
    evidence_names = ["PMC12680351-primary.xml", "PMC12680351-pbio.3003514.s016.pdf",
        "PMC12680351-pbio.3003514.s016.txt", "nags-reference-gene-region.gb", "nags-primary-referenced-Q9K3V1.fasta",
        "nags-reference-protein-metadata.json", "9F7O-source-construct.cif", "pet15b-published-map.pdf",
        "nags-pubchem-substrates.json", "batch4-metabolic-exact-constructs.fasta",
        "batch4-metabolic-development-hits.tsv", "batch4-metabolic-development.log"]
    (SOURCE / "raw").mkdir(parents=True, exist_ok=True)
    for name in evidence_names:
        shutil.copyfile(PILOT / name, SOURCE / "raw" / name)
    with (SOURCE / "candidate_records.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (SOURCE / "construct_sequences.fasta").write_text("".join(
        ">" + key + "\n" + sequence + "\n" for key, sequence in chains.items()), encoding="ascii")
    normalized = [{"schema_version": 1, "candidate_id": row["candidate_id"], "sequence": chains[row["sequence_id"]],
        "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
        "substrate_name": row["substrate_name"], "source_dataset": SOURCE.name,
        "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}} for row in accepted]
    norm = SOURCE / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 4:
        raise ValueError("normalized source count changed")
    audit = {"source_id": SOURCE.name, "audited_on": "2026-11-20",
        "method": "Primary table, explicit restriction sites, retained tag, source genomic DNA/native stop, mutagenesis primer translation and PDB reconciliation; pinned MMseqs2",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": len(rows), "sha256": sha(SOURCE / "candidate_records.csv")},
        "accepted_records": 4, "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "batch4-metabolic-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "batch4-metabolic-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence_names},
        "review_notes": "NagA and three additional finite NagS mutant fits fail the 5x range gate; four inactive mutants have no kcat estimate. Reference core alone is not the retained-tag assay chain.",
        "predictions_permitted": False}
    (SOURCE / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE.name, "accepted": 4, "reviewed": len(rows)}))


if __name__ == "__main__":
    main()
