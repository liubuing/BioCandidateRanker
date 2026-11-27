"""Curate one R75estA small-molecule initial-rate fit from the original campaign."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC13396203"
DOI = "10.3389/fmicb.2026.1870101"
KEY = "R75estA-NdeI-trim23-CLEHis6"


def main():
    article = ET.parse(PILOT / (PMC + "-primary.xml")).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original measurement license changed")
    text = " ".join(" ".join(article.itertext()).split())
    assertions = ["cleavage sites between residues 23–24", "NdeI (5′ end) and XhoI (3′ end)",
                  "in-frame fusion with a C-terminal hexa-histidine tag", "excluded from the synthesized DNA",
                  "0.2–2.8 mM", "Initial velocities", "50 mM HEPES", "20 nM", "every 20 s for 7 min"]
    if not all(value in text for value in assertions):
        raise ValueError("primary construct or kinetic method changed")
    if not re.search(r"p NP-C 8 0\.43\s*±\s*0\.07 10\.57\s*±\s*0\.49", text):
        raise ValueError("original C8 table row changed")
    native_record = SeqIO.read(PILOT / "r75-MGR6587169.gb", "genbank")
    native = str(native_record.seq)
    if native_record.id != "MGR6587169.1" or len(native) != 282 or native_record.annotations["organism"] != "Stutzerimonas sp. R75":
        raise ValueError("primary-declared native identity changed")
    source_feature = next(feature for feature in native_record.features if feature.type == "source")
    if source_feature.qualifiers["collection_date"] != ["2023-06"]:
        raise ValueError("source isolation chronology changed")
    vector = json.loads((PILOT / "r75-Novagen-pET22b-web-evidence.json").read_text(encoding="utf-8"))
    tail = str(Seq(vector["xhoI_through_His6_and_stop_coding_sequence"]).translate())
    if tail != "LEHHHHHH*" or vector["ndeI_start_coding_motif"] != "CATATG":
        raise ValueError("manufacturer coding-frame evidence changed")
    sequence = "M" + native[23:] + tail[:-1]
    if len(sequence) != 268 or not sequence.startswith("MAPLPDTPG"):
        raise ValueError("full cloned-chain reconstruction changed")
    if ProteinAnalysis(sequence).molar_extinction_coefficient()[1] != 47120:
        raise ValueError("full sequence disagrees with source theoretical extinction coefficient")
    if fasta(PILOT / "r75-exact-constructs.fasta") != {KEY: sequence}:
        raise ValueError("searched chain differs from source construct")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / "r75-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("homology version changed")
    if (PILOT / "r75-development-hits.tsv").read_text().strip():
        raise ValueError("complete measured construct has development hits")
    prop = json.loads((PILOT / "r75-pubchem-pnp-octanoate.json").read_text())["PropertyTable"]["Properties"][0]
    if prop["CID"] != 97416 or prop["InChIKey"] != "GGIDEJQGAZSTES-UHFFFAOYSA-N":
        raise ValueError("source small-molecule identity changed")
    date = article.find(".//article-meta/pub-date")
    first = "-".join((date.findtext("year"), date.findtext("month").zfill(2), date.findtext("day").zfill(2)))
    if first != "2026-07-10":
        raise ValueError("original online publication date changed")
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {"r75esta-table3-pnp-c8"})
    row = {"candidate_id": "r75esta-table3-pnp-c8", "sequence_id": KEY, "article_doi": DOI,
        "publication_date": first, "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
        "source_file": "raw/PMC13396203-primary.xml", "source_table": "Table3", "source_row": "pNP-C8",
        "organism": "Stutzerimonas sp. R75", "enzyme_identity": "R75estA; native282aa minus1-23; NdeI initiatorM; XhoI LEHHHHHH retained, total268aa",
        "substrate_name": "4-nitrophenyl octanoate", "substrate_pubchem_cid": prop["CID"],
        "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
        "endpoint": "kcat_s-1", "kcat_s-1": 10.57, "original_kcat_and_uncertainty": "10.57 +/-0.49 s^-1",
        "km_uM": 430, "original_km_and_uncertainty": "0.43 +/-0.07mM",
        "maximum_substrate_uM": 2800, "maximum_substrate_multiple_of_km": 2800 / 430,
        "saturation_evidence": "Original Methods2.9.3 explicit0.2-2.8mM C4/C8 series. OnlyC8 reaches5meanKm; C4 and C12 do not.",
        "assay_temperature_C": 30, "assay_pH": 8.0, "assay_enzyme_nM": 20,
        "assay_buffer": "50mM HEPES,pH8.0;0.5%w/v TritonX100;8%v/v acetonitrile",
        "initial_rate_method": "A410 every20s for7min, source explicitly fits initial velocities from triplicate measurements; pNP standard curve and enzyme-free blank",
        "construct_evidence": "Native GenBank version and organism match original clone accession. Primary states signal1-23 omitted from synthetic gene, NdeI/XhoI and in-frameHis6. Manufacturer coding-frame map resolvesM andLEHHHHHH; no pelB retained atNdeI. Theoretical extinction coefficient47120 matches source. Direct synthetic plasmidDNA/intactMS not supplied; no observed initiator removal assumed.",
        "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
    evidence = [PMC + "-primary.xml", "PMC13396203-Data_Sheet_1.PDF", "r75-MGR6587169.gb",
        "r75-Novagen-pET22b-web-evidence.json", "r75-construct-staging.json", "r75-exact-constructs.fasta",
        "r75-development-hits.tsv", "r75-development.log", "r75-pubchem-pnp-octanoate.json"]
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
        "source_dataset": source.name, "labels": {"log10_kcat": {"value": 10.57, "unit": "s^-1", "evidence": "direct",
            "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                "dataset_url": row["stable_record_url"], "license": row["license"]}}}}
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text(json.dumps(normalized) + "\n", encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 1:
        raise ValueError("normalized source contract rejected the measurement")
    audit = {"source_id": source.name, "audited_on": "2026-11-21",
        "method": "Original CC-BY experimental Table3, actual C8 numerical range, declared initial velocities, primary truncation/cloning plus manufacturer reading-frame/native accession, pinned exact-chain homology",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 1, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 1, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / "r75-exact-constructs.fasta"),
        "homology_hits_sha256": sha(PILOT / "r75-development-hits.tsv"),
        "evidence_sha256": {name: sha(PILOT / name) for name in evidence},
        "review_notes": {"scope": "One fully mapped small-molecule fit; polymer activities and reference database entries are not additional labels.",
            "excluded_range": {"C4": {"km_mM": 1.06, "max_mM": 2.8}, "C12": {"km_mM": .92, "max_mM": 2.4}},
            "construct": row["construct_evidence"],
            "acquisition": "Original supplementary acquisition succeeded after one read-timeout retry. Manufacturer PDF was readable via web reader, binary acquisition timed out twice; the saved evidence is explicitly a bounded web capture, not a claimed local PDF."},
        "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 1}))


if __name__ == "__main__":
    main()
