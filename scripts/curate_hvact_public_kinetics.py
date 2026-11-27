"""Curate two source-condition HvACT fits, retaining their apparent scope."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import fitz
from Bio import SeqIO
from Bio.Seq import Seq

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC13170813"
DOI = "10.5511/plantbiotechnology.25.1209a"
KEY = "HvACT-2HS1-thrombin-GSH-source467"
PRIMARY = "batch21-PMC13170813-primary.xml"
SI = "batch21-PMC13170813-SI.pdf"
NATIVE = "batch21-HvACT-LC877952.gb"
QUERY = "batch21-HvACT-complete-constructs.fasta"
SEARCH_QUERY = "batch21-complete-constructs.fasta"
HITS = "batch21-development-hits.tsv"
LOG = "batch21-development.log"
STAGING = "batch21-HvACT-staging.json"
MAP = "pet28a-published-map.pdf"
FP = "CGCGCGGCAGCCATATGGAGGTCGCTAGCTCACC"
RP = "GTCATGCTAGCCATATCATGCATGGAGATCATCG"
PINNED = {
    PRIMARY: "fcb23212ce098b6c805d68b27da4d9ac5b5b9f439d09590369c2755d49b1ed6d",
    SI: "2e9c671884d3882d85ba995eeb9ac91911e5e9e3f7d08dd204dc9697c42ab411",
    NATIVE: "9b142324f614fe6005ec94b72abd5f58097b5ac02d4704f2f6263cf8edc82992",
    QUERY: "4ea7fa2a4dcc86e76be933b01126211dddecfb0d6358bb93c26010a4fdb75a53",
    MAP: "c501f1ee1782c321c5e267ec89135c5d177801ebdcf47f76a8ff34644f8e967a",
    "pet28a-map-p1.png": "ad0ea894e1013406ada1c7a684e3299a383d992ed89ccec8852fd86cf32d121c",
    "batch21-HvACT-SI-p14.png": "c376d2f11597d291042fe75a45306ca6671acc8cf510fffe639f18b19ebee87b",
    "batch21-HvACT-SI-p15.png": "02e38145db8ffb089c8d9b86b99623bc8dff569eadae3b3a0705f9e069f7c78e",
}
# One agmatine-varied block per source condition; no reciprocal-block duplicates.
SPECS = (
    ("HvACT-2HS1-Table1-agmatine", "table1", "Table1", "FigS7C", "67", "1.1", "30", "1.3", "12", 40, 8.5),
    ("HvACT-2HS1-Table2-agmatine", "table2", "Table2", "FigS8C", "8.7", "0.34", "24", "2.1", "6.5", 25, 7.5),
)


def text(node):
    return " ".join("".join(node.itertext()).split())


def validated_source():
    """Read original evidence only; this function never writes canonical data."""
    for name, digest in PINNED.items():
        if sha(PILOT / name) != digest:
            raise ValueError("source evidence changed: " + name)
    article = ET.parse(PILOT / PRIMARY).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("original primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original measurement license changed")
    date = article.find(".//article-meta/pub-date")
    first = "-".join((date.findtext("year"), date.findtext("month").zfill(2), date.findtext("day").zfill(2)))
    if first != "2026-03-25":
        raise ValueError("original publication date changed")
    sections = {text(section.find("title")): text(section) for section in article.findall(".//sec")
                if section.find("title") is not None}
    cloning = sections["Cloning of HvACT-2HS1 cDNA"]
    for item in ("NdeI site of the pET28a vector", "In-Fusion HD Cloning Kit", "LC877952"):
        if item not in cloning:
            raise ValueError("source-specific cloning context changed: " + item)
    purification = sections["Expression and purification of recombinant HvACT-2HS1"]
    for item in ("digested with thrombin", "for 3 days to remove the His-tag", "His-tag-free recombinant enzyme",
                 "flowthrough and wash fractions were combined", "DEAE-Toyopearl"):
        if item not in purification:
            raise ValueError("actual source tag removal/processing evidence changed: " + item)
    method = sections["Enzyme assay"]
    for item in ("20 min at 40°C", "100 mM Tris-HCl buffer (pH 8.5)",
                 "enzyme concentration and reaction time were adjusted to ensure that the reaction proceeded linearly",
                 "100 µM p-coumaroyl-CoA as the fixed acyl donor", "2–200 µM agmatine",
                 "20 min at 25°C in 100 mM Tris-HCl (pH 7.5)"):
        if item not in method:
            raise ValueError("original rate/range/condition evidence changed: " + item)
    full = text(article)
    if "Apparent Km and kcat values" not in full or "SEM: error in data fitting" not in full:
        raise ValueError("source apparent parameter scope or nonlinear-fit SEM definition changed")
    with fitz.open(PILOT / SI) as doc:
        primers = text_from_pdf = " ".join(doc[5].get_text().split())
        s7 = " ".join(doc[13].get_text().split())
        s8 = " ".join(doc[14].get_text().split())
    if FP not in primers or RP not in primers or "Supplementary Table S4" not in text_from_pdf:
        raise ValueError("source-specific insertion primer evidence changed")
    if "Supplementary Figure S7" not in s7 or "Supplementary Figure S8" not in s8:
        raise ValueError("source exact-condition concentration panels changed")
    # Numeric maxima are directly read from original S7C/S8C graphics, hash-pinned above.
    native_record = SeqIO.read(PILOT / NATIVE, "genbank")
    cds = next(feature for feature in native_record.features if feature.type == "CDS")
    native = cds.qualifiers["translation"][0]
    dna = str(cds.extract(native_record.seq))
    if (native_record.id != "LC877952.1" or cds.qualifiers["protein_id"] != ["BGG97212.1"]
            or len(native) != 467 or len(dna) != 1404 or dna[-3:] != "TGA"
            or str(Seq(dna).translate()) != native + "*"):
        raise ValueError("original full native CDS or encoded stop changed")
    if not FP.endswith(dna[:20]) or str(Seq(RP[-19:]).reverse_complement()) != dna[-19:]:
        raise ValueError("source primers no longer match complete CDS termini including native stop")
    with fitz.open(PILOT / MAP) as doc:
        vector = doc[0].get_text()
    context = "GCGGCCTGGTGCCGCGCGGCAGCCATATGGCTAGCATGACTGGTGGACAGCAAATGGGTCGCGGATCCGAATTCG"
    if "pET-28a(+)" not in vector or "thrombin site" not in vector or context not in vector:
        raise ValueError("vendor-published exact pET28a NdeI/cleavage context changed")
    if FP[:-20] + dna[:3] not in context or str(Seq(RP[:-19]).reverse_complement()) not in context:
        raise ValueError("source In-Fusion overlaps differ from the exact published vector NdeI context")
    # Original pET28a LVPR|GSHM, actual thrombin removal, and NdeI insert give GSH+native.
    sequence = "GSH" + native
    if len(sequence) != 470 or fasta(PILOT / QUERY) != {KEY: sequence}:
        raise ValueError("actual post-thrombin chain changed")
    if fasta(PILOT / SEARCH_QUERY).get(KEY) != sequence:
        raise ValueError("pinned search did not contain this actual measured full chain")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / LOG).read_text(encoding="utf-8-sig")
    version = re.search(r"MMseqs Version:\s+(\S+)", log)
    if (version is None or version[1] != VERSION
            or "--min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --threads 2" not in log
            or SEARCH_QUERY not in log or (PILOT / HITS).read_text().strip()):
        raise ValueError("actual-chain pinned cold audit failed")
    props = []
    for filename, cid, inchikey in (
        ("batch21-pubchem-agmatine.json", 199, "QYPPJABKJHAVHS-UHFFFAOYSA-N"),
        ("batch21-pubchem-p-coumaroyl-CoA.json", 6440013, "DMZOKBALNZWDKI-MATMFAIHSA-N"),
    ):
        prop = json.loads((PILOT / filename).read_text())["PropertyTable"]["Properties"][0]
        if prop["CID"] != cid or prop["InChIKey"] != inchikey:
            raise ValueError("defined source reaction participant structure changed")
        props.append(prop)
    for _, table_id, _, _, kcat, err, km, km_err, paired_km, _, _ in SPECS:
        table = article.find(f'.//table-wrap[@id="{table_id}"]')
        rows = [[text(cell) for cell in row.findall("td")] for row in table.findall(".//tr")]
        acceptor = next(row for row in rows if row and row[0] == "Agmatineb")
        donor = next(row for row in rows if row and row[0] == "p-Coumaroyl-CoAa")
        if acceptor[1:3] != [km + "±" + km_err, kcat + "±" + err] or not donor[1].startswith(paired_km + "±"):
            raise ValueError("source same-reaction parameter strings changed")
        if 200 / float(km) < 5 or 100 / float(paired_km) < 5:
            raise ValueError("actual varied/fixed partner fails operational5meanKm")
    return sequence, props


def main():
    sequence, (prop, donor) = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {spec[0] for spec in SPECS})
    rows, normalized = [], []
    for candidate, _, table, panel, kcat, err, km, km_err, donor_km, temperature, ph in SPECS:
        row = {"candidate_id": candidate, "sequence_id": KEY, "article_doi": DOI,
            "publication_date": "2026-03-25", "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
            "source_file": "raw/" + PRIMARY, "source_table": table, "source_row": "HvACT-2HS1 / agmatine acyl-acceptor block",
            "organism": "Hordeum vulgare subsp. vulgare cv. Betzes", "enzyme_identity": "HvACT-2HS1; LC877952.1 native467aa plus post-thrombin GSH, total470aa",
            "substrate_name": "agmatine", "substrate_pubchem_cid": prop["CID"], "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
            "fixed_substrate": "p-coumaroyl-CoA", "fixed_substrate_pubchem_cid": donor["CID"], "fixed_substrate_isomeric_smiles": donor["SMILES"], "fixed_substrate_concentration_uM": 100,
            "endpoint": "kcat_s-1", "kcat_s-1": kcat, "kcat_unit": "s^-1", "kcat_sem_s-1": err, "km_uM": km, "km_sem_uM": km_err,
            "original_kcat_and_uncertainty": kcat + " ± " + err + " s^-1", "error_type": "SEM of nonlinear Michaelis-Menten fit as defined by authors; not SEM of biological replicates",
            "kinetic_parameter_scope": "Authors call Km/kcat apparent at the reported fixed partner concentration. Retained under the pool's >=5 published meanKm operational gate; not reinterpreted as a global infinite-two-substrate limiting constant.",
            "maximum_substrate_uM": 200, "maximum_substrate_multiple_of_km": 200 / float(km), "fixed_partner_km_uM": donor_km, "fixed_partner_multiple_of_km": 100 / float(donor_km),
            "saturation_evidence": "Original Methods agmatine2-200uM; original" + panel + " highest actual point200uM. FixedpCA100uM checked with same-reaction/condition pCA-Km in same table, not another acceptor/donor reaction.",
            "assay_temperature_C": temperature, "assay_pH": ph, "assay_buffer": "100mM Tris-HCl", "assay_duration_as_reported": "20min, with enzyme concentration and reaction time adjusted by authors to ensure linear progress",
            "assay_enzyme_concentration_as_reported": "20uL appropriately diluted enzyme solution in100uL total; final protein concentration not separately given; author kcat reused, no curator denominator reconstruction",
            "initial_rate_method": "Original Methods explicitly adjusts enzyme concentration and reaction time for linear progress; acid quench and HPLC product quantification. No raw-time trace or independent depletion verification claimed.",
            "construct_evidence": "Primary explicitly reports actual3-day thrombin digestion followed by secondTALON flowthrough and DEAE. Source NdeI In-Fusion primers match full LC877952.1 CDS termini/stop and published pET28a NdeI overlap; source-matched LVPR|GSHM cleavage leaves GSH+native. No C-terminal tag because nativeTGA retained.",
            "vector_evidence_limit": "GeneUniversal vendor-published pET-28a(+) map with exact matching NdeI overlaps; not claimed to be directly downloaded originalNovagen map. Original manufacturer PDF previously403 and not retried.",
            "condition_identity": f"{temperature}C|pH{ph}|Tris100mM|fixedpCA100uM", "replicate_scope": "Same measured construct under two distinct source assay conditions; not independent biological batches",
            "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
        rows.append(row)
        normalized.append({"schema_version": 1, "candidate_id": candidate, "sequence": sequence,
            "substrate_smiles": prop["SMILES"], "organism": row["organism"], "substrate_name": "agmatine", "source_dataset": source.name,
            "labels": {"log10_kcat": {"value": float(kcat), "unit": "s^-1", "evidence": "direct",
                "provenance": {"article_doi": DOI, "source_table": table, "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}})
    evidence = [*PINNED, SEARCH_QUERY, HITS, LOG, STAGING,
                "batch21-pubchem-agmatine.json", "batch21-pubchem-p-coumaroyl-CoA.json", "pet28a-published-map.pdf.receipt.json"]
    (source / "raw").mkdir(parents=True, exist_ok=True)
    for filename in evidence:
        shutil.copyfile(PILOT / filename, source / "raw" / filename)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (source / "construct_sequences.fasta").write_text(">" + KEY + "\n" + sequence + "\n", encoding="ascii")
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(record) + "\n" for record in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 2:
        raise ValueError("normalized direct kinetic source contract rejected")
    audit = {"source_id": source.name, "audited_on": "2026-11-21", "method": "OriginalCCBY apparent directkcat at two distinct source conditions, explicit linear progress, same-reaction fixed/varied5meanKm, actual post-thrombin source CDS/primer/vector chain, pinned cold search",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0, "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 2, "sha256": sha(source / "candidate_records.csv")}, "accepted_records": 2,
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"), "search_query_sha256": sha(PILOT / SEARCH_QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": {filename: sha(PILOT / filename) for filename in evidence},
        "review_notes": {"apparent_scope": rows[0]["kinetic_parameter_scope"], "error_definition": rows[0]["error_type"], "conditions": rows[0]["replicate_scope"],
            "excluded": "Table2 HvACT-2HL1 values are explicitly from2018 and are not new labels. Reciprocal donor blocks are not additional labels. Feruloyl reaction's agmatine saturation is not inferred from pCA reaction; putrescine variedmax fails5Km.",
            "processing": rows[0]["construct_evidence"], "vector": rows[0]["vector_evidence_limit"], "global_admission": "Root performs subsequent global family-cap/dedup and formal admission."}, "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 2}))


if __name__ == "__main__":
    main()
