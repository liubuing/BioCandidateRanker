"""Curate directly deposited ZenA and algal DHODH measurements against primary evidence."""
import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
POOL = ROOT / "artifacts/external/temporal-absolute-kinetics"
VERSION = "5d152c612b6ad2a56f657b7a02c127eceaea2a75"
# Transcribed from the visually checked primary Table 1 (all Km values in microM).
ZENA = [
    ("FZ8UUR", "AYJ13169", 2.924, .047, .34, 33, 8.2),
    ("EV7C7Q", "WP_007388500", 1.230, .054, 1.05, 37, 7.5),
    ("MENAFG", "YP_004810515", 2.156, .050, .52, 35, 7.5),
    ("06PWMQ", "AHH94730", 1.972, .079, 3.02, 35, 7.5),
    ("OIAVKX", "WP_003971353", .712, .037, 2.99, 45, 7.5),
    ("RNCAIZ", "WP_007530102", .169, .006, .14, 26, 7.5),
    ("J8BSD9", "YP_006808627", .007, .001, 11.33, 30, 7.5),
    ("SUPESX", "YP_001134273", .003, .000, 6.01, 45, 7.5),
    ("BTTRMN", "WP_007315861", .024, .004, 17.60, 20, 7.5),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta(path):
    rows, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            rows[name] = ""
        elif name:
            rows[name] += line.strip()
    return rows


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate_parameter(parameter):
    values = parameter.findall("value[@name='kcat']")
    if not values or len({tuple(sorted(v.attrib.items())) for v in values}) != 1:
        raise ValueError("conflicting or missing repeated kcat nodes")
    if values[0].get("unit") != "s-1":
        raise ValueError("unexpected kcat unit")
    return float(values[0].get("value")), len(values)-1


def saturation_status(maximum_uM, km_uM):
    return "source_qualified" if maximum_uM / km_uM >= 5 else "excluded_substrate_maximum_below_5x_km"


def main():
    target = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
    if sha(target) != "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9":
        raise ValueError("development target changed")
    log = (PILOT / "strenda-batch2-development.log").read_text(encoding="utf-8-sig")
    if re.search(r"MMseqs Version:\s+(\S+)", log)[1] != VERSION:
        raise ValueError("search version mismatch")
    hits_path = PILOT / "strenda-batch2-development-hits.tsv"
    hit_ids = {line.split("\t")[0] for line in hits_path.read_text().splitlines() if line}
    queries = fasta(PILOT / "strenda-batch2-exact-constructs.fasta")
    refs = {k.split(".")[0]: v for k, v in fasta(PILOT / "zena-genbank-references.fasta").items()}
    refs.update({k.split(".")[0]: v for k, v in fasta(PILOT / "zena-genbank-Scfl.fasta").items()})
    props = {v["CID"]: v for v in json.loads((PILOT / "pubchem-strenda-round2.json").read_text())["PropertyTable"]["Properties"]}
    groups = {"strenda-ZenA-2024": [], "strenda-V4LL20": []}
    corrections, duplicates, raw_xmls = [], 0, []
    for srn, accession, kcat, error, km, temperature, ph in ZENA:
        path = PILOT / f"strenda-{srn}-record.xml"
        raw_xmls.append(path.name)
        root = ET.parse(path).getroot()
        original = "".join(root.findtext(".//originalSequence").split())
        sequence = "".join(root.findtext(".//modifiedSequence").split())
        tag = "LEHHHHHH" if srn == "FZ8UUR" else "HHHHHH"
        if original != refs[accession] or sequence != original + tag or sequence != queries[srn]:
            raise ValueError(f"construct identity mismatch: {srn}")
        dataset = root.find("./datasets/dataset")
        parameter = dataset.find("./resultSet/kineticParameter")
        observed, repeated = validate_parameter(parameter)
        duplicates += repeated
        if observed != kcat:
            raise ValueError("deposited kcat differs from visually verified primary table")
        compound = dataset.find(".//smallCompound[@role='Substrate']")
        if compound.findtext("inchi") != props[5281576]["InChI"]:
            raise ValueError("substrate structure mismatch")
        km_value = parameter.find("value[@name='km']")
        if float(km_value.get("value")) != km:
            raise ValueError("Km numerical value differs from primary table")
        if km_value.get("unit") != "microM":
            if srn not in ("EV7C7Q", "OIAVKX") or km_value.get("unit") != "mM":
                raise ValueError("unreviewed Km unit conflict")
            corrections.append({"srn": srn, "field": "Km unit", "deposited": "mM", "primary": "microM", "evidence": "Primary Table 1, visually checked"})
        if srn == "RNCAIZ":
            corrections.append({"srn": srn, "field": "dataset name", "deposited": dataset.get("name"),
                                "primary": "ZenA_Rt", "evidence": "Primary Table 1 accession WP_007530102 and exact GenBank native sequence match"})
        concentration = compound.find("value[@name='concentration']")
        if concentration.get("unit") != "microM" or float(concentration.get("endValue")) != 31.41:
            raise ValueError("substrate concentration range changed")
        status = saturation_status(31.41, km)
        if srn in hit_ids:
            status = "excluded_development_homology"
        groups["strenda-ZenA-2024"].append({"candidate_id": "zena-" + srn, "sequence_id": srn,
            "article_doi": "10.1021/acscatal.4c00271", "publication_date": "2024-02-16",
            "stable_record_url": "https://doi.org/10.22011/strenda_db." + srn,
            "source_file": "raw/PMC10913051-primary.xml", "source_table": "Table 1", "source_row": accession,
            "organism": root.findtext("./protein/organism").strip(), "accession": accession,
            "substrate_name": "zearalenone", "substrate_pubchem_cid": 5281576,
            "substrate_isomeric_smiles": props[5281576]["SMILES"], "endpoint": "kcat_s-1", "kcat_s-1": kcat,
            "kcat_error_s-1": error, "error_type": "reported +/-; statistical type unspecified in primary table",
            "km_uM": km, "maximum_substrate_uM": 31.41, "maximum_substrate_multiple_of_km": 31.41/km,
            "saturation_threshold_multiple_of_km": 5, "saturation_evidence": "SI pp11-13, initial-rate substrate titration; Figure S4 for ZenA_Re",
            "assay_pH": ph, "assay_temperature_C": temperature, "license": "CC-BY-4.0",
            "status_at_normalization": "accepted_homology_cold_pool" if status == "source_qualified" else status})
    path = PILOT / "strenda-V4LL20-record.xml"
    raw_xmls.append(path.name)
    root = ET.parse(path).getroot()
    sequence = "".join(root.findtext(".//modifiedSequence").split())
    original = "".join(root.findtext(".//originalSequence").split())
    if sequence != "MHHHHHHHHGS" + original[20:] or sequence != queries["V4LL20"]:
        raise ValueError("algal DHODH construct differs from deposited truncation and tag")
    values = []
    for parameter in root.findall(".//kineticParameter"):
        value, repeated = validate_parameter(parameter)
        values.append(value)
        duplicates += repeated
    if values != [23, 23] or 100/8 < 5 or 1600/170 < 5:
        raise ValueError("algal primary fit/saturation changed")
    groups["strenda-V4LL20"].append({"candidate_id": "ehdhodh-V4LL20-DHO", "sequence_id": "V4LL20",
        "article_doi": "10.3389/fmicb.2023.1266972", "publication_date": "2023-10-06",
        "stable_record_url": "https://doi.org/10.22011/strenda_db.V4LL20",
        "source_file": "raw/PMC10587436-primary.xml", "source_table": "Table 1", "source_row": "E. huxleyi",
        "organism": "Emiliania huxleyi", "accession": "R1EHA9",
        "substrate_name": "L-dihydroorotate", "substrate_pubchem_cid": 439216,
        "substrate_isomeric_smiles": props[439216]["SMILES"], "endpoint": "kcat_s-1", "kcat_s-1": 23,
        "kcat_error_s-1": 1, "error_type": "SD of triplicate measurements", "km_uM": 170,
        "maximum_substrate_uM": 1600, "maximum_substrate_multiple_of_km": 1600/170,
        "cosubstrate": "decylubiquinone", "cosubstrate_pubchem_cid": 2971,
        "fixed_cosubstrate_uM": 100, "cosubstrate_km_uM": 8, "cosubstrate_saturation_multiple": 12.5,
        "assay_pH": 8, "assay_temperature_C": 22, "license": "CC-BY-4.0",
        "status_at_normalization": "excluded_development_homology" if "V4LL20" in hit_ids else "accepted_homology_cold_pool"})
    # Bind primary XML and table/method evidence before writing any admission.
    for name, doi in [("PMC10913051-primary.xml", "10.1021/acscatal.4c00271"), ("PMC10587436-primary.xml", "10.3389/fmicb.2023.1266972")]:
        article = ET.parse(PILOT / name).getroot()
        permissions = ET.tostring(article.find(".//permissions"), encoding="unicode")
        licensed = "creativecommons.org/licenses/by/4.0" in permissions
        if doi == "10.3389/fmicb.2023.1266972":
            publisher_metadata = json.loads((PILOT / "strenda-crossref-78b5b05aa5b6.json").read_text())["message"]
            licensed = (publisher_metadata["DOI"] == doi and "CC BY" in permissions and any(
                "creativecommons.org/licenses/by/4.0" in item.get("URL", "") for item in publisher_metadata.get("license", [])))
        if article.findtext(".//article-id[@pub-id-type='doi']") != doi or not licensed:
            raise ValueError("primary identity or license mismatch")
    evidence_names = raw_xmls + ["PMC10913051-primary.xml", "PMC10587436-primary.xml", "cs4c00271_si_001.pdf",
        "cs4c00271_0013.jpg", "zena-genbank-references.fasta", "zena-genbank-Scfl.fasta", "pubchem-strenda-round2.json",
        "strenda-batch2-exact-constructs.fasta", "strenda-batch2-development-hits.tsv", "strenda-batch2-development.log",
        "strenda-crossref-78b5b05aa5b6.json"]
    summary = {"source_counts": {}, "corrections": corrections, "identical_xml_nodes_removed": duplicates,
               "evidence_sha256": {n: sha(PILOT/n) for n in evidence_names}, "predictions_permitted": False,
               "shared_fit_policy": "Algal Table 1 reports one reaction-level kcat; do not duplicate across two substrate blocks",
               "non_kcat_exclusions": ["51MV7V", "BRMZSC", "ASPJEC", "BSBTCL"]}
    for source_id, rows in groups.items():
        source = POOL / source_id
        (source / "raw").mkdir(parents=True, exist_ok=True)
        accepted = [row for row in rows if row["status_at_normalization"] == "accepted_homology_cold_pool"]
        for name in evidence_names:
            shutil.copy2(PILOT/name, source / "raw" / name)
        ids = {r["sequence_id"] for r in rows}
        (source / "construct_sequences.fasta").write_text("".join(f">{i}\n{queries[i]}\n" for i in sorted(ids)), encoding="ascii")
        write_csv(source / "candidate_records.csv", rows)
        normalized = []
        for row in accepted:
            normalized.append({"schema_version": 1, "candidate_id": row["candidate_id"],
                "sequence": queries[row["sequence_id"]], "substrate_smiles": row["substrate_isomeric_smiles"],
                "organism": row["organism"], "substrate_name": row["substrate_name"], "source_dataset": source_id,
                "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
                    "provenance": {"article_doi": row["article_doi"], "source_table": row["source_table"],
                                   "source_row": row["source_row"], "dataset_url": row["stable_record_url"], "license": row["license"]}}}})
        norm = source / "normalized-kinetics.jsonl"
        norm.write_text("".join(json.dumps(row)+"\n" for row in normalized), encoding="utf-8")
        if len(read_normalized_kinetics_jsonl(norm).records) != len(accepted):
            raise ValueError("normalized contract count mismatch")
        audit = {"source_id": source_id, "audited_on": "2026-11-19", "method": "Pinned MMseqs2 easy-search; direct primary and STRENDA record reconciliation",
            "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
            "development_target_sha256": sha(target), "candidate_records": {"count": len(rows), "sha256": sha(source/'candidate_records.csv')},
            "accepted_records": len(accepted), "construct_sequences_sha256": sha(source/'construct_sequences.fasta'),
            "homology_hits_sha256": sha(hits_path), "search_query_sha256": sha(PILOT/'strenda-batch2-exact-constructs.fasta'),
            "predictions_permitted": False, "claim_boundary": "Source admission; final counts depend on quality-aware global audit"}
        (source/'homology-audit.json').write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")
        summary["source_counts"][source_id] = {"candidates": len(rows), "accepted": len(accepted), "excluded": len(rows)-len(accepted)}
    (PILOT/'strenda-batch2-source-audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({"source_counts": summary["source_counts"], "duplicate_nodes_removed": duplicates},indent=2))


if __name__ == "__main__":
    main()
