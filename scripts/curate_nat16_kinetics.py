"""Register one source-verified NAT16 limiting-kcat measurement; never score models."""
import csv
import hashlib
import json
import shutil
from pathlib import Path

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "artifacts/external/public-database-pilot-20261118"
SOURCE_ID = "strenda-HYQ0CA"
SOURCE = ROOT / "artifacts/external/temporal-absolute-kinetics" / SOURCE_ID


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    audit_file = PILOT / "nat16-source-audit.json"
    evidence = json.loads(audit_file.read_text(encoding="utf-8"))
    row = evidence["candidate"]
    if row["status"] != "source_evidence_ready_pending_global_integration":
        raise ValueError("source evidence is not ready")
    for name, expected in evidence["evidence_sha256"].items():
        if sha(PILOT / name) != expected:
            raise ValueError(f"source evidence changed: {name}")
    if any(h["hit_queries"] for h in evidence["homology"]):
        raise ValueError("unexpected homology hit")
    quality_rows = json.loads((ROOT / "artifacts/external/pool-quality-register-20261005/records.json").read_text(encoding="utf-8"))
    if row["article_doi"].lower() in {r["article_doi"].lower() for r in quality_rows}:
        raise ValueError("article already in historical pool")
    properties = json.loads((PILOT / "pubchem-6274.json").read_text(encoding="utf-8"))["PropertyTable"]["Properties"][0]
    smiles = properties.get("SMILES") or properties.get("IsomericSMILES")
    if not smiles:
        raise ValueError("official isomeric SMILES missing")
    SOURCE.mkdir(exist_ok=True)
    raw = SOURCE / "raw"
    raw.mkdir(exist_ok=True)
    for name in ("PMC12219266-primary.xml", "strenda-HYQ0CA-record.xml", "pubchem-6274.json", "nat16-source-audit.json"):
        shutil.copy2(PILOT / name, raw / name)
    shutil.copy2(PILOT / "nat16-exact-constructs.fasta", SOURCE / "construct_sequences.fasta")
    shutil.copy2(PILOT / "nat16-homology-hits.tsv", SOURCE / "homology_hits.tsv")
    normalized = {"schema_version": 1, "sequence": row["sequence"], "substrate_smiles": smiles,
                  "organism": "Homo sapiens", "ec": "2.3.1.33", "enzyme_type": "WT",
                  "candidate_id": row["candidate_id"], "substrate_name": "L-histidine",
                  "reaction": "acetyl-CoA + L-histidine -> CoA + N-acetyl-L-histidine",
                  "source_dataset": SOURCE_ID, "source_row": 0,
                  "labels": {"log10_kcat": {"value": row["kcat_s-1"], "unit": "s^-1", "evidence": "direct",
                             "provenance": {"article_doi": row["article_doi"], "dataset_doi": row["dataset_doi"],
                                            "source_cell": row["primary_source_cell"], "license": row["license"],
                                            "source_audit_sha256": sha(audit_file), "kinetic_model": row["kinetic_model"]}}}}
    normalized_path = SOURCE / "normalized-kinetics.jsonl"
    normalized_path.write_text(json.dumps(normalized) + "\n", encoding="utf-8")
    parsed = read_normalized_kinetics_jsonl(normalized_path)
    if len(parsed.records) != 1:
        raise ValueError("normalized contract did not yield exactly one measurement")
    candidate = {"candidate_id": row["candidate_id"], "article_doi": row["article_doi"],
                 "stable_record_url": "https://doi.org/" + row["dataset_doi"],
                 "source_file": "raw/PMC12219266-primary.xml", "source_table": "Table 1",
                 "source_cell": "kcat row, mean of three independent series", "organism": "Homo sapiens",
                 "enzyme_identity": "NAT16 / histidine N-acetyltransferase", "sequence_id": "NAT16_WT",
                 "accession": "Q8N8M0", "construct": "full 369-residue sequence plus direct C-terminal His6, deposited modifiedSequence",
                 "substrate_name": "L-histidine", "substrate_pubchem_cid": 6274,
                 "substrate_isomeric_smiles": smiles, "endpoint": "kcat_s-1", "kcat_s-1": row["kcat_s-1"],
                 "kcat_sd_s-1": 4.6, "error_type": "SD", "independent_series": 3,
                 "assay_pH": 7.5, "assay_temperature_C": 37, "enzyme_concentration_nM": 20,
                 "fit": row["kinetic_model"], "saturation_semantics": "limiting Vmax from two-substrate secondary plots; not fixed-cosubstrate apparent fits",
                 "selection_policy": "one reaction-level primary Table 1 estimate; duplicate XML nodes and two substrate parameter blocks not extra measurements",
                 "license": "CC-BY-4.0", "publication_date": row["first_publication_date"],
                 "status_at_normalization": "accepted_homology_cold_pool"}
    csv_path = SOURCE / "candidate_records.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(candidate), lineterminator="\n")
        writer.writeheader()
        writer.writerow(candidate)
    homology = {"source_id": SOURCE_ID, "audited_on": "2026-11-19", "article_doi": row["article_doi"],
                "method": "Pinned MMseqs2 easy-search on deposited exact chains; global linclust recorded separately",
                "mmseqs_version": evidence["homology"][0]["version"], "min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0,
                "development_target_sha256": evidence["homology"][0]["target_sha256"],
                "candidate_records": {"count": 1, "sha256": sha(csv_path)}, "accepted_records": 1,
                "construct_sequences_sha256": sha(SOURCE / "construct_sequences.fasta"),
                "homology_hits_sha256": sha(SOURCE / "homology_hits.tsv"), "exact_sequence_overlap": 0,
                "accepted_unique_sequences": 1, "accepted_unique_substrates": 1,
                "source_evidence_sha256": sha(audit_file), "normalized_contract_sha256": sha(normalized_path),
                "status": "accepted_homology_cold_pool", "predictions_permitted": False,
                "claim_boundary": "Source admission only; overall pool readiness requires quality-aware global audit"}
    (SOURCE / "homology-audit.json").write_text(json.dumps(homology, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source_id": SOURCE_ID, "admitted_source_records": 1, "normalized_contract_records": 1, "predictions_permitted": False}))


if __name__ == "__main__":
    main()
