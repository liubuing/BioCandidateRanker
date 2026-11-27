"""Version six existing CM/CDT fits with source-observed minus-M assay chains.

Read-only validation never creates the accepted source. Main requires the six old
identities already held in the current operational quality manifest. These are
six restored representations of existing measurements, with zero fresh fits.
"""
import csv
import hashlib
import json
import re
import runpy
import shutil
import xml.etree.ElementTree as ET

import fitz

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PARENT = "europepmc-PMC10520331"
SOURCE_ID = "europepmc-PMC10520331-processing-requalified-20261124"
DOI = "10.1016/j.jbc.2023.105161"
PARENT_DIR = ROOT / "artifacts/external/temporal-absolute-kinetics" / PARENT
SELECTED_IDS = (
    "cm-cdt-003", "cm-cdt-004", "cm-cdt-009", "cm-cdt-010",
    "cm-cdt-011", "cm-cdt-012",
)
STAGING = "batch60-inherited-setB-CM-processing-staging.json"
QUERY = "batch60-inherited-setB-CM-processing-queries.fasta"
RECEIPT = "batch60-CM-processing-development-search-receipt.json"
HITS = "batch60-CM-processing-development-hits.tsv"
LOG = "batch60-CM-processing-development.log"
REVIEW = "batch60-inherited-setB-review.json"
INDEPENDENT = "batch60-CM-independent-parent-check.json"
PINNED = {
    PARENT_DIR / "candidate_records.csv": "ddc7e81c659f7d54d148a4101e7266049f401d3765d058c3781abfedddfddaf6",
    PARENT_DIR / "construct_sequences.fasta": "4d0fe0f414d7ad07b510af5838a00c8b9bbed9e716b5e78ac597868b09528119",
    PARENT_DIR / "raw/mmc1.pdf": "3dd7440e5869076b8b840817ba21534837b547e77f4d6609d5f48a1cb8a14a00",
    PARENT_DIR / "raw/PMC10520331-fullText.xml": "b0c4f0da4ea9240b5c7eac26fa9bea4e9d256cae8dfde51abe5e5232b86fba54",
    PARENT_DIR / "homology-audit.json": "ef83781adeb0a191b114d529cdf8398a9c298dd6dad860506262501bd35c237b",
    PILOT / STAGING: "6c8e181814ab3b8a7d87f66098ca6ab71d8225d6384152a800dc761108072172",
    PILOT / QUERY: "e4715eb771638bcd1ff1a772f7912775300c8f7d34e8b55b901276961e2013c0",
    PILOT / RECEIPT: "e6236459a7dbab28b3c284edf98b55a68f6733a4c098e7a7f9bb1c44201aa6a4",
    PILOT / HITS: "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    PILOT / LOG: "a482e85a03fef69663c195a01d172adfb01e472e4b3cdde197e97ad3284d3434",
    PILOT / REVIEW: "d7e3d7fb28e1611118c37b1e4834315b922d3a810c90e94eeec53d91ab328751",
    PILOT / INDEPENDENT: "2bd0ee87df19958e90b3db84950c64c2f3db551ef1d8d7800fcef6ca29c8d43b",
    ROOT / "scripts/curate_cm_cdt_kinetics.py": "eb75bb4266c9af7f0515a8e8c050ae9f7e46d55fcab2d38e2e3fcefee97a19ff",
}
EXPECTED = {
    "cm-cdt-003": ("CM", "6.8", "0.7", "6.3", "3.9"),
    "cm-cdt-004": ("CDT", "32.0", "8.4", "16.6", "2.5"),
    "cm-cdt-009": ("CM", "19.5", "0.2", "3.0", "0.8"),
    "cm-cdt-010": ("CDT", "24.9", "2.0", "14.6", "3.1"),
    "cm-cdt-011": ("CM", "26.3", "1.4", "3.2", "0.0"),
    "cm-cdt-012": ("CDT", "41.8", "3.5", "18.1", "1.7"),
}
PARAMETERS = ("catalytic_activity", "kcat_s-1", "kcat_sd_s-1", "km_uM", "km_sd_uM")


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def compact(value):
    return " ".join(value.split())


def validated_source():
    """Check scientific evidence and return three chains/six rows, without writes."""
    for path, digest in PINNED.items():
        if sha(path) != digest:
            raise ValueError("source evidence changed: " + str(path))
    review = load(PILOT / REVIEW)
    # Pinned reviewed raw evidence includes the three PDB sequence crosschecks
    # used by the read-only algebra helper. Mutable live controls are not inputs.
    for item in review["inputs"]:
        if sha(ROOT / item["path"]) != item["sha256"]:
            raise ValueError("review-bound evidence changed: " + item["path"])
    reviewed = {r["candidate_id"]: r for r in review["records"] if r["source_id"] == PARENT}
    if any(reviewed[c]["status"] != "pending_specific_evidence" for c in SELECTED_IDS):
        raise ValueError("old-identity processing disposition changed")
    article = ET.parse(PARENT_DIR / "raw/PMC10520331-fullText.xml").getroot()
    if article.findtext(".//article-id[@pub-id-type='doi']") != DOI:
        raise ValueError("original measurement DOI changed")
    permission = ET.tostring(article.find(".//permissions"), encoding="unicode")
    if "creativecommons.org/licenses/by/4.0" not in permission:
        raise ValueError("measurement license is not CC-BY-4.0")
    date = article.find(".//article-meta/pub-date[@pub-type='epub']")
    published = "-".join((date.findtext("year"), date.findtext("month").zfill(2), date.findtext("day").zfill(2)))
    if published != "2023-08-14":
        raise ValueError("original first electronic publication changed")
    method = compact(" ".join(article.find(".//sec[@id='sec3.6']").itertext()))
    for assertion in ("Six different substrate concentrations ranging from 2.5 to 100", "four time points between 0 to 4", "v init", "spontaneous background", "two independently prepared biological replicates"):
        if assertion not in method:
            raise ValueError("direct source initial-rate method changed: " + assertion)
    purification = compact(" ".join(article.find(".//sec[@id='sec3.4']").itertext()))
    if "Bradford assay" not in purification or "electrospray ionization mass spectrometry" not in purification:
        raise ValueError("assayed enzyme concentration/processing evidence changed")
    with fitz.open(PARENT_DIR / "raw/mmc1.pdf") as doc:
        ms = compact(doc[31].get_text())
        assay = compact(doc[7].get_text() + " " + doc[8].get_text())
        ranges = compact(doc[32].get_text())
    for assertion in ("*ScCMCDT 45825.5 45694.7b", "*DsCDTCM 44157.9 44026.0b", "*MpCDTCM 44530.4 44399.7b", "cleavage of the N- terminal Met residue (-131.0 Da)"):
        if assertion not in ms:
            raise ValueError("original actual-sample MS evidence changed: " + assertion)
    for assertion in ("substrate turnover below 25%", "50 mM potassium phosphate, pH 7.5", "0.1 mg/mL BSA", "200 µL", "vinit", "0.5 mm quartz cuvettes"):
        if assertion not in assay:
            raise ValueError("assay evidence changed: " + assertion)
    for assertion in ("A1 2.5", "B1 5", "C1 10", "D1 25", "E1 50", "F1 100", "*ScCMCDT 2.5 2.5", "*DsCDTCM 2.5 2.5", "*MpCDTCM 2.5 2.5"):
        if assertion not in ranges:
            raise ValueError("original actual series/enzyme table changed: " + assertion)
    parentcheck = load(PILOT / INDEPENDENT)
    if (parentcheck["result"] != "VALID_PROCESSING_RECONSTRUCTION_AND_PINNED_SEARCH_PROPOSAL"
            or set(parentcheck["six_requalified_old_ids"]) != set(SELECTED_IDS)
            or parentcheck["concrete_scientific_doubts_found_for_processing_proposal"]):
        raise ValueError("independent processing review does not support the proposal")
    # The source-specific DNA/primer/MS interpretation above and independent
    # report supply science; the old helper supplies translation algebra only.
    helper = runpy.run_path(str(ROOT / "scripts/curate_cm_cdt_kinetics.py"), run_name="cm_processing_readonly_helpers")
    encoded, _ = helper["build_sequences"]()
    old = fasta(PARENT_DIR / "construct_sequences.fasta")
    if {key: value["sequence"] for key, value in encoded.items()} != old:
        raise ValueError("source DNA/primers no longer reproduce the old encoded chains")
    staging = load(PILOT / STAGING)
    staged = {r["old_sequence_id"]: r for r in staging["records"]}
    full_query = fasta(PILOT / QUERY)
    if len(full_query) != 4:
        raise ValueError("processed companion query set changed")
    receipt = load(PILOT / RECEIPT)
    if (receipt["returncode"] != 0 or receipt["version_returncode"] != 0
            or receipt["query_count"] != 4 or receipt["development_hit_rows"] != 0
            or receipt["mmseqs_version"] != VERSION or receipt["target_sha256"] != TARGET_SHA):
        raise ValueError("processed-chain actual frozen search did not pass")
    for key, name in (("query_sha256", QUERY), ("staging_sha256", STAGING), ("hits_sha256", HITS), ("log_sha256", LOG)):
        if receipt[key] != sha(PILOT / name):
            raise ValueError("search receipt pin mismatch: " + key)
    if receipt["original_fasta_sha256"] != sha(PARENT_DIR / "construct_sequences.fasta"):
        raise ValueError("search receipt parent mismatch")
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("frozen development target changed")
    # MMseqs ASCII diagnostics share the captured log with a Windows-encoded
    # process footer. Latin-1 preserves every byte for the ASCII checks below;
    # the original bytes are independently bound by receipt SHA above.
    log = (PILOT / LOG).read_bytes().decode("latin-1")
    match = re.search(r"MMseqs Version:\s+(\S+)", log)
    if match is None or match[1] != VERSION or "--min-seq-id 0.3 -c 0.8 --cov-mode 0" not in log:
        raise ValueError("actual search version/parameters changed")
    if (PILOT / HITS).read_bytes():
        raise ValueError("actual complete processed chain has development hits")
    for old_id, item in staged.items():
        key = item["new_query_sequence_id"]
        if not old[old_id].startswith("M") or full_query[key] != old[old_id][1:]:
            raise ValueError("query is not exactly the evidenced single-M processing")
        if item["new_sequence"] != full_query[key] or not full_query[key].endswith("LEHHHHHH"):
            raise ValueError("actual retained C-terminal junction changed")
        if receipt["query_lengths"][key] != len(full_query[key]):
            raise ValueError("search query length pin mismatch")
    with (PARENT_DIR / "candidate_records.csv").open(encoding="utf-8-sig", newline="") as handle:
        parentrows = {r["candidate_id"]: r for r in csv.DictReader(handle)}
    # Read the six direct Table1 parameter cells, not the coupled row values.
    direct_cells = []
    for tr in article.findall(".//table-wrap[@id='tbl1']//tr"):
        cells = [compact("".join(c.itertext())) for c in tr]
        if cells and cells[0] in {"CM", "CDT"}:
            direct_cells.append(cells)
    rows, normalized, chains = [], [], {}
    for cid in SELECTED_IDS:
        parent = parentrows[cid]
        if tuple(parent[k] for k in PARAMETERS) != EXPECTED[cid] or parent != reviewed[cid]["original_source_row"]:
            raise ValueError("original source parameter/condition strings changed: " + cid)
        kc = parent["kcat_s-1"] + " ± " + parent["kcat_sd_s-1"]
        km = parent["km_uM"] + " ± " + parent["km_sd_uM"]
        if not any(cells[0] == parent["catalytic_activity"] and any(cells[i:i+2] == [kc, km] for i in (1, 4)) for cells in direct_cells):
            raise ValueError("direct original Table1 parameter cells do not match: " + cid)
        if float(parent["maximum_substrate_uM"]) < 5 * float(parent["km_uM"]):
            raise ValueError("actual own-substrate maximum fails five times mean Km")
        if parent["substrate_range_uM"] != "2.5,5,10,25,50,100" or parent["enzyme_concentration_nM"] != "2.5":
            raise ValueError("source-specific actual series or enzyme amount changed")
        key = staged[parent["sequence_id"]]["new_query_sequence_id"]
        chains[key] = full_query[key]
        row = dict(parent)
        row["sequence_id"] = key
        row.update(requalifies_source_id=PARENT, parent_candidate_id=cid,
                   measurement_identity_scope="Existing direct Table1 measurement, processed-chain version restoration; zero fresh measurements.",
                   publication_date=published, stable_record_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC10520331/",
                   source_file="raw/PMC10520331-fullText.xml", source_row=parent["source_cell"],
                   substrate_name=parent["variable_substrate"], kcat_unit="s^-1", license="CC-BY-4.0",
                   actual_chain_length_aa=len(chains[key]), actual_processing="Source TableS3 p32 explicit footnoteb: initiator-M removed; all other residues and LEHHHHHH retained.",
                   construct_evidence="Original SI FigS2 DNA and actual cytoplasmic cloning primers pp3-8; actual sample ESI-MS TableS3 p32, source-specific single minus-M observation.",
                   kinetic_source_evidence="Primary Table1 direct separate CM/CDT cells and Methods sec3.6; SI S-8/S-9 initial slopes, <25% turnover and TableS4 S-33 actual range/enzyme amount.",
                   reaction_stoichiometry_note="CM: chorismate to prephenate; chemical acid readout conversion occurs after quench. CDT: prephenate to phenylpyruvate+CO2+H2O. One readout product per turnover; old reaction string preserved.",
                   independence_note="CM and CDT are separate chemical reactions of each same construct; neither sequential coupled CM+CDT fits nor duplicate WT comparator cells are included.")
        if any(row[k] != v for k, v in parent.items() if k != "sequence_id"):
            raise ValueError("an original source field was modified")
        rows.append(row)
        normalized.append({"schema_version": 1, "candidate_id": cid, "sequence": chains[key],
                           "substrate_smiles": row["substrate_isomeric_smiles"], "organism": row["organism"],
                           "substrate_name": row["substrate_name"], "source_dataset": SOURCE_ID,
                           "labels": {"log10_kcat": {"value": float(row["kcat_s-1"]), "unit": "s^-1", "evidence": "direct",
                               "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                                   "dataset_url": row["stable_record_url"], "license": row["license"],
                                   "requalifies_source_id": PARENT, "parent_candidate_id": cid}}}})
    if len(chains) != 3 or len(rows) != 6 or len(normalized) != 6:
        raise ValueError("expected three actual chains and six existing measurements")
    return chains, rows, normalized


def validated_parent_holds():
    """Refuse main until all six old identities are held, with no active doubles."""
    worklist = ROOT / "artifacts/data-pool-management/worklist.json"
    state = load(worklist)
    manifest_path = (ROOT / state["quality_manifest"]).resolve()
    allowed = (ROOT / "artifacts/data-pool-management/quality-manifests").resolve()
    payload_digest = hashlib.sha256(manifest_path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
    if manifest_path.parent != allowed or manifest_path.stem != payload_digest:
        raise ValueError("current quality manifest is not content-addressed operational evidence")
    manifest = load(manifest_path)
    if manifest.get("schema_version") != 1 or manifest.get("predictions_permitted") is not False or "preview_quality_review" in manifest:
        raise ValueError("quality manifest is not an operational non-preview snapshot")
    wanted = {(PARENT, c) for c in SELECTED_IDS}
    held = [r for r in manifest["held"] if (r["source_id"], r["candidate_id"]) in wanted]
    if len(held) != 6 or {(r["source_id"], r["candidate_id"]) for r in held} != wanted or any(not r.get("reasons") for r in held):
        raise ValueError("all six historical processing representations must already be formally held")
    if wanted & {(r["source_id"], r["candidate_id"]) for r in manifest["carry_forward"]}:
        raise ValueError("old identities remain active; refuse duplicate source version")
    parentpath = (PARENT_DIR / "candidate_records.csv").relative_to(ROOT).as_posix()
    bound = [r for r in manifest["source_tables"] if r["path"] == parentpath]
    if len(bound) != 1 or bound[0]["sha256"] != sha(PARENT_DIR / "candidate_records.csv"):
        raise ValueError("quality manifest does not bind unchanged historical CM/CDT rows")
    for item in manifest["inputs"]:
        if sha(ROOT / item["path"]) != item["sha256"]:
            raise ValueError("quality-manifest input changed; regenerate worklist first")
    return worklist, manifest_path


def main():
    chains, rows, normalized = validated_source()
    worklist, manifest = validated_parent_holds()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / SOURCE_ID
    guard_source_destination(source, set(SELECTED_IDS))
    if source.exists():
        raise ValueError("version source already exists; preserve immutable evidence")
    evidence = {
        "PMC10520331-fullText.xml": PARENT_DIR / "raw/PMC10520331-fullText.xml",
        "mmc1.pdf": PARENT_DIR / "raw/mmc1.pdf",
        "pubchem-chorismate.json": PARENT_DIR / "raw/pubchem-chorismate.json",
        "pubchem-prephenate.json": PARENT_DIR / "raw/pubchem-prephenate.json",
        "historical-candidate_records.csv": PARENT_DIR / "candidate_records.csv",
        "historical-construct_sequences.fasta": PARENT_DIR / "construct_sequences.fasta",
        "historical-homology-audit.json": PARENT_DIR / "homology-audit.json",
        STAGING: PILOT / STAGING, QUERY: PILOT / QUERY, RECEIPT: PILOT / RECEIPT,
        HITS: PILOT / HITS, LOG: PILOT / LOG, REVIEW: PILOT / REVIEW,
        INDEPENDENT: PILOT / INDEPENDENT,
        "parent-worklist.json": worklist, "parent-quality-manifest.json": manifest,
    }
    # No accepted-source writes occur until every source and parent-hold guard passes.
    (source / "raw").mkdir(parents=True)
    for name, original in evidence.items():
        shutil.copyfile(original, source / "raw" / name)
    with (source / "candidate_records.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (source / "construct_sequences.fasta").write_text("".join(">" + key + "\n" + seq + "\n" for key, seq in chains.items()), encoding="ascii")
    norm = source / "normalized-kinetics.jsonl"
    norm.write_text("".join(json.dumps(r) + "\n" for r in normalized), encoding="utf-8")
    if len(read_normalized_kinetics_jsonl(norm).records) != 6:
        raise ValueError("normalized source contract rejected the six restored direct labels")
    audit = {
        "source_id": SOURCE_ID, "audited_on": "2026-11-24", "requalifies_source_id": PARENT,
        "parent_candidate_ids": list(SELECTED_IDS), "fresh_experimental_measurements": 0,
        "measurement_identity": "Six original direct Table1 fits restored with source-observed processing; no new experimental measurements. Old source is unchanged and held.",
        "method": "Original DNA/cloning/ESI-MS/kinetic-table scientific review and independently checked processing; actual pinned four-query frozen search includes these three chains plus known-mixed Jb companion as evidence only.",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA, "accepted_records": 6, "accepted_unique_sequences": 3,
        "search_query_count": 4, "development_hit_rows": 0,
        "candidate_records": {"count": 6, "sha256": sha(source / "candidate_records.csv")},
        "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "search_receipt_sha256": sha(PILOT / RECEIPT),
        "evidence_sha256": {name: sha(original) for name, original in evidence.items()},
        "parent_quality_manifest": manifest.relative_to(ROOT).as_posix(), "parent_quality_manifest_sha256": sha(manifest),
        "review_notes": {"values": "All original source CSV fields are copied as exact strings except sequence_id. Numeric loader receives original linear s^-1 kcat and performs log10 itself.",
                         "separate_reactions": rows[0]["independence_note"],
                         "source_stoichiometry": rows[0]["reaction_stoichiometry_note"],
                         "Jb019": "Known +/-M preparation stays under old confirmed identity, counted once; fourth query is companion evidence only.",
                         "global_admission": "Root must run separate current global cap, identity and admission finalization after creating this version."},
        "predictions_permitted": False,
    }
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": SOURCE_ID, "accepted": 6, "requalifies": PARENT, "fresh_experimental_measurements": 0}))


if __name__ == "__main__":
    main()
