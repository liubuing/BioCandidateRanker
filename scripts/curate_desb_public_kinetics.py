"""Curate two desB monoester initial-rate fits; preserve source metal ambiguity."""
import csv
import json
import re
import shutil
import xml.etree.ElementTree as ET

import fitz
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from biocandidate.data.normalized_kinetics import read_normalized_kinetics_jsonl
from curate_gh2_public_kinetics import PILOT, ROOT, TARGET_SHA, VERSION, fasta, sha
from public_kinetics_source_guard import guard_source_destination

PMC = "PMC13131597"
DOI = "10.64898/2026.04.23.720277"
KEY = "desB-source-TableS5-tandemStrep"
PRIMARY = "new-sources-agent-PMC13131597-primary.xml"
SI = "new-sources-agent-deva-media-1.pdf"
FIGURE = "new-sources-agent-deva-fig4.webp"
FIGURE_SHA = "279cbf18af59c6db8d495faf7a4d678b45ebba684b0ea297857db0907cf399e3"
FIGURE_READING = "new-sources-agent-deva-figure4-reading.json"
CROSSREF = "new-sources-agent-deva-crossref.json"
QUERY = "new-sources-agent-deva-exact-constructs.fasta"
HITS = "new-sources-agent-deva-development-hits.tsv"
LOG = "new-sources-agent-deva-development.log"
CHEMICAL_FILES = ("new-sources-agent-pubchem-MUP.json", "new-sources-agent-pubchem-DiFMUP.json")
MEASUREMENTS = (
    ("desB-Figure4H-4MUP", "H", "4-methylumbelliferyl phosphate", 65118,
     "BCHIXGBGRHLSBE-UHFFFAOYSA-N", 0.00038, 0.000005, 0.29, 0.12, 3.2),
    ("desB-Figure4I-DiFMUP", "I", "6,8-difluoro-4-methylumbelliferyl phosphate", 2786976,
     "DZANYXOTJVLAEE-UHFFFAOYSA-N", 0.00040, 0.000005, 0.26, 0.14, 4.0),
)
METAL_LIMITATION = (
    "Original SI pp19-20 simultaneously states Zn sulfate stock500nM, final4uM, and[E]:[Zn]=1:2; "
    "these conflict with each other and the stated2uL stock/100uL reaction. All three original "
    "statements are retained; actual supplemental Zn concentration is unresolved. No numerical "
    "correction, metal-occupancy correction, or assertion of fully occupied kinetic preparations. "
    "Zn is an enzyme-bound catalytic cofactor, not a stoichiometric chemical cosubstrate. "
    "Source matched enzyme-free buffer+Zn backgrounds control free-metal hydrolysis. "
    "Protein250nM stock10uL/100uL gives independently resolved25nM enzyme denominator."
)


def compact(text):
    return " ".join(text.split())


def validated_source():
    """Check original evidence only; this function never writes canonical files."""
    article = ET.parse(PILOT / PRIMARY).getroot()
    if article.findtext('.//article-id[@pub-id-type="doi"]') != DOI:
        raise ValueError("primary DOI changed")
    if "creativecommons.org/licenses/by/4.0" not in ET.tostring(article.find(".//permissions"), encoding="unicode"):
        raise ValueError("original preprint measurement license changed")
    date = article.find(".//article-meta/pub-date")
    version_date = "-".join((date.findtext("year"), date.findtext("month").zfill(2), date.findtext("day").zfill(2)))
    if version_date != "2026-06-18":
        raise ValueError("archived primary evidence-version date changed")
    metadata = json.loads((PILOT / CROSSREF).read_text(encoding="utf-8"))["message"]
    if metadata["DOI"] != DOI or metadata["posted"]["date-parts"] != [[2026, 4, 24]]:
        raise ValueError("official original-work first-publication metadata changed")
    if not any(x["URL"].rstrip("/").endswith("creativecommons.org/licenses/by/4.0") for x in metadata["license"]):
        raise ValueError("official original-work measurement license changed")
    with fitz.open(PILOT / SI) as doc:
        pages = [compact(page.get_text()) for page in doc]
        table = doc[58].get_text()
    match = re.search(r"desB\s+([A-Z\s]+?)desC", table)
    if match is None:
        raise ValueError("original TableS5 complete desB sequence not found")
    sequence = "".join(match[1].split())
    if (len(sequence) != 218 or not sequence.startswith("MRLWGHFH")
            or not sequence.endswith("ARSAWSHPQFEKSAWSHPQFEK")):
        raise ValueError("complete source desB chain or tandem Strep tag changed")
    if "tandem Strep-tag" not in pages[14] or "unintended duplication during cloning" not in pages[14]:
        raise ValueError("source preparation no longer confirms the retained tandem tag")
    if ("expected molecular weight 23741 Da" not in pages[43]
            or "highest peak is 23741" not in pages[43]
            or abs(ProteinAnalysis(sequence).molecular_weight() - 23741) > 1):
        raise ValueError("complete actual kinetic-chain source LC-MS confirmation changed")
    if "one of the biological replicates used in kinetics" not in pages[23]:
        raise ValueError("source mass-to-kinetic-preparation association changed")
    if fasta(PILOT / QUERY) != {KEY: sequence}:
        raise ValueError("searched chain is not the complete measured source chain")
    method = " ".join(pages[15:21])
    assertions = (
        "reaction buffer (40mM HEPES, 50mM NaCl, pH 8.0)",
        "final reaction concentrations of 3.2µM to 25nM",
        "250nM concentration, for a final enzyme concentration of 25nM",
        "84µL of reaction buffer, 10µL of protein stock, and 2µL of the stock zinc sulfate",
        "Protein and substrate were prepared analogously to the 4-MUP kinetics",
        "500nM, for a final concentration of 4µM, in other words [E]:[Zn] = 1:2",
        "without any enzyme at 25ºC", "in reaction buffer and zinc", "three separate days",
        "subtracting the background reaction at each substrate concentration point",
        "initial velocities at each substrate concentration point", "known enzyme concentration",
        "non- linear regression fitting initial data points to the Michaelis-Menten equation",
    )
    for assertion in assertions:
        if assertion not in method:
            raise ValueError("original kinetic/protein/background evidence changed: " + assertion)
    if sha(PILOT / FIGURE) != FIGURE_SHA:
        raise ValueError("original numerical Figure4 graphic changed; reread source panels")
    reading = json.loads((PILOT / FIGURE_READING).read_text(encoding="utf-8"))
    if reading["source_figure_sha256"] != FIGURE_SHA or reading["source_file"] != FIGURE:
        raise ValueError("manual source-panel transcription is not bound to original graphic")
    properties = []
    for spec, filename in zip(MEASUREMENTS, CHEMICAL_FILES):
        candidate_id, panel, _, cid, inchikey, kcat, uncertainty, km, km_uncertainty, maximum = spec
        expected = {"candidate_id": candidate_id, "panel": panel, "kcat_s_1": kcat,
                    "kcat_uncertainty_s_1": uncertainty, "Km_uM": km,
                    "Km_uncertainty_uM": km_uncertainty, "highest_plotted_substrate_uM": maximum}
        if reading["panels"][panel] != expected:
            raise ValueError("source Figure4 numerical transcription changed")
        prop = json.loads((PILOT / filename).read_text(encoding="utf-8"))["PropertyTable"]["Properties"][0]
        if prop["CID"] != cid or prop["InChIKey"] != inchikey:
            raise ValueError("source small-molecule structure changed")
        if 3.2 / km < 5:
            raise ValueError("conservative primary final-concentration bound no longer passes5Km")
        properties.append(prop)
    if sha(ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta") != TARGET_SHA:
        raise ValueError("development target changed")
    log = (PILOT / LOG).read_text(encoding="utf-8-sig")
    version = re.search(r"MMseqs Version:\s+(\S+)", log)
    if version is None or version[1] != VERSION:
        raise ValueError("pinned development homology version changed")
    if "--min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --threads 2" not in log:
        raise ValueError("pinned development homology parameters changed")
    if (PILOT / HITS).read_text(encoding="utf-8").strip():
        raise ValueError("complete measured desB chain has development hits")
    return sequence, properties


def main():
    sequence, properties = validated_source()
    source = ROOT / "artifacts/external/temporal-absolute-kinetics" / ("europepmc-" + PMC)
    guard_source_destination(source, {spec[0] for spec in MEASUREMENTS})
    rows = []
    normalized = []
    for spec, prop in zip(MEASUREMENTS, properties):
        candidate_id, panel, name, _, _, kcat, uncertainty, km, km_uncertainty, maximum = spec
        row = {"candidate_id": candidate_id, "sequence_id": KEY, "article_doi": DOI,
            "publication_date": "2026-04-24", "original_work_first_publication_date": "2026-04-24",
            "label_evidence_version_date": "2026-06-18",
            "label_first_appearance_scope": "Exact row first appearance between April24 first publication and June18 archived evidence unresolved; whole official work-version window is post2023, not a deposit-date substitute.",
            "stable_record_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMC}/",
            "source_file": "raw/" + FIGURE, "source_table": "Figure4" + panel, "source_row": "desB / " + name,
            "organism": "de novo designed protein; expressed in Escherichia coli",
            "enzyme_identity": "desB; full218aa original TableS5 with retained unintended tandemStrep tail; source kinetic-preparation LC-MS23741Da",
            "substrate_name": name, "substrate_pubchem_cid": prop["CID"],
            "substrate_isomeric_smiles": prop["SMILES"], "substrate_inchikey": prop["InChIKey"],
            "endpoint": "kcat_s-1", "kcat_s-1": kcat,
            "original_kcat_and_uncertainty": f"{kcat:.5f} +/-{uncertainty:.6f} s^-1",
            "km_uM": km, "original_km_and_uncertainty": f"{km} +/-{km_uncertainty}uM",
            "maximum_substrate_uM_lower_bound": 3.2,
            "source_figure_highest_substrate_uM": maximum,
            "maximum_substrate_multiple_of_km_lower_bound": 3.2 / km,
            "saturation_evidence": "Original SI p19 explicit final4MUP series25nM-3.2uM; DiFMUP p20 prepared analogously, whereas Figure4I highest measured point4uM. Conservative3.2uM bound passes5Km for both. No guessed reconciliation of different exact maxima.",
            "assay_temperature_as_reported": "25C for source matched enzyme-free backgrounds and product standards; enzyme-trace temperature is not separately specified",
            "assay_pH": 8.0, "assay_enzyme_nM": 25,
            "assay_buffer": "40mM HEPES,50mM NaCl,pH8.0;4MUP in4%v/vDMSO;DiFMUP prepared analogously, source original stocks5%DMSO",
            "assay_metal_conditions_as_reported": METAL_LIMITATION,
            "initial_rate_method": "Source SI p21 matched-substrate background subtraction, initial linear fluorescence slopes, product calibration, known25nM enzyme, three independently purified biological preparations; source baseline offsets and forced-origin slopes preserved as reported, no curator refit",
            "construct_evidence": "Original TableS5 complete ordered218aa; PhaseII Methods p15 explicitly identifies accidental tandemStrep retained. FigureS15 expected/observed23741Da agrees with full sequence23741.3985Da, and Methods p24 ties MS sample to a biological kinetic preparation. No tag trimming or initiator removal.",
            "metal_interpretation": "Retained catalytic zinc is not a stoichiometric chemical cosubstrate. Explicitly ambiguous supplemental metal conditions are a limitation of the published measurement, not a curator correction or a new saturation threshold.",
            "license": "CC-BY-4.0", "status_at_normalization": "accepted_homology_cold_pool"}
        rows.append(row)
        normalized.append({"schema_version": 1, "candidate_id": candidate_id, "sequence": sequence,
            "substrate_smiles": prop["SMILES"], "organism": row["organism"], "substrate_name": name,
            "source_dataset": source.name, "labels": {"log10_kcat": {"value": kcat, "unit": "s^-1", "evidence": "direct",
                "provenance": {"article_doi": DOI, "source_table": row["source_table"], "source_row": row["source_row"],
                    "dataset_url": row["stable_record_url"], "license": row["license"]}}}})
    evidence = [PRIMARY, SI, FIGURE, FIGURE_READING, CROSSREF, QUERY, HITS, LOG, *CHEMICAL_FILES]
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
        raise ValueError("normalized source contract rejected direct measured labels")
    audit = {"source_id": source.name, "audited_on": "2026-11-21",
        "method": "Original CC-BY preprint Figure4H/I; full source TableS5 tandemStrep chain and original kinetic-preparation intact MS, direct initial slopes and conservative numerical range, pinned exact-chain development homology",
        "mmseqs_version": VERSION, "min_identity": .3, "coverage": .8, "coverage_mode": 0,
        "development_target_sha256": TARGET_SHA,
        "candidate_records": {"count": 2, "sha256": sha(source / "candidate_records.csv")},
        "accepted_records": 2, "construct_sequences_sha256": sha(source / "construct_sequences.fasta"),
        "search_query_sha256": sha(PILOT / QUERY), "homology_hits_sha256": sha(PILOT / HITS),
        "evidence_sha256": {filename: sha(PILOT / filename) for filename in evidence},
        "review_notes": {"scope": "Two distinct direct monoester fits; biological preparations are replicates, not extra records. Root performs subsequent global family-cap admission.",
            "metal_limitations": METAL_LIMITATION,
            "source_condition_scope": "ICP/XAS separately zinc-supplemented material is not asserted to be every kinetic sample; neither metal occupancy nor enzyme denominator is corrected.",
            "source_protocol": "Source manually offsets RFU and forces initial-slope regressions through zero; no curator reanalysis or concealed baseline correction.",
            "temperature": rows[0]["assay_temperature_as_reported"],
            "nonlabels": "13 alanine mutant fixed1uM-substrate screens lack independentkcat fits; me-pNPP/bis-pNPP are explicit[S]<<Km linear efficiencies; historical comparisons are not new labels.",
            "source_versions": rows[0]["label_first_appearance_scope"]},
        "predictions_permitted": False}
    (source / "homology-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source": source.name, "accepted": 2}))


if __name__ == "__main__":
    main()
