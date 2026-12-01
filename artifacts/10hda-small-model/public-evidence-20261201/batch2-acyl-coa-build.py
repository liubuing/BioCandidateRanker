"""Bounded primary-source inventory; never a normalized admission or model run."""
from pathlib import Path
from html.parser import HTMLParser
import hashlib
import json
import re
import sys
import zipfile

import fitz

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from biocandidate.substrate_context import describe


def sha(data):
    return hashlib.sha256(data).hexdigest()


def pin(path):
    data = path.read_bytes()
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha(data), "bytes": len(data)}


class Parse(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables = []
        self.table = self.row = self.cell = None
        self.stack = []
        self.paragraphs = []
        self.para = None

    def handle_starttag(self, tag, attrs):
        d = dict(attrs)
        self.stack.append((tag, d.get("id")))
        if tag == "p" and self.para is None:
            self.para = ([], [x for _, x in self.stack if x])
        if tag == "table":
            assert self.table is None
            self.table = []
        elif self.table is not None and tag == "tr":
            self.row = []
        elif self.row is not None and tag in {"td", "th"}:
            self.cell = []

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)
        if self.para is not None:
            self.para[0].append(data)

    def handle_endtag(self, tag):
        if self.table is not None and tag in {"td", "th"} and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif self.table is not None and tag == "tr":
            self.table.append(self.row)
            self.row = None
        elif tag == "table" and self.table is not None:
            self.tables.append(self.table)
            self.table = None
        if tag == "p" and self.para is not None:
            text = " ".join("".join(self.para[0]).split())
            self.paragraphs.append({"ids": self.para[1], "text": text})
            self.para = None
        for i in range(len(self.stack) - 1, -1, -1):
            if self.stack[i][0] == tag:
                self.stack = self.stack[:i]
                break


def evidence(parser, marker):
    selected = [p for p in parser.paragraphs if marker in p["text"]]
    assert len(selected) == 1, (marker, len(selected))
    p = selected[0]
    return {"ancestor_ids": p["ids"], "normalized_paragraph_sha256": sha(p["text"].encode()), "locator_marker": marker}


def main():
    destination = HERE / "batch2-acyl-coa-review.json"
    validation_path = HERE / "batch2-acyl-coa-validation.json"
    assert not destination.exists() and not validation_path.exists(), "Immutable output already exists"
    mainp = HERE / "batch2-Macs-2023-primary.html"
    publisher = HERE / "batch2-Macs-2023-publisher.html"
    oldp = HERE / "batch2-Macs-2010-method-primary.html"
    sip = HERE / "batch2-Macs-2023-SI.pdf"
    archive = HERE / "batch2-Macs-2023-SI-landing.html"
    raw = [mainp, publisher, oldp, sip, archive]
    before = {str(p): sha(p.read_bytes()) for p in raw}
    parser = Parse()
    parser.feed(mainp.read_text(encoding="utf-8"))
    old = Parse()
    old.feed(oldp.read_text(encoding="utf-8"))
    matches = [t for t in parser.tables if len(t) == 7 and t[1] == ["Wild-type", "2.15 ± 0.10", "4.09 ± 0.45"]]
    assert len(matches) == 1
    table = matches[0]
    assert table[0] == ["Enzyme", "kcat(sec−1)", "Km CoA(mM)"]
    expected = [
        ["Wild-type", "2.15 ± 0.10", "4.09 ± 0.45"],
        ["Gly459Ala", "0.41 ± 0.01", "2.09 ± 0.06"],
        ["Lys461Ala", "0.55 ± 0.03", "2.19 ± 0.18"],
        ["Lys461Arg", "0.46 ± 0.10", "1.38 ± 0.14"],
        ["Lys519Ala", "*", "*"],
        ["Lys519Arg", "1.07 ± 0.02", "7.18 ± 0.29"],
    ]
    assert table[1:] == expected
    with zipfile.ZipFile(archive) as z:
        assert z.namelist() == ["life-2464737-supplementary.pdf"]
        assert z.read(z.namelist()[0]) == sip.read_bytes()
    document = fitz.open(sip)
    assert len(document) == 2
    text1 = document[0].get_text()
    section = text1.split("Supplemental Table S2.")[1].split("Supplemental Table S3.")[0]
    compact = lambda s: re.sub(r"\s+", "", s)
    si_rows = [
        ("Wild-type", "8.92 ± 0.51", "4.21 ± 0.11"),
        ("Lys461Ala", "1.18 ± 0.09", "1.64 ± 0.09"),
        ("Lys461Arg", "0.96 ± 0.06", "1.28 ± 0.06"),
        ("Lys519Ala", "*", "*"),
        ("Lys519Arg", "7.96 ± 0.56", "4.63 ± 0.11"),
        ("Gly459Ala", "3.07 ± 0.30", "3.31 ± 0.05"),
    ]
    for row in si_rows:
        assert compact("".join(row)) in compact(section), row
    si_map = {r[0]: (i + 1, r[1], r[2]) for i, r in enumerate(si_rows)}
    provenance = {
        "license": evidence(parser, "Licensee MDPI, Basel"),
        "mutagenesis": evidence(parser, "Site-directed alteration of the MacsMa"),
        "purification": evidence(parser, "The MacsMa and AcsMt enzymes were heterologously"),
        "hydroxamate": evidence(parser, "The hydroxamate assay [25,26]"),
        "fit_and_partners": evidence(parser, "For determination of apparent kinetic parameters"),
        "thioester_validation_method": evidence(parser, "Acyl-CoA thioester bond formation was measured"),
        "Macs_variant_measurements": evidence(parser, "Based on these structural comparisons, we investigated"),
        "Macs_Lys_measurements": evidence(parser, "To provide further confirmation that CoA binding"),
        "old_actual_clone": evidence(old, "The M. acetivorans macs gene (GenBank accession"),
        "old_author_time_linearity": evidence(old, "Reaction times were empirically determined"),
    }
    rows = []
    for body_row, row in enumerate(table[1:], 1):
        name, kcat, coa_km = row
        si_row, acid_km, atp_km = si_map[name]
        endpoints = []
        for endpoint, value, axis, unit, loc in [
            ("kcat", kcat, "CoA-associated Table3 fit; per-axis raw fit not separately deposited", "s^-1", f"life-13-01643-t003/body_row={body_row}/column=2"),
            ("Km", coa_km, "CoA", "mM", f"life-13-01643-t003/body_row={body_row}/column=3"),
            ("Km", acid_km, "2-methylbutyrate", "mM", f"SI/page=1/TableS2/body_row={si_row}/column=2"),
            ("Km", atp_km, "ATP", "mM", f"SI/page=1/TableS2/body_row={si_row}/column=3"),
        ]:
            endpoints.append({"endpoint": endpoint, "source_value_string": value, "measured_axis": axis, "source_unit": unit, "locator": loc, "source_cell_text_sha256": sha(value.encode()), "finite": value != "*"})
        rows.append({
            "stable_row_key": f"10.3390/life13081643|MacsMa|{name}|2-methylbutyrate|Table3+TableS2|55C|pH7.5",
            "source_construct_name": name,
            "main_Table3_body_row": body_row,
            "SI_TableS2_body_row": si_row,
            "reaction": "2-methylbutyrate + ATP + CoA -> 2-methylbutyryl-CoA + AMP + PPi",
            "source_values": endpoints,
            "finite_construct": kcat != "*",
            "classification": "quantified_same_method_candidate_pending_construct_and_fixed_concentrations" if kcat != "*" else "author_activity_too_low_for_kinetic_parameters_retained_as_censored_attempt",
            "known_positive_evidence": ["named purified source construct", "same 55C/pH7.5 assay Methods", "sequencing confirmed site-directed alteration", "original numeric cell and fatty-acid Km from licensed SI" if kcat != "*" else "explicit insufficient-activity footnote; not labeled zero or inactive"],
            "exact_actual_chain": "unresolved_retained_pET19b_N_terminal_vector_junction_sequence; no cleavage reported",
            "fixed_2_methylbutyrate_mM": None,
            "fixed_ATP_mM": None,
            "fixed_CoA_mM_for_fatty_acid_axis": None,
            "author_partner_saturation_design": "Other substrates held at ~5-10 times own Km; per-construct actual fixed concentrations not supplied in main/SI",
            "numerical_partner_concentrations_inferred_from_Km": False,
            "formal_admission": False,
        })
    acid_smiles = "CCC(C)C(=O)O"
    coa_smiles = "CC(C)(COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)[C@H](C(=O)NCCC(=O)NCCS)O"
    descriptors = {}
    for name, smi in [("2_methylbutyric_acid_unspecified_stereo", acid_smiles), ("free_CoASH_descriptor_probe", coa_smiles)]:
        descriptors[name] = {"smiles": smi, "code_result": describe(smi), "role": "explicit descriptor probe; not an admitted stereochemical/source-lot assignment"}
    assert descriptors["2_methylbutyric_acid_unspecified_stereo"]["code_result"]["chemical_form"] == "acid"
    assert descriptors["free_CoASH_descriptor_probe"]["code_result"]["chemical_form"] == "alcohol"
    receipts = [p for p in sorted(HERE.glob("batch2-Macs-*.receipt.json"))]
    report = {
        "schema_version": 1,
        "reviewed_on": "2026-12-01",
        "scope": "Bounded public primary acyl-CoA synthetase/thioesterase evidence review; source facts and stable cell identities only, not formal admissions, labels or training",
        "protocol": pin(ROOT / "configs/10hda_small_model_data_protocol.json"),
        "protocol_version": "0.2_draft_unfrozen",
        "not_applied": ["generic temporal cutoff", "UniKP homology-cold exclusion", "extra mandatory raw time traces/full DNA/MS", "minimum kcat selection"],
        "summary_counts": {"new_licensed_primary_sources_with_quantified_panel": 1, "source_construct_attempts": 6, "finite_constructs": 5, "censored_construct_attempts_retained": 1, "finite_original_endpoint_cells": 20, "starred_original_endpoint_cells_retained": 4, "finite_fatty_acid_Km_cells": 5, "reported_reaction_kcat_cells": 5, "candidate_same_method_partial_groups": 1, "strict_campaigns_closed": 0, "admitted_rows": 0, "complete_assayed_chains_reconstructed": 0, "distinct_fatty_substrates": 1, "fatty_chain_lengths_from_current_code": [4], "fatty_chemical_forms_from_current_code": ["acid"]},
        "primary_source": {
            "title": "The Roles of Coenzyme A Binding Pocket Residues in Short and Medium Chain Acyl-CoA Synthetases",
            "doi": "10.3390/life13081643", "pmcid": "PMC10455477", "published": "2023-07-28",
            "publisher_url": "https://www.mdpi.com/2075-1729/13/8/1643",
            "license": "CC-BY-4.0", "license_evidence": "Actual PMC header copyright/license and independent publisher copyright footer link CC BY4; Table3 and author SI have no contrary third-party table credit",
            "organism": "Methanosarcina acetivorans", "protein": "MacsMa, archaeal medium-chain acyl-CoA synthetase",
            "scope_decision": "ordinary environmental methanogen metabolism; no pathogen, virulence, host-defense or resistance performance branch reviewed",
            "source_institution": ["Clemson University Department of Genetics and Biochemistry", "Wenzhou-Kean University College of Science and Technology"],
            "measurement_lab": "Author study with Clemson/Wenzhou-Kean affiliations; per-experiment institutional division not stated",
            "sequence_provider": "Author cloned M.acetivorans macs gene; 2010 actual cloned-ORF method confirmed Sanger at Clemson",
            "main_raw": pin(mainp), "independent_publisher_raw": pin(publisher),
            "actual_SI_archive": {**pin(archive), "format": "ZIP", "filename_caution": "Saved as SI-landing.html before Content-Type/application/octet-stream was identified as ZIP; bytes unchanged", "official_requested_url": "https://www.mdpi.com/article/10.3390/life13081643/s1", "official_final_url": "https://www.mdpi.com/2075-1729/13/8/1643/s1"},
            "actual_SI_pdf": {**pin(sip), "archive_member": "life-2464737-supplementary.pdf", "pages": 2},
            "SI_visual_review": [pin(HERE / "batch2-Macs-2023-SI-page1.png"), pin(HERE / "batch2-Macs-2023-SI-page2.png")],
            "source_cell_coverage": "All six Table3 attempts and all six TableS2 attempts; construct names joined by identity, not row position or fitted-value rank",
            "old_study_overlap": "2023 acknowledgments explicitly say parts are based on Yu Meng2010 dissertation. Do not claim every WT measurement is newly performed in2023 or count a dissertation/paper duplicate as independent evidence.",
        },
        "method_evidence": {
            "locators": provenance,
            "temperature_C": 55, "nominal_buffer_pH": 7.5,
            "assay": "Methods2.3 hydroxamate assay detects activated acyl groups, both acyl-CoA and acyl-adenylate; A540 comparison to standard curve",
            "assay_mapping_qualification": "Methods2.3 explicitly supplies apparent-kinetics design and MM fit. Table3 does not separately label a readout; Methods2.4 PPi580nm and2.5 acyl-CoA233nm are also available validation methods. No per-mutant independent product-speciation verification is claimed.",
            "volume_mL": 0.3, "buffer": "100mM Tris-HCl[pH7.5];600mM hydroxylamine-HCl[pH7.0] as stated; do not silently reconcile the separate pH wording",
            "solvent": "For ethanol-soluble substrates final ethanol2%; source does not identify which2-MB lot formulation used",
            "fit_model": "nonlinear Michaelis-Menten; apparent parameters",
            "varied_substrates": ["acyl substrate", "MgATP", "CoA"],
            "fixed_partners": "author explicitly saturating, approximately5-10x ownKm; no per-variant numerical fixed concentration list or raw concentration series in two-page SI",
            "identical_numerical_fixed_fatty_concentration_across_constructs_proved": False,
            "statistics": "All reactions triplicate; Methods says fit parameters with standard errors and also values mean±SD. Preserve source uncertainty ambiguity; no independent protein-preparation replicate claim.",
            "initial_rate_evidence": "2010 directly referenced hydroxamate method states reaction time empirically selected for rate linearity;2023 uses apparent kinetic parameters/triplicates but supplies no per-variant time interval/linearity plot. Author statement accepted as method evidence, not an independent raw-trace validation.",
            "purification": "E.coli RosettaBlue(DE3)placI; clarified lysate then5mL His-Trap and imidazole gradient; purified enzyme dialyzed25mMTris10%glycerol pH7.5; Bradford quantification",
            "not_crude_lysate_label": True,
        },
        "construct_evidence": {
            "prior_method_source": {"title": "Characterization of an Archaeal Medium-Chain Acyl Coenzyme A Synthetase from Methanosarcina acetivorans", "doi": "10.1128/JB.00600-10", "pmcid": "PMC2976453", "raw": pin(oldp), "reuse_scope": "construct/method factual provenance only;2010copyright ASM/no qualifying CC shown; no old numeric table labels imported"},
            "2023_link": "Methods2.2 uses same heterologous production as previous11/12; reference11 is2010MacsMa study;2.1 confirms variant sequences",
            "native_accession_as_reported": "NP_617808.1", "GI_as_reported": "20091733",
            "actual_vector_as_reported": "pET19b(Novagen), NdeI/XhoI cloning",
            "actual_forward_primer": "CGCACCCATATGACTTCCTTGCTGAGCCAATTTGTTTCC",
            "actual_reverse_primer": "CTAAACCTCGAGTCATTGGCTCTGGTCCTTGTCACGG",
            "positive": ["actual native gene accession and cloning endpoints explicitly supplied", "actual cloned ORF Sanger confirmed", "2023 mutations explicitly sequence confirmed", "His-Trap actual protein purification", "no tag cleavage/removal step reported"],
            "gap": "Exact retained N-terminal pET19b leader/junction residues are not provided in2023 main or its three-table SI, nor in2010 method text. General vector defaults or3ETC crystal polymer are not substituted for actual assayed chain.",
            "no_complete_chain_or_native_only_FASTA_emitted": True,
        },
        "chemical_identity_and_axis": {
            "fatty_acid_name_as_source": "2-methylbutyrate", "absolute_stereochemistry": "not specified in inspected main/SI; no enantiomer assigned",
            "code": pin(ROOT / "src/biocandidate/substrate_context.py"), "actual_descriptor_probes": descriptors,
            "acid_interpretation": "2-methylbutyrate probe is acid,total5C,longestcarbonchain4; single branchedC5 source, not four ladder substrates",
            "CoA_role": "consumed cosubstrate supplying CoA moiety of product, not nonconsumed catalytic cofactor; ATP also consumed, Mg is catalytic ion",
            "CoA_Km_interpretation": "Table3 column3 is CoA Km only. It cannot be relabeled fatty-acid Km or entered with2-methylbutyrateSMILES.",
            "CoA_descriptor_caution": "Current code classifies freeCoASH probe as alcohol,total21C,chain5,flag_coa0 because flag_coa requires thioester. This is an observed classifier limitation, not permission to count CoA as a C5fattyalcohol or a new fattychemicalform.",
            "kcat_interpretation": "Table3 pairs reaction kcat with CoA Km; conserve its table/axis context. Author partner-saturation design supports apparent turnover for2-MB-CoA formation, but no numerical equal-fixed-fatty comparison is established. SI TableS2 direct2-MB Km is same reaction/construct evidence; no kcat/Km ratio calculated across independently varied axes.",
            "eligible_numeric_endpoints_if_other_gates_close": ["five TableS2 direct2-MB Km cells", "five apparent reaction kcat cells with retained Table3CoA-associated axis and partner context"],
            "not_extra_independent_rows": "CoA/ATP/fattyacid fits and multiple endpoints of one construct/reaction are not independent constructs; six sourceattempts only",
        },
        "rows": rows,
        "strict_panel_decision": {"at_least5_finite_constructs": True, "same_named_fatty_substrate": True, "same_reported_temperature_pH_fit_design": True, "same_exact_fixed_partner_concentrations": "unknown", "actual_full_chains": "unresolved", "fatty_acid_Km_present_after_original_SI_review": True, "status": "five_construct_partial_group_reproducible_source_evidence_only", "formal_admission": False, "targeted_next_evidence": ["actual expressed pET19b leader/junction sequence bound to these constructs", "per-variant fixed2-MB/ATP/CoA concentrations or author source proving equality for the intended comparison", "retain original apparent kinetics/readout and unknown substrate stereochemistry; do not manufacture raw measurements"]},
        "family_ladder_decision": "Only one acid/onebranchedC5substrate, codechain4. Does not fill4substrates/3chainlengths/2chemicalforms family ladder, even if fiveconstruct campaign later closes.",
        "out_of_domain_or_nonkinetic_source_material": ["AcsMt acetateC2Tables1/2/S1 excluded", "propionyl-adenylateC3TableS3 is a half-reaction, notCoA-synthesis or an in-domain ladder", "Figure4 additional variants at15mMCoA are specific-activity points, not extra kcat/Km fits", "insoluble variants are not relabeled measuredzero"],
        "other_new_locator_only_leads": [
            {"doi": "10.1042/BJ20051645", "primary_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC1479741/", "locator": "Table2,C12-CoA block", "construct_attempts": ["WT", "S10A", "D154A", "H157A", "G44A", "N73A"], "finite_count_from_original": 5, "ND_count_retained": 1, "status": "copyrightBiochemicalSociety/no qualifying measurement reuse permission established; stop before numeric import", "method_caution": "Published concentration wording25-200mM versus fittedKm scale appears internally inconsistent; no silentmicroMcorrection", "numeric_values_exported": False},
            {"doi": "10.1021/acschembio.5c00014", "title": "Engineering the Specificity of Acetyl-CoA Synthetase for Diverse Acyl-CoA Thioester Generation", "primary_url": "https://pubs.acs.org/doi/10.1021/acschembio.5c00014", "locator": "Table1,AcsA fromPseudomonaschlororaphis,WT+single/doublevariants", "status": "publisher available-to-purchase/copyrightACS; qualifying measurement reuse permission not established; no numeric import", "PMC_route": "PMC12483075 CAPTCHA, stopped", "numeric_values_exported": False},
            {"doi": "10.1128/jb.00014-22", "primary_url": "https://journals.asm.org/doi/full/10.1128/jb.00014-22", "locator": "Figure2D/E and datasetsS6/S7,environmental/labE.coliMG1655YigI", "status": "no qualifying measurement reuse permission established; also WT-only two kinetic substrates,mutants single-pointinactive not>=5finiteconstructs", "PMC_route": "PMC9380530 CAPTCHA, stopped", "numeric_values_exported": False},
            {"doi": "10.1038/s41598-017-04285-5", "primary_url": "https://www.nature.com/articles/s41598-017-04285-5", "status": "PMC5479800 CAPTCHA and independent publisherIDPauthentication stop; not treated as negative evidence about table contents", "numeric_values_exported": False},
            {"doi": "10.1007/s00253-023-12691-1", "status": "Haemophilusinfluenzae source scopepaused; no performance engineering branch reviewed", "numeric_values_exported": False},
        ],
        "acquisition_receipts": [pin(p) for p in receipts],
        "acquisition_stops": ["PMC supplemental ZIP URL singleHTTP200 returnedHTML rather thanZIP; route stopped. Independently publishedMDPI/s1 delivered actualZIP withoutlogin/challengeworkaround.", "No403/429/CAPTCHA or authentication bypass; no authorcontact or externalmessages"],
        "original_files_unchanged": all(sha(p.read_bytes()) == before[str(p)] for p in raw),
        "formal_data_or_config_writes": [],
        "duplicate_scope_check": "Bounded rg exactDOI acrossconfigs,data,artifacts/10hda-small-model JSON/CSV/MD before creating this review returned only thisnewSIreceipt, not existing canonical data or earlier review. Not a claim of whole-repository/all-service duplicate exclusion.",
    }
    assert len(rows) == 6 and len({r["stable_row_key"] for r in rows}) == 6
    assert sum(r["finite_construct"] for r in rows) == 5
    assert sum(e["finite"] for r in rows for e in r["source_values"]) == 20
    assert report["original_files_unchanged"]
    destination.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    validation = {"review": pin(destination), "builder": pin(Path(__file__)), "checks": {"Table3_all6_rows_exact_local_original": True, "TableS2_all6_rows_exact_extracted_original": True, "TableS2_page1_render_visually_reviewed": True, "SIarchive_member_byte_equal_extractedPDF": True, "all_row_keys_unique": True, "20finite_cells_plus4starred_cells": True, "no_numeric_labels_imported_from_unlicensed_leads": True, "source_raw_bytes_unchanged": report["original_files_unchanged"], "actual_code_probes_executed": True, "no_formal_admission": True}, "pins": [pin(p) for p in raw]}
    validation_path.write_text(json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"review": pin(destination), "validation": pin(validation_path), "counts": report["summary_counts"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
