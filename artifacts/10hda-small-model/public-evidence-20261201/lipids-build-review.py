"""Reproducible source-cell inventory, not a normalized kinetics admission."""
from pathlib import Path
from html.parser import HTMLParser
from collections import Counter
import hashlib
import json
import re
import fitz

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent


def pin(path):
    b = path.read_bytes()
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b)}


def text_hash(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


class Tables(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables = []
        self.table = self.row = self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            assert self.table is None, "No nested table expected"
            self.table = []
        elif self.table is not None and tag == "tr":
            self.row = []
        elif self.row is not None and tag in {"td", "th"}:
            self.cell = []

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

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


def main():
    destination = HERE / "campaign-lipids-review.json"
    assert not destination.exists(), "Do not overwrite a signed review"
    htmlp = HERE / "lipids-TrLipE-publisher-original.html"
    sip = HERE / "lipids-TrLipE-publisher-SI-original.pdf"
    source = htmlp.read_text(encoding="utf-8")
    assert 'http://creativecommons.org/licenses/by/4.0/' in source
    parser = Tables()
    parser.feed(source)
    assert len(parser.tables) == 4
    expected = [f"TrL{i}" for i in range(1, 19)] + ["TrLipE"]
    tables = {}
    for n in (2, 3, 4):
        rows = parser.tables[n-1]
        by_label = {r[0]: (i+1, r) for i, r in enumerate(rows) if r and r[0] in expected}
        assert list(by_label) == expected and len(by_label) == 19
        assert all(len(r) == 9 for _, r in by_label.values())
        tables[n] = by_label
    doc = fitz.open(sip)
    assert len(doc) == 9
    si_text = [p.get_text() for p in doc]
    assert "initial velocity" in si_text[1] and "primers sequence for chimeras" in si_text[2]
    table1 = parser.tables[0]
    donor_rows = {r[-1]: r for r in table1 if r and r[-1] in expected}
    assert len(donor_rows) == 18
    substrates = [
        (4, "butyrate", 2), (6, "hexanoate", 3), (8, "caprylate", 4),
        (10, "decanoate", 5), (12, "laurate", 6), (16, "palmitate", 7),
    ]
    matrices, rows, blanks = [], [], []
    for chain_length, name, col in substrates:
        campaign_key = f"fmicb-2023-1193955__pnp-c{chain_length:02d}__ph8-t60-emulsion"
        members, absent = [], []
        for enzyme in expected:
            cells = [tables[t][enzyme][1][col] for t in (2, 3, 4)]
            populated = [bool(v.strip()) for v in cells]
            assert len(set(populated)) == 1, (enzyme, name, cells)
            locators = [{"table": t, "endpoint": endpoint, "enzyme_row_label": enzyme,
                         "html_tr_index_1based": tables[t][enzyme][0], "column_index_1based": col+1,
                         "column_header": f"4-Nitrophenyl {name}", "source_cell_text_sha256": text_hash(tables[t][enzyme][1][col]),
                         "value_present": bool(tables[t][enzyme][1][col].strip())}
                        for t, endpoint in [(2, "Km"), (3, "kcat"), (4, "kcat/Km")]]
            key = f"10.3389/fmicb.2023.1193955|{enzyme}|pNP-C{chain_length:02d}|pH8.0|60C|A410-emulsion"
            item = {"row_key": key, "campaign_key": campaign_key, "construct_label": enzyme,
                    "substrate": f"4-nitrophenyl {name}", "fatty_acyl_chain_C": chain_length,
                    "chemical_form": "fatty_acid_aryl_ester", "cell_locators": locators,
                    "condition_evidence": "Primary Methods2.3/2.5; SI FigureS2 p2",
                    "construct_evidence": f"PrimaryTable1 {enzyme} donor/core boundaries and Methods2.2; SI TableS1 p3; exact retained affinity-chain context unclosed",
                    "replication_evidence": "Primary Methods2.3/2.5: triplicate and variance calculated; biological/protein-preparation independence not specified; main cells have no explicit per-cell uncertainty",
                    "numeric_values_exported": False, "formal_measurement_record": False}
            if all(populated):
                assert all(re.fullmatch(r"[\d.,]+", v) for v in cells), cells
                item.update(status="source_numeric_cells_confirmed_pending_exact_assayed_chain_and_pairwise_range_review",
                            source_direct_absolute_endpoints=["Km", "kcat", "kcat/Km"],
                            source_units={"Km": "umol/L", "kcat": "min^-1", "kcat/Km": "L min^-1 mmol^-1"})
                rows.append(item)
                members.append(key)
            else:
                item.update(status="blank_in_all_three_original_tables_not_zero_not_automatically_ND",
                            source_direct_absolute_endpoints=[], detection_limit=None)
                blanks.append(item)
                absent.append(key)
        matrices.append({"campaign_key": campaign_key, "substrate": f"4-nitrophenyl {name}",
                         "fatty_acyl_chain_C": chain_length, "chemical_form": "fatty_acid_aryl_ester",
                         "source_table_member_slots": 19, "numeric_construct_members": len(members),
                         "numeric_row_keys": members, "blank_row_keys": absent,
                         "same_substrate_all_members_retained": True,
                         "same_condition_claim": "Methods2.5 says60C for each substrate; Methods2.3 pH8.0/emulsifiedA410 assay; not different per-enzyme optimum temperatures",
                         "campaign_admitted": False})
    assert len(rows) == 111 and len(blanks) == 3
    assert [m["numeric_construct_members"] for m in matrices] == [19, 19, 19, 19, 19, 16]
    assert {r["construct_label"] for r in blanks} == {"TrL7", "TrL13", "TrL16"}
    assert len({r["row_key"] for r in rows+blanks}) == 114
    construct_matrix = []
    for enzyme in expected:
        donor = donor_rows.get(enzyme)
        construct_matrix.append({"construct_label": enzyme,
            "parent_native_enzyme": "Thermomicrobium roseum TrLipE",
            "expression_host": "Escherichia coli BL21 (laboratory expression only)",
            "backbone_segment_reported": "TrLipE Val54-Ala323 for the18 chimeras" if donor else "WT TrLipE",
            "donor_PDB_reported_in_main_Table1": donor[0] if donor else None,
            "donor_segment_reported": donor[1] if donor else None,
            "positive_evidence": ["named construct linked to measured kinetic tables", "source reports verified plasmid sequences and His-affinity purification", "actual chimera primers supplied in SI TableS1"],
            "actual_full_chain_status": "unresolved_not_reconstructed",
            "specific_gaps": ["No complete actual assayed protein/CDS and retained tag/linker/processing sequence identified in this9pageSI or the accessed maintext", "pTIG affinity-chain boundaries and original TrLipE core accession must be bound to actual construct before modeling"],
            "do_not_infer_from": ["generic pTIG vector defaults", "donor crystal PDB polymer as the full measured chimera"],
            "native_donor_organism_check": "not expanded into any pathogen/virulence/AMR branch; donor scope/identity reconciliation remains a precursor to sequence admission"})
    tll_constructs = ["TLL", "R209A", "R209E", "R209H", "R209K", "R209M", "R209P", "R209T", "R209I", "R209Q", "R209V"]
    report = {
        "schema_version": 1, "reviewed_on": "2026-12-01", "protocol_id": "10hda-small-model-data-20261024", "protocol_version": "0.2_draft_unfrozen",
        "scope": "Public primary lipid-enzyme evidence inventory only; stable source-cell identities, not formal label collection, model training or admissions. Excludes ptTES1,SMc03960,Atf1p delegated to taskA.",
        "counts": {"TrLipE_in_domain_numeric_construct_substrate_pairs":111, "TrLipE_endpoint_cells":333, "TrLipE_independent_measurements_not_claimed_as333":True, "TrLipE_blank_slots_retained":3, "TrLipE_candidate_same_substrate_campaigns":6, "TrLipE_families":1, "secondary_TLL_candidate_pairs":11, "admitted_rows":0, "admitted_campaigns":0, "complete_assayed_chains_reconstructed":0},
        "primary_source": {"title":"N-terminal lid swapping contributes to the substrate specificity and activity of thermophilic lipase TrLipE", "doi":"10.3389/fmicb.2023.1193955", "published":"2023-06-26", "publisher_url":"https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2023.1193955/full", "license":"CC-BY-4.0", "license_evidence":"Actual acquired HTML copyright paragraph links http://creativecommons.org/licenses/by/4.0/; author article/SI original contributions, no contrary table credit located", "primary_HTML":pin(htmlp), "actual_SI":pin(sip), "SI_pages":9, "source_institution":"Jiangnan University; Wuxi Food Safety Inspection and Test Center", "measurement_lab":"Jiangnan University author study; per-experiment institutional division not specified", "sequence_provider":"Author pTIG constructs; pTIG provided by acknowledged institute; not an exact sequence deposit", "raw_individual_replicate_payload_found":False},
        "source_methods": {"pH":8.0, "temperature_C":60, "buffer":"50mM Tris-HCl,0.55g/L Arabic gum,1.2g/L sodium deoxycholate", "readout":"p-nitrophenol absorbance410nm; emulsified substrate", "volume_uL":500, "enzyme_solution_uL":20, "enzyme_solution_mg_mL":0.3, "enzyme_mass_ug_derived_arithmetic":6, "substrate_stock":"15mM inDMSO; source general activity recipe mixes stock/buffer1:100; not asserted to be kinetic-titration range", "author_initial_velocity_evidence":"ActualSI FigureS2 p2 explicitly labels substrate concentration/initial velocity fits", "kinetic_concentration_range":"MainMethods does not enumerate full titration points. SIplots have0-500uM horizontal axes; plotextent is not independently verified actual maximum for everyseries.", "range_limit":"Several curves remain unsaturated/approximatelylinear over displayedrange. Do not call everyfinite fittedKm/kcat saturation-validated; inspect matched original series before admission. No generic temporal5x rule imposed.", "protein_quantification":"BCA assay", "replicates":"triplicate; variance calculated; preparation/biological independence not stated", "error_type":"MainTables2-4 present point values without per-cell SD/SEM; not invented.", "conversion_if_later_admitted":{"Km":"uM times1e-6 ->M", "kcat":"min^-1 divided60 ->s^-1", "kcat_per_Km":"L min^-1 mmol^-1 times1000/60 ->M^-1s^-1"}},
        "candidate_campaign_matrix":matrices, "numeric_source_row_inventory":rows, "blank_source_slots":blanks,
        "construct_evidence_matrix":construct_matrix,
        "construct_alias_cautions":["MainTable1 donor1EVQ vs SIprimerprefix1VEQ; main3H18 vs SI3HIB. Preserve actual spellings and reconcile identities rather than silently fixing protein sequences.", "SI7B4Q primer context alone is not a full expressed TrL17 sequence; no sequence inferred."],
        "outside_domain_retained_as_excluded":{"pNP_acetate":"C2 acylchain,19numericpairs excluded from C4-C18 inventory", "pNP_benzoate":"Aromatic benzoate is not a C4-C18 fatty-acid chain; main4numericpairs and SI TablesS5/S6 variant panels not folded into lipid counts", "missing_palmitate":"Three blanksourcecells retained; neither labeled0 nor declared inactive without detection evidence"},
        "secondary_source": {"doi":"10.3390/ijms23168963", "url":"https://www.mdpi.com/1422-0067/23/16/8963", "title":"Discovery of the Key Mutation Site Influencing the Thermostability of Thermomyces lanuginosus Lipase by Rosetta Design Programs", "license":"CC-BY-4.0 per originalpublishercopyright", "source_locator":"Table2; Methods4.1-4.4", "candidate_row_keys":[f"10.3390/ijms23168963|{e}|pNP-C16|pH9.0|37C" for e in tll_constructs], "candidate_constructs":11, "endpoints_reported":["Km","kcat","kcat/Km"], "same_condition":"37C,pH9.0,100mMTris-HCl,pNPP0.08-10mM", "chemical_form":"fatty_acid_aryl_ester", "actual_chain":"Source explicitly N-terminalHis-tag, pPIC9K/PichiaGS115; complete retained junction/mature-chain context unclosed", "statistics":"Table2 has+/- values and significance stars; accessed method does not establish n or whether those are SD/SEM", "normalization_caution":"Vmax mass-specific versus kcat conversion needs source MW/enzyme-concentration reconciliation; no corrected values invented", "status":"secondary_web_primary_lead_pending_raw_SI_construct_and_normalization", "numeric_values_exported":False, "local_HTTP_result":"Single authorized publisherHTML request timed out; no fallback through blockedPMC"},
        "additional_bounded_leads_stopped":[{"doi":"10.1007/s00425-013-2003-0", "title":"Effect of a mutagenized acyl-ACP thioesterase FATA allele from sunflower", "primary_metadata":"https://pubmed.ncbi.nlm.nih.gov/24327259/", "lead":"PlantFatA WT+fourbinding-pocketvariants, fattyacyl-ACP substrate ladder", "status":"measurementreuse_license_not_established_no_table_import", "not_counted":True}, {"doi":"10.1111/nph.17911", "title":"Multiplexed CRISPR/Cas9 editing of the long-chain acyl-CoA synthetase family in the diatom Phaeodactylum tricornutum", "primary_url":"https://nph.onlinelibrary.wiley.com/doi/10.1111/nph.17911", "lead":"Five naturalACSL paralogs,Table1 oleate matchedpanel; adjacentalgal notoleaginousyeast source", "status":"FreeAccess is not a demonstrated reuse license; stopbeforeimport", "not_counted":True}, {"primary_metadata":"https://pubmed.ncbi.nlm.nih.gov/33100277/", "title":"Acyl-CoA synthetases Aal4/Aal7 inYarrowia lipolytica", "lead":"Requested oleaginousyeast source class searched", "status":"No>=5construct directabsolute campaign with reuse rights established in bounded search; absence of evidence is not a claim that no such studyexists", "not_counted":True}],
        "chemical_coverage":{"fatty_acyl_chain_lengths":[4,6,8,10,12,16], "forms":["fatty_acid_aryl_ester"], "chemical_forms_count":1, "TLL_does_not_add_a_second_form":True, "acyl_CoA_and_free_fattyacid_absolute_rows_admitted_here":0, "proxy_boundary":"pNPester hydrolysis probes acylchain preference; not direct10HDA production, nativefreeacid activation or CoAthioester turnover"},
        "boundary":{"no_external_temporal_cutoff_imposed":True,"no_UniKP_homology_cold_requirement_imposed":True,"specialist_family_train_eval_split_still_required_before_modeling":True,"no_model_predictions_or_imputed_labels":True,"no_training_or_inference":True,"formal_data_or_configs_changed":False,"outbound_contacts_sent":0},
        "next_targeted_evidence":["Obtain original actual pTIG expressedchain/tag/linker and coreaccession for eachnamed chimera, reconciling Table1/SIprimer aliases; no genericvector guessing", "Bind numeric initial-rate concentration series and full emulsion/solvent conditions per substrate to the Table2-4 fits", "Retain all19members per substrate and allblank/censored outcomes; do not select by highkineticvalues", "After sequence/structure/condition/licensing closure, build normalizedrecords in a separateversioned ingestion step and record permitted UniKP overlap"],
        "inputs":[pin(ROOT/'configs/10hda_small_model_data_protocol.json'),pin(ROOT/'docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md'),pin(htmlp),pin(sip),pin(HERE/'lipids-TrLipE-SI-page2.png'),pin(HERE/'lipids-TrLipE-SI-page3.png'),*[pin(p) for p in sorted(HERE.glob('lipids-*.receipt.json'))]],
        "validation":{"four_actual_HTML_tables_parsed":True,"all_three_kinetic_tables_have_same19rowlabels":True,"111triples_of_numeric_cells":True,"333endpoint_cells_are_not333independent_measurements":True,"114unique_in_domain_slots":True,"three_blank_C16_slots_preserved":True,"six_campaign_member_counts":[19,19,19,19,19,16],"all111_have_stable_source_table_row_column_locators_and_cell_text_SHA":True,"actual_SI_read_all9pages_and_pages2_3_rendered":True,"table_data_not_copied_as_formal_labels_without_exact_chain":True,"raw_HTML_SI_pins_rechecked":True},
    }
    assert pin(htmlp)["sha256"] == "aa1f4f51425d5bef653e46ffb3caa9f137c22323c7124fc66d4953cd9c1e4ca5"
    assert pin(sip)["sha256"] == "9c4b9915c91879ab006035b85f8550738070d481c8c88a981106b1ac35de4cb3"
    with destination.open('x',encoding='utf-8',newline='\n') as f:
        json.dump(report,f,ensure_ascii=False,indent=2); f.write('\n')
    print(json.dumps({"report":pin(destination),"counts":report["counts"]},ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
