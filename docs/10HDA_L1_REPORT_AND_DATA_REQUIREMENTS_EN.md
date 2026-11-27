# 10-HDA Candidate Prioritization: L1 Report and Experimental Data Requirements

Date: 2026-11-14
Version: 1.0
Status: Internal project report and experimental data specification. The L1 triage table is a decision aid, not a validated ranker.

---

## 1. Executive summary

1. **Goal.** Build a usable candidate-prioritization tool for the 10-HDA (royal jelly acid) route: first narrow the candidate list, then test the ranking direction with a small, low-cost experiment.
2. **Existing assets.** Frozen `log10(kcat)` predictions for 18 enzyme-substrate pairs, the Yeast-MetaTwin FBA enzyme-burden ledger, the SynBioFooDB C10 literature screen, and the MetaTwin comparison.
3. **L1 result.** Twenty triage entries (8 A / 8 B / 4 C), including **seven priority genes**. TES1 is the low-burden production candidate; FOX2/SFA1/POT1/POX1 are the consumption-side priorities; HFD1 is the explicit literature-over-model override.
4. **What L1 can claim.** The list narrows 134 C10 candidates to seven priority genes with explicit reasons, uncertainty, and recommended actions.
5. **What L1 cannot claim.** That the model ranks reliably, predicts titers, or replaces wet-lab work. Every prediction has sd≈1.25–1.35, and most ranking gaps are smaller than one sd.
6. **Decisions requested.** Confirm the target product (10-HDA versus 10-oxo/sebacate); choose the pilot family; approve a CNY 30,000–50,000, 6–8 week pilot.

---

## 2. The target product determines the role

This report assumes **10-HDA accumulation**:

| Role | Genes | Engineering action |
|---|---|---|
| Production | CYP52M1, TES1/PTE1, FAA2, CYP153A, AlkJ | Overexpress |
| Consumption | POX1, FOX2, POT1, SFA1, ADH1/ADH2, HFD1, ALD2/3/6 | Knock down or delete |
| Control | CYP505 | Regioselectivity control |

If the target is **10-oxo or sebacate**, the SFA1/ADH/ALDH role flips to overexpression. **This decision must be made first**, or the constructs will be built with the wrong action. The ADH pilot assay itself is unaffected (it measures the same enzymes against 10-HDA/10-oxo); only the interpretation changes.

---

## 3. Evidence base and methods

### 3.1 Predictions

- Model: `artifacts/full-homology-baseline/best.pt` (ESM-2 multimodal `log10(kcat)`; historical homology-cold test RMSE 1.3916, Pearson 0.381).
- Inputs: 11 enzyme-substrate pairs for Task 1 (10H2DA pathway) and 7 pairs for Task 2 (10-HDA terminal oxidation).
- Uncertainty: raw model sd, uncalibrated; no conformal intervals.

### 3.2 FBA enzyme-burden ledger

- Model: Yeast-MetaTwin (SHA256 `7b257623...`).
- Output: minimum enzyme level (mg/gDW) needed to sustain the anchor flux (0.274011).
- Use: identify which overexpression is most likely to raise flux; not a measured expression level.

### 3.3 Literature and comparison

- SynBioFooDB C10 screen: 170 matched compounds, 453 manufacturing records, 134 unique UniProt entries, 36 papers.
- MetaTwin comparison: routes A/B are indistinguishable; consumption risk is real; HFD1 ranking disagrees.

### 3.4 Triage scoring

- Production: `0.4 × kcat percentile + 0.3 × (1 − FBA burden percentile) + 0.2 × literature + 0.1 × tractability`.
- Consumption: `0.5 × kcat percentile + 0.3 × literature + 0.2 × tractability`.
- Scores are used only within a role, never across roles. Manual tier overrides are allowed (e.g., CYP52M1 route A is downgraded to B because of assay difficulty; HFD1 is upgraded to A because of literature evidence).

---

## 4. L1 results

### 4.1 Production side (overexpression)

| Priority | Gene (UniProt) | Substrate | Predicted kcat (s⁻¹) | FBA (mg/gDW) | Action and rationale |
|---:|---|---|---:|---:|---|
| A1 | TES1/PTE1 (P41903) | 10-HO-dec-2-enoyl-CoA | 7.7 | **0.381** | Overexpress; high kcat, lowest FBA burden |
| A1 | TES1/PTE1 (P41903) | dec-2-enoyl-CoA | 6.5 | 0.449 | Overexpress; shared thioesterase step |
| A2 | CYP52M1 (B8QHP1) | dec-2-enoyl-CoA (route B) | 3.7 | 1.212 | Overexpress; pathway bottleneck, about half the enzyme of route A |

### 4.2 Consumption side (knockdown/deletion)

| Priority | Gene (UniProt) | Substrate | Predicted kcat (s⁻¹) | Action and rationale |
|---:|---|---|---:|---|
| A3 | FOX2 (Q02207) | 10-HO-dec-2-enoyl-CoA | **28.6** | Knock down/delete; highest consumption-side prediction, bypasses POX1 |
| A4 | SFA1 (P32771) | 10-HDA | 23.0 | Knock down/delete; strongest 10-HDA terminal-oxidation evidence, easiest assay |
| A5 | POT1 (P27796) | 3-oxodecanoyl-CoA | 15.0 | Knock down/delete; beta-oxidation chain shortening |
| A6 | POX1 (P13711) | decanoyl-CoA | 9.4 | Delete; standard target, but single knockout may be insufficient |
| A7 | HFD1 (Q04458) | 10-oxodecanoate | 4.6 | Knock down/delete; literature over model |

Tier B (8 entries): ADH1, ADH2, ALD2, FAA2 (production and consumption rows), CYP52M1 route A, CYP153A, AlkJ.
Tier C: ALD3, ALD6, CYP505 (control), fadM (export; not kcat-ranked).

### 4.3 Three key judgments

1. **TES1 is the low-burden first choice.** 0.38–0.45 mg/gDW; it is not limiting at realistic enzyme levels.
2. **CYP52M1 is the bottleneck but hard to assay.** Membrane P450 requiring CPR/NADPH; route B needs about half the enzyme of route A.
3. **Consumption risk is quantitative.** FOX2/SFA1/POT1/POX1 all have higher predicted kcat than the production side; deleting POX1 alone may be bypassed by FOX2.
4. **HFD1 is the literature-over-model case.** The model gives 4.6 s⁻¹ (lowest), but MetaTwin ranks it first on long-chain aldehyde evidence; the 0.68-log (≈4.8-fold) gap is still smaller than the sd. (Values re-run after the 2026-11-28 C10 SMILES correction.)

---

## 5. L2 pilot proposal

### 5.1 Recommended design (ADH/ALDH consumption side)

- Family: SFA1, ADH1, ADH2 + 5 homologs = 8 constructs.
- Substrate: 10-HDA (commercially available); optional 10-oxo as a second substrate.
- Readout: NAD⁺/NADP⁺ reduction at 340 nm, continuous absorbance.
- Scale: 8 constructs × 3 independent protein batches = 24 measurements (8 qualified records).
- Preregistration: freeze the model ranking of the 8 constructs before measuring.
- Success criteria: purity ≥90%, initial substrate consumption ≤10%, batch CV ≤25%, top-half direction not reversed.

### 5.2 Budget and timeline

| Item | Cost (10k CNY) |
|---|---:|
| Gene synthesis/cloning for 8 constructs | 0.8–1.6 |
| Substrates/cofactors/consumables | 0.3–0.6 |
| Expression/purification consumables | 0.8–1.5 |
| Plate-reader time and general consumables | 0.5–1.0 |
| Subtotal | 2.4–4.7 |
| 20% contingency | 0.5–0.9 |
| **Total** | **2.9–5.6 (quote 3–5)** |

Timeline: 6–8 weeks (gene synthesis 2–3 weeks + expression/purification 3 weeks + assay/analysis 2 weeks).

### 5.3 Why not start with CYP52M1

It is a membrane P450 requiring CPR/NADPH/detergent; in vitro reconstitution has a high failure rate. If the assay fails, it is impossible to distinguish "the model is wrong" from "the system is wrong." CYP52M1 belongs in the panel phase.

---

## 6. Experimental data types to collect

This section is the **data-delivery specification** for the experimental group. The goal is not "as much as possible," but every row traceable to a construct, substrate, batch, and raw file, and directly usable for `log10_kcat` / `log10_km` / `log10_kcat_per_km` labels.

### 6.1 Data package overview

| File | Purpose | Minimum requirement |
|---|---|---|
| `constructs.csv` | Construct roster | One row per construct; exact final chain |
| `sequences.fasta` | Final assayed chain sequences | One-to-one with constructs |
| `protein_batches.csv` | Expression/purification batches | ≥3 batches per construct |
| `assay_conditions.csv` | Assay conditions | Constant within a campaign |
| `raw_rates.csv` | Raw initial rates | ≥8 concentration points per record |
| `kinetics_fit.csv` | Fitted parameters | Vmax/Km/kcat/kcat/Km + R² |
| `negatives_attempts.csv` | Negative/failed/censored | Retain every attempted row |
| `campaigns.csv` | Campaign metadata | One row per campaign |
| `provenance.json` | Source/license/hash | Row-level traceability |
| `in_vivo.csv` (optional) | Fermentation/titer | Time series per batch |

### 6.2 Construct and sequence data

| Field | Description | Required |
|---|---|---|
| `construct_id` | Unique ID (gene_variant_tag) | Yes |
| `gene` / `uniprot` | Gene name and UniProt | Yes |
| `parent_construct` | Parent construct | No |
| `mutations` | HGVS or site list | Yes (if any) |
| `tag` / `linker` / `cleavage_site` | Tag, linker, cleavage site | Yes (if used) |
| `mature_termini` | Mature N/C termini | Yes (if applicable) |
| `oligomeric_state` | Monomer/dimer/complex | Yes |
| `expression_host` / `plasmid` | Host and plasmid | Yes |
| `sequence_sha256` | FASTA file hash | Yes |

**Hard rule:** the sequence must be the exact chain that was assayed, not the UniProt representative. Tags, linkers, cleavage scars, mutations, and processed termini must be complete. Constructs without an exact sequence are excluded.

### 6.3 Protein production and QC

| Field | Description | Acceptance |
|---|---|---|
| `batch_id` | Independent expression/purification batch | ≥3 per construct |
| `expression_condition` | Host, temperature, induction OD, duration | Complete |
| `purification_method` | Affinity/IEX/gel filtration | Complete |
| `tag_cleavage` | Removed? enzyme/conditions | Complete |
| `buffer` | Full storage buffer composition | Complete |
| `concentration_mg_ml` | Total protein concentration | A280/BCA, method stated |
| `active_enzyme_nM` | Active enzyme concentration | Measured, not total protein |
| `purity_percent` | SDS-PAGE/Coomassie purity | ≥90% |
| `yield_mg_l` | Purification yield | Recorded |
| `storage` / `freeze_thaw` | Storage and freeze-thaw cycles | Recorded |

### 6.4 Assay conditions

| Field | Description |
|---|---|
| `campaign_id` | Same paper/same experimental campaign |
| `substrate_cid` / `substrate_smiles` | PubChem CID or isomeric SMILES |
| `cofactor` / `cofactor_conc` | NAD⁺/NADP⁺/FAD/O₂ etc. |
| `buffer` / `pH` / `temperature` | Full composition, pH, measured temperature |
| `ionic_strength` / `additives` | Salt, metals, detergent, DMSO |
| `enzyme_conc_nM` | Active enzyme concentration |
| `detection` / `wavelength` / `path_length` | Readout and path length |
| `plate` / `instrument` | Plate type and instrument |
| `calibration` / `blanks` | Standard curve, blanks, zero-substrate control |

### 6.5 Raw rates and fitting

| Field | Description | Acceptance |
|---|---|---|
| `substrate_conc_uM` | Non-zero concentration series | ≥8 points |
| `time_points` | Time series | ≥4 points in the linear range |
| `initial_rate_uM_min` | Initial rate | Substrate consumption ≤10% |
| `replicate` | Technical replicates | ≥2 wells per point |
| `blank` | No-enzyme/zero-substrate | Every plate |
| `consumption_percent` | Consumption within the initial-rate window | ≤10% |
| `linear_range` | Linear range | Recorded |
| `raw_file` | Raw instrument file path/hash | Required |
| `model` | Michaelis-Menten/Hill/other | Recorded |
| `Vmax` / `Km` / `kcat` / `kcat_per_km` | Fitted parameters + units | Required |
| `R2` / `parameter_CI` | Fit quality | Required |
| `saturation_evidence` | Highest concentration ≥5×Km | Required |

**Hard rule:** `kcat = Vmax / [E]active`. A single-point rate cannot be converted to kcat. No interpolation or imputation of missing conditions. Model predictions are never labels.

Note: the CSV field name for initial-rate-window consumption is `substrate_consumption_percent`.

### 6.6 Negative, failed, and censored data

| Field | Description |
|---|---|
| `status` | inactive / not_detected / failed_expression / failed_purification / censored |
| `detection_limit` | Detection limit (required for censored rows) |
| `reason` | Failure reason and observed behavior |
| `evidence` | Raw file, gel image, chromatogram |
| `retained` | Must be true; never delete an attempted row |

### 6.7 Campaign metadata

| Field | Description |
|---|---|
| `campaign_id` | Same paper/table/conditions |
| `lab` / `operator` | Laboratory and operator |
| `date` | Assay date |
| `protocol_version` | Protocol version |
| `deviations` | Deviation log |
| `instrument` / `environment` | Instrument and environmental conditions |

### 6.8 In vivo/fermentation data (optional)

| Field | Description |
|---|---|
| `strain` / `plasmid` | Strain and plasmid |
| `medium` / `scale` | Medium and scale |
| `time` / `OD600` / `glucose` | Time series |
| `product_titer` / `byproducts` | 10-HDA titer and byproducts |
| `DCW` | Dry cell weight |
| `replicate` | Biological replicates |

### 6.9 Source, license, and identity

| Field | Description |
|---|---|
| `doi` / `pmid` | Literature identifiers |
| `source_type` | Experiment/literature/public database |
| `license` | Data license and redistribution boundary |
| `row_mapping` | Table/figure/row to record mapping |
| `sha256` | Raw file hash |
| `acquisition_date` | Acquisition date |

### 6.10 Acceptance gates (summary)

- Purity ≥90% by SDS-PAGE/Coomassie.
- Substrate consumption ≤10% within the initial-rate window.
- ≥8 non-zero substrate concentrations; highest ≥5× fitted Km.
- ≥4 time points confirming linearity.
- ≥2 technical wells per point; ≥3 independent protein batches per construct.
- Technical CV typically ≤15%; inter-batch kcat CV typically ≤25%.
- Every plate has a no-enzyme blank, zero-substrate control, product standard curve, and reference enzyme.
- Every attempted row is retained; negatives/censored are not deleted.
- Exact construct sequence + defined substrate + row-level provenance are all mandatory.

---

## 7. Data governance and blinding

1. **Freeze before measuring.** Construct roster, substrates, conditions, model checkpoint, and predicted ranking are frozen and SHA256-bound.
2. **Blind prediction.** Model predictions are deposited in `blind-predictions.csv` before the experimental team sees them.
3. **Independent custodian.** Labels are held by a non-modeling team member and revealed once.
4. **One-time evaluation.** The panel is evaluated once; the primary endpoint is not changed and the sample is not extended because of a null result.
5. **Keep failures.** Expression failures, purification failures, non-detects, and inactive constructs all go into `negatives_attempts.csv`.

---

## 8. Timeline and decisions requested

| Stage | Duration | Deliverable |
|---|---|---|
| L1 | Completed | 20 triage entries + this report |
| L2 pilot | 6–8 weeks | 8 constructs × 3 batches; 24 measurements; directional conclusion |
| L3 panel | 20–24 weeks | 8+2 families; 108–128 records; blinded evaluation |

**Decisions requested:**

1. Target product: 10-HDA or 10-oxo/sebacate?
2. Pilot family: ADH/ALDH (recommended), TES1 (more relevant, costlier), CYP52M1 (hardest).
3. Approve the CNY 30,000–50,000 pilot and assign one experimentalist.
4. Nominate an independent data custodian for the panel.

---

## 9. Evidence paths

- Triage table: `configs/10hda_candidate_shortlist.json`, `artifacts/10hda-small-model/l1_shortlist.csv`
- Decision brief: `docs/10HDA_DECISION_BRIEF_CN.md`
- Predictions: `artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json`, `task2_10hda_terminal_oxidation-predictions.json`
- FBA: `artifacts/fusion-yeast-pilot/pilot_results.json`
- Literature: `artifacts/external/synbiofoodb/c10_screen/`, `docs/SYNBIOFOODB_INTAKE_20261031_CN.md`
- Comparison: `docs/10H2DA_YEASTMETWIN_COMPARISON_20261004_CN.md`
- Panel: `docs/PANEL_PROTOCOL_20261020_CN.md`, `docs/PANEL_DATA_DICTIONARY_20261020_CN.md`, `docs/PANEL_G0_BLOCKERS_CN.md`

---

## 10. Boundaries

- This report is a decision aid, not a validated ranker. Model sd≈1.3; most A-tier gaps are smaller than one sd.
- There is no Km head, so kcat/Km cannot be computed; the 10-HDA affinity dimension is missing.
- FBA values are simulations; the enzyme levels are the minimum needed to sustain the anchor flux, not measured expression.
- Literature evidence (HFD1) outranks the model; this is "model + mechanism + literature" triage, not a model win.
- The pilot only establishes assay feasibility and direction; statistical ranking validation requires the panel.
