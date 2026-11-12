# Current Results

> **2026-11-12 retraction, resolved:** the original CatPred-DB conditional-v2 metrics
> (1.2004 ± 0.0307), the M1 ensemble (1.1064 / 1.1047), its calibration and seed variance,
> and the 10-HDA conditional surface were produced by a per-split Dataset that closed over
> the loop variable, so train/validation/test all served the test split. Four conditional
> runs were repeated with loader isolation and with `reaction_smiles` matching the CLI
> adapter. Aligned official-split test RMSE is **1.1984 ± 0.0177** (1.1783 / 1.2117 /
> 1.2053); condition-zero ablations are 1.2008 / 1.2529 / 1.2380. The official split is
> still sequence-leaky (2,226/2,316 test rows share a 20% train cluster). The M2
> family-cold split (zero cluster overlap, 19,168/2,279/1,704 rows) gives chunk **1.5282**,
> ESM2-t12 frozen **1.5445**, conditional **1.5589**, and a three-member ensemble **1.5129**:
> the official-split ensemble **1.1399** degrades by **0.373 RMSE (33%)** under
> leakage-controlled evaluation. The recomputed three-member ensemble remains a leaky-split
> reference, not a tool. See `docs/CATPRED_M2_FAMILYCOLD_RESULTS_CN.md`,
> `docs/CATPRED_CONDITIONAL_RETRACTION_CN.md`, `docs/CATPRED_M1_DISPOSITION_CN.md`, and
> `configs/catpred_retractions.json`.

> October 20 prospective-panel drafting: the wet-lab kcat panel now has a draft protocol,
> data dictionary, budget/timeline, and machine-readable parameter file. It is a separate
> unpublished cohort targeting 108–128 records across 8 primary + 2 backup families; it
> does not count toward the temporal literature pool's 300/30/50 gates unless later
> published, licensed, and re-audited. No families, constructs, labels, or predictions were
> generated. See `docs/PANEL_PROTOCOL_20261020_CN.md`,
> `docs/PANEL_DATA_DICTIONARY_20261020_CN.md`, and
> `docs/PANEL_BUDGET_TIMELINE_20261020_CN.md`.

> October 7 small-molecule follow-up: three additional full texts acquired, six reference queries screened, and three LcOe 229 measurements staged with temperature/pH/enzyme concentration. Four no-hit queries represent two sources, not four families. LcOe GenBank/PDB sequences differ at four residues; 13B22 mutation numbering also disagrees with its deposit. CsCE/AOL reference queries have development hits and remain distinct from unconfirmed assayed constructs. Zero admissions; 201 carry-forward / eight held unchanged. See `docs/SMALL_MOLECULE_FOLLOWUP_20261007_CN.md`.

> October 7 priority-source follow-up: all five FLS PDB-reference queries (WT plus four variants) have qualifying development hits, around 93% identity; exact experimental constructs remain unconfirmed and the source is deprioritized. Six AxyAgu115A rows use polymeric beechwood xylan and fail the frozen defined-substrate scope. Supplements remain inaccessible; the Figshare supplement also carries a different license. Zero admissions or predictions; 201 carry-forward / eight held unchanged. See `docs/PRIORITY_SOURCE_FOLLOWUP_20261007_CN.md`.

> October 7 public ranking-data batch: five primary full texts recovered from six attempts, with 23 table-level candidate rows (not admissions). Q9UUN9 WT reference has two qualifying development hits; unqueried variants remain unresolved. Three supplement requests timed out and one full-text endpoint failed. Zero additions; frozen pool/protocol hashes verified. Formal external evaluation remains gated. See `docs/PUBLIC_RANKING_BATCH_20261007_CN.md`.

> October 7 design follow-up: citrate-synthase fixed-cosubstrate conditions recovered from primary Methods; its four rows remain held for replicate mapping/response units after read-only workbook inspection. Metadata-only size sensitivity leaves six candidate groups / 55 rows / three sources at a proposed n>=5 rule (not frozen). Uniform-rank null simulation completed without external labels or predictions. Draft evaluation rules saved; 201 carry-forward / eight held unchanged. See `docs/RANKING_DESIGN_AND_WORKBOOK_20261007_CN.md`.

> October 6 ranking campaign review: all 106 pending campaign/protocol rows reviewed as 26 metadata groups. Shared measurement-context evidence supports 83 candidate rows in 16 groups across seven sources; 23 rows remain held for assay comparability, complex representation, readout scope or source uncertainty. None is evaluation-ready. Absolute eligibility remains 201 carry-forward / 8 held; no admissions or predictions. See `docs/RANKING_CANDIDATES_REVIEW_20261006_CN.md`.

> October 5 full-pool quality register: all 209 records reconciled. Original-protocol record eligibility carried forward for 201 (28 families / 65 substrates); eight CtNDT inosine rows held for source consistency, zero deletions. This inherits prior primary-source reviews and is not 201 newly re-curated or evaluation-ready rows. Ranking: 61 rows have only one sequence within current condition partitions; 148 remain candidates across 33 multi-sequence metadata groups, all pending. Additional gap if holds remain: 99 records and two families. See `docs/POOL_QUALITY_REGISTER_20261005_CN.md`; no predictions.

> October 5 priority-group detail audit: reviewed 29 existing rows (8 CtNDT inosine, 21 sulfoglycosidase). CtNDT has a main/supplement replicate-count conflict and a D62N table/plot scale flag; its existing SD column must not be interpreted as verified SD. Sulfoglycosidase initial-rate measurement and enzyme normalization are documented, with 7/7/7 parent blocks; uncertainty and figure-caption range issues remain. Two new sources screened, zero admissions. Pool **209 / 28 / 66**, no predictions. See `docs/PRIORITY_CAMPAIGN_DETAILS_20261005_CN.md`.

> October 5 completed campaign classification: all 18 remaining buckets reviewed (21 total including the earlier three). This round: 12 common-condition candidates from five sources, two requiring condition splits, four held for metadata. None is evaluation-ready. Missing-condition detection corrected from four to five buckets; historical inventory preserved, v2 is current. Pool remains **209 / 28 / 66**, no predictions. See `docs/CAMPAIGN_REVIEW_COMPLETE_20261005_CN.md`.

> October 5 first campaign audit: 3 of 21 provisional groups reviewed. RacX has one source-supported common-assay subset; DNPH1 requires assay-design comparability review and GFUS requires readout/product-specificity review. No campaign is yet evaluation-ready. Recovered PMC11213884 supplements report fixed-concentration specific activities, not a verified absolute kcat endpoint; no admissions. Pool remains **209 / 28 / 66**. See `docs/CAMPAIGN_AUDIT_20261005_CN.md`.

> October 5 scope refinement: the main question is now within-campaign enzyme ranking from absolute kcat predictions under matched substrate and assay conditions. A metadata-only inventory of 209 accepted rows identifies 21 provisional buckets with at least three sequence signatures across 13 sources; four buckets lack pH or temperature. These are not confirmed independent campaigns. FcCGT construct tracing continues; no new admissions or predictions. See `docs/RESEARCH_SCOPE_AND_DATA_20261005_CN.md`.

> October 5 reassessment: CtCBP WT and the published S497G reference both have qualifying development hits. FcCGT supplementary Table S2 is recovered and its reference has no hits, but three rows remain pending full construct and prior-study deduplication. No admissions: **209 records / 28 families / 66 substrates**. Fifteen saved comparison input hashes verified. The current model has not established a strong-baseline advantage or reliable engineering ranking; the project remains evidence development, not PLOS Computational Biology submission-ready. See `docs/PROJECT_REASSESSMENT_20261005_CN.md`.

> October 4, follow-up verification: recovered 5JGY and excluded its AKR4C13 construct after a qualifying development hit. CaCA deposited mutant/core have no hits but its loop sequence conflicts with the article narrative; PSA_Lip supplemental coding sequence matches its reference precursor but the assayed mature boundary remains unresolved. No new admissions: **209 records / 28 families / 66 substrates** remain current. See `docs/TARGETED_FOLLOWUP_20261004_CN.md`.

> October 4, targeted curation: PlLtn3D adds 10 accepted measurements after full-construct and core homology checks. Fresh global audit `artifacts/external/temporal-global-family-audit-20261004-targeted/readiness-audit.json` reports **209 records / 28 global families / 66 substrates / 21 sources**. Still 91 records and 2 families short. HsEst and R75estA remain pending with explicit condition/construct evidence gaps. No external predictions. See `docs/TARGETED_CURATION_20261004_CN.md`.

> October 4, second batch: three previously pending AaCSE1 measurements are now accepted after documented construct reconstruction using the deposited CDS, exact terminal-primer checks and the original manufacturer vector map. The new independent audit `artifacts/external/temporal-global-family-audit-20261004-batch2/readiness-audit.json` reports **199 records / 27 global families / 60 substrates**, from 20 sources. This round adds 3 records, 1 global family and 2 substrates. Another 20 full texts were screened (13 compatible article licenses); six new reference sequences were checked, five without qualifying development hits, but none of those new sources is yet accepted. No external predictions. See `docs/PUBLIC_DATA_BATCH2_20261004_CN.md`.

> October 4: public-data batch curation added four Ta0887 measurements. The new independent global audit (`artifacts/external/temporal-global-family-audit-20261004/readiness-audit.json`) contains **196 records / 26 global families / 58 substrates** from 19 sources; the previous audit remains unchanged. This is a net gain of 4 records, 1 family and 4 substrates. The frozen record/family gates still fail (104 records and 4 families short). No external model predictions were run. See `docs/PUBLIC_DATA_BATCH_20261004_CN.md` for the 637-record discovery batch, 33 full texts, 15 component screens and explicit pending-source limitations.

> October 3: the evidence sprint has started. The accepted external pool remains 192 records / 25 global families / 54 substrates, with no external predictions. EstSIT01 dispositions are now source-specific: the later paper's conditional activity discrepancy is not applied to the earlier paper. Initial discovery saved 14 metadata records and screened four full texts; three article licenses do not meet the protocol, and one plant CCD source proceeds to sequence prescreening. See `docs/EVIDENCE_SPRINT_20261003_CN.md` and `docs/PUBLICATION_EVIDENCE_MATRIX_20261003_CN.md`. The seven-day plan is scheduled work, not completed validation or an automatic background job.

> September 29: the nested family holdout selector comparison is complete (2,127 outer records, 266 families, drawn solely from the original training partition). NLL versus RMSE selection gives outer RMSE 1.48104 versus 1.48669; the RMSE-rule-minus-NLL-rule difference is +0.00565, CI [-0.01735, 0.03108]. RMSE selection worsened Gaussian NLL and reduced 2-sigma coverage from 92.31% to 88.36%. No selector replacement is supported. This split is distinct from the original test and is not pristine external confirmation. See `docs/NESTED_FAMILY_SELECTION_RESULTS_CN.md`.

> September 28 current-code **retraining and internal evaluation completed**: RMSE **1.41730 ± 0.03568**, MAE **1.09622 ± 0.03063**, Pearson **0.36770 ± 0.01771** across seeds 7/42/123. These replace neither the historical results nor their replay: they are the separate current-method results. Mean errors are higher than CatPred, CataPro and UniKP; paired intervals do not establish superiority. See `docs/CURRENT_RETRAIN_RESULTS_CN.md`. This is an already-observed internal test, not independent confirmation.

> September 28: adapted CatPred Mode B completed all 30 members and the frozen 1,646-row internal test. Three 10-member ensembles give RMSE **1.38932 ± 0.01747**, MAE **1.07436 ± 0.01440**, Pearson **0.38967 ± 0.02790** (seed sample SD). Historical BioCandidateRanker minus CatPred RMSE is **0.00230**, with family-bootstrap 95% CI **[-0.05546, 0.06337]**. Superiority and equivalence are not established. Current-code replay remains distinct from retraining. See `docs/CATPRED_INTERNAL_COMPARISON_CN.md` for the complete comparison and adaptations.

> September 18 replay audit resolved: all historical ESM2 scores reproduce within 1.2e-7 using the historical encoder forward and historical CLI default batch 64. They remain historical-implementation results, not current-code results (current-code checkpoint replay RMSE 1.39560). Paired family intervals for both versions do not establish superiority over CataPro or UniKP. See `docs/PAIRED_FAMILY_AND_REPLAY_AUDIT_CN.md` before interpreting historical tables below.

Results date: 2026-07-27. Software release state updated: 2026-08-21.

## September 2026 Publication Diagnostics

September 18: **CataPro fixed-split retraining and one-time internal test completed**.
Seeds 7/42/123 give RMSE **1.3876 ± 0.0195**, MAE **1.0650 ± 0.0105**,
Pearson **0.4320 ± 0.0004** on the existing 1,646-record test. These are seed SDs,
not confidence intervals. Compared with BioCandidateRanker ESM-2 (1.3916 RMSE,
0.3810 Pearson), CataPro has slightly lower mean error and higher correlation;
BioCandidateRanker superiority is not established. CataPro uses the official head
and defaults with validation early stopping on our fixed split instead of upstream
ten-fold training. Model capacity, inputs and selection differ across comparators.
No temporal/prospective pool was scored. Frozen checkpoints, exact input hashes,
three prediction files and recomputed metrics are verified. See
`docs/CATAPRO_INTERNAL_COMPARISON_CN.md`, `docs/CATAPRO_MODE_B_RUNBOOK_CN.md`,
`configs/catapro_internal_test_freeze.json`, and `artifacts/catapro-mode-b/internal-test/`.

September 17 PCB readiness audit: fixed upstream CatPred/CataPro source versions,
verified existing split-file hashes, and audited CataPro's published kcat data.
The local test has 1,127/1,646 exact sequence/canonical-SMILES pair matches in the
union of CataPro's ten-fold dataset; released ensemble inference is therefore not
an independent comparison on this test. Same-split retraining is required.
The current UniKP context inputs are organism, EC, enzyme type, and an empty
reaction field, not pH/temperature. CataPro's head passed a synthetic-only GPU
forward/backward smoke; no new real-data predictions were produced. Details:
`docs/PCB_BASELINE_AND_ENDPOINT_AUDIT_CN.md` and `artifacts/pcb-readiness/`.

The September 17 post-hoc ESM-2 modality diagnostic completed all six new runs on the
already observed 1,646-record homology-cold internal test. Three-seed RMSE mean ± SD:
protein only 1.5025 ± 0.0064; protein + substrate 1.4454 ± 0.0156; full reference
1.3916 ± 0.0183. All paired seed differences favored adding substrate and then
reaction context. The frozen protocol is
`configs/esm2_modality_diagnostic_protocol.json`; verified machine-readable results
are at `artifacts/esm2-modality-diagnostic/summary.json`. These are post-hoc internal
diagnostics, not independent same-endpoint validation. The prospective external pool
remains below its frozen record and family gates and has not been scored.

## Software Release State

The scientific results below are unchanged since 2026-07-27. The closed software
implementation has advanced through maintenance releases:

- `software-implementation-v1` (2026-07-27): initial archived baseline at
  `configs/software_implementation_release_v1.json`. The normalized kinetics path, frozen
  homology/global audit, grouped validation-only calibration, conformal intervals,
  prospective-ranking governance, and simulated-flux smoke are implemented and tested.
- `software-implementation-v3`: restored tracked data package and refreshed archive receipt.
- `software-implementation-v4`: fixed governed functional defects in prediction and ranking.
- `software-implementation-v5` (2026-08-21): fixed medium-severity robustness and
  engineering issues, added `scripts/verify_software_release.py`.
- `software-implementation-v6`: engineering closeout release; curated scripts expose the
  development corpus through `--development-corpus`, and the release verifier default now
  points at the current closed baseline instead of v1.
- `software-implementation-v7`: re-freeze after the MMseqs2 subprocess-decoding hardening
  in `src/biocandidate/data/homology.py` and the verifier default bump; frozen file scope
  unchanged from v6.
- `software-implementation-v8`: added the enforceable lint gate and re-pinned the frozen
  file list without changing scientific results.
- `software-implementation-v9` (2026-10-19): pinned `ruff==0.15.22`, which is the version
  validated locally; the unpinned range resolved to a newer release whose default rules
  flagged 467 findings the pinned gate does not. Frozen file scope unchanged from v8.
- `software-implementation-v10` (2026-10-23): documentation pass; English module docstrings and targeted comments across src/, scripts/ and tests/ with zero behavior change (AST-verified), frozen scope inherited from v9.

- `software-implementation-v11` (2026-10-24): bilingual documentation pass; Chinese translations appended to the English docstrings across src/, scripts/ and tests/ with zero behavior change (AST-verified on all 216 files), frozen scope inherited from v10.

- `software-implementation-v12` (2026-11-12): governance repair release. Fixed the conditional kcat DataLoader closure leak, added `configs/catpred_retractions.json`, demoted the M1 ensemble to a leaky-split reference, made the CI freeze gate verify tracked files on a fresh clone, migrated archive/dashboard/workbench defaults off v6, and fixed UTF-8 git path decoding. Frozen file list unchanged (38 files); no new scientific claim.

The closed baseline is `configs/software_implementation_release_v12.json`; v1 through v11
remain as historical records.

Calibration coverage is partial: `artifacts/uncertainty-calibration-v2/grouped-cv.json`
matches `artifacts/full-homology-baseline/best.pt` (identity calibrator, 1,640 validation
records) and the workbench returns conformal intervals for it. Other checkpoints have no
matching artifact, and the artifact is not an external calibration claim.

The following scientific workstreams are `blocked_pending_external_data`:

- independent absolute-kinetics benchmark expansion;
- governed Km training;
- governed absolute-activity training;
- experimental-flux training;
- prospective candidate-ranking evaluation.

Broad literature discovery is no longer the primary workstream. Targeted requests,
experimental collaboration, and the post-arrival workflow are documented in
`docs/TARGETED_DATA_REQUESTS.md`, `docs/EXPERIMENTAL_COLLABORATION_SPEC.md`, and
`docs/DATA_ARRIVAL_RUNBOOK.md`.

The targeted evidence phase has now been executed and is recorded in
`artifacts/external/evidence-phase-receipt-2026-07-27.json`. It found no qualifying public
108-row/five-family absolute-kinetics batch, no independently custodied unobserved campaign,
and no currently governable Km or experimental-flux corpus. SABIO-RK exposes substantial
row-level Km metadata, but exact assay chains and permission for the intended training and
artifact use remain unresolved. The targeted yeast flux table lacks units, condition and
replicate metadata, uncertainty, methods, citations, and complete model mappings. No model
was trained from either source, and no closed test was reopened.

## Data Audit

- Raw rows: 17,010
- Accepted after upstream-compatible filtering: 16,838
- Rejected: 172
- Duplicate sequence-SMILES pairs: 395
- Conflicting duplicate measurements: 215
- Conflict policy for reported runs: median on the log10 scale
- Source SHA256: `13643b0b36374f8d3f64d8b014882cf1b3b58946eeaae2b9dcd59e8b2c2d6719`
- Source size: 12,132,719 bytes

The corpus has corpus-level provenance only, redistribution permission is not verified,
and overlap with existing kinetic predictors prevents independent benchmark claims.

## Prospective Temporal Curation

> October 19 current-state reconciliation: the 2026-10-04 targeted audit reports
> **209 accepted records / 28 families / 66 substrates / 21 sources**; the
> 2026-10-05 quality register carries **201 / 28 / 65** forward with eight CtNDT
> inosine rows held. The 2026-07-27 strict audit (192 / 25 / 54) remains pinned in
> the v9 manifest but is superseded for current counts. No predictions were run.

The prospective protocol was frozen before curation at
`configs/temporal_absolute_kinetics_protocol.json`. It requires a primary article dated
2023 or later, CC0 or CC BY 4.0 measurement data, record-level provenance, zero exact
sequence-substrate overlap, and no UniKP MMseqs2 hit at 30% identity and 80% coverage.
No model predictions have been generated for this pool.

The strict registry audit at
`artifacts/external/temporal-absolute-kinetics/registry-readiness-audit.json` supersedes
earlier pool summaries. It reports 192 finalized records with status
`accepted_homology_cold_pool` and 54 globally unique substrates, where substrate identity
is the PubChem CID of the primary or varied, measured substrate. The frozen global audit maps all 192
records from 18 sources to 203 exact row/component sequences and groups them into 25 global
families. The label-independent 20-record family cap retains all 192 records and 54 registry
substrate identities. These counts
must not be reported as a final benchmark size.

CM/CDT homology is now complete for source `europepmc-PMC10520331`. The source contributes
17 saturation-qualified accepted records, comprising 10 isolated CM and 7 isolated CDT
measurements across 12 accepted exact sequences. MMseqs2 found zero development-corpus
hits. Frozen `linclust` grouped all 13 exact assayed constructs into seven source-level
clusters using MMseqs2 version `5d152c612b6ad2a56f657b7a02c127eceaea2a75`, 30% minimum
identity, 80% coverage, and coverage mode 0. The family-cluster SHA256 is
`19a029ee1e80a645c9253e9aa24a552ee8c45330249860b8e55321bf20363dc5`.

The frozen global family count is 25. The record gate is blocked at 192 < 300 and the
family gate is blocked at 25 < 30; the 50-substrate gate passes with 54 identities. The fourth- and
fifth-round machine-readable discovery registries screen 13 and at least 15 additional
absent-by-source families, respectively. No source in either round clears every exact
construct, substrate, saturation/endpoint, license, and homology gate. Fifth-round source
`biostudies-S-EPMC11742315` was fully acquired and curated: eight unique finite ShPepV
rows have exact `QKQ29470.1`/`A0A657M1L9` plus `ENLYFQG-His10` constructs and defined
PubChem substrates. They remain exclusion evidence because the ShPatB-DTNB coupling step
was not shown non-rate-limiting across the fitted series. The pool therefore remains
blocked, is not an external benchmark, and has not been scored by a model.

PMC12676663 (`10.1021/acs.biochem.5c00561`) contributes no accepted records. Two direct
reciprocal-saturation measurements were curated for phosphite varied at 1.0 mM NAD+ and
NAD+ varied at 20 mM phosphite. The exact 339-aa assay construct is the retained `GSH`
thrombin scar plus O69054 carrying all 17 reported substitutions; its calculated mass of
36,764.37 Da agrees with the reported 36,764.4 Da and observed 36,764.1 Da. Pinned WSL
MMseqs2 found 22 development-corpus hits, including a 98.8%-identity hit over 98.8% query
coverage, so both otherwise eligible `kcat` rows are preserved as homology exclusions.
The fragment-activation rate constants are not direct accepted endpoints. No model
predictions were generated.

BioStudies S-EPMC12781114 (`10.1021/acs.biochem.5c00559`) contributes two compliant direct
reaction-level `kcat` rows: 11 +/- 1 s-1 for NQO-WT and 5.4 +/- 0.2 s-1 for NQO-P78G. Both
are global ping-pong bi-bi fits whose `kcat` is defined at saturated NADH and coenzyme Q0;
the values are not duplicated into substrate-specific labels. The exact pET20b(+) products
are Q9I4V0 residues 1-328 followed directly by His6 (334 aa), with P78G at native residue
78 and no pelB signal or linker. PubChem mappings are CID 439153 (NADH) and CID 69068
(coenzyme Q0). Exact checks against all 17,010 development rows and pinned MMseqs2 searches
both found zero overlap/hits. The explicitly unreliable WT NADH Km/specificity values and
pre-steady-state half-reaction constants remain machine-readable exclusions. No model
predictions were generated.

PMC12894115 (`10.1007/s12010-025-05449-0`) contributes no accepted records. The
supplement discloses an unaccessioned 516-aa SnFDHal ORF, but not the complete His6-tagged
assay construct; the reported `NdeI/XhoI` cloning also conflicts with the SI `EcoRI`
reverse primer. All three Table 1 `kcat` values come from 30-minute coupled endpoint
assays, are mass-balance-incompatible with the stated 5.5 uM enzyme concentration, and
lack saturation evidence for Fre, FAD/reduced-flavin supply, NADH, chloride, and oxygen.
Pinned WSL MMseqs2 found five development-corpus hits for the disclosed ORF, with a best
hit of 39.0% identity over 99.8% query coverage. The rows are retained only as audited
exclusions; no model predictions were generated.

## Governed Task Interfaces

The strict normalized-kinetics v1 JSONL adapter accepts direct experimental `kcat`, `Km`,
and `kcat/Km` labels with per-label provenance. Supported source units are normalized to
`log10(s^-1)`, `log10(M)`, and `log10(M^-1 s^-1)`. The `train` and `evaluate` CLI commands
accept `--data-format normalized-kinetics` and explicit subsets of `log10_kcat`,
`log10_km`, and `log10_kcat_per_km`; training fails when a requested task has no train or
validation observations. The adapter explicitly rejects activity and flux labels so that
unresolved endpoints cannot enter the absolute-kinetics path.

The version-2 calibration workflow performs five-fold model selection across identity,
scalar, and affine-variance Gaussian calibrators using frozen validation MMseqs groups only.
Gaussian NLL is primary, CRPS is secondary, and deterministic ties prefer the simpler model.
For the current `log10_kcat` checkpoint, identity won with validation NLL `1.67734` and CRPS
`0.72184`; scalar and affine variance were worse, so no rescaling is forced. The checkpoint-
bound artifact at `artifacts/uncertainty-calibration-v2/grouped-cv.json` also freezes finite-
sample normalized and unnormalized 90% and 95% conformal intervals. Tests prove that test
rows are not requested and MMseqs groups do not cross folds. This validates the calibration
procedure and its current identity selection; it does not create an independent external
calibration claim.

Nonempty FBA context follows schema v1: an ordered, unique feature-ID list must exactly
match vector width and include model, solver, objective, and condition identities. Flux
labels require an explicit `simulated` or `experimental` type, target reaction, canonical
`log10(mmol gDW^-1 h^-1)` unit, and nonempty provenance. The target reaction is forbidden
from the FBA feature IDs to prevent direct target leakage. Current UniKP FBA masks are all
false. No governed absolute Km, flux, or absolute-activity training result is reported;
the EnzEngDB campaign-percentile ranker is only a relative activity-ranking task.

## Frozen Splits

### Protein Homology Cold

- MMseqs2 version: `5d152c612b6ad2a56f657b7a02c127eceaea2a75`
- Identity threshold: 30%
- Coverage threshold: 80%
- Clusters: 2,204
- Raw accepted rows: 13,470 train / 1,684 validation / 1,684 test
- After median aggregation in the full run: 13,157 train / 1,640 validation / 1,646 test

### Scaffold Cold

- Rows: 13,470 train / 1,684 validation / 1,684 test
- Cross-split scaffolds: 0
- Cross-split proteins: 1,580

### Double Cold Stress Split

- Rows: 16,268 train / 285 validation / 285 test
- Cross-split proteins: 0
- Cross-split scaffolds: 0
- Limitation: a large bipartite component makes the split severely imbalanced.

## Full Model

Architecture: 64 hidden dimensions, two local protein layers, two sparse molecular
message-passing layers, one task-query fusion layer, 536,520 parameters.

Best checkpoint was selected on validation loss after epoch 1 of a three-epoch internal
baseline run.

| Model | Test RMSE | Test MAE | Test Pearson |
|---|---:|---:|---:|
| Train mean | 1.5101 | 1.1795 | 0.0000 |
| Amino-acid composition ridge | 1.5262 | 1.1701 | 0.0891 |
| Morgan radius-2 2,048-bit ridge | 1.6883 | 1.2813 | 0.1717 |
| Protein only | 1.5417 | 1.1821 | 0.1222 |
| Molecule only | 1.5370 | 1.1936 | 0.1085 |
| Task-query multimodal | 1.4638 | **1.1222** | 0.2731 |
| Late-concatenation multimodal | **1.4556** | 1.1287 | **0.3061** |

The seed-42 late-concatenation model used the same split, conflict policy, three-epoch
budget, encoder dimensions, and optimizer settings as the task-query run. It has 485,960
parameters versus 536,520. Its small single-seed RMSE and Pearson advantage did not
establish that late fusion was superior, so a fixed three-seed robustness comparison was
run for the two already evaluated architectures.

### Three-Seed Fusion Stability

The post-hoc robustness protocol was frozen before the six runs at seeds 7, 42, and 123.
This internal test had already been observed, so the analysis measures seed stability and
is not a new confirmatory architecture-selection experiment.

| Fusion mode | RMSE mean +/- SD | MAE mean +/- SD | Pearson mean +/- SD |
|---|---:|---:|---:|
| Task query | **1.4699 +/- 0.0064** | **1.1268 +/- 0.0063** | 0.2471 +/- 0.0282 |
| Late concatenation | 1.4801 +/- 0.0230 | 1.1396 +/- 0.0114 | **0.2821 +/- 0.0278** |

Paired `late_concat - task_query` differences were `+0.0101 +/- 0.0168` RMSE,
`+0.0128 +/- 0.0056` MAE, and `+0.0350 +/- 0.0357` Pearson. Late concatenation had lower
RMSE only for seed 42, while task query had lower RMSE for seeds 7 and 123. Late
concatenation had higher Pearson for all three seeds, although the seed-123 difference
was only 0.0003. Neither fusion mode dominates across endpoints, and the current evidence
does not support a robust task-query advantage.

The two ridge baselines used train-only standardized features and selected
`alpha` from `{0.1, 1, 10, 100}` by validation RMSE before test evaluation. Both selected
the grid boundary at 100. The grid must not be expanded based on the observed test result;
these are fixed-budget classical references rather than fully optimized MLP baselines.

### Feature MLP Baselines

The planned amino-acid-composition and Morgan MLP baselines were run at seeds 7, 42,
and 123 under a protocol frozen before training. Both use train-only standardization, a
`128 -> 64` MLP, dropout 0.1, AdamW, 40 epochs, and lowest validation RMSE selection.
Because the internal test had already been observed, these runs complete the baseline
matrix but are not new confirmatory evidence.

| Feature MLP | RMSE mean +/- SD | MAE mean +/- SD | Pearson mean +/- SD |
|---|---:|---:|---:|
| Amino-acid composition | 1.5777 +/- 0.0121 | 1.2185 +/- 0.0104 | 0.0428 +/- 0.0064 |
| Morgan radius-2 2,048-bit | **1.4756 +/- 0.0024** | **1.1469 +/- 0.0022** | **0.2566 +/- 0.0188** |

The Morgan MLP is a strong single-modality reference. Its mean RMSE is only 0.0057 worse
than the three-seed task-query mean and 0.0045 better than the late-concatenation mean.
The current data therefore do not demonstrate a practically large multimodal advantage.

### Internal Architecture Ablations

Three informative seed-42 ablations used the same task-query training budget. Positive
RMSE deltas indicate degradation relative to task-query seed 42 (`1.4638` RMSE):

| Ablation | Test RMSE | Delta RMSE | Test Pearson |
|---|---:|---:|---:|
| Remove context | 1.5046 | +0.0409 | 0.1908 |
| Shared task query | 1.4911 | +0.0273 | 0.2520 |
| Global-mean protein encoder | 1.4910 | +0.0272 | 0.2278 |

These single-seed, post-hoc diagnostics are consistent with contributions from context,
task-specific queries, and the chunk Transformer, but do not establish causal or
confirmatory superiority. FBA removal is not identifiable because all UniKP FBA masks are
false. Evidence-weight removal is also not identifiable because every record has the same
`unknown` tier and constant weight.

### Uncertainty Objective And Calibration

The heteroscedastic Gaussian NLL objective was compared with a fixed-variance mean-only
head trained by masked MSE at the same three seeds. Fixed-variance coverage is not
interpreted because its unit standard deviation is only an interface placeholder.

| Objective | RMSE mean +/- SD | MAE mean +/- SD | Pearson mean +/- SD |
|---|---:|---:|---:|
| Heteroscedastic Gaussian NLL | **1.4699 +/- 0.0064** | **1.1268 +/- 0.0063** | 0.2471 +/- 0.0282 |
| Fixed-variance MSE | 1.5023 +/- 0.0042 | 1.1524 +/- 0.0161 | **0.2586 +/- 0.0038** |

Paired `fixed - heteroscedastic` RMSE was positive for every seed, with mean
`+0.0324 +/- 0.0053`; MAE increased by `+0.0256 +/- 0.0195`. The heteroscedastic objective
therefore provides a stable point-error benefit under this fixed budget, although it does
not improve mean Pearson.

Each heteroscedastic checkpoint then received one validation-only standard-deviation
scale fitted by closed-form Gaussian NLL minimization. Mean scale was
`1.0017 +/- 0.0514`. Held-out test results were:

| Metric | Before calibration | After calibration | Nominal |
|---|---:|---:|---:|
| 1-sigma coverage | 0.6614 | 0.6594 | 0.6827 |
| 2-sigma coverage | 0.9176 | 0.9188 | 0.9545 |
| Gaussian NLL | 1.8247 | 1.8236 | not applicable |

NLL change was inconsistent by seed (`+0.0130`, `+0.0018`, `-0.0180`) and mean coverage
did not move materially toward nominal values. Validation-only scalar calibration is thus
a negative result and does not establish calibrated uncertainty. No alternative
calibration method is selected using this observed test.

Full-model uncertainty coverage was 0.6659 within one predicted standard deviation and
0.9228 within two. These values are not yet calibrated to nominal 68%/95% targets.

## Scaling

RTX 5060 Laptop GPU, batch size 4, hidden size 64, median of 10 warmed iterations:

| Protein length | Peak allocated memory |
|---:|---:|
| 256 | 20.7 MB |
| 512 | 31.1 MB |
| 1024 | 49.3 MB |
| 2048 | 87.4 MB |

All outputs were finite. Memory growth is consistent with chunked local attention and
sparse molecular message passing rather than full-sequence quadratic attention.

## External EnzEngDB Transfer

EnzEngDB v1 was retrieved from Zenodo DOI `10.5281/zenodo.17310823` under CC BY 4.0.
The official `Data.zip` identity is:

- Size: 30,050,527 bytes
- SHA256: `8013ad81586db2187162aada0709c1cabc7e7d69f03dd5c199776aaf000dd6ea`
- Experiment CSV rows: 462,092
- Strictly accepted rows: 245,945 across 160 campaigns

Rows with non-canonical protein sequences, missing/non-finite fitness, non-concrete
wildcard reactions, or unusable reaction SMILES were rejected. Selection retained at
most 2,000 rows per campaign by lowest SHA256 of candidate ID, independent of fitness.

MMseqs2 search against all UniKP development sequences used 30% identity, 80% coverage,
and coverage mode 0. Homology hits were removed, then the minimum 20 rows per campaign
gate was reapplied. The frozen result contains 6,423 rows across 51 campaigns, with zero
exact sequence overlap and zero exact sequence-substrate overlap. Its selection SHA256
is `8e76932fc76b884ea8cf127934683b43b9e896b057b817488a9dc5533cf1fc4b`.

The internal kcat checkpoint was evaluated as a zero-shot proxy for within-campaign
fitness ranking:

| Metric, macro over campaigns | Result | Random expectation |
|---|---:|---:|
| Spearman | 0.0710 | 0.0000 |
| Pairwise accuracy | 0.5237 | 0.5000 |
| Top-10% enrichment | 0.5943 | 1.0000 |
| Top-10% recall | 0.0648 | approximately 0.1000 |

This is a negative/weak transfer result. The current checkpoint is not suitable for
ranking EnzEngDB engineering variants. EnzEngDB fitness is not kcat, and the activity
head had no training labels, so this is neither external kcat validation nor activity
validation.

### Campaign-Aware Activity Ranking

A dedicated one-task ranker was initialized from the kcat encoder while its ranking head
was initialized from scratch. Fitness values were converted to average-tie percentile
ranks within each campaign. Training batches contained one campaign only and optimized
same-campaign pairwise logistic loss.

Campaign representatives were clustered with MMseqs2 at 30% identity and 80% coverage.
All 13 families containing any frozen-test campaign were excluded. After the 20-row
campaign gate and 500-row cap, the family-cold development split contained:

- Train: 7,345 records, 24 campaigns, 1 large family
- Validation: 441 records, 12 campaigns, 8 families
- Frozen test: 6,423 records, 51 campaigns

The single-family training concentration is an important limitation of the available
data. Three full-model seeds were selected independently by lowest family-cold validation
loss and evaluated on the same frozen test selection:

| Metric | Three-seed mean +/- SD | Campaign bootstrap 95% CI | Random |
|---|---:|---:|---:|
| Spearman | -0.0256 +/- 0.0795 | [-0.0549, 0.0033] | 0.0000 |
| Pairwise accuracy | 0.4910 +/- 0.0275 | [0.4808, 0.5014] | 0.5000 |
| Top-10% enrichment | 0.5973 +/- 0.1363 | [0.4443, 0.7585] | 1.0000 |
| Top-10% recall | 0.0665 +/- 0.0157 | [0.0491, 0.0845] | about 0.1000 |

Seed 7 diagnostic comparisons on the frozen test were:

| Model | Spearman | Pairwise accuracy | Top-10% enrichment |
|---|---:|---:|---:|
| Unmodified kcat proxy | 0.0710 | 0.5247 | 0.5859 |
| Full activity ranker | 0.0647 | 0.5223 | 0.4465 |
| Protein-only ranker | 0.0645 | 0.5202 | 0.6731 |
| Molecule-only ranker | -0.0564 | 0.4816 | 0.8054 |

No trained ranker exceeds random top-decile enrichment, and the three-seed confidence
intervals do not support generalization. Activity ranking therefore remains a negative
result and must not be used for candidate prioritization.

## Frozen IMDH Mutation Landscape

The CC0 Dryad dataset `10.5061/dryad.7nd70`, associated with article
`10.1126/science.1115649`, contains a complete 512-genotype landscape at E. coli
3-isopropylmalate dehydrogenase positions 236, 289, 290, 296, 337, and 341. Each genotype
has fitted `ln(Km)` and `ln(kcat/Km)` values for NAD and NADP, yielding 1,024 derived
`ln(kcat)` observations. Because the deposited file does not resolve the source-unit
constant, only within-cofactor ranking metrics were frozen; absolute RMSE is not reported.

- Source size: 38,761 bytes
- Source SHA256: `7bfd71d78235ade06a9e117b8229ad99b1fe7adceb0a5ed72d708c3e925c2a69`
- Exact UniKP sequence, substrate, and sequence-substrate overlap: 0 / 0 / 0 records
- MMseqs2 hits at 30% identity and 80% coverage: 512 / 512 unique sequences
- Best-hit identity range: 67.7% to 69.4%

The selection and metrics were frozen before either predictor was evaluated. Results are:

| Predictor | Spearman | Pairwise accuracy | Top-10% enrichment |
|---|---:|---:|---:|
| BioCandidateRanker full kcat checkpoint | -0.1659 | 0.4452 | 0.4734 |
| DLKcat `upstream-7c15d0d4a7ac` | -0.2586 | 0.4168 | 0.2840 |
| Random expectation | 0.0000 | 0.5000 | 1.0000 |

BioCandidateRanker scored NAD at Spearman -0.0538 and NADP at -0.2779. DLKcat scored
NAD at -0.2159 and NADP at -0.3012. Neither model recovers the experimental mutation
landscape. DLKcat is a legally runnable GPL-3.0-only comparison, but its record-level
training overlap cannot be audited. This is direct kinetic evidence from a familiar
homologous family, not a homology-cold external validation. The landscape is now closed
to model selection and hyperparameter tuning.

## Interpretation

The implementation is operational and the multimodal signal survives the internal
homology-cold test, but the gain is modest. Three-seed results show lower average RMSE and
MAE for task-query fusion but higher Pearson for late concatenation, with inconsistent
paired RMSE direction. A Morgan MLP nearly matches both multimodal models. The existing
kcat model fails both the
homology-cold EnzEngDB cross-endpoint ranking test and the homologous direct-kinetics IMDH
mutation landscape. DLKcat also fails the latter, so the result is not evidence that the
new model is publication-ready. The next scientific requirement remains a genuinely
independent absolute-kinetics benchmark with auditable training-source overlap, not
further tuning against either frozen external result.
# 2026-09-18 initial replay audit notice (superseded by resolved audit above)

Frozen ESM2 checkpoints did not reproduce historical metrics within 1e-5 under the current implementation. Historical scores remain preserved; do not treat them as verified current-code results. A separately declared current-code audit gives mean RMSE 1.39560, MAE 1.07438, Pearson 0.37493. Exploratory paired bootstrap over 219 test families (5,000 draws) has RMSE contrast intervals crossing zero against both CataPro and UniKP. Details: `docs/PAIRED_FAMILY_AND_REPLAY_AUDIT_CN.md`. This is internal post-hoc evidence, not external validation.
