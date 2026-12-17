# Resume Here

The project was archived on 2026-07-27.

Start with:

1. `docs/PROJECT_STATE_ARCHIVE_2026-07-27.md`
2. `artifacts/project-state-archive-2026-07-27.json`
3. `configs/software_implementation_release_v12.json`
4. `configs/external_data_blockers.json`
5. `configs/catpred_retractions.json`
6. `docs/DATA_ARRIVAL_RUNBOOK.md`

Then run:

```powershell
python scripts\verify_software_release.py --manifest configs\software_implementation_release_v12.json
python -m pytest -q
python -m ruff check .
```

Current scientific state: `blocked_pending_external_data`. The conditional loader/context
corrections and M2 family-cold reruns completed on 2026-11-12. Old checkpoint identities
remain retracted; M1 remains an official-split leakage reference, not a validated tool.
M2 ensemble RMSE is 1.5129 on the within-corpus family-cold split; this is a single-seed
result without independent external validation. See `docs/CATPRED_M2_FAMILYCOLD_RESULTS_CN.md`.

Current quality-aware curation pool: 147 retained records / 46 global families /
57 substrates, with 124 held historical representations and a count gap of 153. This combines inherited
original-gate dispositions with finalized public admissions and explicit newer quality
holds; it is not a blanket certification of every inherited row under all current gates.
Public admissions contain 62 entries: 60 public measurements, including AlinE4(1),
R75estA(1),desB(2),HvACT(2),5THNAT(1),ThdF(1),SftG(1),DDR2-Y740C(1),DDR1-WT-FP(1), plus two requalified versions of existing CS measurements.
Four immutable reviews add 116 inherited holds; the original eight CtNDT holds remain.
The two CS versions restore exact tagged chains without changing original kcat values;
all four old CS representations stay held and reciprocal substrate blocks are not duplicated.
Historical source labels and the original quality register have not been rewritten.
Ta0887 was already inherited:zero new records; only003 is retained under the range
gate. An erroneous unadmitted overwrite was recovered byte-for-byte and never finalized.
No predictions are permitted. Current counts are bound by
`configs/public_kinetics_admissions.json` and
`artifacts/external/temporal-global-family-audit-20261123-batch56-ddr1/readiness-audit.json`.
Use the immutable quality-review files listed by `quality_review_journals` in
`configs/external_data_blockers.json`. See `docs/PUBLIC_KINETICS_PROGRESS_20261121_CN.md`.
All inherited source scopes have been screened; twelve held rows remain current-review-incomplete
and other surviving rows still need final whole-protocol certification.
Latest merged primary ledger:219 works(201 XML,5 PDF,13 web); queue146 active/285 paused.
Batch56 added one new2025 DDR1 measurement; batch57 four and batch58/59 seven scientific reviews added zero.
The13 PAD BAEE fits remain candidates: actual series and N-junction unresolved.
Use batch59-primary-merge-receipt.json and the source-specific evidence-request updates;
unchanged held sources are not re-reviewed or counted again.
The next work order is artifacts/data-pool-management/completion-workplan-20261124.json:
147 retained identities are85 inherited plus62 journal entries; this administrative split
does not certify either group automatically. Complete evidence-bound inherited confirmation,
target the specific missing original materials, then continue eligible public-source batches.
The v12 release artifacts retain their historical 209 / 28 / 66 identities.

Public-source discovery, updated 2026-11-19, is separate from accepted pool evidence:
`artifacts/external/public-database-pilot-20261118/SOURCE_REVIEW_CN.md` and
`source-review.json`. Of 408 reference-no-hit annotation candidates, 19 fail the
first-publication cutoff, 36 have conflicting/unresolved citations, 91 were reviewed
in twelve primary papers (13 excluded annotation items, 78 on evidence
hold), and 262 in 50 papers await primary-source review. The exclusions are 11
polymer-substrate items, one nonsaturating activity mislabeled as kcat, and one
forward product mislabeled as substrate. Separately, 18 PAT1
primary-table candidates are staged in `pat1-primary-staging.json` after removing
two explicitly reused WT table rows; they overlap the database annotations and
must not be added to them. The PAT1 supplement does not resolve complete measured
chains; fixed PRPP saturation also remains unverified. Four additional NADH
pyrophosphatase table rows are staged in `nudc-primary-staging.json`, with the
paper/database accession conflict and initial-rate/coupling evidence unresolved.
Those BRENDA counts are discovery dispositions. Separately, all 134 STRENDA index
rows were fetched: 99 pre-cutoff, 15 recent by PMID metadata, and 20 date-unresolved.
Human NAT16 WT provides one independent limiting-kcat estimate, not multiple
records from repeated XML nodes or both substrate parameter blocks. Its complete
deposited construct, PubChem substrate and pinned homology/global clustering have
passed; see `docs/PUBLIC_KINETICS_INTEGRATION_20261119_CN.md`. No predictions ran.
Second-batch public admission: `docs/PUBLIC_KINETICS_BATCH2_20261119_CN.md`.
The 14 new STRENDA records yielded eight admissions, two substrate-range
exclusions and four non-kcat endpoints. DOI metadata is now 104 pre-cutoff,
29 recent, one unresolved (the unresolved old DOI was rate-limited).
CatLog 2026-11-19 discovery was downloaded and hashed: 205,808 annotations,
7,597 recent-looking positive-kcat/reference candidates, 2,477 reference queries,
3,110 no-hit annotation leads. These are not admissions or date-qualified rows.
Public acquisition recovered after approval. All 1,130 PMID dates resolved on 2026-11-20;
the discovery snapshot contains 2,844 candidate annotations in 431 source groups, not admissions.
Third batch admitted three measurements: docs/PUBLIC_KINETICS_BATCH3_20261120_CN.md.
Fourth-batch ongoing review: docs/PUBLIC_KINETICS_BATCH4_20261120_CN.md.
Use public-primary-source-review-ledger.json and catlog-actionable-review-queue-20261120-batch4.json
in the public pilot directory. The old blocked-source worklist is historical.
Reopen held sources only with new evidence. No predictions ran.

2026-11-20 continuation: batch 4 added 13 measurements (7 Riff-Diff, 4 NagS,
1 LguE, 1 D2HDH). The cumulative ledger now covers 40 primaries, including two
official web-reader reviews; the discovery queue has 394 unreviewed groups.
The original next 15-file acquisition process never started: automatic approval review
timed out on both the initial attempt and the allowed retry. Existing user
authorization remains valid; no unsafe verdict was returned. See
`artifacts/external/public-database-pilot-20261118/batch5-acquisition-blocker.json`.
That original event is historical; see the recovery update below. Do not count
unacquired files as successful downloads.
The pool remains below 300; do not mark the user's task complete or run predictions.

Batch 5 continuation: `docs/PUBLIC_KINETICS_BATCH5_20261120_CN.md`.
Small downloads recovered briefly: nine primary XML files and five supplementary
archives were acquired and hashed. Nine new primary reviews added zero admissions:
three license exclusions, five evidence holds, and one discovery construct error
with full-reference homology. The ledger now covers 49 primaries (47 raw XML,
two web-reader reviews); the source queue is 385 unreviewed / 46 paused or processed.
The hSSADH discovery annotations incorrectly use the removed 47-aa transit peptide;
the full reference already has development hits. The fragment audit flags 101
annotations for construct reconciliation, not automatic exclusion or admission.
See `scripts/audit_catlog_reference_fragments.py` and its SHA-bound report.
Later automatic approvals timed out again, including the single permitted retry
of the small acquisition manifest; those retry processes did not start. All events
are retained in `batch5-acquisition-blocker.json`. The six still-unacquired primary
files are explicitly listed in `batch5-unacquired-primary-manifest.json` in the pilot
directory. Resume acquisition when the approval service recovers. The actual pool
was then 226 / 43 / 75, gap 74; no predictions or new exact-chain MMseqs pass occurred in batch 5.

Batch 6 continuation, compiled 2026-11-21: `docs/PUBLIC_KINETICS_BATCH6_20261121_CN.md`.
GcL added fifteen new AHL measurements after retained TEV S/processed-chain numbering,
source-primer/PDB checks, per-plot maxima, PubChem L stereochemistry, pinned development
no-hit and global family-cap checks. All fifteen retained. Current counts are 241 / 44 /
79, gap 59; the eight CtNDT holds remain excluded. Journal SHA and global audit are bound
in `batch6-gcl-admission-receipt.json`. The cumulative ledger now covers 59 primaries
(57 raw XML, two web reviews); the discovery queue is 375 unreviewed / 56 paused or processed.
Acquisition recovered; earlier approval timeouts are historical. Nine further targeted
queue primaries and two external repository leads are being investigated in batch 7;
do not count metadata, archive entries or raw fluorescence files as accepted measurements.
No predictions ran. Related regression tests: 36 passed; v12 verifier valid.

Batch 7 continuation: `docs/PUBLIC_KINETICS_BATCH7_20261121_CN.md`.
Five PSP fits retained after new independent construct evidence reopened the 2025 hold;
the repeated WT comparator was excluded. Current counts are 246 / 45 / 80, gap 54.
The ledger covers 66 primaries (65 acquired XML, one web-only); queue 368 unreviewed /
63 paused or processed. The original batch-5 manifest is now 14/15 acquired XML.
NgaP2 Source Data exposed high-conversion endpoint concerns, so its apparent fit remains
held despite newly corroborated GPG/native chain. The 2.3-GB Zenodo metalloprotease
archive was inspected with bounded HTTP ranges; 47,667 entries and one raw fluorescence
workbook are not admitted labels. Earlier HTTP404/429 failures were not bypassed.
Regression tests: 39 passed. Six new explicit queue primaries are being acquired in
batch 8; cached previously reviewed Kemp/serine-hydrolase files are not new reviews.

Batch 8: `docs/PUBLIC_KINETICS_BATCH8_20261121_CN.md`. HHHT contributes three distinct
donor/acceptor reactions after exact deposited CDS/native stop, both-substrate ranges,
original slopes and trans chemical structures were checked. Repeated parameter blocks
are not additional labels. Global count 249 / 46 / 81, gap 51; all earlier rows retained.
The ledger now covers 70 primaries (69 XML, one web-only); queue 364 unreviewed / 67
paused or processed. Two HTTP500 sources still failed after one retry and their official
web pages presented CAPTCHA; these were not bypassed or counted as primary reviews.
Nineteen relevant admission/global/worklist tests passed after the HHHT mapping update.
Six more explicit queue primaries acquired in batch 9; original supplements are under
review. The KABLE official web primary is readable but XML failed twice; measurement
license is unresolved and model/crystallography deposits are not replacement labels.

Batch 9: `docs/PUBLIC_KINETICS_BATCH9_20261121_CN.md`. The independent NLM-archived
KABLE preprint PMC11838529 explicitly licenses original measurements CC-BY4. Its Table10
DNA continues across PDF pages47-48; all423nt translate140aa plus explicit TAA.
TEV removes the tag and retains the leading S of the127-aa processed chain. One direct
pH6.5 measurement36+/-3s^-1 retained after conservative range/no-hit/global checks.
Current250 /47 /82, gap50. Ledger77 primaries (76 XML, one web-only), queue358 unreviewed /
73 paused or processed. Preprint pH-max fits/journal revisions are not imported as labels.
Mini-cAMPase PMC11230910 original XML/SI/GenBank acquired for batch10; its59-aa untagged
and79-aa tagged constructs are both source-resolvable, but their association with the
reported kinetic rows must be established before admission. No predictions ran.

Batch 10 closed with zero admissions:21 mini-cAMPase candidates remain held pending
per-row assignment to59-aa versus79-aa preparations. A source question is drafted only.
Batch 11: `docs/PUBLIC_KINETICS_BATCH11_20261121_CN.md`. One AlinE4 direct initial-rate
fit retained after full original cloned CDS and pinned exact-chain/global checks.
Current251 /48 /82, gap49. The original Methods explicitly specifies final1000uM
maximum; Table3 Km194uM passes the frozen mean-Km gate. Its cited FigureS14 is absent
from supplied Word SI; no curve verification claimed. Room temperature is retained
verbatim. Ledger83 primaries (82 XML, one web-only); queue353 unreviewed /78 paused.
Eight new queue primaries and two designed-enzyme metadata leads are being acquired
in batch12; downloads and metadata are not admissions. No predictions ran.

External requests are drafts only; zero messages were sent. Sender name `chy` was supplied,
but organization and email were not. No real prospective campaign collaborator or
independent label custodian was supplied.

2026-12-01 update (supersedes stale paths and counts above where they conflict):

The repository now lives at `D:\biological\BioCandidateRanker` (the old
`C:\biological\BioCandidateRanker` path in older notes and skills is stale).
Use Python 3.11 at
`C:/Users/34342/AppData/Local/Programs/Python/Python311/python.exe` with
`PYTHONPATH=src`; `openpyxl` and `ruff` were missing from that environment and
were installed on 2026-12-01 (Tsinghua mirror returned 403; Aliyun mirror worked).
Keep ruff pinned at 0.15.22: newer ruff releases widen the default rule set and
would flag hundreds of style items in the governance scripts that pyproject.toml
explicitly keeps in their authored style.

Current work order is `artifacts/data-pool-management/completion-workplan-20261124.json`:
the strict quality-aware pool is 147 retained / 300 target, gap 153 (85 inherited
identities await evidence-bound final whole-protocol confirmation plus 62 journal
entries). The 251/48/82 global counts above are the older looser ledger, not the
work-order baseline. All five workstreams in `configs/external_data_blockers.json`
remain `blocked_pending_external_data`. No predictions are permitted.

A second, separate line is the 10-HDA C4-C18 specialist model:
official records 0/300, anchor families 0/6, assay campaigns 0/5; protocol 0.2 is
`draft_unfrozen` and the intake audit blocks fitting. See
`docs/10HDA_300_RECORD_PROGRESS_20261201_CN.md` and
`artifacts/10hda-small-model/specialist-progress-20261201.json`. The first pilot
is yeast ADH, 6 constructs x 4 substrates = 24 conditions
(`outputs/01a104ed-cc72-74a0-9492-faacfa1bf2c1/10HDA_ADH_pilot_record.xlsx`);
no experimental data has arrived. The 2026-12-01 intake change counts free-acid
and carboxylate protonation states together for ladder coverage only; campaign
matching and model features keep the exact substrate.

Manuscript: the Framework A rewrite ("Leakage-controlled re-benchmarking of enzyme
kinetic predictors") is complete; all four DOCX/PDF were re-exported and visually
reviewed on 2026-11-18 (`artifacts/manuscript-review-20261118/`). Remaining
submission steps are human-only: §2 metadata, Zenodo DOI upload, and
`built_from_commit` check in `manuscript/SUBMISSION_METADATA_CHECKLIST.md`.

Verification on 2026-12-01: pytest 396 passed / 5 skipped / 8 subtests passed,
v12 release verifier valid, ruff clean after fixing two lint issues in
`scripts/build_10hda_domain_20261128.py` (not a frozen file).

2026-12-02 update (supersedes the work-order baseline above where they conflict):

Prospective protocol v2 is frozen: `configs/temporal_absolute_kinetics_protocol_v2.json`,
sha256 `746643c2...`, status `ADOPTED_AND_FROZEN_PENDING_PROSPECTIVE_COHORT`, authorized by
the owner on 2026-12-02 (200 records / 30 reportable families / top-5 family share <= 0.35 /
eight-step four-role process / 85-identity audit as a precondition). v1 (`a9ebdc02...`)
stays frozen and unchanged. v2 is prospective-only with `non_rescue`: the 147 v1-pool
records remain a curation pool and are not re-gated under relaxed rules.

The v2 cohort is registered as cohort-001 in
`artifacts/external/public-database-pilot-20261118/v2-cohort-registration-20261202.json`.
Its confirmed starting upper bound is 98 records (36 passed inherited + 62 journal
identities), a gap of 102 to 200. This is not a readiness claim: `ready_for_evaluation` is
false and predictions remain prohibited.

The 85-identity whole-protocol final review is recorded in
`configs/public_kinetics_quality_reviews_20261202_inherited_final85.json`
(sha256 `613cf083...`): 36 passed / 49 pending / 0 removed. The admissions ledger sha is now
`d5655fb9...`; scripts that assert the ledger hash must bind this value.

The public broad screen closed on 2026-12-02: 146 groups screened, 0 clean admissions, as
recorded in `route3-yield-backcalc.json`. idx59 MUN-1 was reopened after its supplementary
file recovered and stays on hold (the Bradford total-protein denominator is intrinsic and
Smax is unprinted); see
`artifacts/external/public-database-pilot-20261118/dec02-idx59-si-reopen-review/`.

Route 3 (self-run assays) is packaged, not executed. The package is
`artifacts/external/public-database-pilot-20261118/route3-execution-package-20261202/`:
bench protocol, materials checklist, yield back-calculation and chain-mass template, all
receipt-bound (every bound hash re-verified on 2026-12-05). The user work order is Ta-P7
(pH 4.6) and Ta-V6 (pH 6.5) at one condition each on Ac-PLVQ-AMC, then five pH per enzyme.
All 49 materials-checklist items are `pending_user_confirmation`; no wet experiment has run.
The bench-facing brief is
`outputs/01a104ed-cc72-74a0-9492-faacfa1bf2c1/Temporal_Kinetics_Lab_Entry_CN.docx`
(three pages, rendered and checked on 2026-12-05), built by
`artifacts/wet-lab-plan-build/build_temporal_lab_entry.py`.

The independent data custodian is not designated. It is needed only at steps 4-6 and does
not block current work; a single-person project must disclose self-custody and must not
claim an independent custodian. Governance reference:
`docs/V2-GOVERNANCE-ROLES-AND-FREEZE-PROCESS-CN.md`. Gap analyses:
`docs/TEMPORAL_KINETICS_153_GAP_CN.md` and `docs/10HDA_SELF_RUN_MEASUREMENT_GAPS_CN.md`.
These three docs and the brief were still untracked in git on 2026-12-05.

Pending per the registered process: step 2 (sequence/homology pre-audit of the full cohort
against development-corpus sha `13643b0b...`, with the temporal and license gates) and
step 3 (balanced completion). The route-3 pilot starts only after the materials checklist is
confirmed item by item.

Verification on 2026-12-05: pytest 396 passed / 5 skipped / 8 subtests passed, v12 release
verifier valid, ruff 0.15.22 clean.
Laboratory intake and continuous learning were built on 2026-12-06 and are not committed.
New and untracked: `src/biocandidate/lab/`, `scripts/workbench_static/lab.html` and `login.html`,
`scripts/dev_seed_lab_walkthrough.py`, nine `tests/test_lab_*.py`, and
`docs/LAB_INTAKE_AND_CONTINUOUS_LEARNING_CN.md` (read this first). Modified, not committed:
`scripts/serve_workbench.py`, and in `scripts/workbench_static/index.html` a header link and a
redirect to `/login` when a LAN session has expired.
Start with `python scripts\serve_workbench.py --port 8808` and open `/lab`. Any non-loopback
`--host` serves the LAN and requires key login (`keys.json` under the lab root; share only the
`lab` link with experimenters). Nothing here writes `configs/`, calls `finalize()`, or edits a
frozen file; the 38 frozen files still match their v12 hashes.

Three rules keep it apart from the frozen protocols, each code-enforced and tested:
predict-then-learn (a record is scored once, by the working-model version active when it is
stored, and the residual is frozen); two lanes (locked-lane records are never predicted on or
trained on; the temporal pool defaults to locked, 10-HDA to learning); and a separate
working-model lineage (`artifacts/working-model-vNNN/`; v0 is the frozen prior, read-only).
Working-model metrics are engineering feedback and enter no protocol-governed conclusion.

Three deliberate deviations from the approved plan: (1) the retraining split groups records
by family, identical sequence, construct, UniProt and (organism, gene), never by campaign,
because one campaign is usually a construct-by-substrate panel; (2) the anchor gate holds a
candidate to both its parent and the prior (tolerance 0.05), which stops the ratchet seen in
the walkthrough (v1 anchor 1.2902, v2 1.3005); (3) a plan that failed its gate is not retried
automatically, because every run gets a new seed and a gate retried until it passes guards
nothing.

Retraining needs the development corpus (replay and anchor), read from the path the prior's
checkpoint records or from `--dev-corpus` / `--dev-split`. The corpus is `not_verified` for
redistribution, so working-model weights carry that status. Replay rows are never written;
`run.json` holds corpus identity and source-row indices only. The store under
`artifacts/lab-intake/` is gitignored and must be backed up by hand. The same seed and data
give identical weights but not identical file bytes (the archive's temp-dir prefix is random),
so a version's identity is the sha256 recorded when it was written.

Verified on 2026-12-06 only with made-up records from the seed script, on a real server:
three retraining runs, rollback, the real MMseqs2 through WSL (30 records annotated, 0 hits),
and the export bundle (28 rows read back by the frozen reader). No real experiment has gone
through it and no instrument export has been parsed yet; section 12 of the doc lists the
known limits. Verification on 2026-12-06: pytest 671 passed / 5 skipped / 8 subtests passed,
v12 release verifier valid, ruff 0.15.22 clean.

Public-data research workflows were implemented on 2026-12-16 in the new
`src/biocandidate/public_research/` package, with `scripts/run_public_research.py`
as the entry point and `docs/PUBLIC_DATA_RESEARCH_PROGRAM_CN.md` as the guide.
Outputs are under gitignored `artifacts/public-research-20261216/`; the run manifest
is `manifest.json` and the Chinese summary is `SUMMARY_CN.md`. Nothing here writes
`configs/`, calls `finalize()`, modifies a frozen file, or uses locked-lane records.

Four workflows are complete: (1) BRENDA 2026.1 audit plus six-axis leakage-audited
benchmark; (2) public-fulltext measurement-bias gold standard; (3) family-shift
calibration and retrospective active learning; (4) 10-HDA mechanism matrix and host
ecFBA scenarios. BRENDA produced 308,900 research rows (89,524 turnover, 174,718 Km,
44,658 kcat/Km); CatPred-DB six declared axes have zero cross-split leakage. The
literature workflow holds 408 annotation dispositions and 85 measurement reviews
(36 passed / 49 pending / 0 new admissions).

Calibration reused 3,983 cached predictions and kept test labels out of the cache;
scalar calibration raised 1-sigma coverage from 0.739 to 0.832 at unchanged RMSE
1.5129. Only diversity beat random in retrospective active learning (RMSE 1.3661 vs
1.3779; paired delta -0.01175, 95% CI [-0.01962, -0.00563]). The HDA matrix has 164
rows and 0 formal labels. Yeast ecFBA reproduced the 0.274011 anchor; quantitative
in-vivo readiness remains false because matched measured kcat, enzyme abundance,
in-vivo flux and total-protein budget are missing.

Run `python scriptsun_public_research.py all`. ecFBA needs the existing
`simulation` extra (`cobra>=0.30`), now installed locally. Do not use `python -I`
for the full CLI: isolated mode excludes user-site cobra and falsely blocks ecFBA.
BRENDA archive data are parsed, never executed. The public-research tests are
`tests/test_public_research_*.py` (104 passed); the full suite is 979 passed / 8 subtests
passed. Governance guards forbid finalize calls and lab-store imports. Repository-wide
ruff currently reports nine unrelated unused-import errors across the
reaction-reliability commit series ca36d7e-f45e31b; the new public-research
package itself is ruff-clean.
Next-step decision layer was added on 2026-12-16. Run
`python scriptsun_public_research.py next` (or `next --offline` for cache-only).
New modules are `sequence_resolution.py`, `recovery.py`, `panel.py`, and `decision.py`;
outputs are under `artifacts/public-research-20261216/next/`. The layer does not modify
reaction-reliability, pathway-reliability, or closed-loop files.

Sequence resolution produced 317,512 mappings for all 308,900 BRENDA rows. Of 11,535
unique accessions, 1,284 have UniProt reference sequences and 10,251 remain unresolved;
actual assayed constructs remain 0. The network cache is resumable. Recovery produced
457 tickets (49 pending measurements + 408 annotations): P0=8, P1=33, P2=8. Six CM-CDT
rows recovered to three versioned minus-M chains; 15 RacX rows recovered to two complete
tagged chains with a real full-chain MMseqs2 search (0 hits); 18 FERM-HCT rows remain
unresolved. Eight author-request drafts were written, sent 0. Sixty-three proposed gate
deltas remain unapplied; conclusion/admission/new-measurement changes are all 0.

The constrained panel is honestly blocked: all 958 10-HDA candidates lack actual chain,
protocol eligibility, cost, or materials fields. NEXT_ACTIONS is therefore partial:
417 online-recovery actions, 8 author-request actions, and 0 executable wet-lab actions.
Real results must still enter through `closed_loop.ExperimentResult` / `run_cycle` and be
scored before learning. See `docs/PUBLIC_DATA_RESEARCH_PROGRAM_CN.md` and
`artifacts/public-research-20261216/next/NEXT_ACTIONS_CN.md`.
