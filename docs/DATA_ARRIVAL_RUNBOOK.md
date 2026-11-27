# Data Arrival Runbook

This runbook starts only after a targeted external delivery arrives. Work on one source at
a time; an isolated failure is corrected once, then recorded and skipped so other sources
continue.

## 1. Preserve The Delivery

1. Copy the unmodified delivery into a source-specific external evidence directory.
2. Record source URL/DOI, version, license, retrieval timestamp, byte size, and SHA256.
3. Keep originals read-only. Write normalized files separately.
4. Reject predictions, inferred values, screenshots without source rows, and unknown units.

## 2. Absolute Kinetics

1. Convert direct `kcat`, `Km`, and `kcat/Km` rows to the v1 normalized JSONL contract.
2. Audit exact constructs, PubChem structures, source cells, units, saturation, and formulae.
3. Search exact constructs against the frozen UniKP FASTA with pinned MMseqs2.
4. Regenerate the strict registry and global family audit.
5. Stop before predictions unless records are at least 300, families at least 30, and
   substrates at least 50.

```powershell
$env:PYTHONPATH="src"
python -m biocandidate.temporal_registry `
  --output artifacts\external\temporal-absolute-kinetics\registry-readiness-audit.json

python -m biocandidate.global_temporal_audit `
  --mmseqs "mmseqs" `
  --quality-manifest <source-bound-quality-manifest.json> `
  --output-dir <new-unfrozen-audit-directory>
```

Use the manifest referenced by `artifacts/data-pool-management/worklist.json`.
The CLI requires this argument so inherited quality holds cannot silently re-enter
clustering or family caps. Keep historical release audit directories unchanged.

Latest finalized quality state: `docs/PUBLIC_KINETICS_PROGRESS_20261121_CN.md`.
The curation pool retains 147 records / 46 global families / 57 substrates (count gap 153),
with 124 held historical representations. Two retained entries are requalified versions
of existing CS measurements; their four old representations remain held. Surviving
inherited original-gate records still require final current-gate
verification; this count alone is not certification or permission to evaluate.
Use the current counts in the operational discovery queue `catlog-actionable-review-queue-20261120-batch4.json`.
Its 101 flagged
sequence fragments require construct reconciliation; the flag is neither admission
nor automatic exclusion of legitimate domains. In particular, do not query a removed
transit peptide as the measured enzyme. Acquisition recovered in batch 6;
the historical approval timeouts and actual recovery are both retained in
`batch5-acquisition-blocker.json` in the public pilot directory. The original batch-5
manifest now has 14/15 raw XML acquisitions; the remaining source is web-only.
The batch56 DDR1 admission receipt binds the current global audit and admission-journal hashes.
Large public repository archives are indexed with bounded byte ranges; model files,
directory entries, protein-reporter fluorescence and replicate wells are not new labels.

When every gate passes, freeze the final manifest and checkpoint identities before running
any model against the pool.

Before writing a new source, search the entire canonical registry by DOI and measured-row
identity, including inherited sources absent from the pilot ledger. New curators must call
`guard_source_destination`; matching a paper already in the pool is a re-review, not an addition.

Record direct author-reported initial velocities as such. Do not claim independent
linearity or depletion verification without raw progress evidence; the temporal public
kinetics protocol does not require a recomputable time series for every direct kcat.
Endpoint assays with unresolved contradictions still require specific follow-up. A later
prospective panel has its own raw-data requirements; do not silently replace the public
temporal protocol with those requirements.

Preserve historical files when adding quality holds. Prepare a proposed, evidence-bound
review and audit it before finalizing:

```powershell
python scripts\prepare_pool_worklist.py --preview-quality-review <new-review.json>
# Run the global audit with the returned proposed quality manifest into a new directory.
python scripts\finalize_public_quality_reviews.py --review <new-review.json> `
  --audit-dir <new-audit-directory> --receipt <new-receipt.json>
python scripts\prepare_pool_worklist.py
```

The finalizer requires the global mapping to drop exactly the reviewed inherited IDs and
retain every public admission. Reviews can add pending holds, never change original values
or silently reinstate records. A preview does not replace the operational worklist.

## 3. Km Training

1. Require original linear Km values and units plus row-level provenance.
2. Convert to `log10(M)` with `normalized-kinetics`; do not infer the unit from value range.
3. Audit duplicates and conflicts, then build an MMseqs family-aware split.
4. Train only `log10_km`; bind the source and split identities into the checkpoint.

```powershell
python -m biocandidate.cli train `
  --data artifacts\governed-km.jsonl `
  --data-format normalized-kinetics `
  --tasks log10_km `
  --manifest artifacts\governed-km-manifest.json `
  --split-manifest artifacts\governed-km-split.json `
  --output-dir artifacts\governed-km-training
```

Fit calibration from validation outputs only. Keep any independent test labels closed.

## 4. Absolute Activity Training

Do not reuse the absolute-kinetics adapter until a dedicated activity adapter has been
implemented for the delivered canonical unit. First freeze the endpoint definition,
denominator, assay compatibility rules, provenance schema, and family-aware split. Add
adapter tests before training. EnzEngDB remains campaign ranking only.

## 5. Experimental Flux Training

1. Validate `FluxLabelMetadata` as `experimental` and bind model, solver, objective,
   condition, method, and source identities.
2. Map every target to the frozen reaction namespace and record mapping confidence.
3. Exclude the target reaction and solved fluxes from FBA input features.
4. Freeze condition/strain splits, then train a separate experimental-flux checkpoint.
5. Never merge the simulated smoke labels into the experimental target.

## 6. Prospective Candidate Ranking

Follow `docs/PROSPECTIVE_RANKING_BENCHMARK.md` exactly:

1. `audit-freeze` before labels;
2. generate and `deposit-freeze` complete blind predictions;
3. receive labels from the independent custodian;
4. run `evaluate-once` and preserve the consumption marker and final receipt.

## 7. Calibration And Verification

```powershell
python -m biocandidate.cli fit-calibration `
  --checkpoint <best.pt> --data <data> --manifest <manifest.json> `
  --split-manifest <split.json> --task <task> --method grouped-cv `
  --cv-folds 5 --output <calibration.json> --device cpu

python -m pytest -q
python -m ruff check .
python scripts\verify_software_release.py
```

The final release verifier checks the closed software baseline. New governed datasets and
checkpoints require a new release manifest rather than silently changing v1 identities.
