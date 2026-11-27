# Leakage-controlled re-benchmarking of enzyme kinetic predictors

[Authors anonymized for review]

## Abstract

**Motivation:** Machine-learning models for enzyme turnover number (kcat) are increasingly used to prioritize enzyme candidates, and each new framework reports a higher leaderboard position than the last. Those rankings usually come from random or partially held-out splits in which test enzymes can share sequence homology with training enzymes. How much of a reported advantage survives leakage control, and whether absolute kcat prediction transfers to candidate ranking, has not been systematically measured.

**Results:** We audit four published predictors and re-benchmark them on a frozen MMseqs2 30%-identity homology-cold split. The published UniKP/DLKcat corpus contains every test sequence (1,646/1,646); CataPro's published table shares 1,127/1,646 exact sequence-substrate pairs (68.5%) with the test set; and the CatPred-DB official split places 2,226/2,316 test rows (96.1%) in 20% sequence clusters that also occur in training. After retraining all methods on the same frozen training partition, test RMSE clusters at 1.3876–1.4093 (CataPro, CatPred, our model, UniKP), every family-level paired bootstrap interval for RMSE differences includes zero, and DLKcat collapses to 1.7138. On a zero-cluster-overlap family-cold split, the three-member ensemble degrades from 1.1399 to 1.5129 (+0.373 RMSE, 33%), and the conditional temperature/pH variant has only a small single-seed cold-split ablation benefit, insufficient to establish stable generalization. Zero-shot transfer to EnzEngDB campaign ranking (Spearman 0.071) and the IMDH mutation landscape (−0.166) is no better than random. The one reproducible positive result is representational: with frozen ESM-2, RMSE improves from 1.5025 to 1.4454 to 1.3916 as substrate and reaction context are added, whereas a from-scratch encoder shows no fusion gain (1.4699 vs. 1.4756 for a Morgan fingerprint MLP).

**Conclusions:** Reported leaderboard positions in kcat prediction are not reproducible under leakage control. Fair evaluation yields parity among modern methods, and absolute kcat accuracy does not establish candidate-ranking utility. Prospective, endpoint-matched, family-cold campaigns are required before kcat models can be used to prioritize enzymes.

**Availability and Implementation:** All code, frozen evaluation protocols, audit scripts, and the retraction ledger are deposited in a public archive (DOI to be inserted upon acceptance). The log10(kcat) development corpus is not redistributed; scripts that reconstruct the frozen split from a locally obtained copy are provided. The evaluated external benchmarks (EnzEngDB v1, CC BY 4.0; Lunzer IMDH landscape, CC0) are redistributed with attribution under their original licenses.

**Supplementary information:** Supporting information is provided with the submission.

---

## 1 Introduction

Enzyme kinetic parameters, particularly the catalytic turnover number kcat, are fundamental to metabolic engineering, enzyme discovery, and systems biology (Bar-Even et al., 2011; Kroll et al., 2023). Measuring kcat is slow and expensive, so computational predictors are increasingly used to decide which enzyme variants are worth assaying (Schomburg et al., 2004). A new predictor is typically justified by a lower error than its predecessors on a held-out test set.

That justification is only as strong as the test set. When test proteins share sequence homology with training proteins, a model can succeed by recalling a near-duplicate rather than by learning kinetics. The problem is well documented in machine learning under the name of leakage (Kaufman et al., 2012; Kapoor and Narayanan, 2023), and protein benchmarks have long used homology-aware splits to avoid it (Rost, 1999). Yet kcat prediction papers rarely report how much of their test set overlaps the training corpora of the methods they compare against, and reported rankings are often treated as stable properties of the methods.

The stakes are practical. If the ranking is an artifact of split construction, then a laboratory choosing a predictor for candidate prioritization is choosing based on noise. If absolute kcat accuracy does not imply the ability to rank variants within an engineering campaign, then even an accurate predictor may be the wrong tool for the decision at hand.

We therefore ask three questions. First, how much of the published kcat evidence survives leakage control? Second, after retraining modern predictors on an identical, homology-cold training partition, do their errors separate? Third, does absolute kcat prediction transfer to candidate-ranking endpoints that matter for enzyme engineering?

We address them with a frozen re-benchmarking design. We audit sequence-, pair-, cluster-, and family-level overlap between four published predictors and our evaluation sets; we retrain UniKP, DLKcat, CataPro, and CatPred under their published settings on one frozen training partition; we evaluate a zero-cluster-overlap family-cold split; and we test zero-shot transfer to two external ranking endpoints. We also decompose the modality contribution under matched controls, because a from-scratch multimodal model can appear effective simply by matching a substrate-only baseline.

Our contributions are: (1) a leakage audit showing that published kcat evaluation sets overlap their training corpora at sequence, pair, and cluster level; (2) a same-split re-benchmark in which modern predictors are statistically indistinguishable, with DLKcat as the exception that collapses; (3) a family-cold quantification of the leakage gap, with explicit limits on single-seed and model-configuration comparisons; (4) evidence that absolute kcat prediction does not transfer to two candidate-ranking endpoints; and (5) a reproducible protocol and retraction ledger that make these claims checkable rather than asserted. We do not claim a new state of the art; the paper's claim is about what the current evidence supports.

---

## 2 Methods

### 2.1 Architecture

BioCandidateRanker encodes protein sequence, substrate molecular graph, and reaction context into a shared space and fuses them with task-specific query tokens; the architecture is described in full in the Supplementary Methods and summarized here because it is not the paper's main variable. Protein sequences are encoded either by a chunked Transformer trained from scratch or by a frozen ESM-2 backbone (esm2_t6_8M_UR50D; Lin et al., 2023) followed by chunk pooling. Substrates are encoded by a sparse message-passing network with GRU updates (Gilmer et al., 2017; Cho et al., 2014). Organism, EC number, enzyme type, and reaction string are hashed into 4,096 buckets (Weinberger et al., 2009). A cross-attention fusion layer combines the modality tokens with learnable task queries, and per-task heads output a mean and log-variance under a heteroscedastic Gaussian likelihood (Nix and Weigend, 1994; Kendall and Gal, 2017). An optional eight-dimensional FBA context interface is present but inactive in every experiment reported here.

### 2.2 Data and leakage audit

The development corpus derives from the UniKP/DLKcat-associated dataset (Li et al., 2022; Yu et al., 2023): 17,010 raw rows, 16,838 accepted after removing non-positive values and multi-component SMILES, with 395 duplicate enzyme-substrate pairs aggregated by median on the log10 scale. The source provides corpus-level provenance only; record-level citations are unavailable. The underlying measurements originate primarily from BRENDA (Schomburg et al., 2004).

We define four overlap levels. *Sequence overlap* counts test rows whose protein sequence occurs in a published training corpus. *Pair overlap* counts test rows whose exact (sequence, canonical substrate SMILES) pair occurs in that corpus. *Cluster overlap* counts CatPred-DB test rows assigned to a 20% sequence cluster that also contains a training row. *Family overlap* counts CatPred-DB sequences that share an MMseqs2 30%-identity/80%-coverage family with the UniKP development corpus. Exact matches are computed after whitespace stripping, uppercasing, and RDKit canonicalization; no fuzzy matching is used.

### 2.3 Frozen homology-cold split

Protein sequences are clustered with MMseqs2 (Steinegger and Söding, 2017; version 5d152c612b6ad2a56f657b7a02c127eceaea2a75) at 30% minimum identity, 80% coverage, and coverage mode 0. The frozen split assigns 2,204 clusters to train/validation/test partitions: 13,157 / 1,640 / 1,646 rows after median aggregation. No test cluster shares homology above the threshold with a training cluster. The split manifest is SHA256-bound to the source file identity (Pineau et al., 2021).

### 2.4 Family-cold split

To test whether conclusions survive a stricter, zero-overlap partition, we use the sequence-cluster labels distributed with CatPred-DB (Boorla and Maranas, 2025). Whole 20% clusters are assigned 80/10/10 by cluster count with seed 20261112, producing 19,168 / 2,279 / 1,704 rows and 2,047 / 256 / 256 clusters with zero cluster overlap. This split is stricter than the 30% identity threshold used for the UniKP corpus and is the only split in this paper that supports a leakage-controlled CatPred-DB comparison.

### 2.5 Training protocol

All models use AdamW (Loshchilov and Hutter, 2019) with weight decay 0.01, gradient clipping at norm 1.0, and heteroscedastic Gaussian NLL with masked multitask support. The ESM-2 experiments use batch size 4 with gradient accumulation over 8 micro-batches (effective batch 32), cosine annealing with 2-epoch warmup (Loshchilov and Hutter, 2017), and early stopping with patience 4 on validation loss. The from-scratch baseline uses batch size 32 for 3 epochs. Three seeds (7, 42, 123) are run under a protocol frozen before execution (Pineau et al., 2021; Bouthillier et al., 2021). The CatPred-DB family-cold runs use seed 42 because the split is single-seed by design; no seed variance is claimed for them.

### 2.6 Baselines and Mode B retraining

Baselines are: train-set mean; amino-acid composition MLP; Morgan radius-2 2048-bit fingerprint MLP (Rogers and Hahn, 2010); ridge variants of both feature sets; a late-concatenation multimodal model with identical encoders and budget; and four published predictors retrained on the frozen training partition under their published settings. UniKP uses frozen SMILES-Transformer and ProtT5 features with an ExtraTrees regressor (Yu et al., 2023). DLKcat uses its pinned upstream commit and published hyperparameters (Li et al., 2022). CataPro uses its official prediction head and default optimizer over cached ProtT5 and MolT5 features, with fixed-validation early stopping replacing the official ten-fold scheme (Wang et al., 2025). CatPred uses an adapted pipeline (non-standard residues mapped to a zero embedding, memory-mapped feature cache, per-member seed revision) around frozen 650M-parameter ESM-2 features and official ensemble inference; it is not a bit-level reproduction of the upstream training run (Boorla and Maranas, 2025).

Differences between models are assessed with a family-level paired bootstrap: the 219 MMseqs families of the test partition are resampled with replacement 5,000 times (seed 20260918), the same resample is applied to every model and seed, per-seed metrics are averaged, and seeds are not treated as independent samples. No multiple-comparison correction is applied, and the intervals reflect family resampling only; they do not capture retraining, re-splitting, or data-shift uncertainty.

### 2.7 External evaluation

**EnzEngDB v1** (Long et al., 2026; Zenodo DOI 10.5281/zenodo.17310823, CC BY 4.0): 462,092 experiment CSV rows, 245,945 strictly accepted across 160 campaigns. The frozen homology-cold selection removes sequences with MMseqs2 hits to UniKP, retaining 6,423 rows across 51 campaigns. Metrics are computed within each campaign and macro-averaged.

**Lunzer IMDH landscape** (Lunzer et al., 2005; Dryad DOI 10.5061/dryad.7nd70, CC0): 512 complete six-site genotypes of *E. coli* 3-isopropylmalate dehydrogenase with fitted ln(Km) and ln(kcat/Km) for NAD and NADP. All 512 variants have UniKP homologs (67–69% identity), so this is a mutation-sensitivity test, not homology-cold validation.

### 2.8 Reproducibility and retraction governance

Every data source, split, checkpoint, and evaluation output is bound by a SHA256 file identity; training fails if a source hash changes, and evaluation refuses a checkpoint whose training manifest or split identity differs. The software implementation is frozen with a 38-file release manifest. Auxiliary experiments are covered by a checkpoint-level retraction ledger: a conditional temperature/pH experiment was withdrawn after an internal loader-isolation audit, and its numbers are not used here. The retraction is recorded as part of the release, not silently removed.

---

## 3 Results

### 3.1 Published evaluation splits overlap their training data

We first measured how much of each evaluation set could be recovered from a published training corpus (Figure 1; Table 1). For UniKP and DLKcat, every one of the 1,646 test sequences occurs in the published training corpus, and 107 test rows (6.5%) share an exact sequence-substrate pair. For CataPro, 1,232 test rows (74.8%) share a sequence and 1,127 (68.5%) share an exact pair. The CatPred-DB official split is not family-cold: 2,226 of 2,316 test rows (96.1%) belong to a 20% sequence cluster that also contains a training row, and 1,343 sequences are exact duplicates. At the cross-corpus level, 5,174 of 7,177 unique CatPred-DB sequences (72.1%) share a 30%/80% MMseqs2 family with the UniKP development corpus, and 1,306 of 1,704 family-cold test rows (76.6%) fall in such shared families.

**Table 1.** Overlap between evaluation sets and published training corpora.

| Evaluation set | Comparison | Sequence-level | Exact-pair or cluster-level |
|---|---|---:|---:|
| UniKP/DLKcat corpus, 1,646 test rows | published training corpus | 1,646 (100%) | 107 pairs (6.5%) |
| CataPro, 1,646 test rows | published kcat table | 1,232 (74.8%) | 1,127 pairs (68.5%) |
| CatPred-DB official, 2,316 test rows | official train split | — | 2,226 rows in shared 20% clusters (96.1%) |
| CatPred-DB family-cold, 1,704 test rows | UniKP 30%/80% families | 5,174/7,177 unique sequences (72.1%) | 1,306 rows in shared families (76.6%) |

These are not marginal overlaps. A model evaluated on the published split can score well by recognizing training sequences, and a leaderboard built from such splits is not a comparison of kinetic learning. The cluster-level audit is the most consequential: even the split distributed with a 2025 framework places 96% of its test rows in clusters seen during training.

### 3.2 Same-split retraining removes the apparent ranking

To separate method quality from split quality, we retrained all four published predictors on the same frozen training partition and evaluated them once on the same 1,646-row test set (Table 2; Figure 2). CataPro, CatPred, our ESM-2 model, and UniKP cluster within 0.022 RMSE: 1.3876, 1.3893, 1.3916, and 1.4093. DLKcat is the exception, at 1.7138 with large seed variance, consistent with its dependence on features that do not survive the cold split.

**Table 2.** Same-split re-benchmark, three seeds, 1,646 test rows.

| Model | RMSE | MAE | Pearson |
|---|---:|---:|---:|
| Train mean | 1.5101 | 1.1795 | 0.0000 |
| Morgan fingerprint MLP | 1.4756 ± 0.0024 | 1.1469 ± 0.0022 | 0.2566 ± 0.0188 |
| From-scratch multimodal | 1.4699 ± 0.0064 | 1.1268 ± 0.0063 | 0.2471 ± 0.0282 |
| ESM-2 multimodal (historical) | 1.3916 ± 0.0183 | 1.0708 ± 0.0117 | 0.3810 ± 0.0222 |
| ESM-2 multimodal (current code) | 1.4173 ± 0.0357 | 1.0962 ± 0.0306 | 0.3677 ± 0.0177 |
| UniKP Mode B | 1.4093 ± 0.0094 | 1.0785 ± 0.0041 | 0.3777 ± 0.0222 |
| CatPred Mode B (adapted) | 1.3893 ± 0.0175 | 1.0744 ± 0.0144 | 0.3897 ± 0.0279 |
| CataPro Mode B | 1.3876 ± 0.0195 | 1.0650 ± 0.0105 | 0.4320 ± 0.0004 |
| DLKcat Mode B | 1.7138 ± 0.1415 | 1.3351 ± 0.1251 | 0.1463 ± 0.0764 |

Family-level paired bootstrap intervals for the RMSE differences all include zero: +0.0023 [−0.0555, +0.0634] against CatPred, +0.0080 [−0.0731, +0.0967] against CataPro, and −0.0137 [−0.0717, +0.0511] against UniKP (model minus comparator). Neither superiority nor equivalence is established. The current-code retrain is 0.0257 RMSE worse than the historical implementation; that difference is reported rather than folded into a single “ours” row, because it reflects an implementation change, not a scientific gain.

The practical consequence is that the published ordering (CataPro > CatPred > UniKP > DLKcat) is not reproduced as a property of the methods. What reproduces is a cluster of methods within roughly 0.02 RMSE, and a legacy method that fails when homology is controlled.

### 3.3 Family-cold evaluation removes a third of the apparent accuracy

The UniKP test split is homology-cold at 30% identity but still contains 219 families and was observed during model development. To obtain a stricter, zero-cluster-overlap estimate, we retrained three members on the CatPred-DB 20% family-cold split and compared them with their official-split counterparts (Table 3; Figure 3).

**Table 3.** Official-split versus family-cold RMSE (seed 42 for the family-cold runs).

| Member | Official split (leaky) | Family-cold (20% clusters) | Change |
|---|---:|---:|---:|
| Chunk Transformer | 1.2076 | 1.5282 | +0.3206 |
| ESM-2 t12, frozen | 1.2743 | 1.5445 | +0.2702 |
| Conditional temperature/pH | 1.2117 | 1.5589 | +0.3472 |
| Three-member ensemble | 1.1399 | 1.5129 | +0.3730 |

Every member loses 0.27–0.35 RMSE, and the ensemble loses the most: 1.1399 → 1.5129 (+0.373, 33%). On the official split, the conditional variant scores 1.2117 at seed 42, slightly above chunk at 1.2076; its separate three-seed mean is 1.1984 ± 0.0177 and cannot be ranked against single-seed estimates; on the family-cold split it is the weakest (1.5589), and its condition-zero ablation (1.5663) is slightly worse than the conditioned model (1.5589), a difference of 0.0074 RMSE. The temperature/pH signal is real—removing it costs 0.02–0.04 RMSE on the leaky split—but the 0.0074 RMSE improvement on the family-cold split is a single-seed result and does not establish a stable benefit. The ESM-2 freezing configuration also differs between splits, so the entire ensemble difference cannot be attributed solely to split leakage.

The family-cold ensemble is only 0.015 RMSE better than its best member (1.5129 vs. 1.5282), compared with 0.068 on the official split. Ensembling therefore does not rescue the cold-split result. These are single-seed estimates; the member differences are not interpreted as a ranking.

### 3.4 Pretrained representations, not fusion, carry the modality gain

The re-benchmark above evaluates complete systems. To ask which component carries the signal, we held the training budget fixed and varied the protein encoder and inputs (Table 4).

**Table 4.** Modality decomposition on the frozen UniKP homology-cold split (three seeds).

| Model | RMSE | Pearson |
|---|---:|---:|
| Morgan fingerprint MLP | 1.4756 ± 0.0024 | 0.2566 ± 0.0188 |
| From-scratch multimodal | 1.4699 ± 0.0064 | 0.2471 ± 0.0282 |
| ESM-2 protein only | 1.5025 ± 0.0064 | 0.2174 ± 0.0410 |
| ESM-2 protein + substrate | 1.4454 ± 0.0156 | 0.2791 ± 0.0294 |
| ESM-2 protein + substrate + context | 1.3916 ± 0.0183 | 0.3810 ± 0.0222 |

With a from-scratch encoder, the multimodal model is statistically indistinguishable from a substrate-only Morgan fingerprint MLP (1.4699 vs. 1.4756). The protein modality contributes no measurable complementary signal at this data scale. Replacing the encoder with frozen ESM-2 changes the picture: protein-only is 1.5025, adding substrate lowers it to 1.4454, and adding reaction context lowers it to 1.3916, with the same direction in all three seeds. The gain is representational, not architectural. This is the one positive mechanism result that survives the audit, and it is consistent with reports that pretrained protein representations carry useful signal for kinetic prediction (Rives et al., 2021; Hie et al., 2022).

### 3.5 Uncertainty intervals are not calibrated

Heteroscedastic training lowers point RMSE relative to a fixed-variance objective by 0.032 ± 0.005, but the resulting intervals are not calibrated. One-sigma coverage is 0.66–0.70 against a nominal 0.68, and two-sigma coverage is 0.89–0.95 against 0.95. Validation-only scalar calibration (mean scale 1.002 ± 0.051) does not materially change test NLL or coverage, and a grouped cross-validation comparison selects the identity calibrator over scalar and affine alternatives. On the family-cold split, the ensemble's one-sigma coverage is 0.471, far below nominal. Intervals should therefore be read as relative confidence, not as decision-grade uncertainty; conformal methods would need a separate, prospective calibration set.

### 3.6 Absolute kcat does not transfer to candidate ranking

The external tests ask whether a kcat checkpoint can rank variants within an engineering campaign (Figure 4). On 51 homology-cold EnzEngDB campaigns, the zero-shot kcat proxy achieves macro-averaged Spearman 0.071 and pairwise accuracy 0.524, barely above random (0 and 0.5). A campaign-aware ranker trained with pairwise logistic loss reaches −0.026 ± 0.080 Spearman, and no trained model exceeds random top-decile enrichment. On the 512-genotype IMDH landscape, BioCandidateRanker achieves within-cofactor Spearman −0.166 and DLKcat −0.259; both are worse than random, and the landscape is closed to further model selection.

These failures are not explained by encoder quality: the ESM-2 model's higher internal Pearson (0.38 vs. 0.25) does not improve external ranking. The binding constraint is endpoint semantics. EnzEngDB fitness values mix expression, stability, and process-condition activity; the IMDH ranking depends on Km and kcat/Km trade-offs. A kcat-only predictor is not trained on the quantity the campaign selects for, and no amount of architecture search on a kcat objective fixes that mismatch.

---

## 4 Discussion

### 4.1 What survives leakage control

Three things survive. First, pretrained protein representations improve kcat prediction under a homology-cold split, and the improvement is ordered by modality: protein, then substrate, then context. Second, modern predictors are statistically indistinguishable when retrained on the same partition; the honest summary is parity, not a ranking. Third, absolute kcat accuracy is not candidate-ranking ability. The first is a modest positive mechanism result; the second and third are boundary results that constrain how the field should read its own leaderboards.

What does not survive is the leaderboard itself. DLKcat's published position collapses under the cold split, and the 2022–2025 frameworks cluster within about 0.02 RMSE. The published ordering is an upper reference computed under leakage, not a reproducible property of the methods.

### 4.2 Why leaderboards dissolve

Three mechanisms are visible in the audits. Sequence and cluster leakage let a model recall near-duplicates; the CatPred-DB official split is the clearest case, with 96% of test rows in clusters seen during training. Unequal representation capacity confounds method comparisons: CatPred uses 650M-parameter ESM-2 features while the model evaluated here uses an 8M-parameter encoder, so a difference in RMSE cannot be attributed to the fusion architecture. And evaluation power is limited: with 219 families, the paired bootstrap interval for a 0.02–0.07 RMSE difference is wide enough to include zero, so “no significant difference” is not equivalence either.

The family-cold experiment shows that the lower official-split errors do not persist in test groups without shared sequence clusters. However, the conditional variant is not the best official-split member at seed 42, and the ESM-2 freezing configuration differs between splits. These single-seed comparisons therefore cannot establish that leakage preferentially benefits complex models or attribute the entire ensemble difference to shared clusters.

### 4.3 What candidate ranking would require

The external results imply that a kcat predictor cannot be repurposed as a ranking tool by changing the loss or adding a ranking head. What is missing is endpoint-matched supervision: absolute kcat, Km, and kcat/Km measured on the same construct, substrate, and assay conditions, with enough families to support a family-cold split. It also requires a prospective design: the candidate roster and checkpoint are frozen before labels are seen, predictions are deposited blindly, and the campaign is evaluated once. The current public pool (209 accepted records, 28 families) is below its own 300-record/30-family readiness gate and has never been scored; the wet-lab panel designed to close this gap (8+2 families, 64 constructs, 108–128 records) has not been funded or frozen.

Calibration is a second requirement. The intervals reported here are too narrow on the family-cold split and too wide after scalar rescaling on the leaky split; a ranking tool that reports uncertainty needs a calibration set that is independent of both training and model selection.

### 4.4 Limitations and benchmarking discipline

The UniKP corpus lacks record-level citations, so the overlap audit can establish sequence- and pair-level identity but not the provenance of every measurement. The CatPred-DB family-cold split is zero-cluster-overlap within that corpus, but 72% of its sequences share a UniKP family, so it is not a cross-corpus independent validation. The family-cold runs are single-seed, and the ensemble comparison is descriptive. The 650M-parameter CatPred features mean the capacity frontier of our architecture is untested. The external benchmarks are closed after evaluation; we do not reselect models on them.

We also report a process failure against ourselves. An auxiliary conditional temperature/pH experiment was initially evaluated with a loader-isolation bug that served the test split for training and evaluation. The affected numbers were retracted, the loader was fixed, the reaction context was aligned with the CLI baselines, and all four runs were repeated. The retraction ledger is part of the release. We mention it because the same discipline used to audit published splits must apply to our own pipeline; a paper about leakage that hid its own leakage would not be credible.

---

## 5 Conclusion

Under leakage-controlled evaluation, modern kcat predictors are statistically indistinguishable, and the published leaderboard is not reproducible. The reproducible gain comes from pretrained protein representations, not from multimodal fusion. Absolute kcat accuracy does not transfer to candidate ranking, and the gap is endpoint mismatch rather than encoder quality. Closing that gap requires endpoint-matched, family-cold, prospectively collected data and a blind, one-time evaluation; until then, kcat predictions should be used as priors, not as ranking decisions.

---

## Figure legends

**Figure 1. Published kcat evaluation sets overlap their training corpora.** Left: sequence-level and exact sequence-substrate pair overlap between each evaluation set and the corresponding published training corpus. Right: fraction of CatPred-DB unique sequences and family-cold test rows sharing a UniKP 30%/80% MMseqs2 family. Values are from the frozen overlap audits.

**Figure 2. Same-split re-benchmarking removes the apparent ranking.** Test RMSE for models retrained on the same frozen homology-cold training partition. Family-level paired bootstrap intervals for every RMSE difference include zero; DLKcat collapses under the cold split. Error bars are seed standard deviations where available.

**Figure 3. Family-cold evaluation removes about a third of the apparent accuracy.** Official-split versus zero-cluster-overlap family-cold RMSE for the CatPred-DB members and their ensemble. These are single-seed comparisons; ESM-2 freezing configurations differ between splits, and stable member rankings are not established.

**Figure 4. Absolute kcat prediction does not transfer to candidate ranking.** Zero-shot and campaign-aware ranking on EnzEngDB and the IMDH mutation landscape. Both endpoints are at or below random-ranking expectations; the IMDH landscape is closed to further model selection.

## References

Angelopoulos,A.N. and Bates,S. (2023) Conformal prediction: a gentle introduction. *Found. Trends Mach. Learn.*, **16**, 494–591.

Baltrušaitis,T., Ahuja,C. and Morency,L.P. (2019) Multimodal machine learning: a survey and taxonomy. *IEEE Trans. Pattern Anal. Mach. Intell.*, **41**, 423–443.

Bar-Even,A., Noor,E., Savir,Y., Liebermeister,W., Davidi,D., Tawfik,D.S. and Milo,R. (2011) The moderately efficient enzyme is evolutionary and physicochemical trend shaping kinetic parameters. *Biochemistry*, **50**, 4402–4410.

Beltagy,I., Peters,M.E. and Cohan,A. (2020) Longformer: the long-document transformer. *arXiv*, arXiv:2004.05150.

Boorla,V.S. and Maranas,C.D. (2025) CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters. *Nat. Commun.* DOI: 10.1038/s41467-025-57215-9.

Bouthillier,X., Delaunay,P., Bronzi,M. et al. (2021) Accounting for variance in machine learning benchmarks. In *Proceedings of Machine Learning and Systems*, **3**.

Burges,C., Shaked,T., Renshaw,E., Lazier,A., Deeds,M., Hamilton,N. and Hullender,G. (2005) Learning to rank using gradient descent. In *Proceedings of the 22nd International Conference on Machine Learning*, pp. 89–96.

Cho,K., van Merriënboer,B., Gulcehre,C., Bahdanau,D., Bougares,F., Schwenk,H. and Bengio,Y. (2014) Learning phrase representations using RNN encoder-decoder for statistical machine translation. In *Proceedings of EMNLP*, pp. 1724–1734.

Elnaggar,A., Heinzinger,M., Dallago,C., Rehawi,G., Wang,Y., Jones,L. et al. (2022) ProtTrans: toward understanding the language of life through self-supervised learning. *IEEE Trans. Pattern Anal. Mach. Intell.*, **44**, 7112–7127.

Gasteiger,J., Groß,J. and Günnemann,S. (2020) Directional message passing for molecular graphs. In *International Conference on Learning Representations*.

Gilmer,J., Schoenholz,S.S., Riley,P.F., Vinyals,O. and Dahl,G.E. (2017) Neural message passing for quantum chemistry. In *Proceedings of the 34th International Conference on Machine Learning*, pp. 1263–1272.

Guo,C., Pleiss,G., Sun,Y. and Weinberger,K.Q. (2017) On calibration of modern neural networks. In *Proceedings of the 34th International Conference on Machine Learning*, pp. 1321–1330.

Hie,B.L., Yang,K.K. and Kim,P.S. (2022) Evolutionary velocity with protein language models predicts evolutionary dynamics of diverse proteins. *Cell Syst.*, **13**, 274–285.e9. DOI: 10.1016/j.cels.2022.03.001.

Hutson,M. (2018) Artificial intelligence faces a replication crisis. *Science*, **359**, 864–865.

Jumper,J., Evans,R., Pritzel,A., Green,T., Figurnov,M., Ronneberger,O. et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature*, **596**, 583–589.

Kapoor,S. and Narayanan,A. (2023) Leakage and the reproducibility crisis in machine-learning-based science. *Patterns*, **4**, 100804.

Kaufman,S., Rosset,S., Perlich,C. and Stitelman,O. (2012) Leakage in data mining: formulation, detection, and avoidance. *ACM Trans. Knowl. Discov. Data*, **6**, 1–21.

Kendall,A. and Gal,Y. (2017) What uncertainties do we need in Bayesian deep learning for computer vision? In *Advances in Neural Information Processing Systems*, pp. 5574–5584.

Kroll,A., Ranjan,S., Engqvist,M.K.M. and Lercher,M.J. (2023) Turnover number predictions for kinetically uncharacterized enzymes using machine and deep learning. *Nat. Commun.*, **14**, 4138. DOI: 10.1038/s41467-023-39840-4.

Kuleshov,V., Fenner,N. and Ermon,S. (2018) Accurate uncertainties for deep learning using calibrated regression. In *Proceedings of the 35th International Conference on Machine Learning*, pp. 2796–2804.

Li,F., Yuan,L., Lu,H. et al. (2022) Deep learning-based kcat prediction enables improved enzyme-constrained model reconstruction. *Nat. Catal.*, **5**, 662–672. DOI: 10.1038/s41929-022-00798-z.

Lin,Z., Akin,H., Rao,R., Hie,B., Zhu,Z., Lu,W. et al. (2023) Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, **379**, 1123–1130.

Long,Y., Abbasinejad,F., Li,F.-Z. et al. (2026) Enzyme Engineering Database (EnzEngDB): a platform for sharing and interpreting sequence–function relationships across protein engineering campaigns. *Nucleic Acids Res.*, **54**, D564–D571. DOI: 10.1093/nar/gkaf1142. Dataset: DOI 10.5281/zenodo.17310823.

Loshchilov,I. and Hutter,F. (2017) SGDR: stochastic gradient descent with warm restarts. In *International Conference on Learning Representations*.

Loshchilov,I. and Hutter,F. (2019) Decoupled weight decay regularization. In *International Conference on Learning Representations*.

Lunzer,M., Miller,G.J., Felsheim,R. and Dean,A.M. (2005) The evolutionary biochemistry of an adaptive landscape. *Science*, **310**, 1779–1783.

Madani,A., Krause,B., Greene,E.R., Subramanian,S., Mohr,B.P., Holton,J.M. et al. (2023) Large language models generate functional protein sequences across diverse families. *Nat. Biotechnol.*, **41**, 1099–1106.

Nix,D.A. and Weigend,A.S. (1994) Estimating the mean and variance of the target probability distribution. In *Proceedings of the IEEE International Conference on Neural Networks*, pp. 55–60.

Orth,J.D., Thiele,I. and Palsson,B.O. (2010) What is flux balance analysis? *Nat. Biotechnol.*, **28**, 245–248.

Pineau,J., Vincent-Lamarre,P., Sinha,K., Larivière,V., Beygelzimer,A., d'Alché-Buc,F. et al. (2021) Improving reproducibility in machine learning research. *J. Mach. Learn. Res.*, **22**, 1–20.

Rives,A., Meier,J., Sercu,T., Goyal,S., Lin,Z., Liu,J. et al. (2021) Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. *Proc. Natl Acad. Sci.*, **118**, e2016239118.

Rogers,D. and Hahn,M. (2010) Extended-connectivity fingerprints. *J. Chem. Inf. Model.*, **50**, 742–754.

Rost,B. (1999) Twilight zone of protein sequence alignments. *Protein Eng.*, **12**, 85–94.

Schomburg,I., Chang,A., Ebeling,C., Gremse,M., Heldt,C., Huhn,G. and Schomburg,D. (2004) BRENDA, the enzyme database: updates and major new developments. *Nucleic Acids Res.*, **32**, D431–D433.

Schütt,K.T., Unke,O.T. and Gastegger,M. (2018) Equivariant message passing for the prediction of tensorial properties and molecular spectra. In *Proceedings of the 38th International Conference on Machine Learning*, pp. 9377–9388.

Starr,T.N. and Thornton,J.W. (2016) Epistasis in protein evolution. *Protein Sci.*, **25**, 1204–1218.

Steinegger,M. and Söding,J. (2017) MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nat. Biotechnol.*, **35**, 1026–1028.

Vaswani,A., Shazeer,N., Parmar,N., Uszkoreit,J., Jones,L., Gomez,A.N. et al. (2017) Attention is all you need. In *Advances in Neural Information Processing Systems*, pp. 5998–6008.

Vovk,V., Gammerman,A. and Shafer,G. (2005) *Algorithmic Learning in a Random World*. Springer.

Wang,Z., Xie,D. et al. (2025) Robust enzyme discovery and engineering with deep learning using CataPro. *Nat. Commun.*, **16**. DOI: 10.1038/s41467-025-58038-4.

Weinberger,K., Dasgupta,A., Langford,J., Smola,A. and Attenberg,J. (2009) Feature hashing for large scale multitask learning. In *Proceedings of the 26th International Conference on Machine Learning*, pp. 1113–1120.

Wu,Z., Ramsundar,B., Feinberg,E.N., Gomes,J., Geniesse,C., Pappu,A.S. et al. (2018) MoleculeNet: a benchmark for molecular machine learning. *Chem. Sci.*, **9**, 513–530.

Yang,K.K., Wu,Z. and Arnold,F.H. (2019) Machine-learning-guided directed evolution for protein engineering. *Nat. Methods*, **16**, 687–694.

Yu,H. et al. (2023) UniKP: a unified framework for the prediction of enzyme kinetic parameters. *Nat. Commun.*, **14**, 8505. DOI: 10.1038/s41467-023-44113-1.
