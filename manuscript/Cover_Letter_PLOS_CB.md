# Cover Letter — PLOS Computational Biology（草稿，投稿前替换占位符）

> 收件：PLOS Computational Biology 编辑部（Senior Editors）
> 栏目：Research Article, Biological Macromolecules
> 状态：草稿 v2（2026-11-12），按框架 A（评估研究）重写。占位符见文末清单。

---

Dear Editors,

We are pleased to submit our manuscript, "Leakage-controlled re-benchmarking of
enzyme kinetic predictors," for consideration as a Research Article in PLOS
Computational Biology.

**The question.** Computational predictions of enzyme turnover number (kcat)
increasingly drive which enzyme variants get measured. Each new framework
reports a better leaderboard position than its predecessors, but those
positions are usually computed on test sets that share sequence homology with
the methods' own training data. How much of the reported advantage survives
leakage control, and whether absolute kcat prediction transfers to candidate
ranking, has not been systematically measured.

**What we did.** We audited four published predictors at sequence, exact-pair,
sequence-cluster, and protein-family levels; retrained all of them on one
frozen MMseqs2 30%-identity homology-cold partition; added a zero-cluster-
overlap family-cold split; and tested zero-shot transfer to two external
ranking endpoints (51 homology-cold EnzEngDB campaigns and the 512-genotype
IMDH landscape).

**What we found.** (1) Published evaluation sets overlap their training corpora
heavily: every UniKP/DLKcat test sequence appears in the published corpus,
CataPro shares 68.5% of test pairs, and the CatPred-DB official split places
96.1% of test rows in clusters seen during training. (2) After same-split
retraining, CataPro, CatPred, our model, and UniKP fall within 0.022 RMSE, and
every family-level paired bootstrap interval includes zero; DLKcat collapses.
(3) On a zero-cluster-overlap split, the ensemble degrades from 1.1399 to
1.5129 (+0.373 RMSE, 33%), while the conditional variant's small single-seed cold-split
ablation benefit does not establish stable generalization. (4) Zero-shot ranking on both external
endpoints is no better than random. (5) One positive result survives:
pretrained protein representations improve prediction (1.5025 → 1.4454 →
1.3916), whereas a from-scratch multimodal model does not beat a substrate-only
fingerprint baseline.

**Why this belongs in PLOS Computational Biology.** The field publishes many
multimodal architectures and few controlled tests of what their reported gains
actually measure. Our results quantify how much of a leaderboard survives
honest re-benchmarking, identify endpoint mismatch rather than encoder quality
as the binding constraint on candidate ranking, and release the audit tools,
frozen splits, and retraction ledger needed to check the claims. We believe
this kind of boundary-mapping work is directly relevant to the journal's
emphasis on rigorous, biologically grounded computational methods.

**Reproducibility.** Every number derives from frozen protocols and
SHA256-identified inputs. A deterministic release archive (code, frozen split
manifests, evaluation protocols, audit scripts, and a verifier that recomputes
every hash) will be deposited with a DOI upon acceptance; per-seed results,
paired-family bootstrap intervals, and the retraction ledger are included. The
development corpus itself cannot be redistributed pending upstream permission,
and the data availability statement states this explicitly with reconstruction
instructions.

This manuscript is not under consideration elsewhere and all authors have
approved the submission. The authors declare no competing interests.

Thank you for your consideration.

Sincerely,

`[CORRESPONDING AUTHOR NAME]`
on behalf of all authors

`[INSTITUTION]` — `[EMAIL]`

---

## 提交前必须替换的占位符

| 占位符 | 位置 | 内容 |
|---|---|---|
| `[CORRESPONDING AUTHOR NAME]` | 署名 | 真实通讯作者姓名 |
| `[INSTITUTION]` | 署名 | 所属机构 |
| `[EMAIL]` | 署名 | 可公开联系邮箱 |
| 归档 DOI | "Reproducibility" 段 | Zenodo DOI（路径清洗版归档上传后获得） |
