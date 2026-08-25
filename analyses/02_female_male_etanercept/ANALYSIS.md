# Analysis 2: Female/Male-Etanercept multi-omics response classification (methylation + transcriptomics)

**Cohort:** female n=29, male n=13 (rheumatoid arthritis patients, baseline
pre-Etanercept; Tao et al. 2021, GSE138653/GSE138746 — see
[REFERENCES.md](../../REFERENCES.md)).

**Question:** does the joint methylation + transcriptomics profile predict
Etanercept response, and — separately — does the joint multi-omics
*structure* of the cohort (regardless of response) reveal patient
subgroups driven by identifiable genes/CpGs? Four methods answer the first
question (SNF, DIABLO, Random Forest, each via leave-one-out CV); one
method (joint SNF fusion + NMI feature ranking) answers the second.

This file mirrors [analysis 1](../01_female_male_adalimumab/ANALYSIS.md)'s
structure and rigor exactly, adapted to this drug's own results — the
two are **not** the same story (see §3.2/§3.4): Etanercept's joint
multi-omics structure is expression-driven in both sexes, where
Adalimumab's was sex-split (methylation-led female, expression-led male).
Run order and shared-script notes are in [README.md](README.md); this
file is the full methodological walkthrough + results write-up.

---

## 1. Reproducibility

Identical discipline to analysis 1: every script sets `set.seed(1)`
before any random step; nested-CV repeats (script 13) reseed from a fixed
offset per repeat; nothing depends on wall-clock time or an unseeded RNG
call. `07c`'s fused-network construction, eigen-gap cluster count,
spectral clustering, Fisher p-values, and concordance-NMI matrix were
identical across every rerun in this session (three total, across
iterative fixes to shared logic ported from analysis 1).

Same numerical-reproducibility caveat as analysis 1 applies: bit-identical
reruns require the same R version (4.4.2), package versions (SNFtool,
mixOmics, randomForest, limma, pROC), and BLAS/LAPACK backend.

To reproduce everything in this folder from a clean checkout, run (from
the **repo root**, after steps 1-3 of the shared data-prep pipeline — see
[README.md](README.md)):

```bash
Rscript analyses/02_female_male_etanercept/scripts/07_snf_etanercept.R
Rscript analyses/02_female_male_etanercept/scripts/07c_snf_joint_biomarker_discovery.R
Rscript analyses/02_female_male_etanercept/scripts/08_diablo_multiomics_drug_sex_stratified.R
Rscript analyses/02_female_male_etanercept/scripts/13_random_forest_secondary_model.R
Rscript analyses/02_female_male_etanercept/scripts/99_assemble_etanercept_results.R
Rscript analyses/02_female_male_etanercept/scripts/99b_annotate_biomarker_genes.R
Rscript analyses/02_female_male_etanercept/scripts/99c_assemble_figure1.R
```

`08` and `13` also produce [analysis 1](../01_female_male_adalimumab/)'s
Adalimumab results in the same execution (shared-script convention, see
README) — expected, not a bug. If analysis 1 has already been run in this
checkout, `08`/`13` do not need to be re-run — their repo-root outputs
already cover both drugs.

---

## 2. Script-by-script walkthrough

### `07_snf_etanercept.R` — SNF as a LOOCV classifier

Fits Similarity Network Fusion (Wang et al. 2014, *Nat Methods* 11:333-337)
purely as a **predictive classifier**, evaluated by leave-one-out CV, for
female (n=29) and male (n=13) separately. Identical mechanics to analysis
1's mirror script (`07_snf_adalimumab.R`): per-fold mean-imputation for
methylation NAs, two feature-selection variants (unsupervised top-variance
vs. response-informed `limma`), fusion via `SNF` (K scaled per fold,
α=0.5, T=20), continuous label propagation replicating
`SNFtool:::.csPrediction`'s internals, AUROC + DeLong CI. This script had
a **data-leakage bug prior to this run** (methylation imputed on the whole
cohort before the LOOCV loop, fixed to per-fold `impute_fold_matrix` as of
2026-08-22, matching analysis 1's script) — the numbers in §3.1 are from
the corrected version.

**Output:** `results/tables/Table22_snf_integration_performance.csv`
(repo-root, analysis-2-specific filename — no `b` suffix, unlike analysis
1's `Table22b`, since this is script 07's own primary output here rather
than a drug-specific mirror of another folder's script).

### `07c_snf_joint_biomarker_discovery.R` — joint SNF fusion for biomarker discovery

Line-for-line the same method as analysis 1's script (ported, not
reimplemented): full-cohort per-omics networks (top-variance filter,
response-blind), `SNF()` fusion, eigen-gap cluster count +
`spectralClustering`, Fisher test vs. response, NMI feature ranking
(`rankFeaturesByNMI`, K-adjusted to avoid the small-n `subscript out of
bounds` bug — relevant here too, since male-Etanercept n=13 is still
below SNFtool's hardcoded K=20 default), and concordance check against
script 05's independent response-driven DEG/DMP lists. See
[analysis 1 §2](../01_female_male_adalimumab/ANALYSIS.md#2-script-by-script-walkthrough)
for the full method description — nothing about the method differs here,
only the data it's run on.

**Outputs:** `results/tables/Table_SNFjoint_*.csv`,
`results/figures/Fig_SNFjoint_*.jpg`, `results/SNFjoint_etanercept_fit.rds`.

### `08_diablo_multiomics_drug_sex_stratified.R` / `13_random_forest_secondary_model.R` — shared scripts

Byte-identical files to analysis 1's copies (confirmed via `diff`) — both
scripts fit all drug×sex cells / all six RF items in one execution. See
[analysis 1 §2](../01_female_male_adalimumab/ANALYSIS.md#2-script-by-script-walkthrough)
for the full method description.

### `99_assemble_etanercept_results.R` / `99b_annotate_biomarker_genes.R` / `99c_assemble_figure1.R` — assembly, annotation, composite figure

Same three-stage assembly as analysis 1 (filter shared-script outputs to
this drug, build the cross-method AUROC table/figure, regenerate DIABLO
descriptive panels and the biomarker value heatmap → annotate every
gene/CpG list with `org.Hs.eg.db`/script-4's CpG table and build the
sex-stratified comparison table → assemble the 4-panel composite Figure
1). Panel choices in `99c` are **not** copy-pasted from analysis 1 — they
were re-derived from this drug's own concordance-NMI result (§3.2): Panel
C crops to expression+fused (not methylation+fused, since expression is
the dominant layer here), and Panel D shows the female **expression**
biomarker heatmap flagging **COMTD1** (not the female methylation panel /
LINC01552 from analysis 1).

---

## 3. Results

### 3.1 Response-classification performance, all four methods (LOOCV)

| Sex | Method | AUROC | 95% CI | n | Excludes chance? |
|---|---|---|---|---|---|
| female | DIABLO | 0.498 | [0.322, 0.673] | 29 | No |
| female | Random Forest | 0.666 | [0.456, 0.876] | 29 | No |
| female | SNF (response-informed) | 0.630 | [0.419, 0.841] | 29 | No |
| female | SNF (unsupervised) | 0.380 | [0.168, 0.591] | 29 | No |
| male | DIABLO | 0.667 | [0.460, 0.873] | 13 | No |
| male | **Random Forest** | **0.810** | **[0.559, 1.000]** | 13 | **Yes — above chance** |
| male | SNF (response-informed) | 0.619 | [0.279, 0.959] | 13 | No |
| male | SNF (unsupervised) | 0.595 | [0.244, 0.947] | 13 | No |

Full table: `results/tables/Table_AllMethods_AUROC_comparison_etanercept.csv`.
Figure: `results/figures/Fig_AllMethods_AUROC_comparison_etanercept.jpg`.

**The one genuinely positive result across both analysis folders**:
male-Etanercept Random Forest, AUROC=0.810, 95% CI entirely above 0.5.
Read this carefully rather than as a clean win:

- n=13 is very small — a single held-out patient can swing LOOCV AUROC by
  ~0.08, so a CI of [0.559, 1.000] is wide and this result would benefit
  from an independent validation cohort before being trusted.
- It is **not corroborated** by the other three methods in the same cell
  (DIABLO=0.667, SNF response-informed=0.619, SNF unsupervised=0.595 —
  all directionally consistent but none individually excluding chance).
  That the *other* methods point the same direction, just with wider CIs,
  is what keeps this from looking like a fluke — but it is one method's
  CI crossing the line, not four methods agreeing.
- No female-Etanercept result excludes chance, and no Adalimumab result
  (either sex, [analysis 1 §3.1](../01_female_male_adalimumab/ANALYSIS.md#31-response-classification-performance-all-four-methods-loocv))
  excludes chance either. Male-Etanercept RF is the exception across the
  whole project so far, not the rule.

### 3.2 Joint SNF network structure (script 07c)

| Sex | n | Fused clusters (eigen-gap) | Cluster × response Fisher p |
|---|---|---|---|
| female | 29 | 2 | 0.291 |
| male | 13 | 2 | 0.135 |

Neither sex's fused network structure tracks Etanercept response (both
Fisher p > 0.1), same conclusion as analysis 1.

**Concordance check — top-25 NMI-ranked features vs. independent
response-driven DEG/DMP (script 05):** essentially zero overlap — 1 hit
out of 100 comparisons (male transcriptomics only; female
transcriptomics/methylation and male methylation all 0/25). Same
honest-negative read as analysis 1: the dominant unsupervised
multi-omics structure is not the response signal.

**The genuinely new finding versus analysis 1 — concordance NMI
(`Table_SNFjoint_concordanceNMI_etanercept.csv`):**

| Sex | expression↔fused | methylation↔fused | expression↔methylation |
|---|---|---|---|
| female | **0.686** | 0.081 | 0.039 |
| male | **0.389** | 0.009 | 0.009 |

**Expression, not methylation, drives the fused network in *both* sexes**
for Etanercept — the opposite pattern from Adalimumab, where methylation
led in female (0.54) and expression led in male (0.30,
[analysis 1 §3.4](../01_female_male_adalimumab/ANALYSIS.md#34-sex-stratified-comparison--the-actual-point-of-this-analysis-folder)).
Put the two drugs side by side:

| | Adalimumab (analysis 1) | Etanercept (analysis 2) |
|---|---|---|
| Female | methylation-led (0.54 vs 0.30) | **expression-led (0.69 vs 0.08)** |
| Male | expression-led (0.30 vs 0.12) | **expression-led (0.39 vs 0.01)** |

This is a drug-differential (and, in females, drug-reversing) pattern in
which omics layer's structure dominates the joint network — a second axis
of heterogeneity beyond sex alone, worth treating as its own
hypothesis-generating observation rather than folding into "the sex
finding" from analysis 1.

### 3.3 DIABLO panel — one notable concordant hit (expression, not methylation)

Unlike analysis 1 (where the convergent hit was a methylation CpG),
Etanercept's is on the **expression** side, consistent with §3.2's
concordance pattern. **COMTD1** (ENSG00000165644) is:

1. The single top-loading feature (|loading|=0.657) in the female-Etanercept
   DIABLO expression panel (`results/tables/Table30_diablo_panel_etanercept_ANNOTATED_expression.csv`), and
2. Independently response-associated in script 05's genome-wide DEG scan
   (p=0.0106, `analyses/data_preparation/results/script5/Table3b_response_driven_DEG_top200.csv`).

Same structure of evidence as analysis 1's cg26365776/LINC01552 finding —
two independent analyses (an in-fold sparse discriminant panel here vs. a
genome-wide differential-expression scan in script 05) converging on the
same feature — making COMTD1 the most defensible individual biomarker
candidate from this folder. As with analysis 1's hit, read this against
§3.1: no classifier here (other than the one flagged exception in §3.1)
reaches validated predictive performance at this n.

Other top DIABLO expression loadings, female-Etanercept: *CHRNA7*
(+0.439), *LRIT3* (+0.418), *PIANP* (-0.306) — see
`results/tables/Table30_diablo_panel_etanercept_ANNOTATED_expression.csv`
for the full panel (both sexes, both omics blocks).

### 3.4 Sex-stratified comparison

| Source | Omics | Female-specific | Male-specific | Shared |
|---|---|---|---|---|
| DIABLO panel | transcriptomics | 11 | 13 | **0** |
| DIABLO panel | methylation | 8 | 8 | **0** |
| Joint-SNF top-25-by-NMI | transcriptomics | 14 | 13 | **0** |
| Joint-SNF top-25-by-NMI | methylation | 16 | 15 | **0** |

Same result as analysis 1: **zero gene overlap between female and male**,
in every panel, both supervised (DIABLO) and unsupervised (joint-SNF)
biomarker discovery. Consistent with, not independent proof of, the
project's sex-stratified design (separate cohorts, separate in-fold
feature selection by construction). The more informative sex-differential
signal here is §3.2's concordance-NMI asymmetry, not the gene-list
disjointness alone — and per the table above, it's *also* drug-differential
(§3.2), which analysis 1 alone could not show.

### 3.5 Recommended main figure

`results/figures/Figure1_composite_etanercept.jpg` (script 99c), same
4-panel structure as analysis 1, re-derived from this drug's own results:

- **A** — `Fig_AllMethods_AUROC_comparison_etanercept.jpg`: establishes
  the one exception (male RF) up front, in context against the seven
  other non-significant cells.
- **B** — the two concordance-NMI matrices, female and male: expression
  dominates the fusion in both sexes (0.69 female, 0.39 male vs.
  methylation's 0.08/0.01).
- **C** — female's **expression**-only vs. fused network (cropped from
  the 3-panel `Fig_SNFjoint_omics_comparison_FEMALE_etanercept.jpg`;
  methylation dropped here since it's the near-blank layer for this drug
  — opposite crop choice from analysis 1).
- **D** — the female **expression** biomarker panel
  (`Fig_DIABLO_biomarker_heatmap_FEMALE_expression`), with **COMTD1**
  flagged with `*`.

Suggested caption:

> **Figure 2. Multi-omics integration mostly does not predict Etanercept
> response, with one exception (male Random Forest), and reveals an
> expression-dominated network structure in both sexes.** (A) LOOCV
> AUROC, three integration methods, both sexes; dashed line = chance. (B)
> Concordance (NMI) between each single-omics network's own clustering
> and the fused network's clustering, both sexes. (C) Female-Etanercept
> expression-only and fused patient-similarity networks, patients ordered
> by fused cluster, annotated by response (light/mid/dark =
> good/moderate/no) and cluster (light/dark = 1/2). (D) Female-Etanercept
> DIABLO expression panel, z-scored logCPM, patients grouped by response;
> `COMTD1*` independently ranks first in this panel and in script 05's
> genome-wide differential-expression scan.

---

## 4. Outputs manifest

### `results/tables/`

| File | Contents |
|---|---|
| `Table22_snf_performance_etanercept.csv` | SNF LOOCV AUROC, both variants, both sexes |
| `Table29_diablo_performance_etanercept.csv` | DIABLO LOOCV AUROC, both sexes |
| `Table29b_diablo_scores_etanercept.csv` | Per-patient DIABLO LOOCV scores |
| `Table30_diablo_panel_etanercept.csv` | DIABLO descriptive-fit feature loadings, both blocks, both sexes |
| `Table30_diablo_panel_etanercept_ANNOTATED_expression.csv` | Same, with `org.Hs.eg.db` gene symbols joined in |
| `Table30_diablo_panel_etanercept_ANNOTATED_methylation.csv` | Same, with gene/region/island/chromosome joined in |
| `Table37_rf_performance_etanercept.csv` | RF LOOCV AUROC, both sexes (item 2) |
| `Table37b_rf_scores_etanercept.csv` | Per-patient RF LOOCV scores |
| `Table38_rf_singleomics_performance_etanercept.csv` | RF nested-CV, Etanercept, sex-pooled, single-omics (context) |
| `Table39_rf_response_sexstratified_context_bothdrugs.csv` | RF nested-CV, sex-stratified, drug-pooled (context — NOT Etanercept-only) |
| `Table_AllMethods_AUROC_comparison_etanercept.csv` | §3.1 table above |
| `Table_SNFjoint_cluster_assignments_etanercept.csv` | Per-patient fused-network cluster + response + covariates |
| `Table_SNFjoint_cluster_response_association.csv` | §3.2 Fisher test summary |
| `Table_SNFjoint_biomarker_ranking_transcriptomics_etanercept.csv` | Full NMI ranking, all filtered genes, both sexes, with gene symbol |
| `Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv` | Full NMI ranking, all filtered CpGs, both sexes, with gene/region/island/chromosome |
| `Table_SNFjoint_concordance_vs_response_driven_DEG_DMP.csv` | §3.2 concordance-vs-script-05 summary |
| `Table_SNFjoint_concordanceNMI_etanercept.csv` | §3.2 — NMI agreement between expression-only, methylation-only, and fused clusterings, both sexes |
| `Table_SexStratified_biomarker_comparison_etanercept.csv` | §3.4 — every candidate gene, flagged female-specific / male-specific / shared |

### `results/figures/`

Same Frontiers in Immunology grayscale format as analysis 1 (600 dpi,
RGB, `.jpg`, 180mm width cap except the deliberately-wide 3-up comparison
figure, grayscale-only scales, no in-plot titles) — see
[analysis 1's figure-format notes](../01_female_male_adalimumab/ANALYSIS.md#results-figures)
for the full formatting rationale (identical here, not repeated).

| File | What it shows |
|---|---|
| `Figure1_composite_etanercept.jpg` | §3.5 — the recommended main figure |
| `Fig_AllMethods_AUROC_comparison_etanercept.jpg` | §3.1 forest plot, all methods × both sexes |
| `Fig_SNFjoint_fused_heatmap_{FEMALE,MALE}_etanercept.jpg` | Fused similarity matrix, both axes labeled (patient ID + cluster/response) |
| `Fig_SNFjoint_omics_comparison_{FEMALE,MALE}_etanercept.jpg` | Expression / methylation / fused networks, horizontal 3-up, each a labeled square panel (~30cm wide by design — see analysis 1's note) |
| `Fig_SNFjoint_concordanceNMI_{FEMALE,MALE}_etanercept.jpg` | §3.2 — 3×3 NMI-agreement matrix |
| `Fig_SNFjoint_MDS_{FEMALE,MALE}_etanercept.jpg` | 2D MDS layout of the fused network |
| `Fig_SNFjoint_top_biomarkers_{FEMALE,MALE}_{transcriptomics,methylation}.jpg` | Top-25 NMI-ranked features, gene/CpG names on the x-axis |
| `Fig_DIABLO_plotDiablo_{FEMALE,MALE}_etanercept.jpg` | Standard mixOmics per-block component correlation panel |
| `Fig_DIABLO_plotIndiv_{FEMALE,MALE}_etanercept.jpg` | Per-block component-score ordination, patient IDs (repelled), 3-level response, % expl. var, 95% ellipses |
| `Fig_DIABLO_plotLoadings_{FEMALE,MALE}_{expression,methylation}_etanercept.jpg` | Per-block loading bar charts, bars labeled by gene name |
| `Fig_DIABLO_biomarker_heatmap_{FEMALE,MALE}_{expression,methylation}_etanercept.jpg` | DIABLO panel actual (z-scored) values, gene/CpG names on x-axis, patients as rows |

Same reminder as analysis 1: `Fig_SNFjoint_fused_heatmap`/
`Fig_SNFjoint_omics_comparison` are patient×patient **similarity**
matrices (patient IDs correctly on both axes — there is no gene/CpG
dimension in that data); `Fig_DIABLO_biomarker_heatmap` and
`Fig_SNFjoint_top_biomarkers` are the feature-level plots where gene
names/CpG IDs belong.

### `results/` (top level)

| File | Contents |
|---|---|
| `diablo_drugsex_FEMALE_Etanercept_fit.rds`, `diablo_drugsex_MALE_Etanercept_fit.rds` | Full `block.splsda` fit objects (descriptive, full-cohort) |
| `SNFjoint_etanercept_fit.rds` | Both sexes' full script-07c results (`W_fused`, cluster assignments, NMI rankings) |

---

## 5. References

Same as [analysis 1 §5](../01_female_male_adalimumab/ANALYSIS.md#5-references)
(Wang et al. 2014 for SNF, Singh et al. 2019 for DIABLO, Breiman 2001 for
Random Forest, Tao et al. 2021 for the source cohort). See
[REFERENCES.md](../../REFERENCES.md) for the full project bibliography.
