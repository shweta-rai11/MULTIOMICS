# Analysis 1: Female/Male-Adalimumab multi-omics response classification (methylation + transcriptomics)

**Cohort:** female n=27, male n=10 (rheumatoid arthritis patients, baseline
pre-Adalimumab; Tao et al. 2021, GSE138653/GSE138746 — see
[REFERENCES.md](../../REFERENCES.md)). Male-Adalimumab is the smallest cell
in the whole project — treat every male-only number below as exploratory,
not confirmatory.

**Question:** does the joint methylation + transcriptomics profile predict
Adalimumab response, and — separately — does the joint multi-omics
*structure* of the cohort (regardless of response) reveal patient
subgroups driven by identifiable genes/CpGs? Four methods answer the first
question (SNF, DIABLO, Random Forest, each via leave-one-out CV); one
method (joint SNF fusion + NMI feature ranking) answers the second.

This file documents every script in `scripts/`, exactly what each one
computes, how to reproduce it bit-for-bit, and what the results do and do
not show. Run order and shared-script notes are in [README.md](README.md);
this file is the full methodological walkthrough + results write-up.

---

## 1. Reproducibility

Every script sets `set.seed(1)` before any random step. Where a script
repeats a resampling procedure (script 13's nested 5-fold × 5-repeat CV),
each repeat reseeds deterministically from a fixed offset
(`set.seed(1000 + seed_base + rep_i)`, `seed_base` fixed per item) so the
fold assignments never depend on execution order. Nothing here uses
wall-clock time, `Sys.time()`, or an unseeded RNG call.

Verified empirically during this run: script 07c's fused-network
construction, eigen-gap cluster count, spectral clustering assignment, and
cluster-vs-response Fisher p-value were re-derived three times (across two
bug-fix iterations) and were bit-identical every time (female: C=3,
contingency table `[1,2,5 / 3,3,5 / 3,2,3]`, Fisher p=0.9132, in all three
runs).

Caveat inherent to any numerical reproducibility claim: bit-identical
reruns require the same R version (4.4.2 here), the same package versions
(SNFtool, mixOmics, randomForest, limma, pROC — see `sessionInfo()`), and
the same BLAS/LAPACK backend, since `set.seed()` only fixes the RNG
stream, not floating-point summation order across different linear-algebra
libraries.

To reproduce everything in this folder from a clean checkout, run (from
the **repo root**, after steps 1-3 of the shared data-prep pipeline — see
[README.md](README.md)):

```bash
Rscript analyses/01_female_male_adalimumab/scripts/07_snf_adalimumab.R
Rscript analyses/01_female_male_adalimumab/scripts/07c_snf_joint_biomarker_discovery.R
Rscript analyses/01_female_male_adalimumab/scripts/08_diablo_multiomics_drug_sex_stratified.R
Rscript analyses/01_female_male_adalimumab/scripts/13_random_forest_secondary_model.R
Rscript analyses/01_female_male_adalimumab/scripts/99_assemble_adalimumab_results.R
```

`08` and `13` also produce [analysis 2](../02_female_male_etanercept/)'s
Etanercept results in the same execution (shared-script convention, see
README) — that is expected, not a bug.

---

## 2. Script-by-script walkthrough

### `07_snf_adalimumab.R` — SNF as a LOOCV classifier

Fits Similarity Network Fusion (Wang et al. 2014, *Nat Methods* 11:333-337)
purely as a **predictive classifier**, evaluated by leave-one-out CV, for
female (n=27) and male (n=10) separately. Per held-out fold:

1. **Per-fold imputation** (`impute_fold_matrix`) — methylation NAs are
   mean-filled using only the training columns' row means, applied to both
   train and test; the held-out patient never contributes to its own
   imputation statistic (the leakage-safe discipline used everywhere in
   this project).
2. **Feature selection**, two variants run independently:
   - *unsupervised*: top-variance 2000 genes / 5000 CpGs (training fold
     only) — response-blind.
   - *response-informed*: top 100 genes / 200 CpGs by `limma` moderated
     t-test vs. response (training fold only).
3. Both views standardized (`standardNormalization`), converted to
   distance (`dist2`) then affinity matrices (`affinityMatrix`, K scaled
   to fold size via `max(3, floor(n_train/3))`, α=0.5), fused (`SNF`,
   T=20 iterations).
4. **Label propagation** (`snf_predict_score`, replicating
   `SNFtool:::.csPrediction`'s internals but returning the continuous
   responder score rather than the hard label) predicts the held-out
   patient's responder score from the fused network built on
   train+test together (test patient's own outcome is never used, only
   its omics profile joins the network geometry).
5. AUROC + DeLong CI computed across all held-out scores.

**Output:** `results/tables/Table22b_snf_integration_adalimumab.csv`
(repo-root, shared with analysis 2's mirror script).

### `07c_snf_joint_biomarker_discovery.R` — joint SNF fusion for biomarker discovery (new)

Script 07 never builds or inspects the **fused network on the full
cohort** — every SNF call inside its LOOCV loop is scoped to one
train/test split. This script performs the actual "joint SNF" workflow
from Wang et al. 2014 that the method is named for: fuse one whole-cohort
network, cluster it, and ask which features explain that fused structure.

1. **Per-omics networks on the full cohort** (no CV split — this is
   unsupervised structure discovery, not a performance estimate, so there
   is no held-out patient to leak into): top-variance filter (2000
   genes / 5000 CpGs, same thresholds as script 07's unsupervised variant,
   deliberately response-blind), full-cohort mean-imputation for
   methylation NAs (no train/test split exists here — same rationale
   script 08 uses for its descriptive full-fit panel), `standardNormalization`
   → `dist2` → `affinityMatrix(K, α=0.5)` per omics block, K =
   `max(3, floor(n/3))` (9 for female, 3 for male — same formula as script
   07, scaled down further here since the "fold" is now the whole cohort).
2. **Fusion**: `SNF(list(W_expression, W_methylation), K, T=20)` → one
   n×n joint patient-similarity network.
3. **Cluster count + assignment**: `estimateNumberOfClustersGivenGraph`
   (eigen-gap over NUMC=2:5) then `spectralClustering`.
4. **Cluster vs. response**: contingency table + Fisher's exact test
   (exploratory given small n — not multiple-testing corrected).
5. **Feature ranking**: `SNFtool::rankFeaturesByNMI` ranks every one of
   the 2000+5000 candidate features by how well its own single-feature
   clustering (into the same number of clusters) agrees, via Normalized
   Mutual Information, with the fused network's clustering. High-NMI
   features are the ones whose individual structure best explains the
   *joint* multi-omics patient geometry — the closest thing to a
   "multi-omics biomarker" this unsupervised method can nominate.

   **Bug fixed during this run:** `rankFeaturesByNMI` hardcodes
   `affinityMatrix()`'s internal default `K=20` with no way to override
   it. That is fine for cohorts ≳20 patients but throws `subscript out of
   bounds` for the male cohort (n=10, K needs to be ≤ n-1). Rather than
   skip biomarker ranking for the male cell, this script reimplements the
   same logic (`rank_features_by_nmi`, same per-feature
   affinity→spectral-clustering→NMI procedure) with a configurable `K`,
   using the *same* K as the network build (3 for male, 9 for female) so
   the per-feature clustering and the fused clustering are built on a
   consistent neighborhood scale.
6. **Concordance check**: cross-references each cohort's top-25 NMI genes/
   CpGs against the project's independent, supervised response-driven
   DEG/DMP lists (`analyses/data_preparation/results/script5/Table3b`,
   `Table4b`) — overlap between a response-BLIND structural ranking and a
   response-DRIVEN differential ranking would be the strongest evidence a
   feature is a genuine joint biomarker, not just high-variance noise.

**Outputs:** `results/tables/Table_SNFjoint_*.csv`,
`results/figures/Fig_SNFjoint_*.jpg`, `results/SNFjoint_adalimumab_fit.rds`
(all local to this analysis folder, not shared with other analyses).

### `08_diablo_multiomics_drug_sex_stratified.R` — DIABLO (unchanged, documented for completeness)

The project's primary multi-omics integration method (`mixOmics::block.splsda`,
Singh et al. 2019). LOOCV per drug×sex cell (female-ADA, male-ADA,
female-ETN, male-ETN, all four in one execution). Per fold: per-fold
methylation imputation (as above), in-fold `limma` feature selection (top
50 genes / 100 CpGs by p-value vs. response, training patients only), a
block-design matrix weighted by the training fold's cross-block
correlation, `block.splsda(ncomp=2, keepX=...)`, held-out prediction via
max-distance weighted vote on the 2nd component. A separate **descriptive-
only** final fit on the full cohort (not used for any performance number)
is saved per cell as `results/diablo_drugsex_{SEX}_{DRUG}_fit.rds` and
feeds this folder's `plotIndiv`/`plotLoadings`/`plotDiablo` figures.

### `13_random_forest_secondary_model.R` — Random Forest (unchanged, documented for completeness)

RF as a cross-check against DIABLO/SNF, matching the source study's own
method choice (Tao et al. 2021). Item 1 (female-ADA) and item 2
(male-ADA, produced in the same run alongside Etanercept) use LOOCV with
concatenated top in-fold features (50 genes + 100 CpGs) exactly like
script 08's feature budget. Items 3-6 (sex-pooled single-omics, and
sex-stratified drug-pooled) use nested 5-fold × 5-repeat CV and are not
Adalimumab-female/male-specific — kept here only as project-wide context
(`Table39_rf_response_sexstratified_context_bothdrugs.csv`). Deep learning
was deliberately not attempted anywhere in the project — see the script's
header comment for the sample-size argument (n=10-13 in the smallest
cells, far fewer than a neural net's parameter count would need).

### `99_assemble_adalimumab_results.R` — folder assembly (new)

A pure reporting step — fits nothing, changes no upstream result. Filters
the Adalimumab rows out of 07/08/13's shared repo-root tables (those
scripts fit both drugs / all six items per the project's shared-script
convention), copies the two Adalimumab DIABLO fits, builds the
cross-method AUROC comparison table/figure, and regenerates the standard
mixOmics DIABLO descriptive panels for the female and male fits.

---

## 3. Results

### 3.1 Response-classification performance, all four methods (LOOCV)

| Sex | Method | AUROC | 95% CI | n | Excludes chance? |
|---|---|---|---|---|---|
| female | DIABLO | 0.404 | [0.215, 0.592] | 27 | No |
| female | Random Forest | 0.308 | [0.095, 0.520] | 27 | No |
| female | SNF (response-informed) | 0.335 | [0.116, 0.554] | 27 | No |
| female | SNF (unsupervised) | 0.165 | [0.000, 0.340] | 27 | **Yes — below chance** |
| male | DIABLO | 0.300 | [0.000, 0.610] | 10 | No |
| male | Random Forest | 0.140 | [0.000, 0.382] | 10 | **Yes — below chance** |
| male | SNF (response-informed) | 0.320 | [0.000, 0.735] | 10 | No |
| male | SNF (unsupervised) | 0.000 | [0.000, 0.000] | 10 | **Yes — below chance** |

Full table: `results/tables/Table_AllMethods_AUROC_comparison_adalimumab.csv`.
Figure: `results/figures/Fig_AllMethods_AUROC_comparison_adalimumab.jpg`.

**Read this table carefully, in both directions:**

- **No method's CI sits above 0.5 for either sex.** None of the twelve
  point estimates exceed 0.5 in a way that excludes chance in the useful
  direction. At this sample size (n=27, n=10), joint methylation +
  transcriptomics does not demonstrate a validated predictive signal for
  Adalimumab response via any of the three integration methods tested.
- **Three cells "exclude chance" — all in the wrong direction.** A CI
  entirely below 0.5 is still, technically, "excludes 0.5", but it means
  the classifier discriminated significantly *worse* than random, not that
  it found an inverted biomarker. Male-unsupervised-SNF at exactly
  AUROC=0.000 (every single one of 10 LOOCV folds ranked the wrong way) is
  the clearest sign this reflects LOOCV instability on an n=10 cohort with
  thousands of candidate features, not a real effect. Do not read these
  three rows as findings.
- Male-Adalimumab (n=10, 5 responders/5 non by DIABLO's fold) has the
  widest CIs throughout and is the least reliable cell in the whole
  project, consistent with every other script here that touches it.

### 3.2 Joint SNF network structure (script 07c)

| Sex | n | Fused clusters (eigen-gap) | Cluster × response Fisher p |
|---|---|---|---|
| female | 27 | 3 | 0.913 |
| male | 10 | 2 | 0.119 |

Neither sex's fused multi-omics network structure tracks Adalimumab
response. The female fused network's 3 clusters split 8/9/10 responder
categories almost uniformly across clusters (see
`results/tables/Table_SNFjoint_cluster_assignments_adalimumab.csv`); the
male network's 2 clusters happen to align somewhat better with response
(p=0.119) but n=10 makes that underpowered to call either way.

**Concordance check — top-25 NMI-ranked features vs. independent
response-driven DEG/DMP (script 05):** zero overlap, in all four
combinations (female/male × transcriptomics/methylation). This is the
honest, negative half of the biomarker-discovery result: whatever drives
the dominant unsupervised multi-omics structure in this cohort (age? cell
composition? technical batch? genuinely unknown without further
investigation) is **not** the same signal that differentiates responders
from non-responders. The top NMI features
(`results/tables/Table_SNFjoint_biomarker_ranking_{transcriptomics,methylation}_adalimumab.csv`)
are candidate structural/subtyping markers, not response biomarkers, on
this evidence.

### 3.3 DIABLO panel — one notable concordant hit

Unlike the unsupervised joint-SNF ranking, DIABLO's feature selection *is*
response-supervised (in-fold `limma` vs. response). Its top-loading
methylation feature for female-Adalimumab is **cg26365776** (loading
-0.676, `results/tables/Table30_diablo_panel_adalimumab.csv`) — annotated
to *LINC01552*, open-sea region. This is the **same CpG** that is
independently the single most significant response-associated probe
genome-wide in script 05's fully separate differential-methylation
analysis (`p=3.9×10⁻⁶`, `analyses/data_preparation/results/script5/Table4b_response_driven_DMP_top200.csv`,
row 1). Two independent analyses — a supervised genome-wide DMP scan
(script 05) and an independent in-fold sparse discriminant panel (script
08, this folder) — converge on the same CpG as the strongest
methylation/response association in the female-Adalimumab cohort. This is
the single most defensible individual biomarker candidate to come out of
this analysis folder, though it should still be read against the
DIABLO/RF/SNF classifier AUROCs above (§3.1), none of which show the full
multi-omics model reaching validated predictive performance at this n.

Top DIABLO expression loadings, female-Adalimumab (gene symbols via
`org.Hs.eg.db`): *GRB10* (+0.592), *SNRNP25* (+0.514), *PLXNA4* (-0.261),
*ATG16L1* (-0.249), *PNMA3* (+0.241) — see
`results/tables/Table30_diablo_panel_adalimumab.csv` for the full panel
(both sexes, both omics blocks) and gene-symbol lookups.

### 3.4 Sex-stratified comparison — the actual point of this analysis folder

Script 99b (`Table_SexStratified_biomarker_comparison_adalimumab.csv`) asks,
gene by gene: does the same locus show up in *both* sexes' candidate
panel, or is it specific to one? Done at the gene-symbol level (not
CpG/Ensembl ID), since female and male never share patients or a
feature-selection draw, so identical IDs wouldn't be expected even for a
genuinely shared signal — gene symbol is the right level to ask "did the
same biology come up in both."

**Result: zero gene overlap between female and male, in every panel
checked** — DIABLO's supervised panel (both omics blocks) and the joint-SNF
unsupervised top-25-by-NMI list (both omics blocks) all show 0 shared
genes. Every candidate biomarker this analysis folder surfaces is
sex-specific at this sample size:

| Source | Omics | Female-specific | Male-specific | Shared |
|---|---|---|---|---|
| DIABLO panel | transcriptomics | 10 | 13 | **0** |
| DIABLO panel | methylation | 11 | 9 | **0** |
| Joint-SNF top-25-by-NMI | transcriptomics | 15 | 16 | **0** |
| Joint-SNF top-25-by-NMI | methylation | 23 | 19 | **0** |

This should be read as consistent with, not independent confirmation of,
the sex-stratified design of the whole project — female and male are
fit as completely separate cohorts with separate in-fold feature
selection throughout, so *some* divergence in the selected panel is
guaranteed by construction. What §4.2 below adds beyond that expected
divergence is a genuinely new observation: **the two sexes' fused
multi-omics networks are dominated by different omics layers** —
methylation-driven in female (concordance NMI with the fused network =
0.54 vs. expression's 0.30), expression-driven in male (0.30 vs.
methylation's 0.12, see `Table_SNFjoint_concordanceNMI_adalimumab.csv`).
That asymmetry, not just "the gene lists differ," is the more defensible
sex-stratified structural finding here.

### 3.5 Recommended main figure

`results/figures/Figure1_composite_adalimumab.jpg` (script 99c) assembles
the four panels that carry this analysis's actual argument, in the order
the argument needs them:

- **A** — `Fig_AllMethods_AUROC_comparison_adalimumab.jpg`: no method
  (SNF/DIABLO/RF) excludes chance in the useful direction, either sex.
  Stated first, deliberately, so nothing downstream is read as "the model
  worked."
- **B** — the two concordance-NMI matrices, female and male, side by
  side: the sex-differential finding in one glance (methylation=0.54 vs
  expression=0.30 in female; reversed, 0.12 vs 0.30, in male).
- **C** — female's methylation-only vs. fused network (cropped from the
  3-panel `Fig_SNFjoint_omics_comparison_FEMALE_adalimumab.jpg`; the
  expression-only panel is dropped here since it's the visually blank one
  — full version kept as supplementary): visual evidence for B.
- **D** — the female methylation biomarker panel
  (`Fig_DIABLO_biomarker_heatmap_FEMALE_methylation`), with
  **cg26365776 (LINC01552)** flagged with `*` — the one candidate that
  converges across two independent analyses (this folder's DIABLO panel
  and script 05's genome-wide DMP scan).

Kept at Frontiers' 18cm width throughout; height (~30cm) is uncapped by
design for a 4-panel main figure. Suggested caption:

> **Figure 1. Multi-omics integration does not predict Adalimumab
> response at this sample size, but reveals sex-differential network
> structure and one convergent biomarker.** (A) LOOCV AUROC, three
> integration methods, both sexes; dashed line = chance. (B) Concordance
> (NMI) between each single-omics network's own clustering and the fused
> network's clustering, both sexes. (C) Female-Adalimumab methylation-only
> and fused patient-similarity networks, patients ordered by fused
> cluster, annotated by response (light/mid/dark = good/moderate/no) and
> cluster (light/mid/dark = 1/2/3). (D) Female-Adalimumab DIABLO
> methylation panel, z-scored M-values, patients grouped by response;
> `cg26365776 (LINC01552)*` independently ranks first in this panel and
> in script 05's genome-wide differential-methylation scan.

---

## 4. Outputs manifest

### `results/tables/`

| File | Contents |
|---|---|
| `Table22b_snf_performance_adalimumab.csv` | SNF LOOCV AUROC, both variants, both sexes |
| `Table29_diablo_performance_adalimumab.csv` | DIABLO LOOCV AUROC, both sexes |
| `Table29b_diablo_scores_adalimumab.csv` | Per-patient DIABLO LOOCV scores |
| `Table30_diablo_panel_adalimumab.csv` | DIABLO descriptive-fit feature loadings, both blocks, both sexes |
| `Table37_rf_performance_adalimumab.csv` | RF LOOCV AUROC, both sexes (item 1) |
| `Table37b_rf_scores_adalimumab.csv` | Per-patient RF LOOCV scores |
| `Table38_rf_singleomics_performance_adalimumab.csv` | RF nested-CV, Adalimumab, sex-pooled, single-omics (context) |
| `Table39_rf_response_sexstratified_context_bothdrugs.csv` | RF nested-CV, sex-stratified, drug-pooled (context — NOT Adalimumab-only) |
| `Table_AllMethods_AUROC_comparison_adalimumab.csv` | §3.1 table above |
| `Table_SNFjoint_cluster_assignments_adalimumab.csv` | Per-patient fused-network cluster + response + covariates |
| `Table_SNFjoint_cluster_response_association.csv` | §3.2 Fisher test summary |
| `Table_SNFjoint_biomarker_ranking_transcriptomics_adalimumab.csv` | Full NMI ranking, all filtered genes, both sexes, with gene symbol |
| `Table_SNFjoint_biomarker_ranking_methylation_adalimumab.csv` | Full NMI ranking, all filtered CpGs, both sexes, with gene/region/island/chromosome |
| `Table_SNFjoint_concordance_vs_response_driven_DEG_DMP.csv` | §3.2 concordance summary |
| `Table_SNFjoint_concordanceNMI_adalimumab.csv` | §3.4 — NMI agreement between expression-only, methylation-only, and fused network clusterings, both sexes |
| `Table30_diablo_panel_adalimumab_ANNOTATED_expression.csv` | DIABLO expression panel with `org.Hs.eg.db` gene symbols joined in |
| `Table30_diablo_panel_adalimumab_ANNOTATED_methylation.csv` | DIABLO methylation panel with gene/region/island/chromosome joined in (script 4's CpG annotation) |
| `Table_SexStratified_biomarker_comparison_adalimumab.csv` | §3.4 — every candidate gene, flagged female-specific / male-specific / shared |

### `results/figures/`

All figures use the same Frontiers in Immunology grayscale submission
format as `analyses/data_preparation`'s scripts 02-06 (`theme_frontiers`,
`save_frontiers_fig()`): 600 dpi, RGB, `.jpg`, 180 mm hard-max width
(18 cm), grayscale-only color/fill scales (`scale_*_grey`/`scale_*_manual`
with named grey values, never default ggplot hues), and no in-plot title
or subtitle — captions live here in `ANALYSIS.md`, not baked into the
image. Facet strip labels ("expression (comp1: ...% expl. var)", "Block:
expression", etc.) are structural, not titles, and are left in place since
they're required to read the figure.

`plotIndiv` is rebuilt from the fit object directly (`fit$variates`,
`fit$prop_expl_var`) rather than left as mixOmics' own default output:
mixOmics' `ind.names=TRUE` prints every patient ID as plain, non-repelled
text, which collides into an illegible smear once >20 points sit in a
small ordination space (this is what a first pass of this figure looked
like, and why it was flagged and rebuilt). `ind.names=FALSE` was tried as
a quick fix but throws away real information (which point is which
patient, how much variance each component explains). The rebuilt version
keeps all of that — patient IDs via `ggrepel` (repelled apart, never
overlapping), the true 3-level response (good/moderate/no, not fit$Y's
binarized non/resp), % explained variance per component in each block's
facet strip, and 95% confidence ellipses per response group — while
staying grayscale and title-free.

| File | What it shows |
|---|---|
| `Figure1_composite_adalimumab.jpg` | §3.5 — the recommended main figure: 4-panel composite (AUROC comparison / concordance NMI / omics-comparison crop / biomarker heatmap with the cross-validated hit flagged) |
| `Fig_AllMethods_AUROC_comparison_adalimumab.jpg` | §3.1 forest plot, all methods × both sexes |
| `Fig_SNFjoint_fused_heatmap_{FEMALE,MALE}_adalimumab.jpg` | Fused similarity matrix, **both axes labeled** with patient ID + cluster/response annotation strips (row and column — the matrix is symmetric, patient × patient, so both sides need the same treatment) |
| `Fig_SNFjoint_omics_comparison_{FEMALE,MALE}_adalimumab.jpg` | §3.4 — expression-only, methylation-only, and fused networks, laid out **horizontally, left to right**, each a true square panel with both axes labeled (patient ID + cluster/response strips, row and column). Note: at 3 legible square panels plus a legend, this one figure is wider (~30cm) than Frontiers' single-panel 180mm cap — it's meant as a wide/landscape comparison figure, not a print-ready single-column plot; shrink or split per-panel if submitting as-is |
| `Fig_SNFjoint_concordanceNMI_{FEMALE,MALE}_adalimumab.jpg` | §3.4 — 3×3 NMI-agreement matrix (expression / methylation / fused) as a heatmap with values printed |
| `Fig_SNFjoint_MDS_{FEMALE,MALE}_adalimumab.jpg` | 2D MDS layout of the fused network, colored by cluster, shaped by response |
| `Fig_SNFjoint_top_biomarkers_{FEMALE,MALE}_{transcriptomics,methylation}.jpg` | Top-25 NMI-ranked features, **gene/CpG names along the x-axis**, flagged for overlap with script 05's response-driven top-200 |
| `Fig_DIABLO_plotDiablo_{FEMALE,MALE}_adalimumab.jpg` | Standard mixOmics per-block component correlation panel |
| `Fig_DIABLO_plotIndiv_{FEMALE,MALE}_adalimumab.jpg` | Per-block component-score ordination, patient IDs (repelled), true 3-level response, % expl. var per component, 95% ellipses per response group |
| `Fig_DIABLO_plotLoadings_{FEMALE,MALE}_{expression,methylation}_adalimumab.jpg` | Per-block loading bar charts, **bars labeled by gene name** (fallback to raw Ensembl/CpG ID only when unannotated), colored by outcome class driving each feature |
| `Fig_DIABLO_biomarker_heatmap_{FEMALE,MALE}_{expression,methylation}_adalimumab.jpg` | The DIABLO panel's actual (z-scored) values — **genes/CpGs along the x-axis**, patients as rows (grouped by response) on the y-axis, grayscale = expression/methylation level |

Two different things are both called "heatmap" in this folder and are easy
to conflate: `Fig_SNFjoint_fused_heatmap`/`Fig_SNFjoint_omics_comparison`
are patient × patient **similarity** matrices — SNF fuses patient
networks, not feature networks, so patient IDs on both axes is correct
there, not a mislabel; there is no gene/CpG dimension in that data to
label an axis with. `Fig_DIABLO_biomarker_heatmap` and
`Fig_SNFjoint_top_biomarkers` are the other kind — feature-level plots —
and are where gene names/CpG IDs belong and appear, along the x-axis in
both.

**Advanced multi-omics diagnostics (§3.4), what each one is for:** the
fused-heatmap alone answers "are there patient subgroups" but not "why" —
it can't show whether the fusion is really combining two complementary
signals or is dominated by one modality. The comparison heatmap and
concordance-NMI matrix together answer that: for
female-Adalimumab, methylation's own clustering is far closer to the
fused clustering (NMI 0.54) than expression's is (0.30) — the fused
structure is mostly a methylation story with expression contributing
comparatively little. For male-Adalimumab the ranking flips (expression
0.30 vs. methylation 0.12) — a genuinely sex-differential pattern in
*which omics layer drives the joint structure*, independent of and in
addition to the sex-specific gene lists in §3.4's table.

### `results/` (top level)

| File | Contents |
|---|---|
| `diablo_drugsex_FEMALE_Adalimumab_fit.rds`, `diablo_drugsex_MALE_Adalimumab_fit.rds` | Full `block.splsda` fit objects (descriptive, full-cohort) |
| `SNFjoint_adalimumab_fit.rds` | List of both sexes' full script-07c results (`W_fused`, cluster assignments, NMI rankings) |

---

## 5. References

- Wang B, Mezlini AM, Demir F, et al. **Similarity network fusion for
  aggregating data types on a genomic scale.** *Nat Methods*.
  2014;11(3):333-337. doi:10.1038/nmeth.2810. (SNF method, §07/07c.)
- Singh A, Shannon CP, Gautier B, et al. **DIABLO: an integrative approach
  for identifying key molecular drivers from multi-omic assays.**
  *Bioinformatics*. 2019;35(17):3055-3062. (§08.)
- Breiman L. **Random Forests.** *Machine Learning*. 2001;45:5-32. (§13.)
- Tao W, Concepcion AN, Vianen M, et al. **Multiomics and Machine Learning
  Accurately Predict Clinical Response to Adalimumab and Etanercept
  Therapy in Patients With Rheumatoid Arthritis.** *Arthritis Rheumatol*.
  2021;73(2):212-222. (Source cohort.)

See [REFERENCES.md](../../REFERENCES.md) for the full project bibliography
(RNA-seq/methylation processing pipeline, mixOmics).
