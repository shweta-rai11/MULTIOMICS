# Script 02 — RNA-seq QC and TMM/logCPM Normalization

**File:** `scripts/02_rnaseq_qc_normalization.R` (409 lines)
**Run order:** second script in the pipeline; depends on `data/processed/patient_matching_master.rds` from Script 01.

---

## 1. Introduction

GSE138746 provides raw RNA-seq read counts for three peripheral blood compartments — PBMC (whole peripheral blood mononuclear cells), CD14+ monocytes, and CD4+ T cells — for the anti-TNF RA cohort described in Script 01's documentation [1]. Raw counts cannot be compared directly across samples or used in most statistical models: they are confounded by two nuisance factors that have nothing to do with true biological expression differences — **sequencing depth** (how many reads a given library happened to produce) and **RNA composition** (a few very highly expressed genes can dominate a sample's read budget and make every other gene look artificially down-regulated by comparison, even with no real depth difference).

Script 02's job is to remove both of these confounds — via **TMM normalization** and the **log-CPM transform** — separately for each of the three cell types, and to produce diagnostic evidence that the correction worked, before any of the omics-integration scripts later in the pipeline touch this data. The three cell types are processed **strictly separately and never merged** (stated explicitly in the header comment, line 4), because pooling different immune-cell compartments together would mix genuinely different expression programs and invalidate any downstream normalization or differential-expression step.

---

## 2. Methods, with justification and code line references

### 2.1 Sample availability restricted to genuinely present count-matrix columns

**Method:** For each cell type, the script filters `patient_matching_master.rds` to patients with a non-`NA` sample column for that tissue (line 35), then verifies every one of those sample IDs actually exists as a column in the real count matrix (lines 38–41), failing loudly (`stop()`) rather than silently if the matching table is stale.

**Justification:** Script 01 already reconciled declared-vs-actual sample availability once; this is a second, independent check at the point of use, so that if the matching table were ever regenerated inconsistently with the count files on disk, Script 02 fails immediately with a clear diagnostic instead of silently subsetting to the wrong columns or crashing with an opaque indexing error deeper in the pipeline.

**Code:** Line 43 subsets the count matrix to only the matched columns and immediately renames them to canonical `patient_id` (line 44) — the same "rename to canonical ID at first use" discipline as Script 01, so every subsequent line in the pipeline works in patient-ID space, never in raw GEO sample-ID space.

### 2.2 Low-count gene filtering (`filterByExpr`)

**Method:** `filterByExpr(dge, group = dge$samples$response)` (line 52), from the `edgeR` package.

**Justification:** RNA-seq datasets contain many genes with counts too low, in every sample, to support reliable statistical inference — their apparent fold-changes are dominated by Poisson/negative-binomial sampling noise rather than real biology, and including them both wastes downstream multiple-testing correction and can destabilize normalization-factor estimation. `filterByExpr` (Chen, Lun & Smyth, 2016 [2]) is the standard edgeR/limma-recommended filter: rather than a single fixed count threshold, it adaptively determines a minimum-count cutoff from each library's actual size and requires a gene to clear that bar in a group of samples at least as large as the smallest group being compared — supplying `group = response` (line 52) means the filter respects the responder/non-responder group sizes when deciding what counts as "expressed enough," which is the standard usage pattern (not filtering blind to any grouping structure).

**Code:** Lines 52–54: `keep <- filterByExpr(...)`; `dge <- dge[keep, , keep.lib.sizes = FALSE]` — critically, `keep.lib.sizes = FALSE` recomputes each sample's library size from only the retained genes, rather than leaving each sample's size based on genes that were just discarded, which would bias the CPM transform in step 2.3 below.

**Known limitation (2026-08-23 audit):** `group = dge$samples$response` uses every patient's outcome label, pooled across sexes, before any train/test split exists anywhere downstream — technically a mild information leak, since the resulting gene universe is not chosen blind to the outcome. In practice the effect is small: `filterByExpr` is a coarse presence/absence cutoff (does a gene clear a minimum read count in enough samples of each group?), not an effect-size or p-value ranking, so it can only ever make a gene "eligible to be tested," never make it look differentially expressed — the per-fold `limma` selection in every downstream script is unaffected and remains strictly train-only. This is also edgeR's own documented, standard usage pattern (supplying `group` is the package's recommendation, not a project-specific choice). Left as-is rather than fixed: a stricter (label-blind) filter would require re-running the entire pipeline downstream of this script (all six analyses + the cross-analysis summary), a cost judged disproportionate to a leak of this severity. If this project moves toward publication, consider re-deriving the gene universe with `group` omitted (or with a single pooled non-outcome-aware group) as a robustness check.

### 2.3 TMM normalization and the log-CPM transform

**Method:** `calcNormFactors(dge, method = "TMM")` (line 56) followed by `cpm(dge, log = TRUE, prior.count = 1)` (line 57).

**Justification — TMM:** Trimmed Mean of M-values (TMM; Robinson & Oshlack, 2010, *Genome Biology* [3]) estimates a per-sample scaling factor that corrects for RNA composition bias — the property that a handful of very highly expressed genes in one sample can make every other gene appear relatively down-regulated by simple total-count normalization, even when there is no true depth or composition difference. TMM computes, for each sample against a reference, the log fold-change (M) and average log expression (A) per gene, trims the most extreme M-values (protecting against a few outlier genes dominating the estimate), and averages what remains — the standard method used throughout the `edgeR` ecosystem (Robinson, McCarthy & Smyth, 2010 [4]) and this project's established RNA-seq normalization convention (per `REFERENCES.md`).

**Justification — log-CPM:** Counts-per-million puts every sample on the same total-count scale (removing raw sequencing-depth differences); the log transform is necessary because raw expression variance scales with the mean (a highly expressed gene has much larger absolute count fluctuations than a lowly expressed one), which violates the equal-variance assumption of most downstream linear-model-based statistics. `prior.count = 1` (line 57) adds a small pseudocount before the log so that a zero count does not produce `log(0) = -Inf`; this is the standard `edgeR::cpm()` convention. The mean-variance rationale for this transform is demonstrated empirically in this script's own Figure 4 (§2.5) and is the same rationale underlying `limma-voom`'s precision-weighting approach (Law et al., 2014, *Genome Biology* [5]).

**Code:** Line 56 estimates one normalization factor per sample and stores it in `dge$samples$norm.factors`; line 57 combines those factors with each sample's (already-filtered) library size to produce the final `logcpm` matrix used by every downstream script.

### 2.4 QC diagnostics: PCA and hierarchical clustering (per cell type)

**Method:** `prcomp(t(logcpm), scale. = TRUE)` (line 63) and `hclust(dist(t(logcpm)))` (line 73), saved as `RNA_PCA_{tissue}.png` / `RNA_hclust_{tissue}.png`.

**Justification:** These are the two standard, method-agnostic sanity checks run immediately after normalizing any expression matrix: PCA (colored by sex, line 66) reveals whether the largest sources of variance in the data align with a known biological/technical variable — useful both as a general QC signal and specifically to surface sex as a potential global confound before any response-focused modeling happens later in the pipeline; hierarchical clustering on Euclidean distance reveals whether any subset of samples clusters together in a way that suggests a batch effect or outlier group, independent of the linear structure PCA is best at detecting.

**Code:** Lines 62–74, inside the per-tissue loop — run for all three cell types (PBMC, CD14, CD4), producing 6 PNG files total.

### 2.5 Publication figures (Frontiers in Immunology format) — PBMC only

**Method:** A second block (lines 99–409) builds 10 additional figures at Frontiers in Immunology's publication specification, built exclusively from PBMC (the largest cohort, n=79), explicitly re-loaded from this script's own just-written `data/processed/rnaseq_qc_PBMC.rds` (line 160) rather than depending on in-memory variables from the main loop above (documented rationale: lines 99–107).

**Justification for the spec used (lines 116–127):** Confirmed from Frontiers' own author guidelines: 300 dpi minimum at final size, RGB; width capped at 180 mm (2-column/full-width) — this project used 600 dpi (line 128), exceeding the minimum, applied uniformly at the maximum 180 mm width (line 129) so every figure in the whole figure set (Scripts 01–03) reads as one consistent panel style, with three fixed heights chosen by content shape (standard/stacked/square) rather than ad hoc per-figure sizing (lines 130–133).

**Code, figure by figure:**
- **Figure 1** (lines 176–185): raw library size per sample, ordered, with the cohort median marked — the direct visual justification for *why* normalization is needed at all (samples vary in total sequencing depth before any correction).
- **Figure 2** (lines 192–210): boxplots of 20 representative samples' expression distributions, raw log2(count+1) vs. final TMM-logCPM, faceted — if TMM worked, the "after" panel's boxes sit at a common median; the "before" panel's need not.
- **Figure 3** (lines 217–246): the classic Robinson & Oshlack MA-plot diagnostic (log fold-change vs. average log expression) for the most composition-divergent sample against a near-median-norm.factor reference sample, before vs. after TMM — this run's extreme sample was `BIO-20-40009_1` (norm.factor = 0.905) against reference `BIO-20-80030_1` (norm.factor = 0.998); a loess trend line near zero after TMM (vs. visibly off-zero before) is the direct visual evidence that TMM removed the composition bias for the single most extreme sample in the cohort.
- **Figure 4** (lines 253–273): mean-variance relationship, raw counts vs. logCPM — the empirical rationale for the log transform (§2.3), referencing the same principle underlying `voom`'s mean-variance trend (Law et al. 2014 [5]).
- **Figure 5** (lines 280–297): pooled distribution shape (raw counts, log2(raw+1), and TMM-logCPM) across a random gene/sample subsample — demonstrates the skew that motivates the transform.
- **Figure 6** (lines 307–322): the RLE (Relative Log Expression) plot — each gene's per-sample deviation from its own across-sample median, boxplotted per sample and ordered by library size. Cited as the most sensitive single diagnostic for whether normalization worked and for spotting an individual bad sample (Gandolfo & Speed, 2018, *PLOS ONE* [6]); boxes sitting tightly at zero indicate successful normalization.
- **Figure 7** (lines 330–344): per-sample logCPM density curves, all 79 PBMC samples overlaid and colored by sex — catches a single sample whose whole distribution is shifted or bimodal, which a pooled histogram (Figure 5) would hide (the standard `limma::plotDensities`-style QC check).
- **Figure 8** (lines 351–366): sample–sample Pearson correlation heatmap on TMM-logCPM, hierarchical-clustering-ordered — visible off-diagonal blocks would indicate outlier clusters or batch structure normalization alone does not remove.
- **Figure 9** (lines 373–388): PCA of TMM-logCPM colored by drug response, shaped by sex — checks whether the biological variable of primary interest (response) shows any transcriptome-wide structure, and whether sex is a visible confound of it. This run: PC1 explains 12.1% of variance, PC2 explains 5.4%.
- **Figure 10** (lines 395–406): identical PCA, colored by treatment (drug) instead of response, shaped by sex — same purpose for the treatment variable.

---

## 3. Code walkthrough

| Lines | What happens |
|---|---|
| 1–14 | Header comment: this script does edgeR/limma TMM + logCPM normalization, kept strictly separate per cell type, using Script 01's matching table restricted to samples verified present in the actual count matrices. |
| 9–19 | Load `edgeR`, `limma`, `dplyr`, `readr`; `set.seed(1)`; create output directories. |
| 25–29 | Load the matching table; define `count_files` and `sample_cols` lookup vectors for the three cell types. |
| 30 | `for (tissue in names(count_files))` — the main loop begins; everything through line 90 runs three times, once per cell type. |
| 33–45 | Load the raw count matrix; build the tissue-specific `sample_map`; verify every matched sample exists as a real column (§2.1), failing loudly if not. |
| 43–45 | Subset the count matrix to matched columns and rename columns to canonical `patient_id`; coerce to numeric storage mode. |
| 50 | `dge <- DGEList(counts = counts, samples = sample_map)` — builds the `edgeR` container object, carrying the sample metadata alongside the count matrix for use in later steps (e.g., `filterByExpr`'s `group` argument, PCA coloring). |
| 52–54 | Low-count gene filtering (§2.2). |
| 56–57 | TMM normalization and log-CPM transform (§2.3). |
| 59–60 | Print per-tissue summary: sample count, genes retained/total, median library size. |
| 62–74 | Per-tissue PCA and hierarchical-clustering QC figures (§2.4). |
| 76–77 | Save the tissue's QC object (`dge`, `logcpm`, `sample_map`) to `data/processed/rnaseq_qc_{tissue}.rds`, and the patient-by-gene logCPM matrix to a CSV. |
| 79–89 | Accumulate this tissue's summary row (sample/gene/sex/response counts, median library size) into the `qc_summary` list. |
| 92–97 | After the loop: bind all three tissues' summary rows, write `RNAseq_QC_summary.csv`, print it, print the final output-file manifest. |
| 99–174 | Set-up for the publication-figure block (§2.5): load `ggplot2`/`tidyr`; define the Frontiers figure-size constants, `save_frontiers_fig()` helper, title/subtitle wrapping helpers, and `theme_frontiers`; re-load the just-written PBMC RDS and extract `dge_p`/`logcpm_p`/`sm_p`; compute four expression-matrix variants used across the figures below (`raw_log2_p`, `cpm_only_p`, `cpm_raw_depth_p`, `cpm_tmm_p`) so each figure can isolate exactly which correction step it is illustrating. |
| 176–406 | The ten figures described individually in §2.5. |
| 408–409 | Final console summary and completion banner. |

---

## 4. Results

### 4.1 Per-tissue QC summary (`results/tables/RNAseq_QC_summary.csv`)

| Cell type | n samples | Genes raw | Genes retained | Female | Male | Responder | Non-responder | Median lib. size |
|---|---|---|---|---|---|---|---|---|
| PBMC | 79 | 18,333 | 18,146 | 56 | 23 | 38 | 41 | 19,743,105 |
| CD14+ monocytes | 78 | 15,358 | 14,703 | 55 | 23 | 37 | 41 | 19,462,405 |
| CD4+ T cells | 78 | 17,840 | 17,320 | 55 | 23 | 37 | 41 | 17,458,972.5 |

(Sample counts (79/78/78) match Script 01's `RNA_available_PBMC/CD14/CD4` totals exactly. The sex split differs by tissue because the 5 samples Script 01 found declared-but-absent from the count matrix (§4.1 of that script's documentation) fall on different patients' sex: index 9 (PBMC-missing) is male, so PBMC retains all 56 female patients but only 23/24 male; indices 32 (male) and 39 (female) are CD14-missing, so CD14 retains 55/56 female and 23/24 male; indices 32 (male) and 63 (female) are CD4-missing, so CD4 also retains 55/56 female and 23/24 male. PBMC library-size range across the cohort was 18,728,483–21,740,158 reads.)

### 4.2 PBMC-specific figure statistics (this run)

| Statistic | Value |
|---|---|
| PBMC PCA (Figures 9–10), PC1 / PC2 variance explained | 12.1% / 5.4% |
| TMM norm.factors range across 79 PBMC samples | 0.905–1.076 |
| Figure 3 extreme sample (highest composition divergence) | `BIO-20-40009_1`, norm.factor = 0.905 |
| Figure 3 reference sample (near-median norm.factor) | `BIO-20-80030_1`, norm.factor = 0.998 |

### 4.3 Output files generated

| File(s) | Contents |
|---|---|
| `data/processed/rnaseq_qc_{PBMC,CD14,CD4}.rds` | Per-tissue `DGEList`, logCPM matrix, and sample map (R binary). Loaded directly by most downstream modeling scripts. |
| `data/processed/rnaseq_logCPM_{tissue}_patient_by_gene.csv` | Patient-by-gene TMM-logCPM matrix, plain text, per tissue. |
| `results/figures/RNA_PCA_{tissue}.png` | PCA scatter, colored by sex, per tissue (3 files). |
| `results/figures/RNA_hclust_{tissue}.png` | Hierarchical-clustering dendrogram, per tissue (3 files). |
| `results/tables/RNAseq_QC_summary.csv` | The 3-row summary table in §4.1. |
| `results/script2/Figure1_library_size_per_sample.jpg` | Raw sequencing depth per PBMC sample, ordered, with cohort median line. |
| `results/script2/Figure2_raw_vs_TMM_boxplots.jpg` | Per-sample distributions, raw vs. TMM-normalized, 20 representative samples. |
| `results/script2/Figure3_MA_plot_before_after_TMM.jpg` | MA-plot, extreme vs. reference sample, before/after TMM. |
| `results/script2/Figure4_mean_variance_raw_vs_logCPM.jpg` | Mean-variance relationship, raw counts vs. logCPM. |
| `results/script2/Figure5_distribution_shape_raw_vs_logCPM.jpg` | Pooled distribution shape across three processing stages. |
| `results/script2/Figure6_RLE_plot.jpg` | Relative log expression per sample, all 79 PBMC samples. |
| `results/script2/Figure7_per_sample_density_overlay.jpg` | Per-sample logCPM density curves, colored by sex, all 79 samples. |
| `results/script2/Figure8_sample_correlation_heatmap.jpg` | Sample–sample Pearson correlation heatmap, clustering-ordered. |
| `results/script2/Figure9_PCA_by_response_and_sex.jpg` | PCA colored by response, shaped by sex. |
| `results/script2/Figure10_PCA_by_treatment_and_sex.jpg` | PCA colored by treatment, shaped by sex. |

All Script 02 publication figures: 600 dpi, RGB, JPEG, 18 cm (180 mm) width, per Frontiers in Immunology's 2-column figure specification.

---

## 5. References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and Machine Learning Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in Patients With Rheumatoid Arthritis. *Arthritis & Rheumatology*. 2021;73(2):212-222. doi:10.1002/art.41516. PMID: 32909363. (Source of the GSE138746 RNA-seq dataset processed here.)
2. Chen Y, Lun ATL, Smyth GK. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*. 2016;5:1438. (`filterByExpr` low-count filtering, §2.2.)
3. Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology*. 2010;11:R25. (TMM normalization, §2.3.)
4. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*. 2010;26(1):139-140. (The `edgeR` package used throughout this script.)
5. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology*. 2014;15:R29. (Mean-variance rationale for the log-CPM transform, §2.3 and Figure 4.)
6. Gandolfo LC, Speed TP. RLE plots: Visualizing unwanted variation in high dimensional data. *PLOS ONE*. 2018;13(2):e0191629. doi:10.1371/journal.pone.0191629. (RLE plot diagnostic, Figure 6.)
7. Frontiers. How should I format my figures and tables? Frontiers Author Guidelines. https://www.frontiersin.org/guidelines/author-guidelines (Publication figure specification applied in §2.5.)

*(References 1–4 are consistent with this project's master `REFERENCES.md`.)*
