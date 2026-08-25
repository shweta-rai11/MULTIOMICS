# Script 03 — Methylation QC and Normalization

**File:** `scripts/03_methylation_qc_normalization.R` (439 lines)
**Run order:** third script in the pipeline; depends on `data/processed/patient_matching_master.rds` from Script 01.

---

## 1. Introduction

GSE138653 provides Illumina EPIC-array DNA methylation data — beta values and detection p-values, already processed by the original submitters — for the PBMC compartment only of the same anti-TNF RA cohort [1] used throughout this project (no CD14+ or CD4+ methylation data exists in this GEO deposit). Unlike the RNA-seq data handled in Script 02, this GEO deposit does **not** include per-sample raw IDAT files (confirmed: `data/raw/idat/` is empty; only the manifest, a raw signal matrix, and a submitter-processed beta/detection-p matrix are present inside `GSE138653_RAW.tar`). This precludes the field-standard raw-intensity preprocessing pipeline (`minfi`'s background correction, Noob normalization, dye-bias correction; Aryee et al., 2014 [2]) — a documented limitation carried through to interpretation rather than worked around.

Script 03's job is therefore narrower than a full raw-intensity methylation pipeline: it applies the QC that **is** possible with the data actually available — detection-p-value-based probe and sample filtering — and, because the submitter's own normalization pipeline cannot be independently audited without raw IDATs, adds an independent cross-check that recomputes beta directly from raw signal for a probe subsample, to verify the provided values are standard Illumina-formula beta rather than something unverifiable. It then converts beta to the M-value scale used by every downstream statistical/modeling script in this project.

---

## 2. Methods, with justification and code line references

### 2.1 Reading the submitter-processed matrix (targeted column selection)

**Method:** `fread(cmd = "gunzip -c data/raw/GSE138653_MatrixProcessed_Raw.csv.gz", select = c("ID_REF", beta_cols, pval_cols))` (lines 39–40), selecting only the `__AVG_Beta` and `__DectionPval` columns for the 80 matched patients.

**Justification:** The raw processed file contains many more per-sample columns than just beta and detection p (e.g., signal channels not needed at this stage); `data.table::fread`'s `select=` argument reads the file through a streaming `gunzip -c` pipe and materializes only the requested columns, avoiding loading unused columns for all ~866,000 probes into memory. Line 38 documents that the detection p-value column suffix in the raw file is genuinely misspelled (`__DectionPval`, not `__DetectionPval`) — the code matches the file as it actually is rather than "fixing" it, since silently renaming would risk a silent column-selection failure if the misspelling were ever inconsistent.

**Code:** Line 41's `stopifnot()` fails loudly if any expected column is absent, rather than proceeding with `NA`s. Lines 45–47 build `beta_mat` and `pval_mat` as probe × patient matrices with canonical `patient_id` column names (the same discipline as Scripts 01–02).

### 2.2 Detection-p-value QC filtering

**Method:** Two-sided detection-p-value filtering (lines 53–87): samples failing detection on more than 5% of probes are dropped (`SAMPLE_FAIL_MAX = 0.05`); probes failing detection in more than 1% of samples are dropped (`PROBE_FAIL_MAX = 0.01`), at a per-probe/per-sample detection threshold of p > 0.01 (`DETP_THRESH = 0.01`).

**Justification:** A detection p-value estimates the probability that a given probe's signal in a given sample is not statistically distinguishable from background (negative-control-probe) intensity. This is the standard Illumina/`minfi` QC metric available regardless of whether raw-intensity preprocessing was possible, and is the correct substitute here precisely because full raw-intensity preprocessing (§1) is not available for this dataset. The specific thresholds (5% per-sample, 1% per-probe, p>0.01) are the conventional values used throughout the `minfi`/Illumina QC literature [2]: a looser per-sample threshold reflects that a sample should only be discarded entirely for a broad, severe quality problem, while a stricter per-probe threshold reflects that individual unreliable probes should be removed liberally since there are hundreds of thousands of them and losing a small fraction costs little downstream power.

**Code:** Lines 55–56 compute both fail-rate vectors *before* any filtering is applied — `sample_fail_rate` and `probe_fail_rate` are each computed once, over the complete pre-filter probe/sample set. Lines 61–68 identify and drop failing samples; lines 70–72 identify (but do not yet drop) failing probes. **Lines 74–83** save the complete pre-filter fail-rate vectors, plus the threshold constants and the list of dropped samples, to a small standalone artifact, `data/processed/methylation_detection_rates_full.rds`, *before* the main matrices are subset — this exists specifically so that a QC figure showing what filtering actually removed (§2.5, Figures 1–2) has access to the true pre-filter distribution, since the main output object below only retains post-filter values for the samples/probes that passed. Lines 85–87 then apply both filters to `beta_mat`, `pval_mat`, and `sample_map`.

### 2.3 Independent beta reconstruction cross-check

**Method:** For 5 patients and a random 2,000-probe subsample of the QC-passed probes, beta is recomputed directly from raw methylated (M) and unmethylated (U) signal intensities using Illumina's standard formula, **β = M/(M+U+100)** (lines 93–111), and compared against the submitter-provided `AVG_Beta` value for the same probe/patient.

**Justification:** Because no raw IDATs are available to independently re-run the full Illumina/`minfi` processing pipeline (§1), the only feasible way to gain confidence that the submitter's provided beta values are genuinely standard Illumina-formula beta — rather than something processed by an undocumented or non-standard method — is to recompute beta from the one piece of genuinely raw data this deposit *does* include (the raw signal matrix) using the field-standard formula (Bibikova et al., 2011 [3]; the "+100" offset is Illumina's own convention for stabilizing beta at very low signal intensities) and check agreement. Close agreement is evidence the provided data is standard-formula beta; it is not, and cannot be, evidence that any upstream background-correction or normalization step in the submitter's undocumented pipeline was performed correctly — that limitation is stated plainly in the header comment (lines 10–12) rather than implied to be resolved by this check.

**Code:** Lines 94–97 sample 2,000 probe IDs and read only the `__UnmethylatedSignal`/`__MethylatedSignal` columns for the first 5 patients from the raw signal matrix (`GSE138653_MatrixSignal.csv.gz`), the same targeted-`select` pattern as §2.1. Lines 101–110 loop over those 5 patients, compute `beta_recon`, and accumulate both a per-patient mean absolute error (`recon_errs`) and the full per-probe/per-patient comparison table (`recon_df`) — the latter added specifically so that a validation figure (§2.5, Figure 3) can show the full error distribution rather than only a single summary number.

### 2.4 Beta-to-M-value transform

**Method:** `M = log2(β_clipped / (1 - β_clipped))` (lines 120–121), where beta is first clipped to `[1e-4, 1-1e-4]` (line 120) to avoid `±Inf` at the exact boundaries.

**Justification:** Beta is intuitive (0 = fully unmethylated, 1 = fully methylated) but its variance is not stable across its range — it compresses sharply near the two boundaries — which distorts the equal-variance assumptions of the linear-model-based statistics used throughout this project's downstream modeling scripts. The logit-style M-value transform (Du et al., 2010, *BMC Bioinformatics* [4]) produces a comparatively variance-stable, near-unbounded scale, and is this project's established convention for the input to statistical modeling (per `REFERENCES.md`), with beta retained separately for interpretability. This script's own Figures 4–5 (§2.5) demonstrate the distributional and mean-variance rationale empirically on this dataset rather than asserting it only by citation.

### 2.5 Publication figures (Frontiers in Immunology format)

**Method:** A second block (lines 150–438) builds 9 figures at the same Frontiers in Immunology specification and shared `theme_frontiers`/`save_frontiers_fig()` conventions as Script 02 (§2.5 of that script's documentation), applied to methylation-specific QC evidence. Unlike Script 02's block — which reloads because its main loop discards each tissue's object before moving to the next — this block reloads (lines 172–198) because it is designed to be re-runnable on its own, without repeating the (slower) detection-p QC and raw-signal cross-check steps above it, directly from this script's own just-written outputs (`methylation_qc.rds`, `Methylation_QC_summary.csv`, `methylation_detection_rates_full.rds`).

**Code, figure by figure:**
- **Figure 1** (lines 237–257): per-sample detection p-value failure rate, **all 80 patients** with methylation data (not only QC-passed ones), ordered and colored by pass/fail against the true 5% threshold — the direct evidence for why sample-level filtering was applied, sourced from the full pre-filter artifact saved in §2.2.
- **Figure 2** (lines 259–279): per-probe detection p-value failure rate distribution, **all 866,297 probes**, colored by pass/fail against the true 1% threshold — the direct evidence for probe-level filtering.
- **Figure 3** (lines 281–300): histogram of the cross-check error (recomputed beta − provided beta) from §2.3, across all 10,000 probe/patient comparisons (5 patients × 2,000 probes) — a histogram was used rather than a provided-vs-recomputed scatter because the two values agree so closely that a scatter plot only shows a visually uninformative diagonal line; the error distribution itself is the meaningful result.
- **Figure 4** (lines 302–322): pooled distribution shape, beta vs. M-value, across a random probe/sample subsample — the empirical rationale for the M-value transform (§2.4).
- **Figure 5** (lines 324–348): mean-variance relationship across CpGs, beta vs. M-value — the empirical rationale for preferring M-values for downstream statistics (§2.4).
- **Figure 6** (lines 350–370): per-sample beta-value density curves, all QC-passed samples overlaid and colored by sex — the classic methylation-array QC plot; each curve should show the expected trimodal shape (unmethylated ≈0, intermediate ≈0.5, methylated ≈1), and a shifted or non-trimodal curve flags a bad array.
- **Figure 7** (lines 372–394): sample–sample Pearson correlation heatmap on M-values, clustering-ordered, restricted to complete-case CpGs (no missing values across any sample) since `cor()` returns `NA` for any pair involving a probe with even one missing value.
- **Figure 8** (lines 396–417): PCA of M-values (complete-case CpGs) colored by drug response, shaped by sex — this run: PC1 explains 25.7%, PC2 explains 11.6% of variance.
- **Figure 9** (lines 419–435): identical PCA, colored by treatment instead of response.

**Missing-value handling in Figures 6–9 (methodological note):** ~0.44% of beta/M-values (295,814 of 67,799,120 cells) remain `NA` even after QC filtering — an expected consequence of occasional per-sample, per-probe signal dropout on methylation arrays that per-probe/per-sample aggregate failure-rate filtering does not fully eliminate. `density()` (Figure 6) is called with `na.rm = TRUE`; `cor()` and `prcomp()` (Figures 7–9) cannot accept any `NA` at all, so those three figures are restricted to the 725,359 probes (85.6% of the 847,489 QC-passed set) with complete data across all samples — a standard, disclosed restriction for exploratory QC visualization, not an imputation or a change to the modeling data used by downstream scripts.

---

## 3. Code walkthrough

| Lines | What happens |
|---|---|
| 1–14 | Header comment: states the no-IDAT limitation, what QC method is used instead and why, and that the cross-check exists as an independent validation of the provided data. |
| 16–24 | Load `data.table`, `dplyr`, `readr`; `set.seed(1)`; create output directories. |
| 28–31 | Load the matching table; restrict to patients with a non-`NA` methylation sample. |
| 36–48 | Read beta + detection-p columns for the matched patients from the raw processed matrix (§2.1); build `beta_mat`/`pval_mat`; free the intermediate `data.table` object. |
| 53–72 | Compute full pre-filter fail-rate vectors; apply the sample-level and probe-level thresholds (§2.2). |
| 74–83 | Save the full pre-filter fail-rate artifact used by Figures 1–2 (§2.2). |
| 85–87 | Subset `beta_mat`/`pval_mat`/`sample_map` to QC-passed probes and samples. |
| 93–114 | Independent beta reconstruction cross-check against raw signal (§2.3); free the raw-signal intermediate object. |
| 119–121 | Beta-to-M-value transform (§2.4). |
| 123–128 | Save the main QC output object (`methylation_qc.rds`, including `beta_crosscheck`) and write the patient-by-CpG beta and M-value CSVs. |
| 133–145 | Compute and print the one-row QC summary (probe/sample counts, sex split, mean fail rate, mean reconstruction error); write `Methylation_QC_summary.csv`. |
| 147–148 | Completion banner. |
| 150–235 | Set-up for the publication-figure block (§2.5): load `ggplot2`/`tidyr`/`readr`; re-load `methylation_qc.rds`, `Methylation_QC_summary.csv`, and `methylation_detection_rates_full.rds`; define the Frontiers figure-size constants, `save_frontiers_fig()`, title/subtitle wrapping helpers, and `theme_frontiers` (identical values to Script 02's block). |
| 237–435 | The nine figures described individually in §2.5. |
| 437–438 | Final console summary and completion banner. |

---

## 4. Results

### 4.1 QC filtering counts (this run)

| Check | Result |
|---|---|
| Probes in raw processed matrix | 866,297 |
| Probes excluded (fail detection in >1% of samples) | 18,808 (2.17%) |
| Probes retained | **847,489** |
| Patients with methylation data (from Script 01) | 80 |
| Patients excluded (fail detection on >5% of probes) | **0** |
| Patients retained | **80** (56 female, 24 male) |
| Mean per-sample detection failure rate (retained samples) | 0.206% |

### 4.2 Beta reconstruction cross-check (§2.3)

Mean absolute error between submitter-provided and raw-signal-recomputed beta, across 5 patients × 2,000 probes (10,000 comparisons): **2.50 × 10⁻⁸** — i.e., the provided `AVG_Beta` values match the standard Illumina formula essentially exactly, evidence that the submitter used the standard beta computation (though not evidence about upstream normalization steps not independently reproducible here; §2.3).

### 4.3 Missing-data and complete-case statistics (this run)

| Statistic | Value |
|---|---|
| NA cells in beta/M-value matrices (847,489 probes × 80 samples) | 295,814 of 67,799,120 (0.436%) |
| Complete-case CpGs (used for correlation heatmap and PCA, Figures 7–9) | 725,359 (85.6% of QC-passed probes) |
| PCA (M-values, complete-case), PC1 / PC2 variance explained | 25.7% / 11.6% |

### 4.4 Output files generated

| File | Contents |
|---|---|
| `data/processed/methylation_qc.rds` | Main QC output object: `beta` and `mvalue` matrices (847,489 × 80), `detection_pval` matrix, `sample_map`, post-filter fail-rate vectors, and `beta_crosscheck` (the full cross-check comparison table). |
| `data/processed/methylation_beta_PBMC_patient_by_cpg.csv` | Patient-by-CpG beta matrix, plain text (80 rows × 847,489 columns). |
| `data/processed/methylation_Mvalue_PBMC_patient_by_cpg.csv` | Patient-by-CpG M-value matrix, plain text, same dimensions. |
| `data/processed/methylation_detection_rates_full.rds` | Full pre-filter sample/probe detection fail-rate vectors (all 80 patients, all 866,297 probes) and the filtering thresholds — the source data for Figures 1–2. |
| `results/tables/Methylation_QC_summary.csv` | The one-row summary table in §4.1–4.2. |
| `results/script3/Figure1_sample_detection_failure_rate.jpg` | Per-sample detection failure rate, all 80 patients, real pass/fail split. |
| `results/script3/Figure2_probe_detection_failure_rate.jpg` | Per-probe detection failure rate distribution, all 866,297 probes, real pass/fail split. |
| `results/script3/Figure3_beta_crosscheck_validation.jpg` | Distribution of recomputed-minus-provided beta error, 10,000 comparisons. |
| `results/script3/Figure4_distribution_beta_vs_Mvalue.jpg` | Pooled distribution shape, beta vs. M-value. |
| `results/script3/Figure5_mean_variance_beta_vs_Mvalue.jpg` | Mean-variance relationship across CpGs, beta vs. M-value. |
| `results/script3/Figure6_per_sample_beta_density_overlay.jpg` | Per-sample beta density curves, all 80 samples, colored by sex. |
| `results/script3/Figure7_sample_correlation_heatmap.jpg` | Sample–sample correlation heatmap, M-values, complete-case CpGs. |
| `results/script3/Figure8_PCA_by_response_and_sex.jpg` | PCA colored by response, shaped by sex. |
| `results/script3/Figure9_PCA_by_treatment_and_sex.jpg` | PCA colored by treatment, shaped by sex. |

All Script 03 publication figures: 600 dpi, RGB, JPEG, 18 cm (180 mm) width, per Frontiers in Immunology's 2-column figure specification.

---

## 5. References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and Machine Learning Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in Patients With Rheumatoid Arthritis. *Arthritis & Rheumatology*. 2021;73(2):212-222. doi:10.1002/art.41516. PMID: 32909363. (Source of the GSE138653 methylation dataset processed here.)
2. Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. *Bioinformatics*. 2014;30(10):1363-1369. (Field-standard raw-intensity pipeline this dataset cannot use, and source of the detection-p-value QC convention applied instead, §2.2.)
3. Bibikova M, Barnes B, Tsan C, et al. High density DNA methylation array with single CpG site resolution. *Genomics*. 2011;98(4):288-295. doi:10.1016/j.ygeno.2011.07.007. (Illumina's standard beta formula, β = M/(M+U+100), used for the independent cross-check, §2.3.)
4. Du P, Zhang X, Huang CC, et al. Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics*. 2010;11:587. (Beta-to-M-value transform, §2.4.)
5. Pidsley R, Zotenko E, Peters TJ, et al. Critical evaluation of the Illumina MethylationEPIC BeadChip microarray for whole-genome DNA methylation profiling. *Genome Biology*. 2016;17:208. (EPIC array background; probe annotation conventions used by this project's downstream Script 04.)
6. Frontiers. How should I format my figures and tables? Frontiers Author Guidelines. https://www.frontiersin.org/guidelines/author-guidelines (Publication figure specification applied in §2.5.)

*(References 1, 2, 4, 5 are consistent with this project's master `REFERENCES.md`.)*
