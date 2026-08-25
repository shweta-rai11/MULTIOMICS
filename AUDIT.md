# Project Audit — Research_05_multiomics_sexstratified

**Date:** 2026-08-23
**Scope:** every R script under `analyses/` (data_preparation, analyses 01–07), cross-checked against each folder's README claims and against on-disk result files. Conducted as three independent audit passes (data_preparation + analyses 1–4; analyses 5–6 + cross-summary scripts 09/12/14; cross-summary scripts 15/16/18), each finding independently re-verified rather than taken on trust.

## Overall rating: 78/100

| Dimension | Score | Rationale |
|---|---:|---|
| Methodological rigor | 22/25 | Nested CV, strictly train-only feature selection, and per-fold imputation are the *norm* throughout the pipeline — the two leakage bugs below are exceptions to an otherwise well-enforced discipline, not the pattern. Docked for those two regressions plus the milder, documented-not-fixed script 02 pre-filter leak. |
| Scientific honesty | 20/20 | The project's strongest trait. Negative/non-significant results are reported plainly rather than oversold — nearly every AUROC's CI includes chance, and every README/write-up says so directly. The circularity caveats attached to every descriptive/annotation script (15, 18) are exactly the self-awareness a lot of published work skips. |
| Code structure & consistency | 16/20 | A genuinely economical shared-script convention (one run legitimately produces two analyses' results). Consistent CV scheme choice by cohort size, consistent Frontiers-in-Immunology figure spec project-wide. Docked for the sibling-script copy-paste regression (14 from 11) and an output-path drift between script 12's code and where its figures actually ended up on disk. |
| Documentation | 10/15 | Detailed per-script markdown write-ups for the early pipeline (scripts 01–05 have their own `MD/ScriptNN_*.md`), but coverage drops off after that — no README for `data_preparation` itself, script 06 has no write-up, and multiple analysis-folder READMEs had drifted stale (wrong file extensions, "not yet run" claims for things that had run, resolved staleness caveats left in). All of these were corrected as part of this audit. |
| Reproducibility | 10/12 | Deterministic seeds throughout, clear run-order instructions per folder, self-contained per-folder results. Minor deduction for a repo-root-vs-local output-path inconsistency between sibling scripts (15 vs. 18) that would bite someone running both back-to-back in one session without resetting the working directory. |
| Robustness / guard rails | 0/8 | No assertion that the `response` field is restricted to its three expected categories — a future typo or NA would silently code as "responder" project-wide. Script 06's `tryCatch` blocks silently skip failed CV fold-repeats with no counter, so a shrunk effective N in the smallest cohorts (n=10–23) is indistinguishable from a real result. Currently harmless (verified: 0 NAs in the label field today), but unguarded. |

**Summary:** this is a genuinely rigorous small-*n* analysis — the kind of leakage-safe CV discipline that's often just claimed rather than actually implemented — undercut by two real bugs that slipped into copy-pasted sibling scripts, and by documentation that didn't keep pace with a fast-moving rebuild. Neither is fatal (both bugs are fixed and narrowly scoped), but they're exactly the kind of thing that erodes trust in a result if a reader finds them before the project discloses them.

---

## Confirmed findings, ranked by severity

### 1. Data leakage — Script 14, global instead of per-fold methylation imputation
**File:** `analyses/07_cross_analysis_summary/scripts/14_diablo_drugtype_sexstratified.R:46–48` (pre-fix)
**Severity:** Critical

`get_cohort()` mean-imputed every methylation probe's missing values using **all** patients — train and held-out test folds pooled — before the nested-CV loop ever ran. Its sibling script 11 (which this script was copied from) does this correctly, per-fold, via an `impute_fold_matrix()` helper; script 14 had no such function at all. Every one of the 25 folds per sex (5-fold × 5-repeat) trained and tested on an already-leaked matrix, inflating the reported drug-type AUROCs (originally: female 0.567, male 0.481) by an unknown amount.

**Status: fixed.** `impute_fold_matrix()` was added to script 14, matched exactly to script 11's implementation (train-fold-only imputation statistic, applied to both train and test columns). The final full-cohort descriptive fit (used only for the loadings panel, not performance) retains full-cohort imputation, which is correct there since no held-out patient exists at that stage. Script re-run in full; `Table40`/`Table41`/`Table40b` and both `diablo_drugtype_*_fit.rds` regenerated. Leakage-safe AUROCs: female 0.579 [0.428, 0.729], male 0.504 [0.263, 0.745] — neither excludes chance. The fix moved both numbers modestly (pre-fix leaked values were female 0.567, male 0.481) rather than reversing the conclusion.

### 2. Data leakage — Script 06, the identical bug, independently
**File:** `analyses/data_preparation/scripts/06_nested_cv_model_ABC.R:112–114` (pre-fix)
**Severity:** Critical

This project's own "benchmark vs. published Tao et al. 2021" nested-CV script (5-fold × 10-repeat, Models A/B/C) imputed methylation NAs once per sex-cohort before the CV loop began, directly contradicting its own header comment: *"Feature selection therefore NEVER sees the test fold... properly leakage-safe."* Affects `Table6`–`Table8`, including the headline "Integrated model accuracy vs. published" comparison.

**Status: fixed.** The same `impute_fold_matrix()` pattern was added to both `nested_cv_response_driven()` (Models A/B) and `nested_cv_integrated()` (Model C); the one-time global imputation in `run_for_sex()` was removed. Script re-run in full (5-fold × 10-repeat × 3 models × 2 sexes with nested `cv.glmnet` lambda tuning — took ~1h49m for the female cohort alone). Leakage-safe AUROCs now on disk:

| Sex | Model A (transcriptomics) | Model B (methylomics) | Model C (integrated) |
|---|---|---|---|
| Female (n=56) | 0.338 [0.187, 0.490] | 0.427 [0.274, 0.579] | 0.430 [0.277, 0.584] |
| Male (n=23) | 0.439 [0.190, 0.689] | 0.523 [0.266, 0.779] | 0.409 [0.157, 0.661] |

None exclude chance in either sex; the integrated model does not outperform either single-omics model (DeLong female A-vs-C p=0.41, B-vs-C p=0.92). Benchmark-vs-published integrated accuracy: female 0.411, male 0.565, against Tao et al.'s reported 0.79–0.89 (their non-sex-stratified, differently-validated pipeline) — this project's own honest read is that the sex-stratified, genome-wide, in-fold-selected approach used here does not replicate that published accuracy at this sample size.

### 3. Mild leakage — Script 02, gene universe chosen using full-cohort outcome labels
**File:** `analyses/data_preparation/scripts/02_rnaseq_qc_normalization.R:52`
**Severity:** Moderate

`filterByExpr(dge, group = dge$samples$response)` decides the ~18,146-gene candidate universe using every patient's outcome label, pooled across both sexes, before any train/test split exists anywhere downstream — a real, if mild, violation of "nothing full-cohort reaches the model before the split." Every subsequent per-fold `limma` selection is correctly train-only, but it can only ever choose from genes that survived this full-data, outcome-aware filter. Affects every RNA-based result in the project.

**Status: documented, not fixed.** `filterByExpr` with a `group` argument is edgeR's own recommended usage pattern — it's a coarse presence/absence cutoff by group size, not an effect-size or p-value ranking, so its practical impact is small. Fixing it would require re-running the entire pipeline downstream (all seven analysis folders), a cost judged disproportionate to the leak's severity. Documented in `MD/Script02_RNAseq_QC_Normalization.md` under "Known limitation," with a suggested robustness check (re-derive the gene universe label-blind) if the project moves toward publication.

### 4. Documentation drift across four analysis-folder READMEs
**Severity:** Minor — **fixed**

- `analyses/07_cross_analysis_summary/README.md` claimed scripts 14/15/16 were "not yet executed" (they had run, with results on disk) and listed the drug-type DIABLO fit filenames in the wrong case and the wrong (repo-root vs. local) path.
- `analyses/01_female_male_adalimumab/README.md` cited `.png` figure outputs; the actual files are `.jpg`. It also never mentioned scripts `99b`/`99c` despite both existing and producing on-disk output.
- `analyses/03_pooled_adalimumab_single_omics/README.md` and `analyses/04_pooled_etanercept_single_omics/README.md` both still carried a "script 10 output predates the script, re-run as a precaution" caveat that a subsequent re-run had already resolved.

All four corrected to match on-disk reality as of this audit.

### 5. Silent fold-drops and an unguarded label assumption
**Severity:** Minor — **flagged, not changed**

- `analyses/data_preparation/scripts/06_nested_cv_model_ABC.R` (multiple `tryCatch` sites): failed CV fold-repeats are silently skipped with no counter, and `compute_metrics()` silently drops any patient with an `NA` predicted probability. In the 23–24-patient male cohort under 5-fold CV, a fold losing a class outright is a real risk, and a weak AUROC currently can't be distinguished from one computed on a quietly shrunken effective sample.
- `analyses/data_preparation/scripts/01_data_preparation_patient_sample_matching.R:135,239`: `response` is lowercase/trimmed with no assertion restricting it to `{"good","moderate","no"}`. Every downstream script codes via `ifelse(response == "no", "non", "resp")`, so anything else — a future NA, typo, or renamed EULAR category — would silently become "resp." Currently harmless (verified: good=22 / moderate=17 / no=41, 0 NA).

### 6. Minor naming/consistency nits
**Severity:** Cosmetic — **not changed**

- `07c_snf_joint_biomarker_discovery.R` (identical in analyses 01 and 02) writes output filenames without the drug-name suffix used by every other output in the same script — no collision today (separate directories per folder), but fragile if that ever changes.
- `analyses/01_female_male_adalimumab/scripts/99b_annotate_biomarker_genes.R:139–141` hardcodes the string `"0 genes shared between female and male..."` instead of computing it from `diablo_comparison`, unlike its Etanercept sibling script. Currently accurate; won't self-update if upstream results change.
- `results/Chapter5_multiomics_integration_sixpart.md`, referenced by name in at least six READMEs and script comments as the project's narrative interpretation document, does not exist anywhere in the repository as of this audit.

### 7. Worth a second look, not confirmed
`analyses/03_pooled_adalimumab_single_omics/results/tables/Table33`/`Table38`: the Adalimumab methylation-only AUROC is significantly **below** chance (0.278 elastic net, 0.303 Random Forest, both 95% CI entirely under 0.5) across two independent model families on the same cohort. Label-direction code was checked against the project's verified convention and is correct — this is not a flipped-label bug — but the consistency of a sub-chance result across model families is unusual enough to warrant a second look at column-order alignment in that cohort's `get_cohort()` before citing the number.

### 8. New code this session — audited clean
`analyses/07_cross_analysis_summary/scripts/18_response_panel_biomarker_annotation_concordance.R`, written this session to annotate the female/male drug-pooled response DIABLO panels (mirroring script 15's methodology for the drug×sex Etanercept panels). Independently verified: cohort construction is character-for-character identical to script 11's; the responder coefficient lands at the correct design-matrix column regardless of the drug factor's level ordering; all 1,013 rows of the gene↔CpG concordance table have direction labels consistent with their logFC/delta-M sign; DIABLO loading sign agrees with this script's independently-computed logFC sign on 29/29 panel genes (female 15/15, male 14/14) — no evidence of a responder/non-responder flip between scripts 11 and 18. One gap found — `Table46`, a gene × top-CpG summary, had been generated by an ad hoc command rather than the script itself — was fixed by folding its generation into script 18.

---

## Pipeline as executed

```
Raw data (GEO: RNA-seq counts, methylation beta/M, clinical + drug response)
        │
data_preparation/  (shared upstream — run once, consumed by every analysis folder)
  01 patient/sample matching → patient_matching_master.rds
  02 RNA-seq QC + TMM normalization → rnaseq_qc_*.rds        [mild leak, §3, documented]
  03 methylation QC + M-value transform → methylation_qc.rds
  04 CpG → gene annotation
  05 genome-wide DEG/DMP discovery (FDR: no significant hits)
  06 nested-CV benchmark, Models A/B/C vs. published          [leak, §2, FIXED]
        │
        ├── scripts 07 / 07b (SNF) + 08 (DIABLO) ──→ analyses 1–2 (drug × sex, both omics)
        ├── script 10 (elastic net)              ──→ analyses 3–4 (pooled sex, single-omics)
        ├── script 11 (DIABLO, both sexes in one run) ──→ analyses 5–6 (response y/n)
        └── script 13 (Random Forest, ALL SIX in one run) ──→ analyses 1–6
        │
07_cross_analysis_summary/  (assembly + supplementary, not one of the six requested analyses)
  09  drug × sex full matrix (DIABLO + SNF)
  12  master six-part summary + Figures 3–6
  14  DIABLO, drug-type outcome, sex-stratified               [leak, §1, FIXED]
  15  gene↔CpG concordance, drug×sex Etanercept panels (script 08's panel)
  16  GO/KEGG/Reactome pathway enrichment on 15's genes
  18  gene↔CpG concordance, response panels (script 11's panel)   [new this session, §8]
```

Full interactive version (color-coded pipeline diagram + the findings above as styled cards): https://claude.ai/code/artifact/939869ce-bbe2-4c28-803f-3d20b781eefd

---

## What changed as a result of this audit

- `analyses/07_cross_analysis_summary/scripts/14_diablo_drugtype_sexstratified.R` — leakage fix, re-run.
- `analyses/data_preparation/scripts/06_nested_cv_model_ABC.R` — leakage fix, re-run.
- `analyses/07_cross_analysis_summary/scripts/18_response_panel_biomarker_annotation_concordance.R` — Table46 generation folded into the script.
- `MD/Script02_RNAseq_QC_Normalization.md` — known-limitation note added for the script 02 gene-universe filter.
- `analyses/07_cross_analysis_summary/README.md`, `analyses/01_female_male_adalimumab/README.md`, `analyses/03_pooled_adalimumab_single_omics/README.md`, `analyses/04_pooled_etanercept_single_omics/README.md`, `analyses/05_female_response/README.md`, `analyses/06_male_response/README.md` — stale claims corrected.

Both re-runs have since completed and their leakage-safe AUROC values are reflected in findings §1 and §2 above (script 14: 2026-08-23 12:37; script 06: 2026-08-23 14:00). Local result copies were refreshed in both `analyses/07_cross_analysis_summary/results/` and `analyses/data_preparation/results/script6/` to match.
