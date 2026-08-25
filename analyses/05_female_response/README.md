# Analysis 5: Female (methylomics + transcriptomics) response y/n

Joint-omics drug-response classifier, female-only, both drugs pooled (n≈56),
via DIABLO and RF.

Run all commands from the **repo root**.

## Run order

```bash
Rscript scripts/01_data_preparation_patient_sample_matching.R   # -> data/processed/patient_matching_master.rds
Rscript scripts/02_rnaseq_qc_normalization.R                    # -> data/processed/rnaseq_qc_PBMC.rds (+ CD14/CD4)
Rscript scripts/03_methylation_qc_normalization.R               # -> data/processed/methylation_qc.rds
Rscript scripts/11_diablo_response_sexstratified.R              # DIABLO, BOTH sexes
Rscript scripts/13_random_forest_secondary_model.R              # RF, ALL SIX analyses
```

Steps 1-3 are shared upstream data-prep — skip if already run for another folder.

## Shared-script notes

- **11** fits both the female and male response cohorts in a single execution.
  Running it here also produces [analysis 6](../06_male_response/)'s results —
  one run covers both.
- **13** also produces the RF legs of analyses 1, 2, 3, and 4.

## Expected outputs (repo-root-relative)

- `results/diablo_response_female_fit.rds`
- `results/tables/Table34_diablo_response_sexstratified_performance.csv` (female + male rows)
- `results/tables/Table35_diablo_response_sexstratified_panel.csv`
- `results/tables/Table39_rf_response_sexstratified_performance.csv`

## Known status as of 2026-08-23

Fully done and internally consistent: n=56 confirmed, DIABLO AUROC 0.466, RF
AUROC 0.563, matching `results/Chapter5_multiomics_integration_sixpart.md`.
The earlier mtime-staleness caveat (shared with analyses 3/4) is resolved.
Local `results/tables/` + `results/figures/` (this folder's own copy,
female rows only) assembled via `scripts/99_assemble_female_response_results.R`.
The response-panel DIABLO genes are further annotated (gene<->CpG
concordance, hypo/hyper direction, statistics) by
`analyses/07_cross_analysis_summary/scripts/18_response_panel_biomarker_annotation_concordance.R`
— see that folder's Table44-46.
