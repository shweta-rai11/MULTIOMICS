# Analysis 3: Female+Male-ADA, methylation-only vs transcriptomics-only

Single-omics (methylation-only / transcriptomics-only) elastic-net classifiers,
sex-pooled, Adalimumab cohort (n≈37). RF secondary model included for
completeness (present in the pipeline but not required by the original spec).

Run all commands from the **repo root**.

## Run order

```bash
Rscript scripts/01_data_preparation_patient_sample_matching.R   # -> data/processed/patient_matching_master.rds
Rscript scripts/02_rnaseq_qc_normalization.R                    # -> data/processed/rnaseq_qc_PBMC.rds (+ CD14/CD4)
Rscript scripts/03_methylation_qc_normalization.R               # -> data/processed/methylation_qc.rds
Rscript scripts/10_single_omics_sexpooled_drugstratified.R      # elastic net, BOTH drugs
Rscript scripts/13_random_forest_secondary_model.R              # RF, ALL SIX analyses (secondary)
```

Steps 1-3 are shared upstream data-prep — skip if already run for another folder.

## Shared-script notes

- **10** fits both the Adalimumab and Etanercept cohorts in a single execution.
  Running it here also produces [analysis 4](../04_pooled_etanercept_single_omics/)'s
  results — one run covers both.
- **13** also produces the RF legs of analyses 1, 2, 5, and 6.

## Expected outputs (repo-root-relative)

- `results/tables/Table33_single_omics_sexpooled_drugstratified_performance.csv` (Adalimumab + Etanercept rows, methylation-only + transcriptomics-only)
- `results/tables/Table33b_single_omics_sexpooled_drugstratified_scores.csv`
- `results/tables/Table38_rf_single_omics_sexpooled_performance.csv`

## Known status as of 2026-08-23

`10` has valid outputs matching the n=37 spec and the project write-up
(`results/Chapter5_multiomics_integration_sixpart.md`). The earlier
timestamp-staleness caveat (output older than the script file) is resolved
— outputs on disk now postdate the script (2026-08-23 09:57), i.e. this has
already been re-run since that note was written.
