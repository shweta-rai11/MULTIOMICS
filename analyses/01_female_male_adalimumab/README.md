# Analysis 1: Female-ADA vs Male-ADA (methylation + transcriptomics)

Joint methylation+transcriptomics classifiers for Adalimumab response, stratified
by sex (female n=27, male n=10), via three integration methods: DIABLO, SNF, RF —
plus a fourth, unsupervised joint-SNF biomarker-discovery pass. **See
[ANALYSIS.md](ANALYSIS.md) for the full script-by-script methodology
walkthrough, results tables/figures, and honest interpretation of what did
and didn't come out significant.**

All Rscript calls below must be run from the **repo root** (they use relative
paths like `data/processed/...`), not from inside this folder. Note: this
folder's SNF script is named `07_snf_adalimumab.R` (not `07b`, despite its
internal header comment still calling itself "Script 07b" — a naming
leftover from before the `analyses/` restructuring; harmless, not worth
renaming).

## Run order

```bash
Rscript scripts/01_data_preparation_patient_sample_matching.R   # -> data/processed/patient_matching_master.rds
Rscript scripts/02_rnaseq_qc_normalization.R                    # -> data/processed/rnaseq_qc_PBMC.rds (+ CD14/CD4)
Rscript scripts/03_methylation_qc_normalization.R               # -> data/processed/methylation_qc.rds
Rscript scripts/07_snf_adalimumab.R                             # SNF-as-classifier, LOOCV, Adalimumab, both sexes
Rscript scripts/07c_snf_joint_biomarker_discovery.R             # SNF-as-fusion, full-cohort clustering + NMI biomarker ranking (new)
Rscript scripts/08_diablo_multiomics_drug_sex_stratified.R      # DIABLO, BOTH drugs x both sexes
Rscript scripts/13_random_forest_secondary_model.R              # RF, ALL SIX analyses
Rscript scripts/99_assemble_adalimumab_results.R                # assemble this folder's results/tables + results/figures (new)
Rscript scripts/99b_annotate_biomarker_genes.R                  # gene/CpG annotation of 99's DIABLO panel (new)
Rscript scripts/99c_assemble_figure1.R                           # composite Figure1_composite_adalimumab.jpg (new)
```

Steps 1-3 are the shared upstream data-prep pipeline (QC'd expression + methylation
matrices, patient/sample matching table). If you have already run them for another
analysis folder, skip them here — the outputs land in the same `data/processed/`
regardless of which folder you ran them from.

## Shared-script notes (do not re-run needlessly)

- **08** (DIABLO) fits all four drug x sex cells (Female/Male x Adalimumab/Etanercept)
  in a single execution. Running it here also produces [analysis 2](../02_female_male_etanercept/)'s
  DIABLO results — one run covers both.
- **13** (Random Forest) fits all six analyses' RF models in one execution
  (drug x sex, single-omics pooled, response). Running it here also produces the
  RF legs of analyses 2, 3, 4, 5, and 6.
- **07** (this folder's SNF-as-classifier script) is specific to this analysis
  (Adalimumab only, both sexes) and has no overlap with analysis 2's SNF
  script (`07_snf_integration.R`, Etanercept only). **07c** (joint-SNF
  biomarker discovery) is likewise specific to this folder.

## Expected outputs

Repo-root-relative (shared with other analysis folders per the drug x sex /
six-item fan-out convention — see script header comments):

- `results/diablo_drugsex_FEMALE_Adalimumab_fit.rds`, `results/diablo_drugsex_MALE_Adalimumab_fit.rds`
- `results/tables/Table29_diablo_drugsex_performance.csv` (Adalimumab + Etanercept rows)
- `results/tables/Table22b_snf_integration_adalimumab.csv`
- `results/tables/Table37_rf_drugsex_performance.csv` (all drug x sex rows)

Local to this folder (`analyses/01_female_male_adalimumab/results/`,
Adalimumab-only, both sexes — produced by `07c` and `99`, see
[ANALYSIS.md](ANALYSIS.md) for the full manifest):

- `results/tables/Table_AllMethods_AUROC_comparison_adalimumab.csv` — SNF/DIABLO/RF AUROC side by side
- `results/tables/Table_SNFjoint_*.csv` — fused-network clusters + NMI biomarker rankings
- `results/figures/Fig_*.jpg` — AUROC comparison, fused-network heatmaps/MDS, DIABLO panels, biomarker bar charts (also `Fig_DIABLO_biomarker_heatmap_*.jpg` from 99, `Table30_diablo_panel_adalimumab_ANNOTATED_*.csv` from 99b, `Figure1_composite_adalimumab.jpg` from 99c — see below)

## Known status as of 2026-08-22

All of `07`, `07c`, `08`, `13`, `99`, `99b`, `99c` have been run for this cell as of this
date; see [ANALYSIS.md](ANALYSIS.md) for results, including the honest
negative finding that none of the three classifiers' LOOCV AUROC excludes
chance in the useful direction at this n, and that the joint-SNF fused
network does not track response in either sex. After running all of
analyses 1-6, see [../07_cross_analysis_summary/](../07_cross_analysis_summary/)
to assemble the combined drug x sex matrix and master six-part summary.
