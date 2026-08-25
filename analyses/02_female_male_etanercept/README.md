# Analysis 2: Female-Etanercept vs Male-Etanercept (methylation + transcriptomics)

Joint methylation+transcriptomics classifiers for Etanercept response, stratified
by sex (female n=29, male n=13), via three integration methods: DIABLO, SNF, RF —
plus a fourth, unsupervised joint-SNF biomarker-discovery pass. **See
[ANALYSIS.md](ANALYSIS.md) for the full script-by-script methodology
walkthrough, results tables/figures, and honest interpretation of what did
and didn't come out significant.**

Run all commands from the **repo root** (they use relative paths like
`data/processed/...`), not from inside this folder.

## Run order

```bash
Rscript scripts/01_data_preparation_patient_sample_matching.R   # -> data/processed/patient_matching_master.rds
Rscript scripts/02_rnaseq_qc_normalization.R                    # -> data/processed/rnaseq_qc_PBMC.rds (+ CD14/CD4)
Rscript scripts/03_methylation_qc_normalization.R               # -> data/processed/methylation_qc.rds
Rscript scripts/07_snf_etanercept.R                             # SNF-as-classifier, LOOCV, Etanercept, both sexes
Rscript scripts/07c_snf_joint_biomarker_discovery.R             # SNF-as-fusion, full-cohort clustering + NMI biomarker ranking
Rscript scripts/08_diablo_multiomics_drug_sex_stratified.R      # DIABLO, BOTH drugs x both sexes
Rscript scripts/13_random_forest_secondary_model.R              # RF, ALL SIX analyses
Rscript scripts/99_assemble_etanercept_results.R                # assemble this folder's results/tables + results/figures
Rscript scripts/99b_annotate_biomarker_genes.R                  # gene/CpG annotation + sex-stratified biomarker comparison
Rscript scripts/99c_assemble_figure1.R                          # composite main Figure 1
```

Steps 1-3 are shared upstream data-prep — skip if already run for another folder.

## Shared-script notes

- **08** and **13** also produce [analysis 1](../01_female_male_adalimumab/)'s
  results in the same execution — one run covers both analyses.
- **07** (this folder's SNF-as-classifier script) is specific to this analysis
  (Etanercept only, both sexes); its mirror is `07_snf_adalimumab.R` in
  analysis 1 (internally still titled "Script 07b" as a naming leftover from
  before the `analyses/` restructuring — harmless). **07c** (joint-SNF
  biomarker discovery) is likewise specific to this folder.

## Expected outputs

Repo-root-relative (shared with analysis 1 per the drug x sex / six-item
fan-out convention):

- `results/diablo_drugsex_FEMALE_Etanercept_fit.rds`, `results/diablo_drugsex_MALE_Etanercept_fit.rds`
- `results/tables/Table29_diablo_drugsex_performance.csv` (Adalimumab + Etanercept rows)
- `results/tables/Table22_snf_integration_performance.csv`
- `results/tables/Table37_rf_drugsex_performance.csv` (all drug x sex rows)

Local to this folder (`analyses/02_female_male_etanercept/results/`,
Etanercept-only, both sexes — see [ANALYSIS.md](ANALYSIS.md) for the full
manifest):

- `results/tables/Table_AllMethods_AUROC_comparison_etanercept.csv` — SNF/DIABLO/RF AUROC side by side
- `results/tables/Table_SNFjoint_*.csv` — fused-network clusters + NMI biomarker rankings
- `results/tables/Table_SexStratified_biomarker_comparison_etanercept.csv` — female vs. male candidate overlap
- `results/figures/Figure1_composite_etanercept.jpg` — recommended main figure
- `results/figures/Fig_*.jpg` — AUROC comparison, fused-network heatmaps/MDS, DIABLO panels, biomarker heatmaps

## Known status as of 2026-08-22

All of `07`, `07c`, `08`, `13`, `99`, `99b`, `99c` have been run for this
cell as of this date. `07` previously had a **data-leakage bug**
(methylation imputed on the whole cohort before the LOOCV loop instead of
per-fold) — this has been fixed and the numbers in
[ANALYSIS.md](ANALYSIS.md) are from the corrected run.

Headline results (see [ANALYSIS.md](ANALYSIS.md) for full detail): no
classifier excludes chance in either sex **except** male-Etanercept Random
Forest (AUROC=0.810, 95% CI [0.559, 1.000]) — read with caution given
n=13 (§3.1). The joint-SNF fused network does not track response in
either sex, but its dominant omics layer is **expression in both sexes**
(§3.2) — the opposite pattern from analysis 1's Adalimumab result
(sex-split: methylation-led female, expression-led male). Female/male
candidate biomarker panels share zero genes, same as analysis 1. One
convergent biomarker candidate: **COMTD1** (expression), independently
top-ranked in this folder's DIABLO panel and in script 05's genome-wide
DEG scan.

After running all of analyses 1-6, see
[../07_cross_analysis_summary/](../07_cross_analysis_summary/) to
assemble the combined drug x sex matrix and master six-part summary.
