# Candidate panel provenance

LASSO ∪ Boruta selected features (SVM-RFE excluded), per sex, per omic.
Single source of truth for all scripts in this chapter — do not hardcode
these lists elsewhere; read from these files.

- `tx_panel_female.txt` / `tx_panel_male.txt` — gene symbols. Union of
  LASSO-selected and Boruta-selected genes across BOTH transcriptomics
  feature-selection stages (Stage A: primary/MHC-included MR-candidate
  pool; Stage B: MHC-free MR-candidate pool). Source: `Research_Q4_cross_Omics_sexstratified_COPY/Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY/scripts/goal2_sex_stratified/12_feature_selection.R`
  and `12b_feature_selection_noMHC.R`, tables `mr_fs_selected_bymethod_{female,male}[_noMHC].csv`.
- `meth_panel_female.txt` / `meth_panel_male.txt` — EPIC CpG probe IDs.
  Union of LASSO-selected and Boruta-selected CpGs. Source:
  `Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics/script07_ml_feature_selection/07_feature_selection_female.R`
  and `07b_feature_selection_male.R`, table `ensemble_votes_{female,male}.csv`
  (columns `in_LASSO`, `in_Boruta`).

Not all listed CpGs are present in this chapter's GSE138653 export (30/42
female, 18/28 male recovered — see `results/00_*` or script 01 log for the
exact missing-probe list).
