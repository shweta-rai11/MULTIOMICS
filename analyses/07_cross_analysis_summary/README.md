# Cross-analysis summary (assembly step, run after analyses 1-6)

Not one of the user's 6 requested analyses — this folder holds everything
downstream/supplementary to them: the assembly step that combines their
outputs into a full drug x sex matrix and a master six-part comparison table
(scripts 09, 12), three follow-on analyses that extend script 08's drug x
sex DIABLO work (scripts 14, 15, 16), and a fourth follow-on that instead
annotates the drug-pooled response panels from analyses 5/6 (script 18).

Run all commands from the **repo root**, only after every folder
`01_...` through `06_...` has been executed at least once. Scripts 09/12/14
read/write repo-root `results/` (the shared-output convention used
project-wide); scripts 15/16 also read/write repo-root `results/`; script 18
reads its inputs from repo-root `results/tables/` but writes its own outputs
directly into this folder's local `results/` (tables + figures), to avoid
duplicating files across two locations.

## Run order — assembly (09, 12)

```bash
Rscript scripts/09_multiomics_drugsex_matrix.R      # combines analysis 1+2's DIABLO/SNF/RF into one matrix
Rscript scripts/12_master_six_part_summary.R        # combines all six analyses into Table36 + figures
```

## Inputs required (must already exist before running)

- `results/tables/Table29_diablo_drugsex_performance.csv` (analyses 1+2, script 08)
- `results/tables/Table22_snf_integration_performance.csv` (analysis 2, script 07)
- `results/tables/Table22b_snf_integration_adalimumab.csv` (analysis 1, script 07b)
- `results/tables/Table33_single_omics_sexpooled_drugstratified_performance.csv` (analyses 3+4, script 10)
- `results/tables/Table34_diablo_response_sexstratified_performance.csv` (analyses 5+6, script 11)
- `results/tables/Table37/38/39_rf_*_performance.csv` (all six analyses, script 13)

## Expected outputs — assembly

- `analyses/07_cross_analysis_summary/results/tables/Table32_multiomics_drugsex_full_matrix.csv`
- `analyses/07_cross_analysis_summary/results/tables/Table36_master_six_part_summary.csv`
- `analyses/07_cross_analysis_summary/results/figures/Figure3-6_*.jpg`

## Run order — supplementary (14, 15, 16, 18)

```bash
Rscript scripts/14_diablo_drugtype_sexstratified.R          # DIABLO, drug (ADA vs ETN) as outcome, sex-stratified
Rscript scripts/15_candidate_biomarker_annotation_concordance.R  # annotates script 08's male/female-ETN DIABLO panels
Rscript scripts/16_pathway_enrichment_biomarker_panels.R     # GO/KEGG/Reactome enrichment on the same ETN panels
Rscript scripts/18_response_panel_biomarker_annotation_concordance.R  # annotates script 11's female/male-response DIABLO panels
```

- **14** asks a different question from every other script here: does the
  joint expression+methylation profile separate by drug arm (not response),
  within each sex. Self-contained — only needs scripts 01-03's outputs
  (patient matching, RNA QC, methylation QC), not 08 or anything else in
  this folder.
- **15** and **16** both annotate/interpret the male- and female-Etanercept
  panels from script 08's `Table30_diablo_drugsex_panel.csv` (analyses 1+2),
  not script 14's panels — 15 does gene/CpG annotation and concordance, 16
  does pathway enrichment on 15's panel genes. Run 08 (and 15, for 16) first.
- **18** mirrors 15's methodology but annotates script 11's drug-pooled,
  sex-stratified *response* panels (analyses 5/6's `Table35`) instead of
  script 08's drug x sex Etanercept panels — same gene/CpG concordance
  logic, different source panel and cohort (drug-adjusted, not
  drug-filtered). No pathway-enrichment counterpart to 16 exists for the
  response panels as of this writing.
- Table numbering note: 14 writes `Table40b/41` under its own drugtype
  scheme; 15 separately writes `Table40/41/42` for the ETN-panel annotation
  chain. The two schemes collide on `Table40`/`Table41` — they're unrelated,
  pre-existing analyses, not a renumbering to fix here. 18 continues the
  numbering with `Table44-46`, no collisions.

## Expected outputs — supplementary

- `results/diablo_drugtype_female_fit.rds`, `results/diablo_drugtype_male_fit.rds` (repo-root `results/`, lowercase — not `results/diablo_drugtype_FEMALE_fit.rds`)
- `results/tables/Table40_diablo_drugtype_sexstratified_performance.csv`, `Table40b_diablo_drugtype_sexstratified_scores.csv`, `Table41_diablo_drugtype_sexstratified_panel.csv`
- `results/tables/Table41_etn_panel_genes_annotated.csv`, `Table42_gene_cpg_concordance_male_female_ETN.csv`, `Table42b_gene_cpg_concordance_top3_per_gene.csv`
- `results/tables/Table40_candidate_multiomics_biomarkers_male_female.csv`
- `results/tables/Table43_pathway_enrichment_male_female_ETN_panels.csv`
- `analyses/07_cross_analysis_summary/results/tables/Table44_response_panel_genes_annotated.csv`, `Table44b_candidate_multiomics_biomarkers_response_male_female.csv`, `Table45_gene_cpg_concordance_male_female_response.csv`, `Table45b_gene_cpg_concordance_top3_per_gene.csv`, `Table45c_cpg_count_per_gene.csv`, `Table46_response_panel_gene_topcpg_summary.csv`
- `analyses/07_cross_analysis_summary/results/figures/Figure9_response_panel_loadings.jpg`, `Figure10_gene_cpg_concordance_response.jpg`
- `analyses/07_cross_analysis_summary/results/diablo_drugtype_{female,male}_fit.rds` (local copy)

## Known status as of 2026-08-23

Scripts 09, 12, 14, 15, 16, and 18 have all been run; all output files above
exist and were verified against their generating scripts' actual write
paths (a prior version of this README understated this and had stale
uppercase/repo-root-vs-local filename claims for the drug-type fits — both
corrected above).

**Leakage fix (2026-08-23):** script 14's original run mean-imputed missing
methylation values globally (across all patients, train+test pooled)
*before* the CV split, instead of per-fold like every sibling nested-CV
script in this project (11, 13, and this folder's own 09/12 inputs) — a
regression introduced when 14 was written by copying script 11. Fixed by
adding the same `impute_fold_matrix()` used in script 11, and the affected
tables/fit objects were regenerated. The AUROCs now on disk (Table40) are
the leakage-safe versions — female DIABLO 0.579 [0.428, 0.729], male DIABLO
0.504 [0.263, 0.745], neither excluding chance (the pre-fix, leaked values
were female 0.567, male 0.481 — the fix moved both numbers modestly rather
than reversing the conclusion). Do not cite any AUROC value for script 14
dated before this fix.

Scripts 09/12's outputs live at repo-root `results/` per the project's
shared-script convention; script 18's outputs were deliberately written
directly to this folder's local `results/` rather than repo-root, to avoid
duplicate copies (see the note under "Run order" above).
