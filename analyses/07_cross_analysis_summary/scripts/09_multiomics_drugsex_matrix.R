#!/usr/bin/env Rscript
# Script 09: Assembles the full drug x sex multi-omics comparison matrix --
# DIABLO (script 08, a supervised sparse discriminant model) alongside SNF
# (script 07's Etanercept arm + script 07b's Adalimumab arm -- a
# graph-based patient-similarity fusion, a mechanistically different
# integration strategy) for all four drug x sex cells: female-Adalimumab
# (n=27), male-Adalimumab (n=10), female-Etanercept (n=29),
# male-Etanercept (n=13). This is the direct answer to items 1-2 of the
# project's six-part question structure (see script 12).
#
# male-Adalimumab (n=10, 5/5) is the smallest cell in the whole project --
# see script 07b for the leakage-safety note on that cell.

suppressMessages({
  library(dplyr)
  library(readr)
})

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 09: full drug x sex multi-omics matrix (DIABLO + SNF) =====\n")

diablo_perf <- read_csv("results/tables/Table29_diablo_drugsex_performance.csv", show_col_types = FALSE) %>%
  transmute(sex, drug, method = "DIABLO", variant = "sparse_supervised", auroc, ci_lo, ci_hi, n, n_scored)

snf_etn <- read_csv("results/tables/Table22_snf_integration_performance.csv", show_col_types = FALSE)
snf_ada <- read_csv("results/tables/Table22b_snf_integration_adalimumab.csv", show_col_types = FALSE)
snf_perf <- bind_rows(snf_etn, snf_ada) %>%
  transmute(sex, drug, method = "SNF", variant, auroc, ci_lo, ci_hi, n, n_scored)

full_matrix <- bind_rows(diablo_perf, snf_perf) %>%
  mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5) %>%
  arrange(sex, drug, method, variant)

write_csv(full_matrix, "results/tables/Table32_multiomics_drugsex_full_matrix.csv")
cat("\n=== Full drug x sex multi-omics matrix (items 1-2): DIABLO vs SNF ===\n")
print(full_matrix, n = Inf)

cat("\nOutputs: results/tables/Table32_multiomics_drugsex_full_matrix.csv\n")
cat("=== Script 09 (multi-omics drug x sex matrix) complete ===\n")
