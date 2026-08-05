#!/usr/bin/env Rscript
## Figures + summary tables for the full-feature, sex-stratified multi-omic
## DIABLO analysis (scripts 01-04).

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(pheatmap)
})

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
figdir  <- file.path(resdir, "figures")
tabdir  <- file.path(resdir, "tables")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

theme_set(theme_bw(base_size = 12))
SEX_COL <- c(Female = "#D6604D", Male = "#4393C3")

res_f <- readRDS(file.path(resdir, "diablo_full_FEMALE_fit.rds"))
res_m <- readRDS(file.path(resdir, "diablo_full_MALE_fit.rds"))
meta  <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
final_summary <- fread(file.path(resdir, "diablo_full_final_performance_summary.csv"))
qc_summary    <- fread(file.path(resdir, "00_QC_feature_filtering_summary.csv"))
all_loadings  <- fread(file.path(resdir, "diablo_full_signature_loadings.csv"))

## ---------------------------------------------------------------------
## Table 1. Cohort demographics/clinical characteristics by sex
## ---------------------------------------------------------------------
tbl1 <- meta[, .(n = .N,
                  age_mean = round(mean(age), 1), age_sd = round(sd(age), 1),
                  pct_Ada = round(100 * mean(drug == "Ada"), 1),
                  pct_good = round(100 * mean(eular_response == "good"), 1),
                  pct_moderate = round(100 * mean(eular_response == "moderate"), 1),
                  pct_no = round(100 * mean(eular_response == "no"), 1),
                  pct_responder = round(100 * mean(response_binary == "Responder"), 1)),
              by = sex]
fwrite(tbl1, file.path(tabdir, "Table1_cohort_characteristics_by_sex.csv"))
cat("Table 1 (cohort characteristics):\n"); print(tbl1)

## ---------------------------------------------------------------------
## Table 2. QC feature-filtering summary
## ---------------------------------------------------------------------
fwrite(qc_summary, file.path(tabdir, "Table2_QC_feature_filtering_summary.csv"))

## ---------------------------------------------------------------------
## Table 3. Final predictive performance summary (already produced by 03,
## copied here alongside the other numbered tables for convenience)
## ---------------------------------------------------------------------
fwrite(final_summary, file.path(tabdir, "Table3_predictive_performance_summary.csv"))

## ---------------------------------------------------------------------
## Figure 1. Permutation null distribution vs observed BER, per sex
## ---------------------------------------------------------------------
perm_dt <- rbindlist(list(
  data.table(sex = "Female", perm_ber = res_f$perm_ber),
  data.table(sex = "Male",   perm_ber = res_m$perm_ber)
))
obs_dt <- data.table(sex = c("Female", "Male"),
                      observed = c(final_summary[sex == "Female", observed_Mfold_BER],
                                   final_summary[sex == "Male",   observed_Mfold_BER]),
                      pval = c(final_summary[sex == "Female", perm_pvalue],
                               final_summary[sex == "Male",   perm_pvalue]))

p1 <- ggplot(perm_dt, aes(x = perm_ber, fill = sex)) +
  geom_histogram(bins = 30, alpha = 0.6, position = "identity", color = "white") +
  geom_vline(data = obs_dt, aes(xintercept = observed, color = sex), linewidth = 1, linetype = "dashed") +
  geom_text(data = obs_dt, aes(x = observed, y = Inf, label = sprintf("observed BER=%.2f\np=%.3f", observed, pval), color = sex),
            vjust = 1.3, hjust = -0.05, size = 3.2, show.legend = FALSE) +
  facet_wrap(~sex, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = SEX_COL) + scale_color_manual(values = SEX_COL) +
  labs(title = "Full-feature sparse DIABLO: permutation null vs. observed predictive performance",
       subtitle = "Balanced error rate (BER); lower = better. Null = label-permuted k-fold CV, same tuned sparsity.",
       x = "Balanced Error Rate (k-fold CV)", y = "Permutations (count)") +
  theme(legend.position = "none")
ggsave(file.path(figdir, "Fig1_permutation_test_BER.png"), p1, width = 7, height = 6, dpi = 300)
ggsave(file.path(figdir, "Fig1_permutation_test_BER.pdf"), p1, width = 7, height = 6)

## ---------------------------------------------------------------------
## Figure 2. LOOCV BER trajectory by component, per sex
## ---------------------------------------------------------------------
perf_by_comp <- fread(file.path(resdir, "diablo_full_loocv_ber_by_component.csv"))
p2 <- ggplot(perf_by_comp, aes(x = factor(ncomp), y = LOOCV_BER, color = sex, group = sex)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = SEX_COL) +
  labs(title = "Exact leave-one-out CV balanced error rate by component",
       subtitle = "Dotted line = chance (BER = 0.5) for a balanced binary outcome",
       x = "Component", y = "LOOCV BER") +
  ylim(0, max(0.6, max(perf_by_comp$LOOCV_BER) + 0.05))
ggsave(file.path(figdir, "Fig2_LOOCV_BER_by_component.png"), p2, width = 6, height = 5, dpi = 300)

## ---------------------------------------------------------------------
## Figure 3. Top selected-feature loadings per sex (component 1)
## ---------------------------------------------------------------------
top_loadings <- function(sex_label, top_n = 15) {
  ld <- all_loadings[sex == sex_label]
  ld[, absload := abs(comp1)]
  setorder(ld, -absload)
  head(ld, top_n)
}
top_f <- top_loadings("FEMALE"); top_f[, sex := "Female"]
top_m <- top_loadings("MALE");   top_m[, sex := "Male"]
top_all <- rbind(top_f, top_m)
top_all[, feature_label := paste0(feature, " (", block, ")")]

p3 <- ggplot(top_all, aes(x = reorder(feature_label, comp1), y = comp1, fill = block)) +
  geom_col() + coord_flip() +
  facet_wrap(~sex, scales = "free_y") +
  scale_fill_manual(values = c(expression = "#66C2A5", methylation = "#8DA0CB")) +
  labs(title = "Top sparse-DIABLO-selected features, component 1 (full feature space)",
       x = NULL, y = "Component-1 loading")
ggsave(file.path(figdir, "Fig3_top_signature_loadings.png"), p3, width = 10, height = 6, dpi = 300)

## ---------------------------------------------------------------------
## Figure 4. Selected-feature counts by block and sex
## ---------------------------------------------------------------------
n_sel <- all_loadings[, .N, by = .(sex, block)]
p4 <- ggplot(n_sel, aes(x = block, y = N, fill = sex)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(FEMALE = SEX_COL["Female"], MALE = SEX_COL["Male"])) +
  labs(title = "Number of features selected by the tuned sparse DIABLO model",
       x = NULL, y = "Features selected (non-zero loading, either component)")
ggsave(file.path(figdir, "Fig4_n_features_selected.png"), p4, width = 6, height = 5, dpi = 300)

## ---------------------------------------------------------------------
## Figure 5. Gene-CpG correlation heatmap among selected features, per sex
## ---------------------------------------------------------------------
make_corr_heatmap <- function(res, sex_label) {
  gene_sel <- res$loadings[block == "expression" & (comp1 != 0 | comp2 != 0), feature]
  cpg_sel  <- res$loadings[block == "methylation" & (comp1 != 0 | comp2 != 0), feature]
  if (length(gene_sel) < 2 || length(cpg_sel) < 2) {
    cat("Skipping correlation heatmap for", sex_label, "-- too few selected features\n")
    return(invisible(NULL))
  }
  g <- res$X$expression[, gene_sel, drop = FALSE]
  c <- res$X$methylation[, cpg_sel, drop = FALSE]
  cm <- cor(g, c, method = "pearson")
  png(file.path(figdir, sprintf("Fig5_gene_cpg_correlation_%s.png", sex_label)),
      width = 8, height = 7, units = "in", res = 300)
  pheatmap(cm, main = sprintf("Selected gene x CpG correlation (%s)", sex_label),
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
           breaks = seq(-1, 1, length.out = 102))
  dev.off()
}
make_corr_heatmap(res_f, "FEMALE")
make_corr_heatmap(res_m, "MALE")

## ---------------------------------------------------------------------
## Figure 6. Sex x feature interaction results, if any shared features
## ---------------------------------------------------------------------
inter_path <- file.path(resdir, "diablo_full_sex_interaction_shared_features.csv")
if (file.exists(inter_path)) {
  inter <- fread(inter_path)
  if (nrow(inter) > 0) {
    p6 <- ggplot(inter, aes(x = reorder(feature, -log10(p_value)), y = -log10(p_value), fill = feature_type)) +
      geom_col() + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
      coord_flip() +
      labs(title = "Feature x Sex interaction test (shared selected features)",
           subtitle = "Dashed line = p = 0.05",
           x = NULL, y = expression(-log[10](p)))
    ggsave(file.path(figdir, "Fig6_sex_interaction_pvalues.png"), p6, width = 7, height = 5, dpi = 300)
  } else {
    cat("No shared selected features -- Fig6 skipped (see diablo_full_shared_selected_features.csv).\n")
  }
}

cat("\nAll figures written to:", figdir, "\n")
cat("All tables written to:", tabdir, "\n")
cat("Done.\n")
