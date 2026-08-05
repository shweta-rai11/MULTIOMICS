#!/usr/bin/env Rscript
## Figures + summary tables for the LASSO+Boruta candidate-panel,
## sex-stratified multi-omic response analysis (scripts 01-04).

suppressMessages({
  library(data.table)
  library(ggplot2)
})

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
figdir  <- file.path(resdir, "figures")
tabdir  <- file.path(resdir, "tables")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))
SEX_COL <- c(Female = "#D6604D", Male = "#4393C3")

res_f <- readRDS(file.path(resdir, "panel_FEMALE_fit.rds"))
res_m <- readRDS(file.path(resdir, "panel_MALE_fit.rds"))
meta  <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
summary_dt <- fread(file.path(resdir, "panel_performance_summary.csv"))

## Table 1: cohort characteristics
tbl1 <- meta[, .(n = .N, age_mean = round(mean(age), 1), age_sd = round(sd(age), 1),
                  pct_Ada = round(100 * mean(drug == "Ada"), 1),
                  pct_responder = round(100 * mean(response_binary == "Responder"), 1)), by = sex]
fwrite(tbl1, file.path(tabdir, "Panel_Table1_cohort_characteristics.csv"))

## Table 2: performance summary (copy)
fwrite(summary_dt, file.path(tabdir, "Panel_Table2_performance_summary.csv"))

## Fig1: permutation null vs observed, for BOTH analysis A (joint BER) and C (composite AUC)
permA_dt <- rbindlist(list(
  data.table(sex = "Female", metric = "Joint signature BER", value = res_f$A$perm_ber),
  data.table(sex = "Male",   metric = "Joint signature BER", value = res_m$A$perm_ber)
))
permC_dt <- rbindlist(list(
  data.table(sex = "Female", metric = "Composite score AUC", value = res_f$C$perm_auc),
  data.table(sex = "Male",   metric = "Composite score AUC", value = res_m$C$perm_auc)
))
perm_all <- rbind(permA_dt, permC_dt)
obs_dt <- rbindlist(list(
  data.table(sex = "Female", metric = "Joint signature BER", observed = res_f$A$observed_ber, pval = res_f$A$pval),
  data.table(sex = "Male",   metric = "Joint signature BER", observed = res_m$A$observed_ber, pval = res_m$A$pval),
  data.table(sex = "Female", metric = "Composite score AUC", observed = res_f$C$observed_auc, pval = res_f$C$pval),
  data.table(sex = "Male",   metric = "Composite score AUC", observed = res_m$C$observed_auc, pval = res_m$C$pval)
))

p1 <- ggplot(perm_all, aes(x = value, fill = sex)) +
  geom_histogram(bins = 30, alpha = 0.6, position = "identity", color = "white") +
  geom_vline(data = obs_dt, aes(xintercept = observed, color = sex), linewidth = 1, linetype = "dashed") +
  geom_text(data = obs_dt, aes(x = observed, y = Inf, label = sprintf("obs=%.2f\np=%.3f", observed, pval), color = sex),
            vjust = 1.3, hjust = -0.05, size = 3, show.legend = FALSE) +
  facet_grid(metric ~ sex, scales = "free") +
  scale_fill_manual(values = SEX_COL) + scale_color_manual(values = SEX_COL) +
  labs(title = "LASSO+Boruta candidate-panel: permutation null vs. observed performance",
       x = "Metric value", y = "Permutations") + theme(legend.position = "none")
ggsave(file.path(figdir, "Panel_Fig1_permutation_tests.png"), p1, width = 8, height = 6, dpi = 300)

## Fig2: top signature loadings per sex
all_loadings <- fread(file.path(resdir, "panel_signature_loadings.csv"))
top_loadings <- function(sex_label, top_n = 15) {
  ld <- all_loadings[sex == sex_label]; ld[, absload := abs(comp1)]
  setorder(ld, -absload); head(ld, top_n)
}
top_all <- rbind(top_loadings("FEMALE"), top_loadings("MALE"))
top_all[, feature_label := paste0(feature, " (", block, ")")]
p2 <- ggplot(top_all, aes(x = reorder(feature_label, comp1), y = comp1, fill = block)) +
  geom_col() + coord_flip() + facet_wrap(~sex, scales = "free_y") +
  scale_fill_manual(values = c(expression = "#66C2A5", methylation = "#8DA0CB")) +
  labs(title = "Panel signature loadings (component 1, no sparsity -- full candidate panel)",
       x = NULL, y = "Component-1 loading")
ggsave(file.path(figdir, "Panel_Fig2_signature_loadings.png"), p2, width = 9, height = 6, dpi = 300)

## Fig3: univariate volcano-style plot
uni <- fread(file.path(resdir, "panel_univariate_response_association.csv"))
p3 <- ggplot(uni, aes(x = estimate, y = -log10(p_value), color = block)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  facet_wrap(~sex) +
  scale_color_manual(values = c(expression = "#66C2A5", methylation = "#8DA0CB")) +
  labs(title = "Univariate response association, panel features (drug-adjusted logistic regression)",
       subtitle = "Dashed line = p = 0.05 (uncorrected)", x = "Effect estimate (log-odds)", y = expression(-log[10](p)))
ggsave(file.path(figdir, "Panel_Fig3_univariate_volcano.png"), p3, width = 9, height = 5.5, dpi = 300)

## Fig4: composite score distribution by true response, per sex
comp_dt <- rbindlist(list(
  data.table(sex = "Female", patient_id = res_f$meta$patient_id, response = res_f$Y, score = res_f$C$loo_prob),
  data.table(sex = "Male",   patient_id = res_m$meta$patient_id, response = res_m$Y, score = res_m$C$loo_prob)
))
p4 <- ggplot(comp_dt, aes(x = response, y = score, color = sex)) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8) +
  geom_boxplot(fill = NA, outlier.shape = NA, width = 0.4) +
  facet_wrap(~sex) + scale_color_manual(values = SEX_COL) +
  geom_hline(yintercept = 0.5, linetype = "dotted") +
  labs(title = "Composite elastic-net score (LOOCV predicted probability) by true response",
       x = NULL, y = "Predicted P(Responder)") + theme(legend.position = "none")
ggsave(file.path(figdir, "Panel_Fig4_composite_score_by_response.png"), p4, width = 8, height = 5, dpi = 300)

## Sex-interaction figure, if the file exists and has rows
inter_path <- file.path(resdir, "panel_sex_interaction_shared_features.csv")
if (file.exists(inter_path)) {
  inter <- fread(inter_path)
  if (nrow(inter) > 0) {
    p5 <- ggplot(inter, aes(x = reorder(feature, -log10(p_value)), y = -log10(p_value), fill = feature_type)) +
      geom_col() + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") + coord_flip() +
      labs(title = "Feature x Sex interaction test (features shared by both sex panels)",
           subtitle = "Dashed line = p = 0.05", x = NULL, y = expression(-log[10](p)))
    ggsave(file.path(figdir, "Panel_Fig5_sex_interaction.png"), p5, width = 7, height = 5, dpi = 300)
  }
}

cat("All figures written to:", figdir, "\nAll tables written to:", tabdir, "\nDone.\n")
