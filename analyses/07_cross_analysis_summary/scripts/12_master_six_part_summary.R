#!/usr/bin/env Rscript
# Script 12: consolidates scripts 08-11 (DIABLO, SNF, elastic net) and
# script 13 (Random Forest secondary model) into one master table laid out
# exactly as the requested 6-part question structure:
#   1. female-Adalimumab / male-Adalimumab, both omics (DIABLO + SNF + RF)
#   2. female-Etanercept / male-Etanercept, both omics (DIABLO + SNF + RF)
#   3. sex-pooled Adalimumab, methylation-only vs transcriptomics-only (elastic net + RF)
#   4. sex-pooled Etanercept, methylation-only vs transcriptomics-only (elastic net + RF)
#   5. female, both omics, response y/n (DIABLO + RF)
#   6. male, both omics, response y/n (DIABLO + RF)
# Produces the mechanical CSV only. The narrative interpretation (headline
# finding, novelty position, guardrails) is hand-authored in
# results/Chapter5_multiomics_integration_sixpart.md, matching how every
# other Chapter5_*.md interpretation document in this project is written
# separately from its underlying script output rather than auto-generated.

suppressMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(pROC)
})

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 12: master six-part summary =====\n")

matrix_drugsex <- read_csv("results/tables/Table32_multiomics_drugsex_full_matrix.csv", show_col_types = FALSE)
single_omics <- read_csv("results/tables/Table33_single_omics_sexpooled_drugstratified_performance.csv", show_col_types = FALSE)
diablo_response <- read_csv("results/tables/Table34_diablo_response_sexstratified_performance.csv", show_col_types = FALSE)
rf_drugsex <- read_csv("results/tables/Table37_rf_drugsex_performance.csv", show_col_types = FALSE)
rf_single_omics <- read_csv("results/tables/Table38_rf_single_omics_sexpooled_performance.csv", show_col_types = FALSE)
rf_response <- read_csv("results/tables/Table39_rf_response_sexstratified_performance.csv", show_col_types = FALSE)

item12 <- bind_rows(
  matrix_drugsex %>% mutate(omics = "methylation + transcriptomics (integrated)") %>%
    transmute(item = ifelse(drug == "Adalimumab", 1L, 2L), sex, drug, omics, method,
              variant = ifelse(is.na(variant), "-", variant), n, auroc, ci_lo, ci_hi, excludes_chance),
  rf_drugsex %>% mutate(omics = "methylation + transcriptomics (integrated)") %>%
    transmute(item, sex, drug, omics, method, variant = "-", n, auroc, ci_lo, ci_hi, excludes_chance)
) %>% mutate(question = sprintf("%s-%s", sex, drug))

item34 <- bind_rows(
  single_omics %>% transmute(item = ifelse(drug == "Adalimumab", 3L, 4L), sex = "pooled", drug, omics,
                              method = "elastic net", variant = "-", n, auroc, ci_lo, ci_hi, excludes_chance),
  rf_single_omics %>% transmute(item, sex, drug, omics, method, variant = "-", n, auroc, ci_lo, ci_hi, excludes_chance)
) %>% mutate(question = sprintf("pooled(F+M)-%s", drug))

item56 <- bind_rows(
  diablo_response %>% mutate(drug = "pooled(ADA+ETN)", omics = "methylation + transcriptomics (integrated)") %>%
    transmute(item = ifelse(sex == "female", 5L, 6L), sex, drug, omics, method = "DIABLO", variant = "-", n, auroc, ci_lo, ci_hi, excludes_chance),
  rf_response %>% mutate(omics = "methylation + transcriptomics (integrated)") %>%
    transmute(item, sex, drug, omics, method, variant = "-", n, auroc, ci_lo, ci_hi, excludes_chance)
) %>% mutate(question = sprintf("%s-response", sex))

master <- bind_rows(item12, item34, item56) %>% relocate(question, .after = item) %>% arrange(item, sex, method)
write_csv(master, "results/tables/Table36_master_six_part_summary.csv")

cat("\n=== Master six-part summary ===\n")
print(master, n = Inf)

cat("\nOutputs: results/tables/Table36_master_six_part_summary.csv\n")
cat("Narrative interpretation: results/Chapter5_multiomics_integration_sixpart.md\n")

## ===========================================================================
## Publication-quality figures for the six-part summary above, matching the
## SAME Frontiers in Immunology grayscale spec used throughout scripts 01-06
## (18 cm max width, 600 dpi, theme_frontiers) so the whole pipeline's figure
## set reads as one consistent style. Built directly from the `master` table
## just computed above (no disk round-trip for it); the per-item score
## tables (scores12/34/56) are each other scripts' outputs (08, 10, 11) and
## are read fresh, same as this script already does for
## matrix_drugsex/single_omics/diablo_response above.
##   Figure 3: all-methods AUROC comparison across all six items
##   Figure 4: ROC curves, items 1-2 (DIABLO, drug x sex stratified)
##   Figure 5: ROC curves, items 3-4 (elastic net, sex-pooled, drug-stratified)
##   Figure 6: ROC curves, items 5-6 (DIABLO, sex-stratified, drug-pooled)
## ===========================================================================
dir.create("results/script12", showWarnings = FALSE, recursive = TRUE)
cat("\n===== Script 12: six-part publication figures (Frontiers in Immunology grayscale) =====\n")

## Frontiers in Immunology figure spec (see scripts/02-06 for the source
## citation: frontiersin.org/journals/immunology/for-authors/author-guidelines):
##   - resolution: 300 dpi minimum at final size, RGB color mode
##   - width: 1 column (85 mm) or 2 columns / full width (180 mm, hard max)
##   - smallest visible text >= 8 pt at actual size; lines >= 2 pt wide
## Every figure is built to the SAME 18 cm width so the set reads as one
## consistent panel style; height is one of the fixed values chosen by
## content shape, never by trial and error.
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
FIG_SQ <- 14
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script12/%s.jpg", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, bg = "white")
}
wrap_title <- function(s) paste(strwrap(s, width = 62), collapse = "\n")
wrap_sub <- function(s) paste(strwrap(s, width = 88), collapse = "\n")

theme_frontiers <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 8.5),
    axis.title = element_text(color = "black", face = "bold"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    strip.text = element_text(color = "black", face = "bold", size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 8.5),
    legend.title = element_text(face = "bold", size = 9),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.4),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5)
  )

# BUG-SAFE ROC-to-dataframe helper (see script 06's Figure 2 for the same
# pattern): points must be sorted by FPR before connecting, and
# geom_step(direction="vh") draws the correct empirical ROC staircase instead
# of a straight-line zigzag.
roc_to_df <- function(score, y_num, label) {
  roc_obj <- tryCatch(roc(y_num, score, quiet = TRUE, direction = "<"), error = function(e) NULL)
  if (is.null(roc_obj)) return(NULL)
  df <- data.frame(fpr = 1 - roc_obj$specificities, tpr = roc_obj$sensitivities, group = label)
  df <- df[order(df$fpr, df$tpr), ]
  df <- rbind(data.frame(fpr = 0, tpr = 0, group = label), df, data.frame(fpr = 1, tpr = 1, group = label))
  df[!duplicated(df), ]
}

## ---------------------------------------------------------------------
## Figure 3: all-methods AUROC comparison, all six items
## ---------------------------------------------------------------------
cat("[1/4] Figure 3: master AUROC comparison across all six items...\n")

master_fig <- master %>%
  filter(!is.na(auroc)) %>%
  mutate(cell_label = sprintf("%d: %s", item, question),
         method_label = ifelse(variant == "-" | is.na(variant), method, sprintf("%s (%s)", method, variant)))

fig3_df <- master_fig %>%
  mutate(cell_label = factor(cell_label, levels = rev(sort(unique(cell_label)))))

p3 <- ggplot(fig3_df, aes(x = cell_label, y = auroc, fill = method_label)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_col(color = "black", width = 0.75, position = position_dodge(width = 0.8)) +
  geom_errorbar(aes(ymin = pmax(ci_lo, 0), ymax = pmin(ci_hi, 1.05)), width = 0.15, linewidth = 0.4,
                position = position_dodge(width = 0.8)) +
  scale_fill_grey(start = 0.9, end = 0.2) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  coord_flip() +
  labs(title = wrap_title("Six-part multi-omics summary: AUROC by item and method"),
       subtitle = wrap_sub("All six sex x drug x omics cells, out-of-fold AUROC with 95% CI; dashed line = chance (0.5)"),
       x = NULL, y = "AUROC (95% CI)", fill = "Method") +
  theme_frontiers

save_frontiers_fig(p3, "Figure3_sixpart_model_comparison", height_cm = FIG_H_STACKED)

## ---------------------------------------------------------------------
## Figure 4: ROC curves, items 1-2 (DIABLO, drug x sex stratified)
## ---------------------------------------------------------------------
cat("[2/4] Figure 4: ROC curves, items 1-2 (DIABLO, drug x sex)...\n")

scores12 <- read_csv("results/tables/Table29b_diablo_drugsex_scores.csv", show_col_types = FALSE) %>% filter(!is.na(score))
roc_df4 <- bind_rows(lapply(split(scores12, list(scores12$sex, scores12$drug), drop = TRUE), function(d) {
  y_num <- as.integer(d$response != "no")
  auc_val <- tryCatch(as.numeric(roc(y_num, d$score, quiet = TRUE, direction = "<")$auc), error = function(e) NA)
  out <- roc_to_df(d$score, y_num, sprintf("%s (n=%d), AUROC=%.2f", tools::toTitleCase(unique(d$sex)), nrow(d), auc_val))
  if (!is.null(out)) out$drug <- unique(d$drug)
  out
}))
roc_df4$group <- factor(roc_df4$group, levels = unique(roc_df4$group))

p4 <- ggplot(roc_df4, aes(x = fpr, y = tpr, linetype = group)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
  geom_step(direction = "vh", linewidth = 0.7, color = "black") +
  scale_linetype_manual(values = rep(c("solid", "dashed"), length.out = n_distinct(roc_df4$group))) +
  coord_equal() +
  facet_wrap(~ drug) +
  labs(title = wrap_title("ROC curves, items 1-2: DIABLO, drug x sex stratified"),
       subtitle = wrap_sub("Both-omics integrated panel, LOOCV out-of-fold scores, faceted by drug"),
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)", linetype = "Sex") +
  theme_frontiers +
  guides(linetype = guide_legend(nrow = 2))

save_frontiers_fig(p4, "Figure4_ROC_drugsex_DIABLO")

## ---------------------------------------------------------------------
## Figure 5: ROC curves, items 3-4 (elastic net, sex-pooled, drug-stratified)
## ---------------------------------------------------------------------
cat("[3/4] Figure 5: ROC curves, items 3-4 (elastic net, sex-pooled)...\n")

scores34 <- read_csv("results/tables/Table33b_single_omics_sexpooled_drugstratified_scores.csv", show_col_types = FALSE) %>% filter(!is.na(score))
roc_df5 <- bind_rows(lapply(split(scores34, list(scores34$omics, scores34$drug), drop = TRUE), function(d) {
  y_num <- as.integer(d$response != "no")
  auc_val <- tryCatch(as.numeric(roc(y_num, d$score, quiet = TRUE, direction = "<")$auc), error = function(e) NA)
  out <- roc_to_df(d$score, y_num, sprintf("%s (n=%d), AUROC=%.2f", tools::toTitleCase(unique(d$omics)), nrow(d), auc_val))
  if (!is.null(out)) out$drug <- unique(d$drug)
  out
}))
roc_df5$group <- factor(roc_df5$group, levels = unique(roc_df5$group))

p5 <- ggplot(roc_df5, aes(x = fpr, y = tpr, linetype = group)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
  geom_step(direction = "vh", linewidth = 0.7, color = "black") +
  scale_linetype_manual(values = rep(c("solid", "dashed"), length.out = n_distinct(roc_df5$group))) +
  coord_equal() +
  facet_wrap(~ drug) +
  labs(title = wrap_title("ROC curves, items 3-4: single-omics, sex-pooled, drug-stratified"),
       subtitle = wrap_sub("Elastic net, nested 5-fold x 5-repeat CV out-of-fold scores, faceted by drug"),
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)", linetype = "Omics") +
  theme_frontiers +
  guides(linetype = guide_legend(nrow = 2))

save_frontiers_fig(p5, "Figure5_ROC_singleomics_sexpooled")

## ---------------------------------------------------------------------
## Figure 6: ROC curves, items 5-6 (DIABLO, sex-stratified, drug-pooled)
## ---------------------------------------------------------------------
cat("[4/4] Figure 6: ROC curves, items 5-6 (DIABLO, response y/n)...\n")

scores56 <- read_csv("results/tables/Table34b_diablo_response_sexstratified_scores.csv", show_col_types = FALSE) %>% filter(!is.na(score))
roc_df6 <- bind_rows(lapply(split(scores56, scores56$sex, drop = TRUE), function(d) {
  y_num <- as.integer(d$response != "no")
  auc_val <- tryCatch(as.numeric(roc(y_num, d$score, quiet = TRUE, direction = "<")$auc), error = function(e) NA)
  roc_to_df(d$score, y_num, sprintf("%s (n=%d), AUROC=%.2f", tools::toTitleCase(unique(d$sex)), nrow(d), auc_val))
}))
roc_df6$group <- factor(roc_df6$group, levels = unique(roc_df6$group))

p6 <- ggplot(roc_df6, aes(x = fpr, y = tpr, linetype = group)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
  geom_step(direction = "vh", linewidth = 0.7, color = "black") +
  scale_linetype_manual(values = c("solid", "dashed")) +
  coord_equal() +
  labs(title = wrap_title("ROC curves, items 5-6: DIABLO, sex-stratified, drug-pooled"),
       subtitle = wrap_sub("Both-omics integrated panel, nested CV out-of-fold scores, by sex"),
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)", linetype = "Sex") +
  theme_frontiers +
  theme(legend.position = c(0.7, 0.15), legend.background = element_rect(color = "black", fill = "white"))

save_frontiers_fig(p6, "Figure6_ROC_response_sexstratified", width_cm = FIG_SQ, height_cm = FIG_SQ)

cat(sprintf("\nOutputs: results/tables/Table36_master_six_part_summary.csv, results/script12/Figure3-6_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("Narrative interpretation: results/Chapter5_multiomics_integration_sixpart.md\n")
cat("=== Script 12 (master six-part summary + publication figures) complete ===\n")
