#!/usr/bin/env Rscript
# Script 99: Assemble this analysis folder's self-contained results/ --
# filters the female rows out of scripts 11/13's shared repo-root outputs
# (those scripts fit BOTH sexes in one execution, per the project's
# shared-script convention -- see README.md), copies the female DIABLO fit,
# builds a cross-method AUROC comparison table + figure, an ROC curve, and
# regenerates the standard mixOmics DIABLO descriptive panels
# (plotDiablo/plotLoadings) for the female-response fit. Purely a
# reporting/assembly step -- fits nothing new, changes no upstream result.
# Run AFTER 11 and 13. Mirrors analysis 1's script 99, scoped to one sex and
# one (drug-pooled) cell instead of two drug x sex cells.

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(mixOmics)
  library(ggplot2)
  library(pROC)
  library(dplyr)
  library(readr)
})

ensembl_to_symbol <- function(ids) {
  suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = "SYMBOL")
  ) %>% distinct(ENSEMBL, .keep_all = TRUE)
}
cpg_ann <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv", show_col_types = FALSE) %>%
  group_by(CpG) %>%
  summarise(Gene = paste(sort(unique(na.omit(Gene))), collapse = ";"), .groups = "drop") %>%
  mutate(Gene = na_if(Gene, ""))

out_tab <- "analyses/05_female_response/results/tables"
out_fig <- "analyses/05_female_response/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 99: Assemble female-response results =====\n")

## ---------------------------------------------------------------------
## Filter each shared script's repo-root output down to female rows
## ---------------------------------------------------------------------
diablo_perf   <- read_csv("results/tables/Table34_diablo_response_sexstratified_performance.csv", show_col_types = FALSE) %>% filter(sex == "female")
diablo_scores <- read_csv("results/tables/Table34b_diablo_response_sexstratified_scores.csv",      show_col_types = FALSE) %>% filter(sex == "female")
diablo_panel  <- read_csv("results/tables/Table35_diablo_response_sexstratified_panel.csv",        show_col_types = FALSE) %>% filter(sex == "female")
rf_perf       <- read_csv("results/tables/Table39_rf_response_sexstratified_performance.csv",      show_col_types = FALSE) %>% filter(sex == "female")

write_csv(diablo_perf,   file.path(out_tab, "Table34_diablo_performance_female.csv"))
write_csv(diablo_scores, file.path(out_tab, "Table34b_diablo_scores_female.csv"))
write_csv(diablo_panel,  file.path(out_tab, "Table35_diablo_panel_female.csv"))
write_csv(rf_perf,       file.path(out_tab, "Table39_rf_performance_female.csv"))

## Copy the female DIABLO fit (needed for the descriptive panels below, and
## for anyone re-loading the model directly).
file.copy("results/diablo_response_female_fit.rds",
          file.path(dirname(out_tab), "diablo_response_female_fit.rds"), overwrite = TRUE)

## ---------------------------------------------------------------------
## Frontiers in Immunology grayscale figure spec -- same conventions used
## throughout this project (600 dpi, RGB, 180 mm hard-max width).
## ---------------------------------------------------------------------
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
FIG_SQ <- 14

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
    axis.ticks = element_line(linewidth = 0.4)
  )

save_frontiers_fig <- function(plot, path, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(path, plot, width = width_cm, height = height_cm, units = "cm", dpi = FIG_DPI, bg = "white")
}

## ---------------------------------------------------------------------
## Cross-method AUROC comparison, female response: DIABLO + RF
## ---------------------------------------------------------------------
all_methods <- bind_rows(
  diablo_perf %>% transmute(method = "DIABLO", auroc, ci_lo, ci_hi, n, excludes_chance),
  rf_perf %>% transmute(method = "Random Forest", auroc, ci_lo, ci_hi, n, excludes_chance)
)
write_csv(all_methods, file.path(out_tab, "Table_AllMethods_AUROC_comparison_female_response.csv"))
cat("\n=== All-methods AUROC comparison, female response ===\n"); print(all_methods, n = Inf)

all_methods$method <- factor(all_methods$method, levels = rev(unique(all_methods$method)))
p_auc <- ggplot(all_methods, aes(x = auroc, y = method)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), color = "grey15", size = 0.7) +
  labs(x = "AUROC (nested 5-fold x 5-repeat CV)", y = NULL) +
  theme_frontiers
save_frontiers_fig(p_auc, file.path(out_fig, "Fig_AllMethods_AUROC_comparison_female_response.jpg"),
                    height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM)

## ---------------------------------------------------------------------
## ROC curve, female response, DIABLO out-of-fold scores
## ---------------------------------------------------------------------
roc_scores <- diablo_scores %>% filter(!is.na(score))
y_num <- as.integer(roc_scores$response != "no")
roc_obj <- roc(y_num, roc_scores$score, quiet = TRUE, direction = "<")
roc_df <- data.frame(fpr = 1 - roc_obj$specificities, tpr = roc_obj$sensitivities)
roc_df <- roc_df[order(roc_df$fpr, roc_df$tpr), ]
roc_df <- rbind(data.frame(fpr = 0, tpr = 0), roc_df, data.frame(fpr = 1, tpr = 1))
roc_df <- roc_df[!duplicated(roc_df), ]

p_roc <- ggplot(roc_df, aes(x = fpr, y = tpr)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
  geom_step(direction = "vh", linewidth = 0.7, color = "black") +
  coord_equal() +
  labs(subtitle = sprintf("Female response (n=%d), DIABLO, AUROC=%.3f", nrow(roc_scores), as.numeric(roc_obj$auc)),
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
  theme_frontiers
save_frontiers_fig(p_roc, file.path(out_fig, "Fig_ROC_female_response_DIABLO.jpg"), height_cm = FIG_SQ, width_cm = FIG_SQ)

## ---------------------------------------------------------------------
## Standard mixOmics DIABLO descriptive panels (full-cohort fit, not CV --
## same descriptive-only fit script 11 already saved). Grayscale via
## col.per.group/legend.color (outcome order matches co$responder's factor
## levels, c("non","resp")); no title passed to any panel.
## ---------------------------------------------------------------------
OUTCOME_GREY <- c(non = "grey70", resp = "grey15")
fit_f <- readRDS("results/diablo_response_female_fit.rds")

jpeg(file.path(out_fig, "Fig_DIABLO_plotDiablo_FEMALE_response.jpg"),
     width = FIG_SQ + 2, height = FIG_SQ + 2, units = "cm", res = FIG_DPI, quality = 100)
tryCatch(plotDiablo(fit_f, ncomp = 1, col.per.group = unname(OUTCOME_GREY)),
         error = function(e) cat(sprintf("  [skip plotDiablo: %s]\n", conditionMessage(e))))
dev.off()

## plotLoadings' name.var must be a vector the same length AND order as
## colnames(fit$X[[block]]) -- the block's full input feature set, not just
## the sparse-selected subset the bars actually display.
build_name_var <- function(fit, blk) {
  ids <- colnames(fit$X[[blk]])
  if (blk == "expression") {
    sym <- ensembl_to_symbol(ids)
    lab <- sym$SYMBOL[match(ids, sym$ENSEMBL)]
    ifelse(is.na(lab), ids, lab)
  } else {
    gene <- cpg_ann$Gene[match(ids, cpg_ann$CpG)]
    gene1 <- sub(";.*$", "", gene)
    ifelse(is.na(gene1), ids, sprintf("%s (%s)", ids, gene1))
  }
}

for (blk in c("expression", "methylation")) {
  jpeg(file.path(out_fig, sprintf("Fig_DIABLO_plotLoadings_FEMALE_%s_response.jpg", blk)),
       width = FIG_WIDTH_CM, height = FIG_H_STACKED, units = "cm", res = FIG_DPI, quality = 100)
  tryCatch(plotLoadings(fit_f, block = blk, contrib = "max", method = "median",
                        name.var = build_name_var(fit_f, blk), size.name = 0.45,
                        title = "", legend.color = unname(OUTCOME_GREY)),
            error = function(e) cat(sprintf("  [skip plotLoadings %s: %s]\n", blk, conditionMessage(e))))
  dev.off()
}

cat("\n=== Script 99 (assemble female-response results) complete ===\n")
cat("Outputs: analyses/05_female_response/results/tables/*_female.csv\n")
cat("         analyses/05_female_response/results/figures/Fig_*.jpg\n")
cat("         analyses/05_female_response/results/diablo_response_female_fit.rds\n")
