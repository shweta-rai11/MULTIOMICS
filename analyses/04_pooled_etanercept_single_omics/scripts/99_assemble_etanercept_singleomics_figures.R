#!/usr/bin/env Rscript
# Script 99: Assemble this analysis folder's figures -- builds an AUROC
# comparison figure (elastic net vs. Random Forest, methylation-only vs.
# transcriptomics-only) from this folder's own results/tables/ (already
# filtered to Etanercept by this same script's table-assembly step -- see
# README). Purely a reporting/assembly step -- fits nothing new, changes
# no upstream result. Run AFTER scripts 10 and 13.

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

out_tab <- "analyses/04_pooled_etanercept_single_omics/results/tables"
out_fig <- "analyses/04_pooled_etanercept_single_omics/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 99: Assemble Etanercept single-omics results =====\n")

## ---------------------------------------------------------------------
## Filter scripts 10/13's shared repo-root outputs down to Etanercept rows
## (same pattern as analysis 1/2's own 99 script)
## ---------------------------------------------------------------------
en_perf <- read_csv("results/tables/Table33_single_omics_sexpooled_drugstratified_performance.csv", show_col_types = FALSE) %>%
  filter(drug == "Etanercept")
en_scores <- read_csv("results/tables/Table33b_single_omics_sexpooled_drugstratified_scores.csv", show_col_types = FALSE) %>%
  filter(drug == "Etanercept")
rf_perf <- read_csv("results/tables/Table38_rf_single_omics_sexpooled_performance.csv", show_col_types = FALSE) %>%
  filter(drug == "Etanercept")

write_csv(en_perf,   file.path(out_tab, "Table33_singleomics_performance_etanercept.csv"))
write_csv(en_scores, file.path(out_tab, "Table33b_singleomics_scores_etanercept.csv"))
write_csv(rf_perf,   file.path(out_tab, "Table38_rf_singleomics_performance_etanercept.csv"))

## ---------------------------------------------------------------------
## AUROC comparison figure: elastic net (script 10) vs. Random Forest
## (script 13), methylation-only vs. transcriptomics-only, Etanercept,
## sex-pooled (n=42). Frontiers in Immunology grayscale format -- same
## FIG_DPI/FIG_WIDTH_CM/theme_frontiers conventions as
## analyses/data_preparation and analysis 1/2/3's own 99 scripts.
## ---------------------------------------------------------------------
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10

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

all_methods <- bind_rows(
  en_perf %>% transmute(omics, method = "Elastic Net", auroc, ci_lo, ci_hi, n, excludes_chance),
  rf_perf %>% transmute(omics, method = "Random Forest", auroc, ci_lo, ci_hi, n, excludes_chance)
) %>%
  mutate(omics_label = recode(omics, methylation = "Methylation-only", transcriptomics = "Transcriptomics-only")) %>%
  arrange(omics_label, method)
write_csv(all_methods, file.path(out_tab, "Table_SingleOmics_AUROC_comparison_etanercept.csv"))
cat("\n=== Single-omics AUROC comparison, Etanercept (n=42, sex-pooled) ===\n"); print(all_methods, n = Inf)

all_methods$method <- factor(all_methods$method, levels = rev(c("Elastic Net", "Random Forest")))
p <- ggplot(all_methods, aes(x = auroc, y = method, color = omics_label)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5), size = 0.7) +
  scale_color_manual(values = c("Methylation-only" = "grey15", "Transcriptomics-only" = "grey65")) +
  labs(x = "AUROC (nested cross-validation)", y = NULL, color = NULL,
       title = "Single-omics baseline performance, Etanercept (n=42, sex-pooled)") +
  theme_frontiers
save_frontiers_fig(p, file.path(out_fig, "Fig_SingleOmics_AUROC_comparison_etanercept.jpg"))

cat("\n=== Script 99 (assemble Etanercept single-omics results) complete ===\n")
cat("Outputs: analyses/04_pooled_etanercept_single_omics/results/tables/*_etanercept.csv\n")
cat("         analyses/04_pooled_etanercept_single_omics/results/figures/Fig_SingleOmics_AUROC_comparison_etanercept.jpg\n")
