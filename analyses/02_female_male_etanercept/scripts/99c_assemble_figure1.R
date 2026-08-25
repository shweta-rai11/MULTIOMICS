#!/usr/bin/env Rscript
# Script 99c: Assemble the recommended main Figure 1 for this analysis --
# a 4-panel composite combining the AUROC comparison, the concordance-NMI
# finding, its visual evidence, and the one convergent biomarker hit, into
# one publication-style figure. Purely an assembly/plotting step -- reads
# already-computed results (07c, 08/99), fits nothing new. Run AFTER 07c,
# 99, and 99b.
#
# Panel choice mirrors analysis 1's Figure 1, but adapted to THIS drug's
# own finding -- Etanercept's concordance-NMI pattern is not analysis 1's
# (Adalimumab: methylation-led in female, expression-led in male); here
# EXPRESSION dominates the fused network in BOTH sexes (female
# expression-fused NMI=0.69 vs methylation-fused=0.04; male 0.39 vs 0.01).
# Panel choices below follow that:
#   A. Fig_AllMethods_AUROC_comparison -- establishes upfront that no
#      method reaches validated performance in either sex (honest framing
#      before anything else).
#   B. Concordance-NMI heatmaps, female + male side by side -- the actual
#      finding: expression, not methylation, drives the fused network in
#      both sexes for Etanercept.
#   C. Omics-comparison heatmap, female, CROPPED to expression + fused
#      only (of the 3 available panels) -- visual evidence for B, using
#      the two panels that carry the finding (methylation is dropped here
#      since it's the near-blank one for this drug -- opposite of analysis
#      1 -- full 3-panel version is
#      Fig_SNFjoint_omics_comparison_FEMALE_etanercept.jpg, kept as-is,
#      supplementary).
#   D. Biomarker value heatmap, female EXPRESSION (not methylation -- see
#      above), with the one cross-validated hit flagged with "*":
#      ENSG00000165644 / COMTD1 is simultaneously the #1 loading in the
#      female-Etanercept DIABLO expression panel (|loading|=0.657) AND
#      independently response-significant in script 05's genome-wide DEG
#      scan (p=0.0106) -- the same "top-loading AND independently
#      significant" convergence analysis 1 found for cg26365776/LINC01552,
#      just on the expression side here rather than methylation.

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(mixOmics)
  library(SNFtool)
  library(pheatmap)
  library(gridExtra)
  library(cowplot)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
})

out_fig <- "analyses/02_female_male_etanercept/results/figures"
FIG_DPI <- 600
FIG_WIDTH_CM <- 18

theme_frontiers <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 8.5),
    axis.title = element_text(color = "black", face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 8.5),
    legend.title = element_text(face = "bold", size = 9),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.4)
  )

cpg_ann <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv", show_col_types = FALSE) %>%
  group_by(CpG) %>%
  summarise(Gene = paste(sort(unique(na.omit(Gene))), collapse = ";"), .groups = "drop") %>%
  mutate(Gene = na_if(Gene, ""))
ensembl_to_symbol <- function(ids) {
  suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
    distinct(ENSEMBL, .keep_all = TRUE)
}
clamp_diag <- function(W) { diag(W) <- max(W[row(W) != col(W)]); W }

cat("\n===== Script 99c: Assemble Figure 1 =====\n")

## ---------------------------------------------------------------------
## Panel A -- AUROC comparison (already-written table, rebuilt as ggplot)
## ---------------------------------------------------------------------
all_methods <- read_csv("analyses/02_female_male_etanercept/results/tables/Table_AllMethods_AUROC_comparison_etanercept.csv", show_col_types = FALSE)
all_methods$method <- factor(all_methods$method, levels = rev(unique(all_methods$method)))
panel_A <- ggplot(all_methods, aes(x = auroc, y = method, color = sex)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5), size = 0.6) +
  scale_color_manual(values = c(female = "grey15", male = "grey65")) +
  labs(x = "AUROC (leave-one-out cross-validation)", y = NULL, color = "Sex") +
  theme_frontiers + theme(legend.margin = margin(t = -8))

## ---------------------------------------------------------------------
## Panel B -- concordance-NMI heatmaps, female + male
## ---------------------------------------------------------------------
conc <- read_csv("analyses/02_female_male_etanercept/results/tables/Table_SNFjoint_concordanceNMI_etanercept.csv", show_col_types = FALSE)
make_conc_grob <- function(sex_label) {
  m <- conc %>% filter(sex == sex_label) %>% select(view_row, view_col, nmi) %>%
    pivot_wider(names_from = view_col, values_from = nmi) %>% column_to_rownames("view_row") %>% as.matrix()
  pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE, number_format = "%.2f",
           color = colorRampPalette(c("white", "grey10"))(100), border_color = "white",
           fontsize = 8, fontsize_number = 8, legend = FALSE, main = sex_label, silent = TRUE)[[4]]
}
panel_B <- cowplot::plot_grid(make_conc_grob("female"), make_conc_grob("male"), ncol = 2)

## ---------------------------------------------------------------------
## Panel C -- omics-comparison, female, cropped to EXPRESSION + fused
## (expression, not methylation, is the dominant layer for Etanercept)
## ---------------------------------------------------------------------
snf_fit <- readRDS("analyses/02_female_male_etanercept/results/SNFjoint_etanercept_fit.rds")
res_f <- snf_fit$female
ord <- order(res_f$cluster_tbl$snf_cluster)
ids_short <- sub("^BIO-20-", "", res_f$cluster_tbl$patient_id[ord], ignore.case = TRUE)
ann <- data.frame(cluster = factor(res_f$cluster_tbl$snf_cluster[ord]), response = res_f$cluster_tbl$response[ord])
rownames(ann) <- ids_short
ann_colors <- list(
  cluster = setNames(grey(seq(0.75, 0.05, length.out = nlevels(ann$cluster))), levels(ann$cluster)),
  response = setNames(grey(seq(0.85, 0.15, length.out = nlevels(factor(ann$response)))), levels(factor(ann$response)))
)
## annotation_legend=FALSE on both -- pheatmap's legend grob positions
## itself at a fixed offset relative to its OWN panel and overlaps the
## neighboring panel when two such grobs sit side by side via
## cowplot::plot_grid (confirmed visually: response/cluster keys
## overlapped). The cluster/response grey levels are already keyed in
## panel B's heatmap and this figure's own caption text, so nothing is
## lost by dropping the redundant legend here.
make_omics_panel <- function(W, label) {
  Wc <- clamp_diag(W[ord, ord]); rownames(Wc) <- colnames(Wc) <- ids_short
  pheatmap(Wc, cluster_rows = FALSE, cluster_cols = FALSE, annotation_row = ann, annotation_col = ann,
           show_rownames = FALSE, show_colnames = FALSE,
           annotation_names_row = FALSE, annotation_names_col = FALSE,
           color = colorRampPalette(c("white", "grey10"))(100),
           annotation_colors = ann_colors, annotation_legend = FALSE, legend = FALSE,
           border_color = NA, fontsize = 8, main = label, silent = TRUE)[[4]]
}
panel_C <- cowplot::plot_grid(
  make_omics_panel(res_f$W_expr, "expression"),
  make_omics_panel(res_f$W_fused, "fused"),
  ncol = 2
)

## ---------------------------------------------------------------------
## Panel D -- biomarker value heatmap, female EXPRESSION, COMTD1 flagged
## ---------------------------------------------------------------------
fit_f <- readRDS("analyses/02_female_male_etanercept/results/diablo_drugsex_FEMALE_Etanercept_fit.rds")
scores_f <- read_csv("analyses/02_female_male_etanercept/results/tables/Table29b_diablo_scores_etanercept.csv", show_col_types = FALSE) %>% filter(sex == "female")
RESPONSE_GREY <- c(good = "grey80", moderate = "grey45", no = "grey10")
ids_full <- rownames(fit_f$X$expression)
ids_short_d <- sub("^BIO-20-", "", ids_full, ignore.case = TRUE)
resp <- factor(scores_f$response[match(ids_full, scores_f$patient_id)], levels = names(RESPONSE_GREY))
ann_row <- data.frame(response = resp); rownames(ann_row) <- ids_short_d
patient_ord <- order(resp)

sel <- selectVar(fit_f, comp = 1, block = "expression")$expression
feat_ids <- rownames(sel$value)
Xz <- scale(fit_f$X$expression[, feat_ids, drop = FALSE])
rownames(Xz) <- ids_short_d
Xz <- Xz[patient_ord, , drop = FALSE]
sym_tbl <- ensembl_to_symbol(feat_ids)
gene_sym <- sym_tbl$SYMBOL[match(feat_ids, sym_tbl$ENSEMBL)]
lab <- ifelse(is.na(gene_sym), feat_ids, gene_sym)
lab[feat_ids == "ENSG00000165644"] <- paste0(lab[feat_ids == "ENSG00000165644"], " *")
colnames(Xz) <- lab

panel_D_grob <- pheatmap(Xz, cluster_rows = FALSE, cluster_cols = FALSE,
                          annotation_row = ann_row, annotation_colors = list(response = RESPONSE_GREY),
                          show_rownames = FALSE, show_colnames = TRUE,
                          fontsize_col = 7, angle_col = 90,
                          color = colorRampPalette(c("white", "grey10"))(100),
                          border_color = NA, fontsize = 8, main = NA, silent = TRUE)[[4]]
panel_D <- cowplot::plot_grid(panel_D_grob)

## ---------------------------------------------------------------------
## Compose: A (full width) / B (2-up) / C (2-up) / D (full width), labeled
## ---------------------------------------------------------------------
fig1 <- cowplot::plot_grid(
  panel_A, panel_B, panel_C, panel_D,
  ncol = 1, labels = c("A", "B", "C", "D"), label_size = 14,
  rel_heights = c(1, 1.05, 1.05, 1.1)
)

out_path <- file.path(out_fig, "Figure1_composite_etanercept.jpg")
ggsave(out_path, fig1, width = FIG_WIDTH_CM, height = 30, units = "cm", dpi = FIG_DPI, bg = "white")

cat("\n=== Script 99c (assemble Figure 1) complete ===\n")
cat("Output: analyses/02_female_male_etanercept/results/figures/Figure1_composite_etanercept.jpg\n")
cat("Panel D's '*' marks ENSG00000165644 (COMTD1) -- the cross-validated hit (see ANALYSIS.md sec 3.3).\n")
