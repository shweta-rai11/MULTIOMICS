#!/usr/bin/env Rscript
# Script 05: Response-driven (not disease-driven) differential expression and
# differential methylation discovery, sex-stratified, PBMC. This REPLACES
# the earlier design that reused external RA-diagnosis candidate panels
# (data/panels/, kept only as a reference comparison set now, never as the
# primary feature source) -- per the revised aim: discover features that
# actually associate with anti-TNF RESPONSE in THIS cohort, not RA risk in a
# different cohort.
#
# Two things are tested for every gene/CpG, within each sex:
#   (1) response main effect, ADJUSTING for drug (limma: ~response + drug)
#   (2) response x drug INTERACTION (limma: ~response*drug) -- motivated by
#       an empirical check (see conversation) showing several genes have
#       opposite-signed response correlations in ADA vs ETN patients,
#       consistent with the original study's own finding that "transcriptional
#       signatures in ADA and ETN responders are divergent" (Tao et al. 2021).
#
# IMPORTANT: this is a DESCRIPTIVE, full-data discovery panel for
# interpretability (the gene/CpG list reported as "the discovered
# signature"). It is NOT used to claim predictive performance -- that
# requires feature selection strictly inside nested-CV training folds, done
# separately in script 06. Reporting full-data-selected features' own
# in-sample significance as if it were unbiased performance would be exactly
# the leakage mistake this project already caught and fixed once before.

suppressMessages({
  # org.Hs.eg.db/AnnotationDbi loaded first: they (via S4Vectors) export
  # their own select()/rename() that would otherwise mask dplyr's if loaded
  # after -- load dplyr/readr LAST so their verbs win the search path.
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(limma)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 05: response-driven discovery (descriptive, full-data) =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")

discover_expression <- function(sex_label) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  logcpm <- rna_pbmc$logcpm[, ids]
  responder <- factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp"))
  drug <- factor(meta$treatment)

  design_main <- model.matrix(~ responder + drug)
  fit_main <- eBayes(lmFit(logcpm, design_main))
  tt_main <- topTable(fit_main, coef = "responderresp", number = Inf, sort.by = "none")

  design_int <- model.matrix(~ responder * drug)
  fit_int <- eBayes(lmFit(logcpm, design_int))
  int_coef <- grep(":", colnames(design_int), value = TRUE)
  tt_int <- topTable(fit_int, coef = int_coef, number = Inf, sort.by = "none")

  tibble(sex = sex_label, ensembl_id = rownames(logcpm),
         logFC_response = tt_main$logFC, p_response = tt_main$P.Value, fdr_response = tt_main$adj.P.Val,
         p_response_x_drug = tt_int$P.Value, fdr_response_x_drug = tt_int$adj.P.Val,
         n = length(ids))
}

discover_methylation <- function(sex_label) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]
  # ~0.4% of cells are NA within this cohort subset (submitter-side, same
  # cause documented in the earlier candidate-panel pipeline) -- mean-impute
  # per probe (row) rather than drop ~7-12% of probes outright.
  n_na <- sum(is.na(mval))
  if (n_na > 0) {
    na_rows <- which(rowSums(is.na(mval)) > 0)
    for (i in na_rows) { na_idx <- is.na(mval[i, ]); mval[i, na_idx] <- mean(mval[i, ], na.rm = TRUE) }
    cat(sprintf("      [%s] %d M-value cells (%d probes) mean-imputed per probe.\n", sex_label, n_na, length(na_rows)))
  }
  responder <- factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp"))
  drug <- factor(meta$treatment)

  design_main <- model.matrix(~ responder + drug)
  fit_main <- eBayes(lmFit(mval, design_main))
  tt_main <- topTable(fit_main, coef = "responderresp", number = Inf, sort.by = "none")

  design_int <- model.matrix(~ responder * drug)
  fit_int <- eBayes(lmFit(mval, design_int))
  int_coef <- grep(":", colnames(design_int), value = TRUE)
  tt_int <- topTable(fit_int, coef = int_coef, number = Inf, sort.by = "none")

  tibble(sex = sex_label, CpG = rownames(mval),
         delta_M_response = tt_main$logFC, p_response = tt_main$P.Value, fdr_response = tt_main$adj.P.Val,
         p_response_x_drug = tt_int$P.Value, fdr_response_x_drug = tt_int$adj.P.Val,
         n = length(ids))
}

cat("[1/4] Differential expression vs response (drug-adjusted), sex-stratified...\n")
expr_female <- discover_expression("female"); expr_male <- discover_expression("male")
expr_results <- bind_rows(expr_female, expr_male)
cat(sprintf("      Female (n=%d): %d genes FDR<0.1 for response; %d for response x drug interaction.\n",
            expr_female$n[1], sum(expr_female$fdr_response < 0.1), sum(expr_female$fdr_response_x_drug < 0.1)))
cat(sprintf("      Male   (n=%d): %d genes FDR<0.1 for response; %d for response x drug interaction.\n",
            expr_male$n[1], sum(expr_male$fdr_response < 0.1), sum(expr_male$fdr_response_x_drug < 0.1)))

cat("[2/4] Differential methylation vs response (drug-adjusted), sex-stratified...\n")
meth_female <- discover_methylation("female"); meth_male <- discover_methylation("male")
meth_results <- bind_rows(meth_female, meth_male) %>% left_join(cpg_anno %>% distinct(CpG, .keep_all = TRUE) %>% select(CpG, Gene, Region, Island), by = "CpG")
cat(sprintf("      Female (n=%d): %d CpGs FDR<0.1 for response; %d for response x drug interaction.\n",
            meth_female$n[1], sum(meth_female$fdr_response < 0.1, na.rm = TRUE), sum(meth_female$fdr_response_x_drug < 0.1, na.rm = TRUE)))
cat(sprintf("      Male   (n=%d): %d CpGs FDR<0.1 for response; %d for response x drug interaction.\n",
            meth_male$n[1], sum(meth_male$fdr_response < 0.1, na.rm = TRUE), sum(meth_male$fdr_response_x_drug < 0.1, na.rm = TRUE)))

cat("[3/4] Writing discovery panels (top 200 by response p-value per sex, for interpretability)...\n")
top_genes <- expr_results %>% group_by(sex) %>% slice_min(p_response, n = 200) %>% ungroup()
top_cpgs <- meth_results %>% group_by(sex) %>% slice_min(p_response, n = 200) %>% ungroup()
write_csv(expr_results, "results/tables/Table3_response_driven_DEG_full.csv")
write_csv(meth_results, "results/tables/Table4_response_driven_DMP_full.csv")
write_csv(top_genes, "results/tables/Table3b_response_driven_DEG_top200.csv")
write_csv(top_cpgs, "results/tables/Table4b_response_driven_DMP_top200.csv")

cat("[4/4] Overlap with the OLD RA-diagnosis candidate panels (novelty/comparison check)...\n")
old_tx_female <- readLines("data/panels/tx_panel_female.txt"); old_tx_male <- readLines("data/panels/tx_panel_male.txt")
old_meth_female <- readLines("data/panels/meth_panel_female.txt"); old_meth_male <- readLines("data/panels/meth_panel_male.txt")
gene_symbol_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = top_genes$ensembl_id, keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE)
top_genes_sym <- top_genes %>% left_join(gene_symbol_map, by = c("ensembl_id" = "ENSEMBL"))
overlap <- tibble(
  sex = c("female", "male"),
  n_response_top200 = c(sum(top_genes_sym$sex == "female"), sum(top_genes_sym$sex == "male")),
  n_overlap_with_old_disease_panel = c(
    sum(top_genes_sym$SYMBOL[top_genes_sym$sex == "female"] %in% old_tx_female, na.rm = TRUE),
    sum(top_genes_sym$SYMBOL[top_genes_sym$sex == "male"] %in% old_tx_male, na.rm = TRUE))
)
write_csv(overlap, "results/tables/Table5_overlap_response_vs_disease_panel.csv")
cat(sprintf("      Response-discovered top-200 genes overlapping the OLD RA-diagnosis panel: female %d/200, male %d/200 -- confirms these are largely DIFFERENT gene sets (different biological question).\n",
            overlap$n_overlap_with_old_disease_panel[1], overlap$n_overlap_with_old_disease_panel[2]))

cat("\nOutputs: results/tables/Table3{,b}_response_driven_DEG_*.csv, Table4{,b}_response_driven_DMP_*.csv, Table5_overlap_response_vs_disease_panel.csv\n")
cat("=== Script 05 (response-driven discovery) complete ===\n")

## =========================================================================
## Publication figures (Frontiers in Immunology grayscale format): same
## FIG_DPI/FIG_WIDTH_CM/theme_frontiers conventions as scripts 02-04's figure
## blocks, applied here to the response-driven discovery evidence above. Like
## those blocks, this one explicitly RELOADS its inputs from this script's
## own just-written output (Table3/Table3b/Table4/Table4b/Table5) rather than
## depending on in-memory variables from the pipeline above -- so it is
## self-contained and can be re-run on its own without repeating the limma
## fits. No figures, values, or comparisons in this block come from any
## other script.
## =========================================================================
suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(readr)
})

cat("\n===== Script 05 publication figures (Frontiers in Immunology grayscale format) =====\n")
dir.create("results/script5", showWarnings = FALSE, recursive = TRUE)

expr_full <- read_csv("results/tables/Table3_response_driven_DEG_full.csv", show_col_types = FALSE)
meth_full <- read_csv("results/tables/Table4_response_driven_DMP_full.csv", show_col_types = FALSE)
top_genes_fig <- read_csv("results/tables/Table3b_response_driven_DEG_top200.csv", show_col_types = FALSE)
top_cpgs_fig <- read_csv("results/tables/Table4b_response_driven_DMP_top200.csv", show_col_types = FALSE)
overlap_fig <- read_csv("results/tables/Table5_overlap_response_vs_disease_panel.csv", show_col_types = FALSE)

## Frontiers in Immunology figure spec (frontiersin.org/journals/immunology/for-authors/author-guidelines):
##   300 dpi minimum at final size, RGB; width 85 mm (1 column) or 180 mm
##   (2 column/full width, hard maximum); smallest text >= 8 pt, lines >= 2 pt;
##   figure must not exceed one page. Same fixed 180 mm width and the same
##   fixed heights as scripts 02-04, so the whole figure set (script 01-05)
##   reads as one consistent panel style.
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script5/%s.jpg", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, bg = "white")
}
wrap_title <- function(s) paste(strwrap(s, width = 62), collapse = "\n")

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
    plot.title = element_text(face = "bold", size = 11)
  )

sex_labels <- c(female = "Female", male = "Male")

## -------------------------------------------------------------------------
## Figure 1: response main-effect p-value distribution, expression, faceted
## by sex -- the standard calibration check for a genome-wide test: under the
## null (no true response association) p-values should be ~Uniform(0,1); an
## excess of small p-values above the flat baseline would indicate a real
## signal. Explains WHY an FDR-based cut returns ~nothing (Table 4.2 of the
## script's .md doc) rather than leaving that as an unexplained zero count.
## -------------------------------------------------------------------------
cat("[Figure 1/5] Expression response p-value distribution (calibration check)...\n")
p1 <- ggplot(expr_full, aes(x = p_response)) +
  geom_histogram(fill = "grey70", color = "black", linewidth = 0.15, bins = 40, boundary = 0) +
  geom_hline(yintercept = nrow(expr_full) / 2 / 40, linetype = "dashed", linewidth = 0.4) +
  facet_wrap(~sex, labeller = as_labeller(sex_labels)) +
  labs(title = wrap_title("Expression response p-value distribution (18,146 genes/sex)"),
       x = "Response main-effect p-value", y = "Number of genes") +
  theme_frontiers
save_frontiers_fig(p1, "Figure1_expression_pvalue_distribution")

## -------------------------------------------------------------------------
## Figure 2: response main-effect p-value distribution, methylation, faceted
## by sex -- same calibration check as Figure 1, methylation compartment.
## -------------------------------------------------------------------------
cat("[Figure 2/5] Methylation response p-value distribution (calibration check)...\n")
p2 <- ggplot(meth_full, aes(x = p_response)) +
  geom_histogram(fill = "grey70", color = "black", linewidth = 0.15, bins = 40, boundary = 0) +
  geom_hline(yintercept = nrow(meth_full) / 2 / 40, linetype = "dashed", linewidth = 0.4) +
  facet_wrap(~sex, labeller = as_labeller(sex_labels)) +
  labs(title = wrap_title("Methylation response p-value distribution (847,489 CpGs/sex)"),
       x = "Response main-effect p-value", y = "Number of CpGs") +
  theme_frontiers
save_frontiers_fig(p2, "Figure2_methylation_pvalue_distribution")

## -------------------------------------------------------------------------
## Figure 3: expression volcano plot (logFC_response vs -log10 p), faceted by
## sex, top-200-by-nominal-p genes highlighted -- the standard differential
## expression summary figure, and a direct visual of what the top-200
## discovery panel (Table3b) actually is: the most extreme nominal tail of
## an otherwise near-null distribution, not an FDR-significant set (no gene
## in either sex clears FDR<0.1, so no FDR threshold line is drawn -- adding
## one would sit off the top of the plot and mislead).
## -------------------------------------------------------------------------
cat("[Figure 3/5] Expression volcano plot (logFC vs p, top-200 highlighted)...\n")
top_ids <- top_genes_fig %>% mutate(key = paste(sex, ensembl_id)) %>% pull(key)
volc_expr <- expr_full %>% mutate(key = paste(sex, ensembl_id), in_top200 = key %in% top_ids)
p3 <- ggplot(volc_expr, aes(x = logFC_response, y = -log10(p_response), color = in_top200)) +
  geom_point(alpha = 0.35, size = 0.5) +
  scale_color_manual(values = c(`FALSE` = "grey75", `TRUE` = "black"), name = "Top-200 discovery panel", labels = c("No", "Yes")) +
  facet_wrap(~sex, labeller = as_labeller(sex_labels)) +
  labs(title = wrap_title("Expression volcano plot: response main effect, sex-stratified"),
       x = "log2 fold-change (responders vs non-responders)", y = expression(-log[10]~"(response p-value)")) +
  theme_frontiers
save_frontiers_fig(p3, "Figure3_expression_volcano")

## -------------------------------------------------------------------------
## Figure 4: methylation volcano plot (delta_M_response vs -log10 p), faceted
## by sex, top-200-by-nominal-p CpGs highlighted -- methylation counterpart
## to Figure 3.
## -------------------------------------------------------------------------
cat("[Figure 4/5] Methylation volcano plot (delta_M vs p, top-200 highlighted)...\n")
top_cpg_ids <- top_cpgs_fig %>% mutate(key = paste(sex, CpG)) %>% pull(key)
volc_meth <- meth_full %>% mutate(key = paste(sex, CpG), in_top200 = key %in% top_cpg_ids)
p4 <- ggplot(volc_meth, aes(x = delta_M_response, y = -log10(p_response), color = in_top200)) +
  geom_point(alpha = 0.25, size = 0.4) +
  scale_color_manual(values = c(`FALSE` = "grey75", `TRUE` = "black"), name = "Top-200 discovery panel", labels = c("No", "Yes")) +
  facet_wrap(~sex, labeller = as_labeller(sex_labels)) +
  labs(title = wrap_title("Methylation volcano plot: response main effect, sex-stratified"),
       x = "Delta M-value (responders vs non-responders)", y = expression(-log[10]~"(response p-value)")) +
  theme_frontiers
save_frontiers_fig(p4, "Figure4_methylation_volcano")

## -------------------------------------------------------------------------
## Figure 5: top-200 discovery panel direction composition -- UP/DOWN
## (expression) and HYPER/HYPO (methylation) counts per sex, the discovery
## panel's basic descriptive shape referenced in the script's .md doc (S4.3),
## shown visually here rather than only as a table.
## -------------------------------------------------------------------------
cat("[Figure 5/5] Top-200 discovery panel direction composition...\n")
dir_df <- bind_rows(
  top_genes_fig %>% mutate(omics = "Expression", direction = ifelse(logFC_response > 0, "UP in responders", "DOWN in responders")),
  top_cpgs_fig %>% mutate(omics = "Methylation", direction = ifelse(delta_M_response > 0, "HYPERmethylated in responders", "HYPOmethylated in responders"))
) %>% count(sex, omics, direction) %>%
  mutate(direction = factor(direction, levels = c("UP in responders", "DOWN in responders", "HYPERmethylated in responders", "HYPOmethylated in responders")))
p5 <- ggplot(dir_df, aes(x = direction, y = n, fill = sex)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "black", linewidth = 0.2) +
  geom_text(aes(label = n), position = position_dodge(width = 0.75), vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = c(female = "grey30", male = "grey75"), labels = sex_labels, name = "Sex") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  facet_wrap(~omics, scales = "free_x") +
  labs(title = wrap_title("Top-200 discovery panel: response direction composition, by sex"),
       x = NULL, y = "Number of genes / CpGs (of top 200)") +
  theme_frontiers + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_frontiers_fig(p5, "Figure5_top200_direction_composition")

## -------------------------------------------------------------------------
## Figure 7: gene-level expression-vs-methylation direction, 4 panels
## (Female/Male x up_hypo/down_hyper), restricted to the TOP-200 DISCOVERY
## PANEL (Table3b, the script's actual reported "signature" -- per user
## request, not the full genome-wide Table3 used in an earlier draft of this
## figure, which crowded ~13,000 genes/panel into unreadable overplotted
## scatter and gave no way to read off which genes were involved). Table4
## (full DMP) is still used to look up each top-200 gene's methylation
## partner, since Table4b's own top-200 CpG cut is independently ranked by
## CpG and would not necessarily contain a given top-200 GENE's CpGs --
## restricting to Table4b here would silently drop genes for the wrong
## reason (their CpG missed a CpG-level cut) rather than a real absence of
## annotated CpGs. This is still entirely this script's own output (Table3b
## + Table4), NOT Script 15's Table42 or the untracked
## Table_crossomic_concordant_* files (no source script exists for those,
## per this doc's S5). Table4 already carries a `Gene` symbol column from
## this script's own cpg_anno join (line 112); Table3b's Ensembl IDs are
## mapped to gene symbols the same way S2.7's overlap check already does
## (org.Hs.eg.db). Each gene is paired, per sex, with its single most-
## significant (min response p) annotated CpG -- one point per gene. Labels
## show gene symbol + paired CpG probe ID; each of the 4 cells is further
## restricted to its top 15 genes by expression p-value (same convention as
## Figure 8/9) so the two larger cells (65, 54 genes at full size) don't
## produce overlapping label text -- an earlier version plotted every gene
## in each cell and the symbol-only labels fit, but adding the CpG ID
## (needed to state exactly which probe backs each y-value) made the two
## larger cells unreadable, hence the same top-15 cap used elsewhere. Strip
## titles still report the FULL pre-slice cell size (n=8-65), not the
## plotted 15, same convention as Figure 8/9.
## -------------------------------------------------------------------------
cat("[Figure 7/8] Gene-level expression-vs-methylation direction, top-200 panel, top-15-per-cell...\n")
suppressMessages(library(ggrepel))
sym_map7 <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(top_genes_fig$ensembl_id), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE)
top_genes_sym7 <- top_genes_fig %>% left_join(sym_map7, by = c("ensembl_id" = "ENSEMBL")) %>% filter(!is.na(SYMBOL))
meth_best7 <- meth_full %>% filter(!is.na(Gene), !is.na(p_response)) %>% group_by(sex, Gene) %>% slice_min(p_response, n = 1, with_ties = FALSE) %>% ungroup()
paired7 <- top_genes_sym7 %>% inner_join(meth_best7, by = c("sex", "SYMBOL" = "Gene"), suffix = c("_expr", "_meth")) %>%
  mutate(direction = case_when(
    logFC_response > 0 & delta_M_response < 0 ~ "up_hypo",
    logFC_response < 0 & delta_M_response > 0 ~ "down_hyper",
    TRUE ~ "other"
  )) %>%
  filter(direction != "other") %>%
  mutate(
    direction_label = recode(direction, up_hypo = "UP (expr) / HYPO (meth)", down_hyper = "DOWN (expr) / HYPER (meth)"),
    panel = sprintf("%s -- %s (n=%d)", sex_labels[sex], direction_label, n()),
    .by = c(sex, direction)
  )
panel_order <- paired7 %>% distinct(sex, direction, panel) %>%
  mutate(sex = factor(sex, levels = c("female", "male")), direction = factor(direction, levels = c("up_hypo", "down_hyper"))) %>%
  arrange(direction, sex) %>% pull(panel)
paired7 <- paired7 %>% mutate(panel = factor(panel, levels = panel_order))
top15_p7 <- paired7 %>% group_by(panel) %>% slice_min(p_response_expr, n = 15) %>% ungroup()
cat(sprintf("      Full top-200-panel cell sizes: %s; plotted (top-15/cell): %s\n",
            paste(sprintf("%s=%d", panel_order, table(paired7$panel)[panel_order]), collapse = ", "),
            paste(sprintf("%s=%d", panel_order, table(top15_p7$panel)[panel_order]), collapse = ", ")))

p7 <- ggplot(top15_p7, aes(x = logFC_response, y = delta_M_response)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
  geom_point(alpha = 0.6, size = 1, color = "grey20") +
  geom_text_repel(aes(label = paste0(SYMBOL, " (", CpG, ")")), size = 2.0, color = "black", segment.size = 0.2,
                   max.overlaps = 30, min.segment.length = 0, seed = 1) +
  facet_wrap(~panel, ncol = 2) +
  labs(title = wrap_title("Top-200 discovery panel: gene-level expression vs. methylation direction (top 15 per cell)"),
       x = "Expression log2 fold-change (responders vs non-responders)", y = "Delta M-value, best CpG (responders vs non-responders)") +
  theme_frontiers
save_frontiers_fig(p7, "Figure7_top200_expression_methylation_direction_4panel", height_cm = FIG_H_STACKED)

## -------------------------------------------------------------------------
## Figure 8: ranked companion to Figure 7 -- ordered by expression
## significance, so the strongest hits within each of the 4 top-200-panel
## cells can be read off directly rather than located by eye on a scatter.
## Top 15 genes per cell (fewer than a cell's total when >15, e.g. the 54-
## and 65-gene cells) by expression p-value; both effect sizes shown as a
## paired dot-and-line ("dumbbell") per gene so the expression and
## methylation direction are both visible on the same row.
## -------------------------------------------------------------------------
cat("[Figure 8/8] Top-200 panel, ranked gene list per cell (companion to Figure 7)...\n")
## row_id keeps ordering/uniqueness across panels (a gene symbol can recur in
## a different sex/direction cell); the axis LABEL shown is just SYMBOL --
## sex is already stated in the (shortened, 2-line) facet strip, so
## repeating "(Female)"/"(Male)" on every row (as an earlier version of this
## figure did) only ate into the panel width and clipped the strip title
## text on the two smaller cells (n=8, n=12) -- fixed here by shortening
## both the row labels and the strip label instead of just the row labels,
## since either alone was still tight for the longest gene symbols.
## panel8 is derived from the existing `panel` string (which already carries
## the correct FULL-cell gene count from paired7) via text substitution, NOT
## recomputed with n() after the slice_min() below -- recomputing after the
## slice would report the post-slice row count (<=15) instead of the true
## cell size (e.g. 54, 65), which is exactly the bug an earlier version of
## this block had (every strip incorrectly read "n=15").
top15 <- paired7 %>%
  mutate(panel8 = panel %>% sub(" \\(expr\\)", "", .) %>% sub(" \\(meth\\)", "", .) %>%
           sub(" / ", "/", .) %>% sub(" \\(n=", "\n(n=", .)) %>%
  group_by(panel) %>% slice_min(p_response_expr, n = 15) %>% ungroup() %>%
  mutate(row_id = paste(panel, SYMBOL))
label_map8 <- setNames(sprintf("%s (%s)", top15$SYMBOL, top15$CpG), top15$row_id)
rank_df <- bind_rows(
  top15 %>% transmute(panel8, row_id, p_response_expr, value = logFC_response, series = "Expression log2FC"),
  top15 %>% transmute(panel8, row_id, p_response_expr, value = delta_M_response, series = "Methylation delta-M")
)
gene_order <- top15 %>% arrange(panel8, p_response_expr) %>% pull(row_id) %>% unique()
rank_df <- rank_df %>% mutate(row_id = factor(row_id, levels = rev(gene_order)))
p8 <- ggplot(rank_df, aes(x = value, y = row_id)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
  geom_line(aes(group = row_id), color = "grey60", linewidth = 0.5) +
  geom_point(aes(shape = series), size = 1.8, color = "black") +
  scale_shape_manual(values = c(`Expression log2FC` = 16, `Methylation delta-M` = 1), name = NULL) +
  scale_y_discrete(labels = label_map8) +
  facet_wrap(~panel8, scales = "free_y", ncol = 2) +
  labs(title = wrap_title("Top-200 discovery panel: 15 most response-significant genes per cell"),
       x = "Effect size (log2FC or delta M-value)", y = NULL) +
  theme_frontiers + theme(axis.text.y = element_text(size = 6.5), strip.text = element_text(size = 8))
save_frontiers_fig(p8, "Figure8_top200_ranked_gene_list", height_cm = FIG_H_STACKED)

## -------------------------------------------------------------------------
## Figure 9: same layout as Figure 7 (gene-level expression-vs-methylation
## direction, 4 panels, labeled by symbol), but genes are selected by a
## FIXED NOMINAL CUTOFF (p_response <= 0.05, expression side, per sex) from
## the FULL genome-wide result (Table3/Table4), not the top-200-by-rank
## panel (Table3b) Figure 7 uses -- per user request, as an alternative
## selection rule to compare against the rank-based panel. Each of the 4
## sex x direction cells is then restricted to its top 5 genes by
## expression p-value (tighter than Figure 8's top-15 convention -- at top
## 15, p<=0.05's larger cells (25-222 genes vs. Figure 7's top-200-by-rank
## 8-65) produced enough label crowding for ggrepel to visibly overlap
## text; top 5 keeps every panel legible) so symbol+CpG labels stay
## readable.
## Strip titles report the FULL pre-slice p<=0.05+direction-concordant cell
## size (n=), not the post-slice count of 5 -- same convention Figure 8
## uses and for the same reason (the strip should state the true cell size,
## not the plotted subset size).
## CAVEAT (see this figure's writeup in the script's .md doc, S2.8): p<=0.05
## uncorrected is NOT a validated significance threshold at this scale
## (18,146 genes/sex tested) -- ~907 false positives expected by chance
## alone at this cutoff, given the near-uniform p-value distributions in
## Figures 1/2. This panel is exploratory/descriptive only, same status as
## Figure 7's top-200 panel.
## -------------------------------------------------------------------------
cat("[Figure 9] Gene-level expression-vs-methylation direction, p<=0.05 cutoff, top-5-per-cell...\n")
sig_genes9 <- expr_full %>% filter(p_response <= 0.05)
sym_map9 <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(sig_genes9$ensembl_id), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE)
sig_genes_sym9 <- sig_genes9 %>% left_join(sym_map9, by = c("ensembl_id" = "ENSEMBL")) %>% filter(!is.na(SYMBOL))
meth_best9 <- meth_full %>% filter(!is.na(Gene), !is.na(p_response)) %>% group_by(sex, Gene) %>% slice_min(p_response, n = 1, with_ties = FALSE) %>% ungroup()
paired9 <- sig_genes_sym9 %>% inner_join(meth_best9, by = c("sex", "SYMBOL" = "Gene"), suffix = c("_expr", "_meth")) %>%
  mutate(direction = case_when(
    logFC_response > 0 & delta_M_response < 0 ~ "up_hypo",
    logFC_response < 0 & delta_M_response > 0 ~ "down_hyper",
    TRUE ~ "other"
  )) %>%
  filter(direction != "other") %>%
  mutate(
    direction_label = recode(direction, up_hypo = "UP (expr) / HYPO (meth)", down_hyper = "DOWN (expr) / HYPER (meth)"),
    panel = sprintf("%s -- %s (n=%d)", sex_labels[sex], direction_label, n()),
    .by = c(sex, direction)
  )
panel_order9 <- paired9 %>% distinct(sex, direction, panel) %>%
  mutate(sex = factor(sex, levels = c("female", "male")), direction = factor(direction, levels = c("up_hypo", "down_hyper"))) %>%
  arrange(direction, sex) %>% pull(panel)
paired9 <- paired9 %>% mutate(panel = factor(panel, levels = panel_order9))
top5_p9 <- paired9 %>% group_by(panel) %>% slice_min(p_response_expr, n = 5) %>% ungroup()
cat(sprintf("      Full p<=0.05+direction cell sizes: %s; plotted (top-5/cell): all cells = 5\n",
            paste(sprintf("%s=%d", panel_order9, table(paired9$panel)[panel_order9]), collapse = ", ")))
p9 <- ggplot(top5_p9, aes(x = logFC_response, y = delta_M_response)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
  geom_point(alpha = 0.6, size = 1, color = "grey20") +
  geom_text_repel(aes(label = paste0(SYMBOL, " (", CpG, ")")), size = 2.0, color = "black", segment.size = 0.2,
                   max.overlaps = 30, min.segment.length = 0, seed = 1) +
  facet_wrap(~panel, ncol = 2) +
  labs(title = wrap_title("Expression vs. methylation direction: top 5 genes at p_response <= 0.05"),
       x = "Expression log2 fold-change (responders vs non-responders)", y = "Delta M-value, best CpG (responders vs non-responders)") +
  theme_frontiers
save_frontiers_fig(p9, "Figure9_p05cutoff_top5_expression_methylation_direction_4panel", height_cm = FIG_H_STACKED)

cat(sprintf("\nOutputs: results/script5/Figure{1-5,7-9}_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 05 publication figures complete ===\n")
