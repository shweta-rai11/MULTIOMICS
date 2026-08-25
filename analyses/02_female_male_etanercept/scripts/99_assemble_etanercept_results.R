#!/usr/bin/env Rscript
# Script 99: Assemble this analysis folder's self-contained results/ --
# filters the Etanercept rows out of scripts 07/08/13's shared repo-root
# outputs (those scripts fit BOTH drugs/all six items in one execution, per
# the project's shared-script convention -- see README.md), copies the two
# Etanercept DIABLO fits, builds a single cross-method AUROC comparison
# table + figure, and regenerates the standard mixOmics DIABLO descriptive
# panels (plotIndiv/plotLoadings/plotDiablo) for the female- and
# male-Etanercept fits. Purely a reporting/assembly step -- fits nothing
# new, changes no upstream result. Run AFTER 07, 08, 13 (and 07c).

suppressMessages({
  # org.Hs.eg.db/AnnotationDbi and mixOmics (via MASS) each export their own
  # select()/rename() that would mask dplyr's if loaded after -- load them
  # first so dplyr/readr/tidyr's verbs win the search path (same ordering
  # discipline used in script 07c and the project's script 05).
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(mixOmics)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(dplyr)
  library(readr)
  library(tidyr)
})

## Ensembl -> gene symbol and CpG -> gene/region lookups, needed so
## plotLoadings' bars are labeled by gene name / CpG+gene rather than bare
## database IDs (same sources as script 07c's ensembl_to_symbol and script
## 99b's cpg_ann; duplicated here, not sourced from 99b, so this script
## still runs standalone if 99b hasn't been run yet).
ensembl_to_symbol <- function(ids) {
  suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = "SYMBOL")
  ) %>% distinct(ENSEMBL, .keep_all = TRUE)
}
cpg_ann <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv", show_col_types = FALSE) %>%
  group_by(CpG) %>%
  summarise(Gene = paste(sort(unique(na.omit(Gene))), collapse = ";"), .groups = "drop") %>%
  mutate(Gene = na_if(Gene, ""))

out_tab <- "analyses/02_female_male_etanercept/results/tables"
out_fig <- "analyses/02_female_male_etanercept/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 99: Assemble female/male-Etanercept results =====\n")

## ---------------------------------------------------------------------
## Filter each shared script's repo-root output down to Etanercept rows
## ---------------------------------------------------------------------
snf   <- read_csv("results/tables/Table22_snf_integration_performance.csv", show_col_types = FALSE)  # already Etanercept-only (script 07's own output filename, no "b" suffix -- that's analysis 1's Adalimumab mirror)
diablo_perf   <- read_csv("results/tables/Table29_diablo_drugsex_performance.csv", show_col_types = FALSE) %>% filter(drug == "Etanercept")
diablo_scores <- read_csv("results/tables/Table29b_diablo_drugsex_scores.csv",    show_col_types = FALSE) %>% filter(drug == "Etanercept")
diablo_panel  <- read_csv("results/tables/Table30_diablo_drugsex_panel.csv",     show_col_types = FALSE) %>% filter(drug == "Etanercept")
rf_perf12   <- read_csv("results/tables/Table37_rf_drugsex_performance.csv", show_col_types = FALSE) %>% filter(drug == "Etanercept")
rf_scores12 <- read_csv("results/tables/Table37b_rf_drugsex_scores.csv",     show_col_types = FALSE) %>% filter(drug == "Etanercept")
rf_perf34   <- read_csv("results/tables/Table38_rf_single_omics_sexpooled_performance.csv", show_col_types = FALSE) %>% filter(drug == "Etanercept")
rf_perf56   <- read_csv("results/tables/Table39_rf_response_sexstratified_performance.csv", show_col_types = FALSE)  # pooled across BOTH drugs -- contextual only, not Etanercept-specific

write_csv(snf,           file.path(out_tab, "Table22_snf_performance_etanercept.csv"))
write_csv(diablo_perf,   file.path(out_tab, "Table29_diablo_performance_etanercept.csv"))
write_csv(diablo_scores, file.path(out_tab, "Table29b_diablo_scores_etanercept.csv"))
write_csv(diablo_panel,  file.path(out_tab, "Table30_diablo_panel_etanercept.csv"))
write_csv(rf_perf12,     file.path(out_tab, "Table37_rf_performance_etanercept.csv"))
write_csv(rf_scores12,   file.path(out_tab, "Table37b_rf_scores_etanercept.csv"))
write_csv(rf_perf34,     file.path(out_tab, "Table38_rf_singleomics_performance_etanercept.csv"))
write_csv(rf_perf56,     file.path(out_tab, "Table39_rf_response_sexstratified_context_bothdrugs.csv"))

## ---------------------------------------------------------------------
## Copy the two Etanercept DIABLO fits (needed for the descriptive panels
## below, and for anyone re-loading the model directly).
## ---------------------------------------------------------------------
file.copy("results/diablo_drugsex_FEMALE_Etanercept_fit.rds",
          file.path(dirname(out_tab), "diablo_drugsex_FEMALE_Etanercept_fit.rds"), overwrite = TRUE)
file.copy("results/diablo_drugsex_MALE_Etanercept_fit.rds",
          file.path(dirname(out_tab), "diablo_drugsex_MALE_Etanercept_fit.rds"), overwrite = TRUE)

## ---------------------------------------------------------------------
## Cross-method AUROC comparison, female/male-Etanercept: SNF (both
## feature-selection variants) + DIABLO + RF, one table, one figure.
##
## Figures below use Frontiers in Immunology grayscale format -- same
## FIG_DPI/FIG_WIDTH_CM/theme_frontiers conventions as
## analyses/data_preparation's scripts 02-06 and this folder's own script
## 07c: 600 dpi, RGB, 180 mm hard-max width, grayscale only, no in-plot
## titles (captions live in the manuscript text / ANALYSIS.md, not on the
## figure itself).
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

all_methods <- bind_rows(
  snf %>% transmute(sex, method = paste0("SNF (", variant, ")"), auroc, ci_lo, ci_hi, n, excludes_chance),
  diablo_perf %>% transmute(sex, method = "DIABLO", auroc, ci_lo, ci_hi, n, excludes_chance),
  rf_perf12 %>% transmute(sex, method = "Random Forest", auroc, ci_lo, ci_hi, n, excludes_chance)
) %>% arrange(sex, method)
write_csv(all_methods, file.path(out_tab, "Table_AllMethods_AUROC_comparison_etanercept.csv"))
cat("\n=== All-methods AUROC comparison, female/male-Etanercept ===\n"); print(all_methods, n = Inf)

all_methods$method <- factor(all_methods$method, levels = rev(unique(all_methods$method)))
p <- ggplot(all_methods, aes(x = auroc, y = method, color = sex)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5), size = 0.7) +
  scale_color_manual(values = c(female = "grey15", male = "grey65")) +
  labs(x = "AUROC (leave-one-out cross-validation)", y = NULL, color = "Sex") +
  theme_frontiers
save_frontiers_fig(p, file.path(out_fig, "Fig_AllMethods_AUROC_comparison_etanercept.jpg"), height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM)

## ---------------------------------------------------------------------
## Standard mixOmics DIABLO descriptive panels (full-cohort fit, not LOOCV
## -- same descriptive-only fits script 08 already saved), for female and
## male Etanercept. Grayscale via col/col.per.group/legend.color (outcome
## order matches co$responder's factor levels, c("non","resp")); no
## title= passed to any panel (mixOmics defaults to no title when omitted).
## ---------------------------------------------------------------------
OUTCOME_GREY <- c(non = "grey70", resp = "grey15")

plot_diablo_panels <- function(fit, sex_label) {
  tag <- toupper(sex_label)

  jpeg(file.path(out_fig, sprintf("Fig_DIABLO_plotDiablo_%s_etanercept.jpg", tag)),
       width = FIG_SQ + 2, height = FIG_SQ + 2, units = "cm", res = FIG_DPI, quality = 100)
  tryCatch(plotDiablo(fit, ncomp = 1, col.per.group = unname(OUTCOME_GREY)),
           error = function(e) cat(sprintf("  [skip plotDiablo %s: %s]\n", tag, conditionMessage(e))))
  dev.off()

  ## mixOmics' own plotIndiv(ind.names=TRUE, the default) prints every
  ## patient ID as plain (non-repelled) text at its point -- with 29
  ## female (or 13 male) patients in a small ordination space these labels
  ## collide into an illegible smear; ind.names=FALSE removes them
  ## entirely, losing per-patient traceability and % explained variance.
  ## Rebuild the same per-block component-score scatter directly from the
  ## fit object instead, so all three can be added properly: patient IDs
  ## via ggrepel (labels repel apart instead of overlapping), the real
  ## 3-level response (good/moderate/no, joined from Table29b -- fit$Y is
  ## binarized to non/resp and would throw away that resolution), and each
  ## block's actual %-explained-variance in its facet strip.
  plot_indiv_detailed <- function(fit, sex_label, scores_tbl, path) {
    blocks <- setdiff(names(fit$variates), "Y")
    pev <- fit$prop_expl_var
    df <- bind_rows(lapply(blocks, function(blk) {
      v <- fit$variates[[blk]]
      strip_label <- sprintf("%s (comp1: %.1f%% / comp2: %.1f%% expl. var)",
                              blk, 100 * pev[[blk]]["comp1"], 100 * pev[[blk]]["comp2"])
      tibble(patient_id = rownames(v), block = blk, strip = strip_label, comp1 = v[, 1], comp2 = v[, 2])
    })) %>%
      left_join(scores_tbl %>% select(patient_id, response), by = "patient_id") %>%
      mutate(response = factor(response, levels = c("good", "moderate", "no")))

    p <- ggplot(df, aes(comp1, comp2, color = response)) +
      stat_ellipse(aes(group = response), level = 0.95, linewidth = 0.4, show.legend = FALSE) +
      geom_point(size = 2.2) +
      ggrepel::geom_text_repel(aes(label = sub("^BIO-20-", "", patient_id, ignore.case = TRUE)),
                                size = 2.2, color = "black", max.overlaps = Inf,
                                segment.size = 0.2, seed = 1) +
      facet_wrap(~strip, scales = "free") +
      scale_color_grey(start = 0.75, end = 0.05, name = "Response") +
      labs(x = "Component 1", y = "Component 2") +
      theme_frontiers
    save_frontiers_fig(p, path, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM)
  }
  plot_indiv_detailed(fit, sex_label, diablo_scores %>% filter(sex == sex_label),
                      file.path(out_fig, sprintf("Fig_DIABLO_plotIndiv_%s_etanercept.jpg", tag)))

  ## plotLoadings' name.var must be a vector the same length AND order as
  ## colnames(fit$X[[block]]) -- the block's FULL input feature set (50
  ## genes / 100 CpGs here), not just the smaller sparse-selected subset
  ## the bars actually display; mixOmics indexes into it internally
  ## (get.loadings.ndisplay) after picking which features to show. Without
  ## this, bars are labeled by bare Ensembl ID / CpG accession -- opaque to
  ## a reader, and the reason this figure was flagged as not properly
  ## formatted.
  build_name_var <- function(fit, blk) {
    ids <- colnames(fit$X[[blk]])
    if (blk == "expression") {
      sym <- ensembl_to_symbol(ids)
      lab <- sym$SYMBOL[match(ids, sym$ENSEMBL)]
      ifelse(is.na(lab), ids, lab)
    } else {
      # A CpG occasionally overlaps >1 gene (Table2_cpg_gene_annotation.csv,
      # e.g. cg02567719 -> ENOPH1;HNRPDL); cpg_ann already joins those with
      # ";" for the annotated CSV tables (script 99b), where full precision
      # matters. For this bar-chart LABEL specifically, take only the first
      # gene -- plotLoadings' own internal margin auto-sizing
      # (par(mar=...nchar(colnames.X)/3...) in mixOmics:::plotLoadings.sgccda)
      # doesn't leave enough room for the full multi-gene "cgXXXXXXXX
      # (GENE1;GENE2)" strings and clips them at the left edge; the CpG ID
      # is always kept, so no identifying information is lost -- the full
      # multi-gene annotation is one lookup away in the _ANNOTATED table.
      gene <- cpg_ann$Gene[match(ids, cpg_ann$CpG)]
      gene1 <- sub(";.*$", "", gene)
      ifelse(is.na(gene1), ids, sprintf("%s (%s)", ids, gene1))
    }
  }

  for (blk in c("expression", "methylation")) {
    jpeg(file.path(out_fig, sprintf("Fig_DIABLO_plotLoadings_%s_%s_etanercept.jpg", tag, blk)),
         width = FIG_WIDTH_CM, height = FIG_H_STACKED, units = "cm", res = FIG_DPI, quality = 100)
    ## plotLoadings falls back to an auto-generated "Contribution on comp
    ## N" title whenever title=NULL for a single block -- pass "" (not
    ## NULL) to actually suppress it, per Frontiers' no-in-plot-title rule.
    ## mixOmics sizes the left margin from raw nchar(name.var) alone
    ## (max(7, max_nchar/3) lines), independent of size.name -- so a
    ## smaller size.name (actual rendered width) is the only reliable way
    ## to guarantee the longest combined "cgXXXXXXXX (GENE)" labels fit
    ## inside that margin rather than clipping at the left edge.
    tryCatch(plotLoadings(fit, block = blk, contrib = "max", method = "median",
                          name.var = build_name_var(fit, blk), size.name = 0.45,
                          title = "", legend.color = unname(OUTCOME_GREY)),
              error = function(e) cat(sprintf("  [skip plotLoadings %s/%s: %s]\n", tag, blk, conditionMessage(e))))
    dev.off()
  }
}

fit_f <- readRDS("results/diablo_drugsex_FEMALE_Etanercept_fit.rds")
fit_m <- readRDS("results/diablo_drugsex_MALE_Etanercept_fit.rds")
plot_diablo_panels(fit_f, "female")
plot_diablo_panels(fit_m, "male")

## ---------------------------------------------------------------------
## Biomarker VALUE heatmap: the DIABLO-panel genes/CpGs on one axis,
## patients on the other, colored by each feature's own (z-scored)
## expression/M-value. This is the complementary figure to
## Fig_SNFjoint_omics_comparison / Fig_SNFjoint_fused_heatmap, which are
## patient x patient SIMILARITY matrices and are correctly labeled by
## patient ID -- SNF fuses patient networks, not feature networks, so
## gene names never belong on those figures' axes. This is the actual
## "heatmap with gene names and CpG IDs on it" figure.
## ---------------------------------------------------------------------
RESPONSE_GREY <- c(good = "grey80", moderate = "grey45", no = "grey10")

## Patients as ROWS, genes/CpGs as COLUMNS (x-axis) -- the transpose of a
## more common bioinformatics convention (genes as rows), but this is what
## was asked for: gene/CpG names reading along the bottom, not down the
## side.
plot_biomarker_value_heatmap <- function(fit, sex_label, scores_tbl) {
  tag <- toupper(sex_label)
  ids_full <- rownames(fit$X$expression)
  ids_short <- sub("^BIO-20-", "", ids_full, ignore.case = TRUE)
  resp <- factor(scores_tbl$response[match(ids_full, scores_tbl$patient_id)], levels = names(RESPONSE_GREY))
  ann_row <- data.frame(response = resp); rownames(ann_row) <- ids_short
  ann_colors <- list(response = RESPONSE_GREY)
  patient_ord <- order(resp)  # group patients visually by response

  for (blk in c("expression", "methylation")) {
    sel <- selectVar(fit, comp = 1, block = blk)[[blk]]
    feat_ids <- rownames(sel$value)
    ## z-score each feature (column) so every gene/CpG sits on the same
    ## grayscale scale regardless of its raw logCPM/M-value range --
    ## otherwise one high-variance feature would wash out the rest of the
    ## panel's contrast. Patients (rows) grouped by response.
    Xz <- scale(fit$X[[blk]][, feat_ids, drop = FALSE])  # patient (row) x feature (col)
    rownames(Xz) <- ids_short
    Xz <- Xz[patient_ord, , drop = FALSE]

    if (blk == "expression") {
      sym <- ensembl_to_symbol(feat_ids)
      lab <- sym$SYMBOL[match(feat_ids, sym$ENSEMBL)]
      colnames(Xz) <- ifelse(is.na(lab), feat_ids, lab)
    } else {
      gene <- cpg_ann$Gene[match(feat_ids, cpg_ann$CpG)]
      gene1 <- sub(";.*$", "", gene)
      colnames(Xz) <- ifelse(is.na(gene1), feat_ids, sprintf("%s (%s)", feat_ids, gene1))
    }

    path <- file.path(out_fig, sprintf("Fig_DIABLO_biomarker_heatmap_%s_%s_etanercept.jpg", tag, blk))
    jpeg(path, width = FIG_WIDTH_CM, height = FIG_H_STANDARD, units = "cm", res = FIG_DPI, quality = 100)
    pheatmap(Xz, cluster_rows = FALSE, cluster_cols = FALSE,
             annotation_row = ann_row[rownames(Xz), , drop = FALSE], annotation_colors = ann_colors,
             show_rownames = TRUE, show_colnames = TRUE,
             fontsize_row = 6, fontsize_col = 7, angle_col = 90,
             color = colorRampPalette(c("white", "grey10"))(100),
             border_color = NA, fontsize = 9, main = NA)
    dev.off()
  }
}
plot_biomarker_value_heatmap(fit_f, "female", diablo_scores %>% filter(sex == "female"))
plot_biomarker_value_heatmap(fit_m, "male", diablo_scores %>% filter(sex == "male"))

cat("\n=== Script 99 (assemble Etanercept results) complete ===\n")
cat("New: Fig_DIABLO_biomarker_heatmap_{FEMALE,MALE}_{expression,methylation}_etanercept.jpg\n")
cat("Outputs: analyses/02_female_male_etanercept/results/tables/*_etanercept.csv\n")
cat("         analyses/02_female_male_etanercept/results/figures/Fig_*.jpg\n")
cat("         analyses/02_female_male_etanercept/results/diablo_drugsex_{FEMALE,MALE}_Etanercept_fit.rds\n")
