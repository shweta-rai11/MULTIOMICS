#!/usr/bin/env Rscript
# Script 15: annotates the male-Etanercept and female-Etanercept DIABLO
# panels (script 08's Table30) -- the only two cells in the drug x sex
# matrix with a promising point estimate, male-ETN being the one that is
# actually statistically supported (Random Forest AUROC=0.857, script 13's
# Table37). Three outputs:
#   (A) gene symbols + univariate response p-values for each panel gene,
#       computed within that same drug x sex cohort
#   (B) for every panel gene, EVERY CpG annotated to that gene (not just the
#       CpGs DIABLO's methylation block happened to also pick), each with
#       its own methylation-response association and genomic region --
#       lets a panel gene's expression direction be checked against nearby
#       methylation for the classic promoter-silencing / gene-body pattern
#   (C) a male-vs-female comparison shortlist (top 10 genes + top 10 CpGs
#       per cell by DIABLO loading strength)
#
# IMPORTANT CIRCULARITY CAVEAT (stated once here, applies to all three
# outputs): every p-value in this script is computed on the SAME patients
# DIABLO used to select these exact features. That makes this script
# descriptive/interpretive -- it explains what a selected feature is doing
# and how internally consistent the panel's story is -- NOT independent
# statistical evidence. The one number in this whole analysis that IS
# leakage-safe is the cross-validated AUROC from scripts 08-13 (fold-held-
# out throughout). This mirrors the same discipline already established in
# script 05 ("full-data discovery panel for interpretability... NOT used to
# claim predictive performance") and the archived mofa_and_sparse_integration
# script.

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(limma)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 15: candidate biomarker annotation + gene<->CpG concordance =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")
panel <- read_csv("results/tables/Table30_diablo_drugsex_panel.csv", show_col_types = FALSE)
rf_perf <- read_csv("results/tables/Table37_rf_drugsex_performance.csv", show_col_types = FALSE)

get_cohort <- function(sex_label, drug_filter) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), treatment == drug_filter, !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]
  na_rows <- which(rowSums(is.na(mval)) > 0)
  for (i in na_rows) { na_idx <- is.na(mval[i, ]); mval[i, na_idx] <- mean(mval[i, ], na.rm = TRUE) }
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")))
}

## ---------------------------------------------------------------------
## (A) + (B): per-sex gene annotation and full gene<->CpG concordance
## ---------------------------------------------------------------------
annotate_sex <- function(sex_label, drug_name) {
  co <- get_cohort(sex_label, drug_name)
  genes <- panel %>% filter(sex == sex_label, drug == drug_name, view == "expression") %>% pull(feature)
  sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = genes, keytype = "ENSEMBL", columns = c("SYMBOL", "GENENAME"))) %>%
    distinct(ENSEMBL, .keep_all = TRUE)

  design <- model.matrix(~ co$responder)
  fit_e <- eBayes(lmFit(co$logcpm[genes, , drop = FALSE], design))
  gene_stats <- tibble(ENSEMBL = genes, logFC = fit_e$coefficients[, 2], gene_p = fit_e$p.value[, 2]) %>%
    mutate(fdr_within_panel = p.adjust(gene_p, method = "BH")) %>%
    left_join(sym_map, by = "ENSEMBL") %>%
    left_join(panel %>% filter(sex == sex_label, drug == drug_name, view == "expression") %>% select(feature, loading), by = c("ENSEMBL" = "feature")) %>%
    mutate(sex = sex_label, drug = drug_name, expr_direction = ifelse(logFC > 0, "UP in responders", "DOWN in responders"), .before = 1) %>%
    arrange(gene_p)

  concordance <- bind_rows(lapply(seq_len(nrow(gene_stats)), function(i) {
    g <- gene_stats[i, ]
    if (is.na(g$SYMBOL)) return(tibble())
    # dedup on (CpG, Region), NOT CpG alone -- a CpG can legitimately map to
    # the same gene through more than one region context (script 04's
    # annotation deliberately keeps those as separate rows), and collapsing
    # to CpG-only would silently pick an arbitrary region and could feed the
    # wrong region into the biological_pattern classification below.
    cpg_hits <- cpg_anno %>% filter(Gene == g$SYMBOL) %>% distinct(CpG, Region, .keep_all = TRUE) %>% filter(CpG %in% rownames(co$mval))
    if (nrow(cpg_hits) == 0) return(tibble())
    fit_m <- eBayes(lmFit(co$mval[cpg_hits$CpG, , drop = FALSE], design))
    tibble(
      sex = sex_label, drug = drug_name, SYMBOL = g$SYMBOL, ENSEMBL = g$ENSEMBL,
      expr_logFC = g$logFC, expr_p = g$gene_p, expr_direction = g$expr_direction,
      CpG = cpg_hits$CpG, region = cpg_hits$Region, island = cpg_hits$Island,
      delta_M = fit_m$coefficients[, 2], meth_p = fit_m$p.value[, 2],
      meth_direction = ifelse(fit_m$coefficients[, 2] > 0, "HYPERmethylated in responders", "HYPOmethylated in responders")
    )
  })) %>%
    mutate(biological_pattern = case_when(
      grepl("TSS|1stExon|5'UTR", region) & expr_direction == "UP in responders" & meth_direction == "HYPOmethylated in responders" ~ "concordant (promoter hypomethylation -> higher expression)",
      grepl("TSS|1stExon|5'UTR", region) & expr_direction == "DOWN in responders" & meth_direction == "HYPERmethylated in responders" ~ "concordant (promoter hypermethylation -> lower expression)",
      grepl("Body", region) & expr_direction == "UP in responders" & meth_direction == "HYPERmethylated in responders" ~ "concordant (gene-body hypermethylation -> higher expression)",
      grepl("Body", region) & expr_direction == "DOWN in responders" & meth_direction == "HYPOmethylated in responders" ~ "concordant (gene-body hypomethylation -> lower expression)",
      TRUE ~ "non-canonical / not the textbook direction"
    )) %>%
    arrange(expr_p, meth_p)

  list(gene_stats = gene_stats, concordance = concordance)
}

male_etn <- annotate_sex("male", "Etanercept")
female_etn <- annotate_sex("female", "Etanercept")

gene_stats_all <- bind_rows(male_etn$gene_stats, female_etn$gene_stats)
concordance_all <- bind_rows(male_etn$concordance, female_etn$concordance)
concordance_top3 <- concordance_all %>% group_by(sex, SYMBOL) %>% slice_min(meth_p, n = 3) %>% ungroup() %>% arrange(sex, expr_p, meth_p)

write_csv(gene_stats_all, "results/tables/Table41_etn_panel_genes_annotated.csv")
write_csv(concordance_all, "results/tables/Table42_gene_cpg_concordance_male_female_ETN.csv")
write_csv(concordance_top3, "results/tables/Table42b_gene_cpg_concordance_top3_per_gene.csv")

cat(sprintf("\n[A/B] Male-Etanercept: %d panel genes annotated, %d gene<->CpG concordance rows.\n", nrow(male_etn$gene_stats), nrow(male_etn$concordance)))
cat(sprintf("      Female-Etanercept: %d panel genes annotated, %d gene<->CpG concordance rows.\n", nrow(female_etn$gene_stats), nrow(female_etn$concordance)))

## ---------------------------------------------------------------------
## (C) male-vs-female candidate biomarker shortlist (top 10 per block per cell)
## ---------------------------------------------------------------------
## NOTE on provenance: `loading` (from Table30) and `auroc`/CI (from Table37,
## rf_perf) come from two DIFFERENT models -- DIABLO's descriptive full-data
## panel and Random Forest's cross-validated LOOCV performance, respectively.
## They are reported together here because they characterize the same
## sex x drug cell, NOT because the cited AUROC measures the predictive
## power of these specific loadings/features. `panel_source_model` and
## `performance_model` are kept as separate, explicitly-labeled columns so
## this is never ambiguous downstream (e.g. in this script's own Figure 7,
## below).
build_shortlist <- function(sex_label, drug_name) {
  perf <- rf_perf %>% filter(sex == sex_label, drug == drug_name)
  status <- ifelse(isTRUE(perf$excludes_chance[1]), "statistically_supported", "exploratory_not_significant")
  sub <- panel %>% filter(sex == sex_label, drug == drug_name)
  bind_rows(lapply(c("expression", "methylation"), function(v) {
    sub %>% filter(view == v) %>% arrange(desc(abs(loading))) %>% slice_head(n = 10) %>%
      transmute(sex, drug, biomarker_status = status,
                panel_source_model = "DIABLO", performance_model = perf$method[1],
                performance_auroc = perf$auroc[1], performance_ci_lo = perf$ci_lo[1], performance_ci_hi = perf$ci_hi[1], n = perf$n[1],
                omics = ifelse(v == "expression", "transcriptomics_gene", "methylation_CpG"),
                feature, loading, rank_within_block = row_number())
  }))
}
shortlist <- bind_rows(
  build_shortlist("male", "Etanercept"),
  build_shortlist("female", "Etanercept")
)
write_csv(shortlist, "results/tables/Table40_candidate_multiomics_biomarkers_male_female.csv")
cat(sprintf("[C] Shortlist: %d rows (top 10 genes + top 10 CpGs per cell, male vs female Etanercept).\n", nrow(shortlist)))

cat("\nOutputs: results/tables/Table40_*.csv, Table41_*.csv, Table42{,b}_*.csv\n")

## ===========================================================================
## Publication-quality figures for the shortlist and concordance results
## above, matching the SAME Frontiers in Immunology grayscale spec used
## throughout scripts 01-06 and 12 (18 cm max width, 600 dpi,
## theme_frontiers). Built directly from `shortlist` and `concordance_top3`
## already computed above -- no disk round-trip, no new analysis.
##   Figure 7: DIABLO loadings, top genes + CpGs, male-ETN vs female-ETN
##   Figure 8: expression logFC vs methylation delta-M concordance scatter,
##             male-ETN vs female-ETN, faceted, shaped by genomic region
## ===========================================================================
dir.create("results/script17", showWarnings = FALSE, recursive = TRUE)
cat("\n===== Script 15: biomarker panel + concordance publication figures (Frontiers in Immunology grayscale) =====\n")

FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STACKED <- 16
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STACKED, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script17/%s.jpg", name), plot, width = width_cm, height = height_cm,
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
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5)
  )

## ---------------------------------------------------------------------
## Figure 7: DIABLO loadings, top features, male-ETN vs female-ETN
## ---------------------------------------------------------------------
cat("[1/2] Figure 7: candidate biomarker panel loadings (male vs female ETN)...\n")

## NOTE on provenance: loadings/features are DIABLO's descriptive full-data
## panel; AUROC/CI/n are Random Forest's cross-validated LOOCV performance
## for the same cell (see the NOTE above build_shortlist()). Both are shown
## together because they characterize the same sex x drug cell, not because
## the cited AUROC measures these specific features' predictive power --
## label the panel title accordingly rather than implying one model
## produced both.
shortlist_fig <- shortlist %>%
  mutate(cell_label = sprintf("%s (%s)\nn=%d, RF AUROC=%.2f | DIABLO panel", tools::toTitleCase(sex), ifelse(biomarker_status == "statistically_supported", "significant", "exploratory"),
                               n, performance_auroc),
         feature_label = paste0(feature, " (", ifelse(omics == "transcriptomics_gene", "gene", "CpG"), ")"),
         direction = ifelse(loading > 0, "positive loading (higher in responders)", "negative loading (lower in responders)")) %>%
  # manual within-facet ordering (the tidytext::reorder_within pattern,
  # implemented by hand to avoid an extra dependency): reorder() alone
  # computes ONE global factor-level order across the whole faceted
  # dataset, which only happens to look right today because no feature name
  # currently repeats across sex/omics panels -- this makes the ordering
  # correct regardless of future overlap. plot_order must be a GLOBALLY
  # unique integer (not reset per facet) -- scale_x_continuous's breaks/
  # labels below are supplied once for the whole plot, and with facet
  # scales="free" each panel only renders the breaks that fall inside its
  # own data's range, so a repeated plot_order value across facets would
  # make one panel show another panel's label at that position.
  arrange(omics, cell_label, abs(loading)) %>%
  mutate(plot_order = row_number())

p7 <- ggplot(shortlist_fig, aes(x = plot_order, y = loading, fill = direction)) +
  geom_col(color = "black", width = 0.7) +
  scale_fill_manual(values = c("positive loading (higher in responders)" = "grey20", "negative loading (lower in responders)" = "grey75")) +
  scale_x_continuous(breaks = shortlist_fig$plot_order, labels = shortlist_fig$feature_label, expand = expansion(add = 0.6)) +
  coord_flip() +
  facet_grid(omics ~ cell_label, scales = "free", space = "free_y") +
  labs(title = wrap_title("Candidate biomarker panel loadings, male vs female Etanercept"),
       x = NULL, y = "DIABLO loading (component 1)", fill = NULL) +
  theme_frontiers

save_frontiers_fig(p7, "Figure7_biomarker_panel_loadings")

## ---------------------------------------------------------------------
## Figure 8: expression vs methylation concordance scatter
## ---------------------------------------------------------------------
cat("[2/2] Figure 8: gene<->CpG concordance (expression logFC vs methylation delta-M)...\n")

conc_fig <- concordance_top3 %>%
  mutate(sex_label = sprintf("%s-Etanercept", tools::toTitleCase(sex)),
         region_group = case_when(
           grepl("TSS|1stExon|5'UTR", region) ~ "Promoter/5' region",
           grepl("Body", region) ~ "Gene body",
           TRUE ~ "Other/3'"
         ),
         concordant = grepl("^concordant", biological_pattern))

p8 <- ggplot(conc_fig, aes(x = expr_logFC, y = delta_M, shape = region_group, fill = concordant)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_point(size = 3, color = "black", stroke = 0.6) +
  scale_shape_manual(values = c("Promoter/5' region" = 21, "Gene body" = 22, "Other/3'" = 24)) +
  scale_fill_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey90"), labels = c(`TRUE` = "concordant direction", `FALSE` = "non-canonical direction")) +
  guides(fill = guide_legend(override.aes = list(shape = 21)), shape = guide_legend(override.aes = list(fill = "grey50"))) +
  facet_wrap(~ sex_label) +
  labs(title = wrap_title("Gene<->CpG concordance: expression vs methylation direction"),
       x = "Gene expression logFC (responders vs non-responders)", y = "Methylation delta-M (responders vs non-responders)",
       shape = NULL, fill = NULL) +
  theme_frontiers

save_frontiers_fig(p8, "Figure8_gene_cpg_concordance")

cat(sprintf("\nOutputs: results/tables/Table40_*.csv, Table41_*.csv, Table42{,b}_*.csv, results/script17/Figure7-8_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 15 (candidate biomarker annotation + concordance + publication figures) complete ===\n")
