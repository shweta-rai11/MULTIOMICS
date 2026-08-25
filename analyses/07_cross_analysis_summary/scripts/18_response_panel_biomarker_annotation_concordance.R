#!/usr/bin/env Rscript
# Script 18: annotates the female-response and male-response DIABLO panels
# (script 11's Table35, analyses 5/6 -- drug-pooled, sex-stratified) the
# same way script 15 annotates script 08's drug x sex Etanercept panels:
#   (A) gene symbols + univariate response p-values for each panel gene,
#       computed within that same sex's drug-pooled response cohort
#       (~response + drug, matching script 11's in-fold design)
#   (B) for every panel gene, EVERY CpG annotated to that gene, each with
#       its own methylation-response association, genomic region, and a
#       concordance call against the gene's expression direction
#   (C) a male-vs-female candidate biomarker shortlist (top panel genes +
#       CpGs by DIABLO loading strength), cross-referenced against the
#       leakage-safe CV performance of the panel's own model (script 11)
#
# IMPORTANT CIRCULARITY CAVEAT (same as script 15): every p-value here is
# computed on the SAME patients DIABLO used to select these exact features.
# Descriptive/interpretive only -- NOT independent statistical evidence.
# The one leakage-safe number for this panel is script 11's nested-CV
# AUROC (Table34: female 0.466 [0.315,0.617], male 0.523 [0.273,0.772] --
# neither excludes chance at this n).

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(limma)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
out_tab <- "analyses/07_cross_analysis_summary/results/tables"
out_fig <- "analyses/07_cross_analysis_summary/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 18: response-panel biomarker annotation + gene<->CpG concordance =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")
panel <- read_csv("results/tables/Table35_diablo_response_sexstratified_panel.csv", show_col_types = FALSE)
diablo_perf <- read_csv("results/tables/Table34_diablo_response_sexstratified_performance.csv", show_col_types = FALSE)

## Drug-pooled cohort per sex, same construction as script 11's get_cohort().
get_cohort <- function(sex_label) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]
  na_rows <- which(rowSums(is.na(mval)) > 0)
  for (i in na_rows) { na_idx <- is.na(mval[i, ]); mval[i, na_idx] <- mean(mval[i, ], na.rm = TRUE) }
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")),
       drug = factor(meta$treatment))
}

## ---------------------------------------------------------------------
## (A) + (B): per-sex gene annotation and full gene<->CpG concordance
## ---------------------------------------------------------------------
annotate_sex <- function(sex_label) {
  co <- get_cohort(sex_label)
  genes <- panel %>% filter(sex == sex_label, view == "expression") %>% pull(feature)
  sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = genes, keytype = "ENSEMBL", columns = c("SYMBOL", "GENENAME"))) %>%
    distinct(ENSEMBL, .keep_all = TRUE)

  design <- model.matrix(~ co$responder + co$drug)
  fit_e <- eBayes(lmFit(co$logcpm[genes, , drop = FALSE], design))
  gene_stats <- tibble(ENSEMBL = genes, logFC = fit_e$coefficients[, 2], gene_p = fit_e$p.value[, 2]) %>%
    mutate(fdr_within_panel = p.adjust(gene_p, method = "BH")) %>%
    left_join(sym_map, by = "ENSEMBL") %>%
    left_join(panel %>% filter(sex == sex_label, view == "expression") %>% select(feature, loading), by = c("ENSEMBL" = "feature")) %>%
    mutate(sex = sex_label, expr_direction = ifelse(logFC > 0, "UP in responders", "DOWN in responders"), .before = 1) %>%
    arrange(gene_p)

  concordance <- bind_rows(lapply(seq_len(nrow(gene_stats)), function(i) {
    g <- gene_stats[i, ]
    if (is.na(g$SYMBOL)) return(tibble())
    cpg_hits <- cpg_anno %>% filter(Gene == g$SYMBOL) %>% distinct(CpG, Region, .keep_all = TRUE) %>% filter(CpG %in% rownames(co$mval))
    if (nrow(cpg_hits) == 0) return(tibble())
    fit_m <- eBayes(lmFit(co$mval[cpg_hits$CpG, , drop = FALSE], design))
    tibble(
      sex = sex_label, SYMBOL = g$SYMBOL, ENSEMBL = g$ENSEMBL,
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

female <- annotate_sex("female")
male <- annotate_sex("male")

gene_stats_all <- bind_rows(female$gene_stats, male$gene_stats)
concordance_all <- bind_rows(female$concordance, male$concordance)
cpg_count_per_gene <- concordance_all %>% count(sex, SYMBOL, name = "n_cpg_annotated")
concordance_top3 <- concordance_all %>% group_by(sex, SYMBOL) %>% slice_min(meth_p, n = 3) %>% ungroup() %>% arrange(sex, expr_p, meth_p)

write_csv(gene_stats_all, file.path(out_tab, "Table44_response_panel_genes_annotated.csv"))
write_csv(concordance_all, file.path(out_tab, "Table45_gene_cpg_concordance_male_female_response.csv"))
write_csv(concordance_top3, file.path(out_tab, "Table45b_gene_cpg_concordance_top3_per_gene.csv"))
write_csv(cpg_count_per_gene, file.path(out_tab, "Table45c_cpg_count_per_gene.csv"))

cat(sprintf("\n[A/B] Female-response: %d panel genes annotated, %d gene<->CpG concordance rows.\n", nrow(female$gene_stats), nrow(female$concordance)))
cat(sprintf("      Male-response:   %d panel genes annotated, %d gene<->CpG concordance rows.\n", nrow(male$gene_stats), nrow(male$concordance)))

## One-row-per-gene summary: expression stats + the single strongest
## (lowest meth_p) associated CpG + how many CpGs map to that gene in
## total. A compact companion view of gene_stats_all + concordance_top3 +
## cpg_count_per_gene, for quick reading rather than re-deriving by hand.
gene_stats_named <- gene_stats_all %>% filter(!is.na(SYMBOL))
best_cpg <- concordance_top3 %>% group_by(sex, SYMBOL) %>% slice_min(meth_p, n = 1, with_ties = FALSE) %>% ungroup()
gene_topcpg_summary <- gene_stats_named %>%
  left_join(best_cpg %>% select(sex, SYMBOL, CpG, region, island, delta_M, meth_p, meth_direction, biological_pattern), by = c("sex", "SYMBOL")) %>%
  left_join(cpg_count_per_gene, by = c("sex", "SYMBOL")) %>%
  arrange(sex, gene_p) %>%
  transmute(sex, gene = SYMBOL, ENSEMBL, expr_direction, expr_logFC = round(logFC, 3), expr_p = signif(gene_p, 3),
            top_CpG = CpG, cpg_region = region, cpg_island = island,
            meth_direction, delta_M = round(delta_M, 3), meth_p = signif(meth_p, 3),
            n_cpg_annotated_to_gene = n_cpg_annotated, biological_pattern)
write_csv(gene_topcpg_summary, file.path(out_tab, "Table46_response_panel_gene_topcpg_summary.csv"))
cat(sprintf("[D] Gene x top-CpG summary: %d rows.\n", nrow(gene_topcpg_summary)))

## ---------------------------------------------------------------------
## (C) male-vs-female candidate biomarker shortlist (all panel genes/CpGs
## here -- panels are already small, 15 genes/CpGs per sex, unlike script
## 15's top-10-of-many slice)
## ---------------------------------------------------------------------
build_shortlist <- function(sex_label) {
  perf <- diablo_perf %>% filter(sex == sex_label)
  status <- ifelse(isTRUE(perf$excludes_chance[1]), "statistically_supported", "exploratory_not_significant")
  sub <- panel %>% filter(sex == sex_label)
  bind_rows(lapply(c("expression", "methylation"), function(v) {
    sub %>% filter(view == v) %>% arrange(desc(abs(loading))) %>%
      transmute(sex, biomarker_status = status,
                panel_source_model = "DIABLO", performance_model = "DIABLO (nested CV)",
                performance_auroc = perf$auroc[1], performance_ci_lo = perf$ci_lo[1], performance_ci_hi = perf$ci_hi[1], n = perf$n[1],
                omics = ifelse(v == "expression", "transcriptomics_gene", "methylation_CpG"),
                feature, loading, rank_within_block = row_number())
  }))
}
shortlist <- bind_rows(build_shortlist("female"), build_shortlist("male"))
write_csv(shortlist, file.path(out_tab, "Table44b_candidate_multiomics_biomarkers_response_male_female.csv"))
cat(sprintf("[C] Shortlist: %d rows (all panel genes + CpGs, female vs male response).\n", nrow(shortlist)))

cat(sprintf("\nOutputs: %s/Table44{,b}_*.csv, Table45{,b,c}_*.csv\n", out_tab))

## ===========================================================================
## Figures, same Frontiers in Immunology grayscale spec as scripts 12/15.
##   Figure 9: DIABLO loadings, panel genes + CpGs, female-response vs male-response
##   Figure 10: expression logFC vs methylation delta-M concordance scatter
## ===========================================================================
cat("\n===== Script 18: response-panel biomarker figures (Frontiers in Immunology grayscale) =====\n")

FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STACKED <- 16
save_frontiers_fig <- function(plot, path, height_cm = FIG_H_STACKED, width_cm = FIG_WIDTH_CM) {
  ggsave(path, plot, width = width_cm, height = height_cm, units = "cm", dpi = FIG_DPI, bg = "white")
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

cat("[1/2] Figure 9: response-panel loadings (female vs male)...\n")
shortlist_fig <- shortlist %>%
  mutate(cell_label = sprintf("%s (%s)\nn=%d, DIABLO AUROC=%.2f", tools::toTitleCase(sex), ifelse(biomarker_status == "statistically_supported", "significant", "exploratory"),
                               n, performance_auroc),
         feature_label = paste0(feature, " (", ifelse(omics == "transcriptomics_gene", "gene", "CpG"), ")"),
         direction = ifelse(loading > 0, "positive loading (higher in responders)", "negative loading (lower in responders)")) %>%
  arrange(omics, cell_label, abs(loading)) %>%
  mutate(plot_order = row_number())

p9 <- ggplot(shortlist_fig, aes(x = plot_order, y = loading, fill = direction)) +
  geom_col(color = "black", width = 0.7) +
  scale_fill_manual(values = c("positive loading (higher in responders)" = "grey20", "negative loading (lower in responders)" = "grey75")) +
  scale_x_continuous(breaks = shortlist_fig$plot_order, labels = shortlist_fig$feature_label, expand = expansion(add = 0.6)) +
  coord_flip() +
  facet_grid(omics ~ cell_label, scales = "free", space = "free_y") +
  labs(title = wrap_title("Response-panel DIABLO loadings, female vs male"),
       x = NULL, y = "DIABLO loading (component 1)", fill = NULL) +
  theme_frontiers
save_frontiers_fig(p9, file.path(out_fig, "Figure9_response_panel_loadings.jpg"))

cat("[2/2] Figure 10: gene<->CpG concordance (expression logFC vs methylation delta-M)...\n")
conc_fig <- concordance_top3 %>%
  mutate(sex_label = sprintf("%s-response", tools::toTitleCase(sex)),
         region_group = case_when(
           grepl("TSS|1stExon|5'UTR", region) ~ "Promoter/5' region",
           grepl("Body", region) ~ "Gene body",
           TRUE ~ "Other/3'"
         ),
         concordant = grepl("^concordant", biological_pattern))

p10 <- ggplot(conc_fig, aes(x = expr_logFC, y = delta_M, shape = region_group, fill = concordant)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_point(size = 3, color = "black", stroke = 0.6) +
  scale_shape_manual(values = c("Promoter/5' region" = 21, "Gene body" = 22, "Other/3'" = 24)) +
  scale_fill_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey90"), labels = c(`TRUE` = "concordant direction", `FALSE` = "non-canonical direction")) +
  guides(fill = guide_legend(override.aes = list(shape = 21)), shape = guide_legend(override.aes = list(fill = "grey50"))) +
  facet_wrap(~ sex_label) +
  labs(title = wrap_title("Gene<->CpG concordance: expression vs methylation direction, response panels"),
       x = "Gene expression logFC (responders vs non-responders)", y = "Methylation delta-M (responders vs non-responders)",
       shape = NULL, fill = NULL) +
  theme_frontiers
save_frontiers_fig(p10, file.path(out_fig, "Figure10_gene_cpg_concordance_response.jpg"))

cat(sprintf("\nOutputs: %s/Figure9-10_*.jpg\n", out_fig))
cat("=== Script 18 (response-panel biomarker annotation + concordance + figures) complete ===\n")
