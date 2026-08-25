#!/usr/bin/env Rscript
# Script 07c: Joint SNF multi-omics biomarker discovery, Etanercept, both
# sexes (primary: female n=29; secondary: male n=13 -- smaller cell,
# treat as exploratory only, though not the smallest in the project overall;
# that is male-Adalimumab, n=10, analysis 1).
#
# WHAT THIS ADDS ON TOP OF SCRIPT 07:
#   07 uses SNF purely as a per-fold classifier (LOOCV, predicting
#   response) and never fuses a network on the full cohort or asks which
#   features drive the fused structure. This script performs the "textbook"
#   SNF workflow from Wang et al. 2014 (Similarity Network Fusion for
#   aggregating data types on a genomic scale, Nature Methods 11:333-337):
#     1. Build one patient-similarity network per omics layer on the FULL
#        cohort (no CV split -- this is unsupervised structure discovery,
#        not a predictive-performance estimate, so there is no held-out
#        patient to leak into).
#     2. Fuse the two per-omics networks into ONE joint network via
#        SNFtool::SNF() -- this is the actual "joint SNF" step; 07 never
#        calls SNF() on more than a single train/test fold's affinity
#        matrices assembled inside the classifier, they never inspect the
#        fused full-cohort network itself.
#     3. Cluster the fused network (spectralClustering, k chosen by
#        eigen-gap via estimateNumberOfClustersGivenGraph) to ask whether
#        the joint methylation+transcriptomics structure reveals patient
#        subgroups, and whether those subgroups track clinical response.
#     4. Rank every feature by how well ITS OWN single-feature clustering
#        agrees (NMI) with the fused network's clustering
#        (SNFtool::rankFeaturesByNMI) -- the features that best explain the
#        joint patient-similarity structure are the multi-omics biomarker
#        candidates this script is built to surface.
#     5. Cross-check those candidates against the project's independent,
#        supervised response-driven DEG/DMP lists (script 05,
#        analyses/data_preparation/results/script5/Table3b, Table4b) --
#        features that are BOTH high-NMI (unsupervised, response-blind) AND
#        response-differential (supervised) are the strongest joint
#        multi-omics biomarker candidates from this analysis.
#
# Deliberately unsupervised/response-blind feature filtering (top-variance,
# not top-limma-p-value) going into the network build in steps 1-4, so that
# any subsequent association between the fused SNF clusters and response
# (step 3) or any overlap with the response-driven DEG/DMP lists (step 5)
# is not circular -- the network itself never saw the response label.
#
# Same K/alpha/T family as script 07 (K scaled to small n via
# max(3, floor(n/3)), alpha=0.5, T=20) for direct comparability with this
# project's other SNF results.

suppressMessages({
  # org.Hs.eg.db/AnnotationDbi loaded first: they (via S4Vectors) export
  # their own select()/rename() that would otherwise mask dplyr's if loaded
  # after -- load dplyr/readr/tibble LAST so their verbs win the search path
  # (same ordering discipline as script 05).
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(SNFtool)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(gridExtra)
  library(dplyr)
  library(readr)
  library(tibble)
  library(tidyr)
})

set.seed(1)

out_dir_base <- "analyses/02_female_male_etanercept/results"
dir.create(file.path(out_dir_base, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir_base, "figures"), showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 07c: Joint SNF multi-omics biomarker discovery, Etanercept =====\n")

VAR_TOP_EXPR <- 2000
VAR_TOP_METH <- 5000
SNF_T <- 20
SNF_ALPHA <- 0.5
TOP_BIOMARKERS <- 25

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc  <- readRDS("data/processed/methylation_qc.rds")

## Ensembl -> gene symbol lookup, reused for every expression feature table
## produced below (same source, org.Hs.eg.db, used project-wide since script 05).
ensembl_to_symbol <- function(ids) {
  suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = "SYMBOL")
  ) %>% distinct(ENSEMBL, .keep_all = TRUE)
}

## CpG -> gene lookup (same source/dedup logic as script 99/99b's cpg_ann),
## needed so the methylation NMI ranking carries a gene symbol from the
## moment it's built, not just later when script 99b annotates the CSV --
## the top-biomarkers bar chart below is drawn directly from this tibble.
cpg_ann <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv", show_col_types = FALSE) %>%
  group_by(CpG) %>%
  summarise(Gene = paste(sort(unique(na.omit(Gene))), collapse = ";"), .groups = "drop") %>%
  mutate(Gene = na_if(Gene, ""))

get_cohort <- function(sex_label, drug_filter) {
  cohort <- matching %>%
    filter(sex == substr(sex_label, 1, 1), treatment == drug_filter,
           !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm))
  ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  list(ids = ids, meta = meta,
       logcpm = rna_pbmc$logcpm[, ids, drop = FALSE],
       mval   = meth_qc$mvalue[, ids, drop = FALSE],
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")))
}

## Full-cohort mean-imputation for methylation NAs -- appropriate here (as in
## script 08's final descriptive fit) because there is no train/test split:
## every patient in this unsupervised network build is "in-sample" together.
impute_full_matrix <- function(X) {
  na_rows <- which(rowSums(is.na(X)) > 0)
  for (i in na_rows) {
    m <- mean(X[i, ], na.rm = TRUE)
    X[i, is.na(X[i, ])] <- m
  }
  X
}

variance_filter <- function(X, top_n) {
  v <- apply(X, 1, var)
  keep <- names(sort(v, decreasing = TRUE))[seq_len(min(top_n, nrow(X)))]
  X[keep, , drop = FALSE]
}

## Re-implementation of SNFtool::rankFeaturesByNMI with a configurable K
## (the original hardcodes affinityMatrix()'s default K=20 internally with
## no way to override it, which throws "subscript out of bounds" once a
## cohort's n drops below ~20 -- exactly this project's male-Etanercept
## cell, n=13). Logic is otherwise identical: per feature, build a
## single-feature affinity matrix, spectral-cluster it into the SAME number
## of clusters as the fused network, and score NMI against the fused
## network's own clustering. Reuses the already-computed fused clustering
## (clustering_fused/num_clusters) instead of recomputing it from W, since
## run_joint_snf() already has it -- functionally identical to the
## original (which derives the same thing from W internally) but avoids
## doing it twice.
rank_features_by_nmi <- function(data_list, clustering_fused, num_clusters, K, alpha = SNF_ALPHA) {
  scores <- vector("list", length(data_list))
  ranks <- vector("list", length(data_list))
  for (dt in seq_along(data_list)) {
    nf <- ncol(data_list[[dt]])
    s <- numeric(nf)
    for (fi in seq_len(nf)) {
      x <- as.matrix(data_list[[dt]][, fi])
      aff <- affinityMatrix(dist2(x, x), K, alpha)
      cl <- spectralClustering(aff, num_clusters)
      s[fi] <- calNMI(clustering_fused, cl)
    }
    scores[[dt]] <- s
    ranks[[dt]] <- rank(-s, ties.method = "first")
  }
  list(scores, ranks)
}

## ---------------------------------------------------------------------
## Core joint-SNF routine: build both per-omics networks, fuse, cluster,
## rank features by NMI against the fused network -- run once per cohort.
## ---------------------------------------------------------------------
run_joint_snf <- function(co, sex_label, drug_name = "Etanercept") {
  n <- length(co$ids)
  cat(sprintf("\n[%s, %s, n=%d] Building per-omics networks...\n", sex_label, drug_name, n))

  expr_f <- variance_filter(co$logcpm, VAR_TOP_EXPR)
  mval_imputed <- impute_full_matrix(co$mval)
  meth_f <- variance_filter(mval_imputed, VAR_TOP_METH)

  ## SNFtool expects samples-in-rows, features-in-columns for its own
  ## standardNormalization()/dist2()/rankFeaturesByNMI() calls.
  expr_t <- t(expr_f)
  meth_t <- t(meth_f)

  K <- max(3, floor(n / 3))
  W_expr <- affinityMatrix(dist2(standardNormalization(expr_t), standardNormalization(expr_t))^(1/2), K, SNF_ALPHA)
  W_meth <- affinityMatrix(dist2(standardNormalization(meth_t), standardNormalization(meth_t))^(1/2), K, SNF_ALPHA)

  cat("Fusing expression + methylation networks (SNF)...\n")
  W_fused <- SNF(list(W_expr, W_meth), K, SNF_T)
  rownames(W_fused) <- colnames(W_fused) <- co$ids

  numc_range <- 2:min(5, n - 1)
  est <- estimateNumberOfClustersGivenGraph(W_fused, NUMC = numc_range)
  C <- est[[1]]
  cat(sprintf("Eigen-gap-optimal number of fused clusters: C=%d (candidates tried: %s)\n", C, paste(numc_range, collapse = ",")))
  cluster <- spectralClustering(W_fused, C)

  cluster_tbl <- tibble(
    patient_id = co$ids, sex = sex_label, drug = drug_name,
    snf_cluster = cluster, response = co$meta$response,
    age = co$meta$age, rf = co$meta$rf, anti_ccp = co$meta$anti_ccp, smoking = co$meta$smoking
  )

  ## Cluster vs. response association -- exploratory given small n; report
  ## the contingency table and Fisher's exact test p-value, not a corrected
  ## multiple-testing claim.
  ct <- table(cluster_tbl$snf_cluster, cluster_tbl$response)
  fisher_p <- tryCatch(fisher.test(ct)$p.value, error = function(e) NA_real_)
  cat("Fused-cluster x response contingency table:\n"); print(ct)
  cat(sprintf("Fisher's exact test, cluster vs. response: p=%.4f\n", fisher_p))

  cat("Ranking features by NMI against the fused network (rankFeaturesByNMI, K-adjusted)...\n")
  nmi <- rank_features_by_nmi(list(expr_t, meth_t), cluster, C, K)

  expr_rank <- tibble(ensembl_id = rownames(expr_f), nmi_score = nmi[[1]][[1]], nmi_rank = nmi[[2]][[1]]) %>%
    arrange(nmi_rank) %>%
    left_join(ensembl_to_symbol(rownames(expr_f)), by = c("ensembl_id" = "ENSEMBL")) %>%
    rename(gene_symbol = SYMBOL) %>%
    mutate(sex = sex_label, drug = drug_name, omics = "transcriptomics") %>%
    select(sex, drug, omics, ensembl_id, gene_symbol, nmi_score, nmi_rank)

  meth_rank <- tibble(cpg = rownames(meth_f), nmi_score = nmi[[1]][[2]], nmi_rank = nmi[[2]][[2]]) %>%
    arrange(nmi_rank) %>%
    left_join(cpg_ann, by = c("cpg" = "CpG")) %>%
    rename(gene_symbol = Gene) %>%
    mutate(sex = sex_label, drug = drug_name, omics = "methylation") %>%
    select(sex, drug, omics, cpg, gene_symbol, nmi_score, nmi_rank)

  list(W_expr = W_expr, W_meth = W_meth, W_fused = W_fused, K = K,
       cluster_tbl = cluster_tbl, fisher_p = fisher_p, C = C,
       expr_rank = expr_rank, meth_rank = meth_rank)
}

## ---------------------------------------------------------------------
## Run: primary cohort female-Etanercept (n=29), secondary male-Etanercept (n=13)
## ---------------------------------------------------------------------
co_f <- get_cohort("female", "Etanercept")
res_f <- run_joint_snf(co_f, "female")

co_m <- get_cohort("male", "Etanercept")
res_m <- run_joint_snf(co_m, "male")

## ---------------------------------------------------------------------
## Concordance vs. the project's independent, supervised response-driven
## DEG/DMP lists (script 05) -- overlap between response-blind NMI top
## features and response-differential features is the strongest evidence
## a feature is a genuine joint multi-omics biomarker, not just high-variance.
## ---------------------------------------------------------------------
deg_path <- "analyses/data_preparation/results/script5/Table3b_response_driven_DEG_top200.csv"
dmp_path <- "analyses/data_preparation/results/script5/Table4b_response_driven_DMP_top200.csv"
deg_top200 <- read_csv(deg_path, show_col_types = FALSE)
dmp_top200 <- read_csv(dmp_path, show_col_types = FALSE)

annotate_concordance <- function(rank_tbl, ref_tbl, sex_label, join_col, ref_col) {
  ref_ids <- ref_tbl %>% filter(sex == sex_label) %>% pull({{ ref_col }})
  rank_tbl %>% mutate(in_response_driven_top200 = .data[[join_col]] %in% ref_ids)
}

expr_rank_f <- annotate_concordance(res_f$expr_rank, deg_top200, "female", "ensembl_id", ensembl_id)
meth_rank_f <- annotate_concordance(res_f$meth_rank, dmp_top200, "female", "cpg", CpG)
expr_rank_m <- annotate_concordance(res_m$expr_rank, deg_top200, "male", "ensembl_id", ensembl_id)
meth_rank_m <- annotate_concordance(res_m$meth_rank, dmp_top200, "male", "cpg", CpG)

concordance_summary <- bind_rows(
  expr_rank_f %>% slice_head(n = TOP_BIOMARKERS) %>% summarise(sex = "female", omics = "transcriptomics", n_top = TOP_BIOMARKERS, n_concordant = sum(in_response_driven_top200)),
  meth_rank_f %>% slice_head(n = TOP_BIOMARKERS) %>% summarise(sex = "female", omics = "methylation",     n_top = TOP_BIOMARKERS, n_concordant = sum(in_response_driven_top200)),
  expr_rank_m %>% slice_head(n = TOP_BIOMARKERS) %>% summarise(sex = "male",   omics = "transcriptomics", n_top = TOP_BIOMARKERS, n_concordant = sum(in_response_driven_top200)),
  meth_rank_m %>% slice_head(n = TOP_BIOMARKERS) %>% summarise(sex = "male",   omics = "methylation",     n_top = TOP_BIOMARKERS, n_concordant = sum(in_response_driven_top200))
)
cat("\n=== Top-25-by-NMI overlap with independent response-driven top-200 DEG/DMP (script 05) ===\n")
print(concordance_summary)

## ---------------------------------------------------------------------
## Tables
## ---------------------------------------------------------------------
write_csv(bind_rows(res_f$cluster_tbl, res_m$cluster_tbl), file.path(out_dir_base, "tables", "Table_SNFjoint_cluster_assignments_etanercept.csv"))
write_csv(bind_rows(expr_rank_f, expr_rank_m), file.path(out_dir_base, "tables", "Table_SNFjoint_biomarker_ranking_transcriptomics_etanercept.csv"))
write_csv(bind_rows(meth_rank_f, meth_rank_m), file.path(out_dir_base, "tables", "Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv"))
write_csv(concordance_summary, file.path(out_dir_base, "tables", "Table_SNFjoint_concordance_vs_response_driven_DEG_DMP.csv"))

fisher_summary <- tibble(sex = c("female", "male"), drug = "Etanercept", n = c(length(co_f$ids), length(co_m$ids)),
                          n_fused_clusters = c(res_f$C, res_m$C), fisher_p_cluster_vs_response = c(res_f$fisher_p, res_m$fisher_p))
write_csv(fisher_summary, file.path(out_dir_base, "tables", "Table_SNFjoint_cluster_response_association.csv"))

saveRDS(list(female = res_f, male = res_m), file.path(out_dir_base, "SNFjoint_etanercept_fit.rds"))

## ---------------------------------------------------------------------
## Figures -- Frontiers in Immunology grayscale format (same FIG_DPI /
## FIG_WIDTH_CM / theme_frontiers conventions as analyses/data_preparation's
## scripts 02-06: 600 dpi, RGB, 180 mm hard-max width, no in-plot titles --
## captions live in the manuscript text, not on the figure itself).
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

## A patient-similarity matrix is symmetric (row i / column j is the same
## quantity as row j / column i, and row i's own patient is column i's own
## patient) -- so for SNF specifically, BOTH axes need the same treatment:
## the same patient ordering, the same identifying labels, and the same
## cluster/response annotation strip on both the row and column side. This
## helper builds that consistently and is reused for the fused network and
## for each single-omics network in the comparison panel below.
build_ann <- function(cluster_tbl, ord) {
  ann <- data.frame(cluster = factor(cluster_tbl$snf_cluster[ord]), response = cluster_tbl$response[ord])
  rownames(ann) <- cluster_tbl$patient_id[ord]
  n_resp <- nlevels(factor(ann$response))
  ann_colors <- list(
    cluster = setNames(grey(seq(0.75, 0.05, length.out = nlevels(ann$cluster))), levels(ann$cluster)),
    response = setNames(grey(seq(0.85, 0.15, length.out = n_resp)), levels(factor(ann$response)))
  )
  list(ann = ann, ann_colors = ann_colors)
}

## Clamp the diagonal to the off-diagonal max before drawing -- an SNF
## affinity matrix's self-similarity is always far larger than any
## off-diagonal entry, so a color scale spanning the raw matrix collapses
## every off-diagonal cell (the block structure the heatmap exists to
## show) to the same shade.
clamp_diag <- function(W) { diag(W) <- max(W[row(W) != col(W)]); W }

plot_fused_heatmap <- function(res, sex_label, path) {
  ord <- order(res$cluster_tbl$snf_cluster)
  W <- clamp_diag(res$W_fused[ord, ord])
  ids_short <- sub("^BIO-20-", "", res$cluster_tbl$patient_id[ord], ignore.case = TRUE)
  rownames(W) <- colnames(W) <- ids_short
  b <- build_ann(res$cluster_tbl, ord)
  rownames(b$ann) <- ids_short
  ann_col <- b$ann; rownames(ann_col) <- ids_short  # column annotation = same patients, same order (symmetric matrix)
  jpeg(path, width = FIG_WIDTH_CM, height = FIG_WIDTH_CM, units = "cm", res = FIG_DPI, quality = 100)
  pheatmap(W, cluster_rows = FALSE, cluster_cols = FALSE,
           annotation_row = b$ann, annotation_col = ann_col,
           show_rownames = TRUE, show_colnames = TRUE,
           fontsize_row = 5.5, fontsize_col = 5.5, angle_col = 90,
           color = colorRampPalette(c("white", "grey10"))(100),
           annotation_colors = b$ann_colors, annotation_legend = TRUE,
           border_color = NA, fontsize = 9, main = NA)
  dev.off()
}
plot_fused_heatmap(res_f, "Female", file.path(out_dir_base, "figures", "Fig_SNFjoint_fused_heatmap_FEMALE_etanercept.jpg"))
plot_fused_heatmap(res_m, "Male", file.path(out_dir_base, "figures", "Fig_SNFjoint_fused_heatmap_MALE_etanercept.jpg"))

## ---------------------------------------------------------------------
## Advanced multi-omics diagnostics: does the fused network add real joint
## structure beyond what either omics layer shows alone, and how much does
## each layer individually agree with the fusion?
## ---------------------------------------------------------------------

## 1. Small-multiple heatmaps: expression-only, methylation-only, and
## fused networks, ALL patients in the SAME order (by fused cluster) so
## the reader can visually compare block-specific structure to the joint
## structure directly, panel by panel. Each patient-similarity matrix is
## square (n patients x n patients) and each panel gets its own labeled
## row/column axis (patient ID + cluster/response annotation strip on
## BOTH sides, same treatment as the standalone fused heatmap above) --
## an earlier version left both axes blank, which is not a readable
## heatmap. Panels are laid out HORIZONTALLY (one row, 3 columns). The
## actual bug in an earlier version was not the horizontal layout itself
## -- it was pairing a 3-way-narrowed WIDTH with an unchanged, still-tall
## HEIGHT (each panel ended up ~6cm wide but ~16cm tall), which is what
## stretched every square matrix into a visibly elongated rectangle. The
## fix is matching height to width per panel, not switching orientation:
## each panel here targets PANEL_SQ_CM x PANEL_SQ_CM (truly square), so
## the figure's total width is 3x that plus room for the legend --
## wider than Frontiers' single-panel 180mm cap, same trade-off as any
## other 3-up comparison figure (this is flagged in ANALYSIS.md, not
## silently done).
plot_omics_comparison <- function(res, sex_label, path) {
  ord <- order(res$cluster_tbl$snf_cluster)
  ids_short <- sub("^BIO-20-", "", res$cluster_tbl$patient_id[ord], ignore.case = TRUE)
  b <- build_ann(res$cluster_tbl, ord)
  rownames(b$ann) <- ids_short
  ann_col <- b$ann; rownames(ann_col) <- ids_short
  fs <- if (length(ids_short) > 20) 5 else 6.5
  PANEL_SQ_CM <- 11

  make_panel <- function(W, label) {
    Wc <- clamp_diag(W[ord, ord]); rownames(Wc) <- colnames(Wc) <- ids_short
    pheatmap(Wc, cluster_rows = FALSE, cluster_cols = FALSE,
             annotation_row = b$ann, annotation_col = ann_col,
             show_rownames = TRUE, show_colnames = TRUE,
             fontsize_row = fs, fontsize_col = fs, angle_col = 90,
             color = colorRampPalette(c("white", "grey10"))(100),
             annotation_colors = b$ann_colors, annotation_legend = (label == "fused"),
             legend = FALSE, border_color = NA, fontsize = 9, main = label, silent = TRUE)[[4]]
  }
  g1 <- make_panel(res$W_expr, "expression")
  g2 <- make_panel(res$W_meth, "methylation")
  g3 <- make_panel(res$W_fused, "fused")
  jpeg(path, width = PANEL_SQ_CM * 3 + 4, height = PANEL_SQ_CM + 2, units = "cm", res = FIG_DPI, quality = 100)
  gridExtra::grid.arrange(g1, g2, g3, ncol = 3)
  dev.off()
}
plot_omics_comparison(res_f, "Female", file.path(out_dir_base, "figures", "Fig_SNFjoint_omics_comparison_FEMALE_etanercept.jpg"))
plot_omics_comparison(res_m, "Male", file.path(out_dir_base, "figures", "Fig_SNFjoint_omics_comparison_MALE_etanercept.jpg"))

## 2. Concordance NMI (SNFtool::concordanceNetworkNMI): how much does each
## single-omics network's own clustering agree with the fused network's
## clustering (and with the other omics layer's), at the SAME number of
## clusters C used throughout this script. This is the standard SNF
## diagnostic (Wang et al. 2014) for "how much did each data type
## contribute to the fusion" -- high concordance = that layer alone would
## have given a similar clustering; low concordance = the fusion is
## genuinely combining complementary, disagreeing structure.
compute_concordance <- function(res, sex_label) {
  conc <- concordanceNetworkNMI(list(res$W_expr, res$W_meth, res$W_fused), res$C)
  rownames(conc) <- colnames(conc) <- c("expression", "methylation", "fused")
  as_tibble(conc, rownames = "view_row") %>%
    pivot_longer(-view_row, names_to = "view_col", values_to = "nmi") %>%
    mutate(sex = sex_label, drug = "Etanercept") %>%
    select(sex, drug, view_row, view_col, nmi)
}
concordance_f <- compute_concordance(res_f, "female")
concordance_m <- compute_concordance(res_m, "male")
write_csv(bind_rows(concordance_f, concordance_m), file.path(out_dir_base, "tables", "Table_SNFjoint_concordanceNMI_etanercept.csv"))
cat("\n=== Concordance NMI (expression / methylation / fused), female-Etanercept ===\n")
print(concordance_f %>% select(view_row, view_col, nmi) %>% pivot_wider(names_from = view_col, values_from = nmi))
cat("\n=== Concordance NMI (expression / methylation / fused), male-Etanercept ===\n")
print(concordance_m %>% select(view_row, view_col, nmi) %>% pivot_wider(names_from = view_col, values_from = nmi))

plot_concordance_heatmap <- function(conc_tbl, path) {
  m <- conc_tbl %>% select(view_row, view_col, nmi) %>% pivot_wider(names_from = view_col, values_from = nmi) %>% column_to_rownames("view_row") %>% as.matrix()
  jpeg(path, width = FIG_SQ, height = FIG_SQ, units = "cm", res = FIG_DPI, quality = 100)
  pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE, number_format = "%.2f",
           color = colorRampPalette(c("white", "grey10"))(100), border_color = "white",
           fontsize = 10, fontsize_number = 10, legend = FALSE, main = NA)
  dev.off()
}
plot_concordance_heatmap(concordance_f, file.path(out_dir_base, "figures", "Fig_SNFjoint_concordanceNMI_FEMALE_etanercept.jpg"))
plot_concordance_heatmap(concordance_m, file.path(out_dir_base, "figures", "Fig_SNFjoint_concordanceNMI_MALE_etanercept.jpg"))


plot_mds <- function(res, sex_label, path) {
  D <- 1 - res$W_fused
  D <- (D + t(D)) / 2; diag(D) <- 0
  mds <- cmdscale(D, k = 2)
  df <- tibble(x = mds[, 1], y = mds[, 2],
               cluster = factor(res$cluster_tbl$snf_cluster),
               response = res$cluster_tbl$response)
  p <- ggplot(df, aes(x, y, color = cluster, shape = response)) +
    geom_point(size = 3, alpha = 0.9, stroke = 0.8) +
    scale_color_grey(start = 0.75, end = 0.05, name = "SNF cluster") +
    labs(x = "MDS 1", y = "MDS 2", shape = "Response") +
    theme_frontiers
  save_frontiers_fig(p, path, height_cm = FIG_SQ, width_cm = FIG_SQ + 4)
}
plot_mds(res_f, "Female", file.path(out_dir_base, "figures", "Fig_SNFjoint_MDS_FEMALE_etanercept.jpg"))
plot_mds(res_m, "Male", file.path(out_dir_base, "figures", "Fig_SNFjoint_MDS_MALE_etanercept.jpg"))

## Genes/CpGs along the x-axis (bottom), NMI score on y -- same convention
## as Fig_DIABLO_biomarker_heatmap, not the coord_flip()'d horizontal bars
## this used originally.
plot_top_biomarkers <- function(rank_tbl, label_col, sex_label, omics_label, path) {
  df <- rank_tbl %>% slice_head(n = TOP_BIOMARKERS) %>%
    mutate(label = .data[[label_col]], label = ifelse(is.na(label), .data[[label_col]], label)) %>%
    arrange(desc(nmi_score))
  df$label <- factor(df$label, levels = df$label)
  p <- ggplot(df, aes(x = label, y = nmi_score, fill = in_response_driven_top200)) +
    geom_col(color = "black", linewidth = 0.2) +
    scale_fill_manual(values = c(`TRUE` = "grey10", `FALSE` = "grey80"),
                       labels = c(`TRUE` = "in response-driven top200 (script 05)", `FALSE` = "not in response-driven top200"),
                       name = NULL) +
    labs(x = NULL, y = "NMI vs. fused network clustering") +
    theme_frontiers + theme(axis.text.x = element_text(size = 7.5, angle = 90, hjust = 1, vjust = 0.5))
  save_frontiers_fig(p, path, height_cm = FIG_H_STANDARD + 3, width_cm = FIG_WIDTH_CM)
}
plot_top_biomarkers(expr_rank_f %>% mutate(label = ifelse(is.na(gene_symbol), ensembl_id, gene_symbol)), "label", "Female", "transcriptomics",
                     file.path(out_dir_base, "figures", "Fig_SNFjoint_top_biomarkers_FEMALE_transcriptomics.jpg"))
plot_top_biomarkers(meth_rank_f %>% mutate(label = ifelse(is.na(gene_symbol), cpg, sprintf("%s (%s)", cpg, sub(";.*$", "", gene_symbol)))), "label", "Female", "methylation",
                     file.path(out_dir_base, "figures", "Fig_SNFjoint_top_biomarkers_FEMALE_methylation.jpg"))
plot_top_biomarkers(expr_rank_m %>% mutate(label = ifelse(is.na(gene_symbol), ensembl_id, gene_symbol)), "label", "Male", "transcriptomics",
                     file.path(out_dir_base, "figures", "Fig_SNFjoint_top_biomarkers_MALE_transcriptomics.jpg"))
plot_top_biomarkers(meth_rank_m %>% mutate(label = ifelse(is.na(gene_symbol), cpg, sprintf("%s (%s)", cpg, sub(";.*$", "", gene_symbol)))), "label", "Male", "methylation",
                     file.path(out_dir_base, "figures", "Fig_SNFjoint_top_biomarkers_MALE_methylation.jpg"))

cat("\n=== Script 07c (joint SNF biomarker discovery) complete ===\n")
cat("Outputs: analyses/02_female_male_etanercept/results/tables/Table_SNFjoint_*.csv\n")
cat("         analyses/02_female_male_etanercept/results/figures/Fig_SNFjoint_*.jpg\n")
cat("         analyses/02_female_male_etanercept/results/SNFjoint_etanercept_fit.rds\n")
