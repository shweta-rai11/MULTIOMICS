# Phase 2a (spec section 5): RNA-seq QC / filtering / normalization for
# PBMC (primary tissue), CD14+ monocytes and CD4+ T cells (secondary,
# cell-type-specific sensitivity analyses per spec section 21).
#
# Raw counts (data/raw/{PBMC,CD14,CD4}_counts.csv) are already integer read
# counts per the original study's own upstream processing -- not raw FASTQ,
# but genuine raw counts (not normalized/log-transformed), so a standard
# edgeR/limma-voom workflow is appropriate (never apply microarray
# normalization to RNA-seq counts).
#
# No sequencing-batch covariate exists in GEO metadata for this series
# (single instrument, single library prep, single sequencingid prefix
# across all 240 samples) -- batch assessment here is PCA-based visual
# inspection only, documented as such rather than assumed away.

suppressMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(pheatmap)
})

set.seed(1)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

master <- readRDS("data/processed/patient_matching_master.rds")  # n=79, PBMC counts confirmed present
master_all <- readRDS("data/processed/patient_matching_master_all80.rds")

qc_one_tissue <- function(tissue, counts_path, title_col, patients) {
  cat("\n===== RNA-seq QC:", tissue, "=====\n")
  raw <- read.csv(counts_path, row.names = 1, check.names = FALSE)
  colnames(raw) <- tolower(colnames(raw))

  pts <- patients %>% filter(!is.na(.data[[title_col]])) %>%
    mutate(title_lc = tolower(.data[[title_col]])) %>%
    filter(title_lc %in% colnames(raw))
  cat("Patients with", tissue, "counts available:", nrow(pts), "/", nrow(patients), "\n")

  mat <- raw[, pts$title_lc, drop = FALSE]
  colnames(mat) <- pts$patient_id
  pts <- pts %>% arrange(match(patient_id, colnames(mat)))

  lib_sizes <- colSums(mat)
  cat("Library size range:", round(min(lib_sizes)/1e6, 2), "-", round(max(lib_sizes)/1e6, 2), "million reads\n")

  dge <- DGEList(counts = as.matrix(mat), samples = pts)
  keep <- filterByExpr(dge, group = dge$samples$response)
  cat("Genes retained after filterByExpr:", sum(keep), "/", nrow(dge), "\n")
  dge <- dge[keep, , keep.lib.sizes = FALSE]

  dge <- calcNormFactors(dge, method = "TMM")
  cat("TMM norm factor range:", round(min(dge$samples$norm.factors), 3), "-",
      round(max(dge$samples$norm.factors), 3), "\n")

  design <- model.matrix(~1, data = dge$samples)
  v <- voom(dge, design, plot = FALSE)
  logcpm <- v$E  # gene x patient, voom-transformed log2-CPM

  # PCA on the voom matrix
  pca <- prcomp(t(logcpm), scale. = TRUE)
  var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pca_df <- as.data.frame(pca$x[, 1:min(5, ncol(pca$x))]) %>%
    mutate(patient_id = rownames(.)) %>%
    left_join(pts, by = "patient_id")

  p_pca <- ggplot(pca_df, aes(PC1, PC2, color = sex, shape = response)) +
    geom_point(size = 2.5, alpha = 0.85) +
    labs(title = paste0("RNA-seq PCA - ", tissue),
         x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")) +
    theme_bw()
  ggsave(paste0("results/figures/RNA_PCA_", tissue, ".png"), p_pca, width = 6.5, height = 5, dpi = 150)

  # outlier detection: Mahalanobis-style distance on top PCs (>3 SD flagged), not silently dropped
  pc_mat <- pca$x[, 1:min(10, ncol(pca$x))]
  center <- colMeans(pc_mat); covm <- cov(pc_mat)
  d2 <- mahalanobis(pc_mat, center, covm)
  outlier_thresh <- qchisq(0.999, df = ncol(pc_mat))
  outliers <- rownames(pc_mat)[d2 > outlier_thresh]
  cat("PCA-based outliers (Mahalanobis p<0.001 on top PCs):", length(outliers),
      if (length(outliers) > 0) paste("->", paste(outliers, collapse = ", ")) else "", "\n")

  # hierarchical clustering
  hc <- hclust(dist(t(logcpm)), method = "average")
  png(paste0("results/figures/RNA_hclust_", tissue, ".png"), width = 1200, height = 500, res = 150)
  plot(hc, main = paste0("Hierarchical clustering - ", tissue), xlab = "", sub = "", cex = 0.5)
  dev.off()

  list(logcpm = logcpm, dge = dge, patients = pts, outliers = outliers, var_exp = var_exp)
}

pbmc <- qc_one_tissue("PBMC", "data/raw/PBMC_counts.csv", "title_rna_pbmc", master)
cd14  <- qc_one_tissue("CD14", "data/raw/CD14_counts.csv", "title_rna_cd14", master)
cd4   <- qc_one_tissue("CD4",  "data/raw/CD4_counts.csv",  "title_rna_cd4",  master)

saveRDS(pbmc, "data/processed/rnaseq_qc_PBMC.rds")
saveRDS(cd14, "data/processed/rnaseq_qc_CD14.rds")
saveRDS(cd4,  "data/processed/rnaseq_qc_CD4.rds")

# clean PATIENT x GENE matrices (primary output for downstream modeling)
write.csv(t(pbmc$logcpm), "data/processed/rnaseq_logCPM_PBMC_patient_by_gene.csv")
write.csv(t(cd14$logcpm), "data/processed/rnaseq_logCPM_CD14_patient_by_gene.csv")
write.csv(t(cd4$logcpm),  "data/processed/rnaseq_logCPM_CD4_patient_by_gene.csv")

qc_summary <- tibble(
  tissue = c("PBMC", "CD14", "CD4"),
  n_patients = c(ncol(pbmc$logcpm), ncol(cd14$logcpm), ncol(cd4$logcpm)),
  n_genes_retained = c(nrow(pbmc$logcpm), nrow(cd14$logcpm), nrow(cd4$logcpm)),
  n_pca_outliers = c(length(pbmc$outliers), length(cd14$outliers), length(cd4$outliers)),
  pc1_var_pct = c(pbmc$var_exp[1], cd14$var_exp[1], cd4$var_exp[1]),
  pc2_var_pct = c(pbmc$var_exp[2], cd14$var_exp[2], cd4$var_exp[2])
)
write_csv(qc_summary, "results/tables/RNAseq_QC_summary.csv")
print(qc_summary)

cat("\n=== Phase 2a (RNA-seq QC/normalization) complete ===\n")
