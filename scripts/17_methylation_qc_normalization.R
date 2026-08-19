# Phase 2b (spec section 6-7): DNA methylation QC / normalization for the
# GSE138653 EPIC array (PBMC only).
#
# No per-sample IDATs exist for this GEO series (GSE138653_RAW.tar contains
# only the platform manifest) -- confirmed in Phase 1. GSE138653_MatrixSignal
# instead gives raw per-probe Methylated/Unmethylated signal intensities and
# detection p-values for every sample, which is enough to replicate the
# substance of a standard minfi/wateRmelon EPIC QC workflow (detection-p
# filtering, beta/M-value computation, SNP-probe removal, sex-chromosome
# handling, quantile normalization) -- EXCEPT bead-count filtering, which is
# only recoverable from raw IDATs and is not available for this series. This
# is documented here rather than silently skipped.
#
# No published cross-reactive/multi-mapping EPIC probe list (e.g. Pidsley
# 2016 supplementary table) or the `maxprobes` package is available in this
# environment, so cross-reactive probe filtering is limited to SNP-affected
# probes (via the EPIC manifest annotation) rather than the full published
# list. Documented as a limitation, not silently applied as if complete.

suppressMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(minfi)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

set.seed(1)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

master <- readRDS("data/processed/patient_matching_master_all80.rds")  # all 80 have methylation

cat("Reading raw methylation signal matrix (866k probes x 80 samples x 3 cols) ...\n")
sig <- fread("data/raw/GSE138653_MatrixSignal.csv.gz")
cat("Loaded:", nrow(sig), "probes x", (ncol(sig) - 1) / 3, "samples\n")

probe_ids <- sig[[1]]
sample_titles <- unique(gsub("__.*$", "", colnames(sig)[-1]))
cat("Sample titles (first 3):", head(sample_titles, 3), "\n")

get_mat <- function(suffix) {
  cols <- paste0(sample_titles, suffix)
  m <- as.matrix(sig[, ..cols])
  rownames(m) <- probe_ids
  colnames(m) <- sample_titles
  m
}
U <- get_mat("__UnmethylatedSignal")
M <- get_mat("__MethylatedSignal")
detP <- get_mat("__DectionPval")
rm(sig); gc()

# map sample titles -> patient_id via the master table. Methylation series
# titles use a "DNA_" prefix (e.g. DNA_E_n_01) where the RNA series uses
# "PBMC_" (e.g. PBMC_E_n_01) for the same patient/drug/response code.
title_map <- master %>%
  transmute(title_meth = tolower(gsub("^PBMC", "DNA", title_rna_pbmc)), patient_id, sex, response, drug)
colnames_lc <- tolower(colnames(U))
stopifnot(all(colnames_lc %in% title_map$title_meth))
ord <- match(colnames_lc, title_map$title_meth)
patient_ids <- title_map$patient_id[ord]
colnames(U) <- colnames(M) <- colnames(detP) <- patient_ids

# ---- Sample-level QC: detection p-value failure rate ----------------------
sample_fail_rate <- colMeans(detP > 0.01)
sample_qc <- tibble(patient_id = colnames(detP), pct_probes_failed = 100 * sample_fail_rate)
bad_samples <- sample_qc %>% filter(pct_probes_failed > 1)  # standard threshold: >1% failed probes
cat("\nSamples failing >1% probes at detP<0.01 threshold:", nrow(bad_samples), "\n")
if (nrow(bad_samples) > 0) print(bad_samples)

# ---- Probe-level QC: fraction of samples failing detection --------------
probe_fail_rate <- rowMeans(detP > 0.01)
keep_probes_detp <- probe_fail_rate <= 0.05  # standard threshold: probe removed if failing in >5% of samples
cat("Probes retained after detection-p filtering (<=5% sample failure):",
    sum(keep_probes_detp), "/", length(keep_probes_detp), "\n")

# ---- SNP-affected probe filtering (via EPIC manifest annotation) --------
ann <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
ann <- ann[match(probe_ids, rownames(ann)), ]
snp_affected <- !is.na(ann$Probe_rs) | !is.na(ann$CpG_rs) | !is.na(ann$SBE_rs)
cat("Probes SNP-affected (Probe_rs/CpG_rs/SBE_rs):", sum(snp_affected, na.rm = TRUE), "\n")

# ---- sex-chromosome probes: kept separately for a sex-check, excluded from
# the primary autosomal analysis matrix -------------------------------------
is_sex_chr <- ann$chr %in% c("chrX", "chrY")
cat("Sex-chromosome probes:", sum(is_sex_chr, na.rm = TRUE), "\n")

keep_autosomal <- keep_probes_detp & !snp_affected & !is_sex_chr & !is.na(ann$chr)
cat("\nFinal QC-passing autosomal probes:", sum(keep_autosomal), "/", length(keep_autosomal), "\n")

# ---- beta / M-values ------------------------------------------------------
beta_all <- M / (M + U + 100)
beta_all <- pmin(pmax(beta_all, 1e-4), 1 - 1e-4)

# ---- sex check: predicted sex from mean chrX beta vs reported sex ---------
chrX_probes <- rownames(ann)[ann$chr == "chrX" & !is.na(ann$chr)]
chrX_probes <- intersect(chrX_probes, rownames(beta_all))
mean_chrX_beta <- colMeans(beta_all[chrX_probes, , drop = FALSE], na.rm = TRUE)
sex_check <- tibble(patient_id = names(mean_chrX_beta), mean_chrX_beta = mean_chrX_beta) %>%
  left_join(title_map %>% select(patient_id, reported_sex = sex), by = "patient_id")
km <- kmeans(sex_check$mean_chrX_beta, centers = 2)
sex_check$cluster <- km$cluster
# label clusters by mean beta: lower mean chrX beta (more hypomethylated/active X in males with 1 copy... )
# rather than assume direction, just check concordance both ways and report whichever is consistent
tab <- table(sex_check$cluster, sex_check$reported_sex)
cat("\nSex-check (2-means clustering on mean chrX beta) vs reported sex:\n")
print(tab)
concordance <- max(sum(diag(tab)), sum(tab) - sum(diag(tab))) / sum(tab)
cat("Best-alignment concordance:", round(100 * concordance, 1), "%\n")
write_csv(sex_check, "results/tables/Methylation_sex_check.csv")

# ---- normalize (probe-type-stratified quantile normalization: standard,
# fast, addresses Type I/II design bias without requiring IDAT-derived
# control probes needed by functional/noob normalization) -----------------
beta_qc <- beta_all[keep_autosomal, , drop = FALSE]
probe_type <- ann$Type[match(rownames(beta_qc), rownames(ann))]

normalize_by_type <- function(beta, type) {
  out <- beta
  for (t in unique(type)) {
    idx <- which(type == t)
    out[idx, ] <- limma::normalizeQuantiles(beta[idx, , drop = FALSE])
  }
  out
}
cat("\nNormalizing (quantile normalization stratified by Infinium Type I/II)...\n")
beta_norm <- normalize_by_type(beta_qc, probe_type)
beta_norm <- pmin(pmax(beta_norm, 1e-4), 1 - 1e-4)
mval_norm <- log2(beta_norm / (1 - beta_norm))

cat("Final methylation matrix:", nrow(beta_norm), "CpGs x", ncol(beta_norm), "patients\n")

# ---- PCA on M-values -------------------------------------------------------
pca <- prcomp(t(mval_norm), scale. = TRUE, rank. = 10)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df <- as.data.frame(pca$x) %>% mutate(patient_id = rownames(.)) %>%
  left_join(title_map, by = "patient_id")
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = sex, shape = response)) +
  geom_point(size = 2.5, alpha = 0.85) +
  labs(title = "Methylation PCA (M-values, QC-passing autosomal CpGs)",
       x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_bw()
ggsave("results/figures/Methylation_PCA.png", p_pca, width = 6.5, height = 5, dpi = 150)

pc_mat <- pca$x
d2 <- mahalanobis(pc_mat, colMeans(pc_mat), cov(pc_mat))
outlier_thresh <- qchisq(0.999, df = ncol(pc_mat))
meth_outliers <- rownames(pc_mat)[d2 > outlier_thresh]
cat("PCA-based methylation outliers (p<0.001):", length(meth_outliers),
    if (length(meth_outliers) > 0) paste("->", paste(meth_outliers, collapse = ", ")) else "", "\n")

# ---- save PATIENT x CpG matrices ------------------------------------------
saveRDS(list(beta = beta_norm, mval = mval_norm, annotation = ann[keep_autosomal, ],
             sample_qc = sample_qc, sex_check = sex_check, outliers = meth_outliers,
             var_exp = var_exp),
        "data/processed/methylation_qc.rds")
write.csv(t(beta_norm), "data/processed/methylation_beta_PBMC_patient_by_cpg.csv")
write.csv(t(mval_norm), "data/processed/methylation_Mvalue_PBMC_patient_by_cpg.csv")

qc_summary <- tibble(
  metric = c("Total probes (EPIC array)", "Probes failing detection-p QC (removed)",
             "SNP-affected probes (removed)", "Sex-chromosome probes (excluded from autosomal matrix)",
             "Final QC-passing autosomal CpGs", "Samples", "Samples failing sample-level QC (>1% probes)",
             "Sex-check concordance (%)", "PCA-based sample outliers"),
  value = c(length(probe_ids), sum(!keep_probes_detp), sum(snp_affected, na.rm = TRUE),
            sum(is_sex_chr, na.rm = TRUE), sum(keep_autosomal), ncol(beta_norm), nrow(bad_samples),
            round(100 * concordance, 1), length(meth_outliers))
)
write_csv(qc_summary, "results/tables/Methylation_QC_summary.csv")
print(qc_summary)

cat("\n=== Phase 2b (methylation QC/normalization) complete ===\n")
