#!/usr/bin/env Rscript
## Response-BLIND preprocessing of the full-feature multi-omics matrices.
## No feature is chosen, dropped, or ranked using EULAR response at this
## stage -- every filter here is a standard QC step applied identically
## regardless of outcome label, so it cannot bias the downstream predictive
## test (Robinson & Oshlack 2010; Ritchie et al. 2015; Du et al. 2010).
##
##  Expression (RNA-seq counts, PBMC, all genes):
##   - edgeR::filterByExpr (library-size-aware low-count filter)
##   - TMM normalization + log2-CPM (edgeR::calcNormFactors, edgeR::cpm)
##  Methylation (EPIC array beta values, all CpGs):
##   - drop probes with any missing beta
##   - drop chrX/chrY probes (standard for pooled/autosomal analyses; sex is
##     already the stratifying variable, so sex-chromosome probes are
##     structurally confounded with the stratum itself)
##   - drop probes overlapping a common SNP at the CpG or single-base-
##     extension site (IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
##   - beta -> M-value transform (Du et al. 2010) for modeling; beta
##     retained for interpretation/plotting

suppressMessages({
  library(data.table)
  library(edgeR)
  library(minfi)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"

meta     <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
expr_mat <- readRDS(file.path(datadir, "expression_ALLGENES_PBMC_matrix.rds"))
meth_mat <- readRDS(file.path(datadir, "methylation_ALLCPG_matrix.rds"))
stopifnot(identical(colnames(expr_mat), meta$patient_id),
          identical(colnames(meth_mat), meta$patient_id))

cat("Input: expression", nrow(expr_mat), "genes,  methylation", nrow(meth_mat), "CpGs,",
    ncol(expr_mat), "patients\n")

## ---------------------------------------------------------------------
## 1. Expression: filterByExpr + TMM + log2-CPM
## ---------------------------------------------------------------------
group <- factor(paste(meta$sex, meta$eular_response, sep = "_"))
keep_genes <- filterByExpr(expr_mat, group = group)
cat("\nExpression filterByExpr (group = sex x response, library-size aware):",
    sum(keep_genes), "/", length(keep_genes), "genes retained\n")

dge <- DGEList(counts = expr_mat[keep_genes, ])
dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 1)   ## genes x patients

## ---------------------------------------------------------------------
## 2. Methylation: NA / sex-chromosome / SNP-affected probe removal
## ---------------------------------------------------------------------
n_na <- rowSums(is.na(meth_mat))
keep_complete <- n_na == 0
cat("\nMethylation: dropping", sum(!keep_complete), "probes with any missing beta\n")

anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
anno_dt <- as.data.table(anno, keep.rownames = "cpg_id")

probes_complete <- rownames(meth_mat)[keep_complete]
anno_sub <- anno_dt[cpg_id %in% probes_complete]

autosomal <- anno_sub[!chr %in% c("chrX", "chrY"), cpg_id]
no_snp <- anno_sub[(is.na(Probe_rs) | Probe_rs == "") &
                    (is.na(CpG_rs)   | CpG_rs == "")   &
                    (is.na(SBE_rs)   | SBE_rs == ""), cpg_id]

keep_cpgs <- intersect(probes_complete, intersect(autosomal, no_snp))
cat("Methylation: dropping", length(probes_complete) - length(intersect(probes_complete, autosomal)),
    "chrX/chrY probes, and", length(probes_complete) - length(intersect(probes_complete, no_snp)),
    "SNP-affected probes (may overlap)\n")
cat("Methylation: FINAL", length(keep_cpgs), "/", nrow(meth_mat), "autosomal, complete, SNP-clean CpGs retained\n")

beta_mat <- meth_mat[keep_cpgs, ]
beta_clipped <- pmin(pmax(beta_mat, 0.001), 0.999)   ## avoid +/-Inf at the M-value transform
mval_mat <- log2(beta_clipped / (1 - beta_clipped))  ## CpGs x patients

stopifnot(identical(colnames(logcpm), meta$patient_id),
          identical(colnames(mval_mat), meta$patient_id))

## ---------------------------------------------------------------------
## 3. Save full-cohort processed matrices + per-sex splits
## ---------------------------------------------------------------------
saveRDS(logcpm,   file.path(datadir, "expression_logCPM_ALLGENES.rds"))
saveRDS(mval_mat, file.path(datadir, "methylation_Mvalue_ALLCPG.rds"))
saveRDS(beta_mat, file.path(datadir, "methylation_beta_ALLCPG.rds"))

for (s in c("F", "M")) {
  pts <- meta[sex == s, patient_id]
  saveRDS(logcpm[, pts],   file.path(datadir, sprintf("expression_logCPM_%s.rds",
                                                        ifelse(s == "F", "FEMALE", "MALE"))))
  saveRDS(mval_mat[, pts], file.path(datadir, sprintf("methylation_Mvalue_%s.rds",
                                                        ifelse(s == "F", "FEMALE", "MALE"))))
  cat(sprintf("\n%s: n=%d patients, %d genes, %d CpGs\n",
              ifelse(s == "F", "FEMALE", "MALE"), length(pts), nrow(logcpm), nrow(mval_mat)))
}

qc_summary <- data.table(
  step = c("raw_genes", "genes_after_filterByExpr",
           "raw_cpgs", "cpgs_after_complete_autosomal_nosnp"),
  n = c(nrow(expr_mat), sum(keep_genes), nrow(meth_mat), length(keep_cpgs))
)
fwrite(qc_summary, "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results/00_QC_feature_filtering_summary.csv")
print(qc_summary)
cat("\nDone.\n")
