#!/usr/bin/env Rscript
suppressMessages(library(data.table))

outdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"

## per-feature z-score standardization: mean 0, sd 1 -- not hard-bounded, not
## dictated by a single extreme patient the way min-max is at small n. This is
## the standard preprocessing for PLS/DIABLO-type multi-block models.
zscore <- function(x) {
  (x - mean(x)) / sd(x)
}

scale_sex_table <- function(path, gene_cols) {
  dt <- fread(path)
  cpg_cols <- grep("^cg", names(dt), value = TRUE)
  clinical_cols <- setdiff(names(dt), c(gene_cols, cpg_cols))

  ## expression: log2(count+1) [corrects RNA-seq right-skew] then per-gene z-score
  expr_scaled <- copy(dt[, ..gene_cols])
  for (g in gene_cols) {
    lg <- log2(expr_scaled[[g]] + 1)
    expr_scaled[[g]] <- zscore(lg)
  }

  ## methylation: per-CpG z-score of the observed beta values in this cohort
  meth_scaled <- copy(dt[, ..cpg_cols])
  for (cg in cpg_cols) {
    meth_scaled[[cg]] <- zscore(meth_scaled[[cg]])
  }

  out <- cbind(dt[, ..clinical_cols], expr_scaled, meth_scaled)

  ## categorical encoding, replacing the original text labels
  out[, sex_encoded := fifelse(sex == "M", 1L, 0L)]                                   # nominal: F=0, M=1
  out[, drug_encoded := fifelse(drug_meth == "Etn", 1L, 0L)]                          # nominal: Ada=0, Etn=1
  out[, eular_response_encoded := fcase(                                              # ordinal: increasing response
    eular_response == "no", 0L,
    eular_response == "moderate", 1L,
    eular_response == "good", 2L
  )]
  out[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]   # binary target: 0/1

  out[, c("sex", "drug_meth", "eular_response", "response_binary") := NULL]

  out
}

female_genes <- c("IKZF3", "PGAP3", "INPP5B", "PHF19", "MED1", "SMARCC2", "CDC37", "SH2B1")
male_genes   <- c("IKZF3", "PGAP3", "INPP5B", "MED1", "SMARCC2", "AP4B1", "NCOA5", "PHF19", "TAB1")

female_scaled <- scale_sex_table(file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE.csv"), female_genes)
male_scaled   <- scale_sex_table(file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE.csv"), male_genes)

fwrite(female_scaled, file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"))
fwrite(male_scaled,   file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"))

female_cpg_cols <- grep("^cg", names(female_scaled), value = TRUE)
male_cpg_cols   <- grep("^cg", names(male_scaled), value = TRUE)

cat("=== FEMALE scaled preview ===\n")
print(female_scaled[1:5, c("patient_id", "eular_response_encoded", "IKZF3", "PGAP3", female_cpg_cols[1:2]), with = FALSE], digits = 4)

cat("\n=== MALE scaled preview ===\n")
print(male_scaled[1:5, c("patient_id", "eular_response_encoded", "IKZF3", "PGAP3", male_cpg_cols[1:2]), with = FALSE], digits = 4)

cat("\nFEMALE scaled expression -- mean / sd (should be ~0 / 1):\n")
print(rbind(mean = sapply(female_scaled[, ..female_genes], mean), sd = sapply(female_scaled[, ..female_genes], sd)))
cat("FEMALE scaled methylation -- mean / sd (should be ~0 / 1):\n")
print(rbind(mean = sapply(female_scaled[, ..female_cpg_cols], mean), sd = sapply(female_scaled[, ..female_cpg_cols], sd))[, 1:5])

cat("\nMALE scaled expression -- mean / sd (should be ~0 / 1):\n")
print(rbind(mean = sapply(male_scaled[, ..male_genes], mean), sd = sapply(male_scaled[, ..male_genes], sd)))
cat("MALE scaled methylation -- mean / sd (should be ~0 / 1):\n")
print(rbind(mean = sapply(male_scaled[, ..male_cpg_cols], mean), sd = sapply(male_scaled[, ..male_cpg_cols], sd))[, 1:5])

cat("\nDone.\n")
