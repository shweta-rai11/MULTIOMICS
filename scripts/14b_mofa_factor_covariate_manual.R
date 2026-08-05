#!/usr/bin/env Rscript
## MOFA2's built-in correlate_factors_with_covariates() returns degenerate
## p=1.0 for most factor x covariate pairs in this small-n, few-factor
## setting (verified against manual cor.test(): e.g. MALE Factor1 x
## response manually gives r=0.325, p=0.130, not the package's p=1.0).
## This script recomputes every factor x covariate association directly
## with cor.test() -- the authoritative numbers for this dataset. The
## package's plot_variance_explained() and plot_top_weights() outputs from
## script 14 are unaffected (they don't go through this broken code path).

suppressMessages({
  library(reticulate); use_python("/opt/anaconda3/bin/python3", required = TRUE)
  library(MOFA2)
  library(data.table)
})
resdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
covars <- c("response", "drug", "rf_positive", "accp_positive", "age", "smoking", "bmi")

manual_corr <- function(sex_label) {
  res <- readRDS(file.path(resdir, sprintf("mofa_textbook_%s_fit.rds", sex_label)))
  Z <- get_factors(res$fit)[[1]]
  sm <- res$sample_meta
  stopifnot(identical(rownames(Z), sm$sample))
  rbindlist(lapply(seq_len(ncol(Z)), function(k) {
    rbindlist(lapply(covars, function(cv) {
      ct <- cor.test(Z[, k], sm[[cv]])
      data.table(sex = sex_label, factor = paste0("Factor", k), covariate = cv,
                 r = unname(ct$estimate), p_value = ct$p.value)
    }))
  }))
}
corr_all <- rbind(manual_corr("FEMALE"), manual_corr("MALE"))
corr_all[, p_fdr := p.adjust(p_value, method = "BH")]
setorder(corr_all, p_value)
fwrite(corr_all, file.path(resdir, "mofa_textbook_factor_covariate_pvalues.csv"))

cat("=== MOFA+ factor x covariate association (manual cor.test, all factors x all covariates) ===\n")
print(corr_all)
resp_rows <- corr_all[covariate == "response"]
cat(sprintf("\nFactor <-> RESPONSE specifically: %d/%d nominal p<0.05\n",
            sum(resp_rows$p_value < 0.05), nrow(resp_rows)))
print(resp_rows)
cat(sprintf("\nAll factor x covariate tests: %d/%d nominal p<0.05; %d survive FDR<0.10\n",
            sum(corr_all$p_value < 0.05), nrow(corr_all), sum(corr_all$p_fdr < 0.10)))
print(corr_all[p_value < 0.05])
cat("\nDone.\n")
