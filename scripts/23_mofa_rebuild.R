#!/usr/bin/env Rscript
## Phase 6a (spec section 14): MOFA+ on the full-rebuild matched cohort,
## generalizing this chapter's existing "textbook" MOFA+ workflow
## (scripts/14_mofa_textbook_workflow.R: convergence_mode="slow", standard
## variance-decomposition + correlate_factors_with_covariates diagnostics,
## use_basilisk=FALSE with system Python -- basilisk's bundled conda env
## segfaults on this host, documented in script 11's header).
##
## Unlike DIABLO, MOFA does its own regularized factorization and does not
## need supervised pre-selection to stay tractable at genome scale, so this
## runs on the FULL QC-passing feature space (all RNA genes, all
## promoter-level methylation features) -- run POOLED (primary, n=79, with
## sex/response/drug etc. correlated against factors post hoc, never used
## to drive factorization) and sex-stratified (secondary, matching this
## chapter's other analyses) rather than restricted to the candidate panels.

suppressMessages({
  library(reticulate)
  library(MOFA2)
  library(dplyr)
  library(readr)
  library(ggplot2)
})
set.seed(42)
use_python("/opt/anaconda3/bin/python3", required = TRUE)

resdir <- "results"
figdir <- file.path(resdir, "figures_mofa_rebuild")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

master <- readRDS("data/processed/patient_matching_master.rds")
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm[, master$patient_id]
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]
# drop zero-variance features
logcpm <- logcpm[apply(logcpm, 1, function(r) var(r) > 0), ]
promoter_mval <- promoter_mval[apply(promoter_mval, 1, function(r) var(r) > 0), ]

run_mofa_rebuild <- function(cohort_label, patient_ids) {
  expr <- logcpm[, patient_ids, drop = FALSE]
  meth <- promoter_mval[, patient_ids, drop = FALSE]
  meta_s <- master[match(patient_ids, master$patient_id), ]

  cat(sprintf("\n========== [%s] MOFA+ rebuild: n=%d | %d genes, %d meth features ==========\n",
              cohort_label, length(patient_ids), nrow(expr), nrow(meth)))

  mofa_obj <- create_mofa(list(expression = expr, methylation = meth))
  sample_meta <- data.frame(
    sample = meta_s$patient_id,
    response = as.numeric(meta_s$response != "no"),
    sex = as.numeric(factor(meta_s$sex)),
    drug = as.numeric(factor(meta_s$drug)),
    rf_positive = as.numeric(factor(meta_s$rf_positive)),
    accp_positive = as.numeric(factor(meta_s$accp_positive)),
    age = meta_s$age
  )
  samples_metadata(mofa_obj) <- sample_meta

  model_opts <- get_default_model_options(mofa_obj)
  model_opts$num_factors <- min(15, length(patient_ids) - 1)
  train_opts <- get_default_training_options(mofa_obj)
  train_opts$seed <- 42; train_opts$verbose <- FALSE
  train_opts$convergence_mode <- "slow"
  mofa_obj <- prepare_mofa(mofa_obj, model_options = model_opts, training_options = train_opts)

  cat("  Training (convergence_mode='slow')...\n")
  fit <- tryCatch(run_mofa(mofa_obj, use_basilisk = FALSE, save_data = FALSE),
                   error = function(e) { cat("  MOFA run failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) return(NULL)
  cat("  Trained:", ncol(get_factors(fit)[[1]]), "active factors retained\n")

  tryCatch({
    p1 <- plot_variance_explained(fit, x = "view", y = "factor")
    ggsave(file.path(figdir, sprintf("variance_explained_%s.png", cohort_label)), p1, width = 6, height = 5, dpi = 200)
  }, error = function(e) cat("  plot_variance_explained failed:", conditionMessage(e), "\n"))

  covars <- c("response", "sex", "drug", "rf_positive", "accp_positive", "age")
  if (cohort_label != "pooled") covars <- setdiff(covars, "sex")
  corr_data <- NULL
  tryCatch({
    p2 <- correlate_factors_with_covariates(fit, covariates = covars, plot = "log_pval")
    ggsave(file.path(figdir, sprintf("factor_covariate_correlation_%s.png", cohort_label)), p2, width = 7, height = 5, dpi = 200)
    corr_data <- correlate_factors_with_covariates(fit, covariates = covars, plot = "log_pval", return_data = TRUE)
  }, error = function(e) cat("  correlate_factors_with_covariates failed:", conditionMessage(e), "\n"))

  nfac <- ncol(get_factors(fit)[[1]])
  for (k in seq_len(min(nfac, 5))) {
    for (v in c("expression", "methylation")) {
      tryCatch({
        p3 <- plot_top_weights(fit, view = v, factors = k, nfeatures = 10)
        ggsave(file.path(figdir, sprintf("top_weights_%s_factor%d_%s.png", cohort_label, k, v)), p3, width = 6, height = 5, dpi = 200)
      }, error = function(e) NULL)
    }
  }

  list(cohort = cohort_label, fit = fit, corr_data = corr_data, sample_meta = sample_meta)
}

res_pooled <- run_mofa_rebuild("pooled", master$patient_id)
res_f <- run_mofa_rebuild("FEMALE", master$patient_id[master$sex == "F"])
res_m <- run_mofa_rebuild("MALE", master$patient_id[master$sex == "M"])

saveRDS(res_pooled, file.path(resdir, "mofa_rebuild_pooled_fit.rds"))
saveRDS(res_f, file.path(resdir, "mofa_rebuild_FEMALE_fit.rds"))
saveRDS(res_m, file.path(resdir, "mofa_rebuild_MALE_fit.rds"))

extract_corr_table <- function(res) {
  if (is.null(res) || is.null(res$corr_data)) return(NULL)
  # correlate_factors_with_covariates(..., return_data=TRUE) returns a plain
  # (factor x covariate) matrix of -log10(p) in this MOFA2 version, not a
  # list with $coeff.
  as.data.frame(as.table(res$corr_data)) %>%
    setNames(c("factor", "covariate", "neg_log10_pval")) %>%
    mutate(cohort = res$cohort, p_value = 10^(-neg_log10_pval))
}
corr_all <- bind_rows(lapply(list(res_pooled, res_f, res_m), extract_corr_table)) %>% arrange(p_value)
write_csv(corr_all, "results/tables/Table7_mofa_factor_covariate_pvalues.csv")

cat("\n=== MOFA+ rebuild: factor x covariate association p-values (top 20) ===\n")
print(head(corr_all %>% select(cohort, factor, covariate, p_value), 20))
resp_rows <- corr_all %>% filter(covariate == "response")
cat(sprintf("\nFactor <-> RESPONSE specifically: %d/%d nominal p<0.05\n",
            sum(resp_rows$p_value < 0.05, na.rm = TRUE), nrow(resp_rows)))
print(resp_rows %>% select(cohort, factor, p_value))

cat("\nDiagnostic plots written to:", figdir, "\nDone.\n")
