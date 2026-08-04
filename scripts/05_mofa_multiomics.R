#!/usr/bin/env Rscript
## Standard multi-omics factor analysis (MOFA2) as a complementary method to
## DIABLO (scripts 03-04). MOFA is UNSUPERVISED: it decomposes the
## expression + methylation blocks into latent factors that explain shared
## and block-specific variance, blind to response. The response association
## is tested AFTER training, as is standard MOFA practice -- this also means
## permutation testing does not need to retrain MOFA (it doesn't see Y), only
## the much cheaper downstream factor~response test, so we permute that step.
##
## Per sex:
##  1. Train MOFA (expression view + methylation view), num_factors = 4.
##  2. Test association of each factor with response_binary_encoded
##     (logistic regression), with a permutation-based correction for having
##     tested multiple factors (max-T / min-p permutation).
##  3. Extract top feature weights per view for the response-associated
##     factor(s) -- the multi-omic signature MOFA implicates.

suppressMessages({
  library(data.table)
  library(MOFA2)
  library(parallel)
})

set.seed(42)

root    <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified"
datadir <- file.path(root, "data")
resdir  <- file.path(root, "results")
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

NUM_FACTORS <- 4
NPERM <- 2000  # cheap: only refits logistic regressions, not MOFA itself

## non-feature columns present in the *_SCALED.csv files (everything else is
## either a methylation CpG (name starts with "cg") or an expression gene)
NON_FEATURE_COLS <- c("patient_id", "gsm_meth", "title_meth", "age",
                       "sex_encoded", "drug_encoded", "eular_response_encoded", "response_binary_encoded")

run_mofa_sex <- function(path, sex_label, num_factors = NUM_FACTORS) {
  dt <- fread(path)
  cpg_cols  <- grep("^cg", names(dt), value = TRUE)
  gene_cols <- setdiff(names(dt), c(NON_FEATURE_COLS, cpg_cols))

  expr_m <- t(as.matrix(dt[, ..gene_cols])); colnames(expr_m) <- as.character(dt$patient_id)
  meth_m <- t(as.matrix(dt[, ..cpg_cols]));  colnames(meth_m) <- as.character(dt$patient_id)

  mofa_obj <- create_mofa(list(expression = expr_m, methylation = meth_m))
  mopts <- get_default_model_options(mofa_obj); mopts$num_factors <- num_factors
  dopts <- get_default_data_options(mofa_obj)
  topts <- get_default_training_options(mofa_obj); topts$seed <- 42; topts$verbose <- FALSE
  mofa_obj <- prepare_mofa(mofa_obj, model_options = mopts, data_options = dopts, training_options = topts)

  outfile <- file.path(tempdir(), sprintf("mofa_%s.hdf5", tolower(sex_label)))
  mofa_trained <- run_mofa(mofa_obj, outfile = outfile, use_basilisk = TRUE, save_data = TRUE)

  Z <- get_factors(mofa_trained)[[1]]                      # N x num_factors
  Z <- Z[as.character(dt$patient_id), , drop = FALSE]
  y <- dt$response_binary_encoded
  names(y) <- as.character(dt$patient_id)
  y <- y[rownames(Z)]
  drug <- dt$drug_encoded
  names(drug) <- as.character(dt$patient_id)
  drug <- drug[rownames(Z)]

  ## observed association: logistic regression per factor, adjusted for drug
  ## (Ada/Etn) -- drug is a fixed covariate here, only the response label is
  ## permuted below, since we're testing factor~response beyond drug.
  factor_p <- vapply(seq_len(ncol(Z)), function(k) {
    zk <- Z[, k]
    m <- glm(y ~ zk + drug, family = binomial())
    summary(m)$coefficients["zk", "Pr(>|z|)"]
  }, numeric(1))
  observed_minp <- min(factor_p)

  ## permutation: shuffle Y, recompute min-p across factors (MOFA factors held fixed -- unsupervised,
  ## so only the cheap downstream logistic regression needs to be refit per permutation)
  null_minp <- unlist(mclapply(seq_len(NPERM), function(i) {
    yp <- sample(y)
    ps <- vapply(seq_len(ncol(Z)), function(k) {
      zk <- Z[, k]
      m <- tryCatch(glm(yp ~ zk + drug, family = binomial()), error = function(e) NULL)
      if (is.null(m)) return(NA_real_)
      co <- summary(m)$coefficients
      if ("zk" %in% rownames(co)) co["zk", "Pr(>|z|)"] else NA_real_
    }, numeric(1))
    if (all(is.na(ps))) NA_real_ else min(ps, na.rm = TRUE)
  }, mc.cores = max(1, detectCores() - 2), mc.set.seed = TRUE))
  null_minp <- null_minp[!is.na(null_minp)]

  fwer_pval <- (1 + sum(null_minp <= observed_minp)) / (1 + length(null_minp))

  factor_summary <- data.table(sex = sex_label, factor = paste0("Factor", seq_len(ncol(Z))),
                                raw_p = factor_p)
  setorder(factor_summary, raw_p)

  best_factor <- which.min(factor_p)
  w_expr <- get_weights(mofa_trained, views = "expression", factors = best_factor)[[1]]
  w_meth <- get_weights(mofa_trained, views = "methylation", factors = best_factor)[[1]]
  weights <- rbind(
    data.table(sex = sex_label, block = "expression", feature = rownames(w_expr), weight = w_expr[, 1]),
    data.table(sex = sex_label, block = "methylation", feature = rownames(w_meth), weight = w_meth[, 1])
  )
  setorder(weights, -abs(weight))

  var_explained <- get_variance_explained(mofa_trained)$r2_per_factor[[1]]

  list(sex = sex_label, n = nrow(Z), num_factors = ncol(Z),
       observed_minp = observed_minp, fwer_pval = fwer_pval, n_valid_perms = length(null_minp),
       factor_summary = factor_summary, best_factor = best_factor, weights = weights,
       var_explained = var_explained)
}

cat("=== Training MOFA (Female) ===\n")
mofa_f <- run_mofa_sex(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"), "Female")
cat("=== Training MOFA (Male) ===\n")
mofa_m <- run_mofa_sex(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"), "Male")

summary_dt <- data.table(
  sex = c("Female", "Male"),
  n = c(mofa_f$n, mofa_m$n),
  best_factor = c(mofa_f$best_factor, mofa_m$best_factor),
  raw_p_best_factor = c(min(mofa_f$factor_summary$raw_p), min(mofa_m$factor_summary$raw_p)),
  FWER_pvalue = c(mofa_f$fwer_pval, mofa_m$fwer_pval),
  n_valid_perms = c(mofa_f$n_valid_perms, mofa_m$n_valid_perms)
)
fwrite(summary_dt, file.path(resdir, "05_mofa_factor_response_association.csv"))
fwrite(rbind(mofa_f$factor_summary, mofa_m$factor_summary), file.path(resdir, "05_mofa_all_factor_pvalues.csv"))
fwrite(rbind(mofa_f$weights, mofa_m$weights), file.path(resdir, "05_mofa_signature_weights.csv"))

cat("\n=== MOFA factor~response association (FWER-corrected via permutation, ", NPERM, "perms) ===\n")
print(summary_dt)
cat("\nFEMALE top 5 weighted features (best factor):\n"); print(head(mofa_f$weights, 5))
cat("\nMALE top 5 weighted features (best factor):\n"); print(head(mofa_m$weights, 5))
cat("\nDone. Results written to:", resdir, "\n")
