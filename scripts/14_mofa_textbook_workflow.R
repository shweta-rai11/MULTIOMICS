#!/usr/bin/env Rscript
## Standard MOFA2 workflow (Argelaguet et al. 2020 MOFA+; Argelaguet et al.
## 2018 MOFA), applied per sex to the LASSO+Boruta candidate panel.
## Departures from the earlier ad hoc script 11 in this conversation:
##   1. convergence_mode = "slow" (thorough convergence for a final
##      analysis, vs the "fast" default meant for exploration).
##   2. Sample metadata attached directly to the MOFA object, so factor
##      associations use the PACKAGE'S OWN correlate_factors_with_covariates()
##      rather than a hand-rolled glm loop -- standard diagnostic, produces
##      the canonical MOFA2 heatmap output.
##   3. plot_variance_explained() for the standard variance-decomposition
##      heatmap (factor x view), plot_top_weights()/plot_weights() for
##      per-factor feature loadings -- the standard MOFA2 deliverables.
##   4. use_basilisk=FALSE with system Python (basilisk's bundled conda env
##      segfaults on this host; documented + fixed in script 11).

suppressMessages({
  library(data.table)
  library(reticulate)
  library(MOFA2)
})
set.seed(42)
use_python("/opt/anaconda3/bin/python3", required = TRUE)

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
figdir  <- file.path(resdir, "figures_mofa_textbook")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))

run_mofa_textbook <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- readRDS(file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", sex_label)))
  meth <- readRDS(file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", sex_label)))
  meta_s <- meta[sex == sex_code]; setorder(meta_s, patient_id)
  expr <- expr[, meta_s$patient_id, drop = FALSE]; meth <- meth[, meta_s$patient_id, drop = FALSE]

  cat(sprintf("\n========== [%s] MOFA+ textbook: n=%d | %d genes, %d CpGs ==========\n",
              sex_label, ncol(expr), nrow(expr), nrow(meth)))

  mofa_obj <- create_mofa(list(expression = expr, methylation = meth))

  sample_meta <- data.frame(
    sample = meta_s$patient_id,
    response = as.numeric(meta_s$response_binary == "Responder"),
    drug = as.numeric(factor(meta_s$drug)),
    rf_positive = as.numeric(factor(meta_s$rf_positive)),
    accp_positive = as.numeric(factor(meta_s$accp_positive)),
    age = meta_s$age,
    smoking = as.numeric(factor(meta_s$smoking_status)),
    bmi = meta_s$bmi
  )
  samples_metadata(mofa_obj) <- sample_meta

  model_opts <- get_default_model_options(mofa_obj)
  model_opts$num_factors <- min(10, ncol(expr) - 1)
  train_opts <- get_default_training_options(mofa_obj)
  train_opts$seed <- 42; train_opts$verbose <- FALSE
  train_opts$convergence_mode <- "slow"   ## thorough convergence, standard for a final (non-exploratory) run
  mofa_obj <- prepare_mofa(mofa_obj, model_options = model_opts, training_options = train_opts)

  cat("  Training (convergence_mode='slow')...\n")
  fit <- tryCatch(run_mofa(mofa_obj, use_basilisk = FALSE, save_data = FALSE),
                   error = function(e) { cat("  MOFA run failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) return(NULL)
  cat("  Trained:", ncol(get_factors(fit)[[1]]), "active factors retained\n")

  ## standard diagnostics
  tryCatch({
    p1 <- plot_variance_explained(fit, x = "view", y = "factor")
    ggplot2::ggsave(file.path(figdir, sprintf("variance_explained_%s.png", sex_label)), p1, width = 6, height = 5, dpi = 200)
  }, error = function(e) cat("  plot_variance_explained failed:", conditionMessage(e), "\n"))

  tryCatch({
    p2 <- correlate_factors_with_covariates(fit, covariates = c("response", "drug", "rf_positive", "accp_positive", "age", "smoking", "bmi"),
                                             plot = "log_pval")
    ggplot2::ggsave(file.path(figdir, sprintf("factor_covariate_correlation_%s.png", sex_label)), p2, width = 7, height = 5, dpi = 200)
    corr_data <- correlate_factors_with_covariates(fit, covariates = c("response", "drug", "rf_positive", "accp_positive", "age", "smoking", "bmi"),
                                                    plot = "log_pval", return_data = TRUE)
  }, error = function(e) { cat("  correlate_factors_with_covariates failed:", conditionMessage(e), "\n"); corr_data <<- NULL })

  nfac <- ncol(get_factors(fit)[[1]])
  for (k in seq_len(min(nfac, 5))) {
    for (v in c("expression", "methylation")) {
      tryCatch({
        p3 <- plot_top_weights(fit, view = v, factors = k, nfeatures = 10)
        ggplot2::ggsave(file.path(figdir, sprintf("top_weights_%s_factor%d_%s.png", sex_label, k, v)), p3, width = 6, height = 5, dpi = 200)
      }, error = function(e) cat(sprintf("  plot_top_weights factor%d %s failed: %s\n", k, v, conditionMessage(e))))
    }
  }

  list(sex = sex_label, fit = fit, corr_data = corr_data, sample_meta = sample_meta)
}

res_f <- run_mofa_textbook("FEMALE")
res_m <- run_mofa_textbook("MALE")
saveRDS(res_f, file.path(resdir, "mofa_textbook_FEMALE_fit.rds"))
saveRDS(res_m, file.path(resdir, "mofa_textbook_MALE_fit.rds"))

extract_corr_table <- function(res) {
  if (is.null(res) || is.null(res$corr_data)) return(NULL)
  cd <- res$corr_data
  dt <- as.data.table(as.table(cd$coeff), value.name = "log10_pval")
  setnames(dt, c("factor", "covariate", "neg_log10_pval"))
  dt[, sex := res$sex]
  dt
}
corr_all <- rbindlist(list(extract_corr_table(res_f), extract_corr_table(res_m)), fill = TRUE)
if (nrow(corr_all)) {
  corr_all[, p_value := 10^(-neg_log10_pval)]
  setorder(corr_all, -neg_log10_pval)
  fwrite(corr_all, file.path(resdir, "mofa_textbook_factor_covariate_pvalues.csv"))
  cat("\n=== MOFA+ textbook: factor x covariate association p-values (top 15) ===\n")
  print(head(corr_all[, .(sex, factor, covariate, p_value)], 15))
  resp_rows <- corr_all[covariate == "response"]
  cat(sprintf("\nFactor <-> RESPONSE specifically: %d/%d nominal p<0.05\n",
              sum(resp_rows$p_value < 0.05, na.rm = TRUE), nrow(resp_rows)))
  print(resp_rows[, .(sex, factor, p_value)])
}
cat("\nDiagnostic plots written to:", figdir, "\nDone.\n")
