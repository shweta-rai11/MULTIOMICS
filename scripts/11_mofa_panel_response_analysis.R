#!/usr/bin/env Rscript
## Complementary multi-omics integration method: MOFA+ (unsupervised
## latent factor discovery, Argelaguet et al. 2020) instead of DIABLO's
## supervised discriminant components (script 03/10). MOFA+ finds shared
## variance structure across expression + methylation WITHOUT using
## response as input; factors are only tested against response
## post-hoc. This is a genuinely different inductive bias from DIABLO
## (supervised) -- convergent null/positive results across both methods
## is stronger evidence than either alone.
##
## INPUT: expression_panel_logCPM_{FEMALE,MALE}.rds,
##   methylation_panel_Mvalue_{FEMALE,MALE}.rds (LASSO+Boruta candidate
##   panel), patient_clinical_metadata.csv (response, drug, RF, anti-CCP).
## OUTPUT: results/mofa_factor_response_association.csv -- per sex, per
##   factor, association with response (drug+serostatus-adjusted logistic
##   regression) + variance explained per view.

suppressMessages({
  library(data.table)
  library(reticulate)
  library(MOFA2)
})
set.seed(42)
## basilisk's bundled conda env segfaults on this host (aarch64 mac) during
## Python connection -- use the system Python (mofapy2 installed via
## `python3 -m pip install mofapy2`) instead, with use_basilisk=FALSE below
use_python("/opt/anaconda3/bin/python3", required = TRUE)

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
NFACTORS <- 5

meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))

run_mofa_sex <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- readRDS(file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", sex_label)))   ## genes x patients
  meth <- readRDS(file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", sex_label)))  ## CpGs x patients
  meta_s <- meta[sex == sex_code]; setorder(meta_s, patient_id)
  expr <- expr[, meta_s$patient_id, drop = FALSE]; meth <- meth[, meta_s$patient_id, drop = FALSE]

  cat(sprintf("\n=== [%s] MOFA+ : n=%d | %d genes, %d CpGs ===\n", sex_label, ncol(expr), nrow(expr), nrow(meth)))

  mofa_obj <- create_mofa(list(expression = expr, methylation = meth))
  model_opts <- get_default_model_options(mofa_obj); model_opts$num_factors <- NFACTORS
  train_opts <- get_default_training_options(mofa_obj); train_opts$seed <- 42; train_opts$verbose <- FALSE
  mofa_obj <- prepare_mofa(mofa_obj, model_options = model_opts, training_options = train_opts)
  mofa_fit <- tryCatch(run_mofa(mofa_obj, use_basilisk = FALSE, save_data = FALSE), error = function(e) {
    cat("  MOFA run_mofa failed:", conditionMessage(e), "\n"); NULL
  })
  if (is.null(mofa_fit)) return(NULL)

  Z <- get_factors(mofa_fit)[[1]]  ## patients x factors
  ve <- get_variance_explained(mofa_fit)$r2_per_factor[[1]]  ## factors x views

  Y01 <- as.integer(meta_s$response_binary == "Responder")
  covar_df <- data.frame(drug = factor(meta_s$drug), rf = factor(meta_s$rf_positive), accp = factor(meta_s$accp_positive))

  assoc <- rbindlist(lapply(seq_len(ncol(Z)), function(k) {
    d <- data.frame(y = Y01, factor = Z[meta_s$patient_id, k], covar_df)
    m <- tryCatch(glm(y ~ ., data = d, family = binomial()), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    co <- summary(m)$coefficients
    if (!"factor" %in% rownames(co)) return(NULL)
    data.table(sex = sex_label, factor = paste0("Factor", k),
               ve_expression = ve[k, "expression"], ve_methylation = ve[k, "methylation"],
               estimate = co["factor", "Estimate"], p_value = co["factor", "Pr(>|z|)"])
  }))
  assoc[, p_fdr := p.adjust(p_value, method = "BH")]
  setorder(assoc, p_value)
  list(sex = sex_label, assoc = assoc, mofa_fit = mofa_fit, Z = Z)
}

res_f <- run_mofa_sex("FEMALE")
res_m <- run_mofa_sex("MALE")

all_assoc <- rbindlist(list(res_f$assoc, res_m$assoc), fill = TRUE)
fwrite(all_assoc, file.path(resdir, "mofa_factor_response_association.csv"))

cat("\n=== MOFA+ factor <-> response association (drug+RF+anti-CCP-adjusted) ===\n")
print(all_assoc)
cat(sprintf("\n%d / %d factor tests nominally significant (p<0.05); %d survive FDR<0.10\n",
            sum(all_assoc$p_value < 0.05), nrow(all_assoc), sum(all_assoc$p_fdr < 0.10)))
cat("\nDone.\n")
