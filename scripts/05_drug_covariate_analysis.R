#!/usr/bin/env Rscript
## Follow-up: does the anti-TNF DRUG (adalimumab vs etanercept) matter on top
## of sex? Three questions, each keeping the existing sex-stratified n intact
## (no further sex x drug subgroup splitting -- Male-Ada alone is n=11):
##  A. Is response itself associated with drug, within each sex, and does
##     drug's effect on response differ by sex (drug x sex interaction)?
##  B. Does the feature-response relationship (per candidate gene/CpG,
##     within each sex's own panel) differ by drug (feature x drug
##     interaction) -- same design as script 03's feature x sex test.
##  C. Does adding drug as a covariate change the glmnet elastic-net
##     predictive performance from script 04 (drug-free baseline)?
##  D. Outcome swap: same block.plsda (DIABLO) design as script 03, but
##     predicting DRUG (Etanercept vs Adalimumab) instead of response --
##     i.e. does the baseline multi-omic panel distinguish which drug a
##     patient was on, per sex? (Same LOOCV BER + permutation-test method,
##     same candidate panels, only Y is swapped.)

suppressMessages({
  library(data.table)
  library(glmnet)
  library(mixOmics)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(42)

root    <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified"
datadir <- file.path(root, "data")
resdir  <- file.path(root, "results")
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

MC_CORES <- max(1, detectCores() - 2)
NPERM    <- 500

female_genes <- c("IKZF3", "PGAP3", "INPP5B", "PHF19", "MED1", "SMARCC2", "CDC37", "SH2B1")
male_genes   <- c("IKZF3", "PGAP3", "INPP5B", "MED1", "SMARCC2", "AP4B1", "NCOA5", "PHF19", "TAB1")

## =======================================================================
## A. Drug <-> response association per sex, and drug x sex interaction
##    on response itself (all 80 patients, clinical metadata only)
## =======================================================================
cat("=== A. Drug <-> response association ===\n")

clin <- fread(file.path(datadir, "patient_clinical_metadata.csv"))
clin[, response_binary := fifelse(eular_response == "no", "NonResponder", "Responder")]
clin[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]
clin[, drug_encoded := fifelse(drug_meth == "Etn", 1L, 0L)]
clin[, sex_encoded := fifelse(sex == "M", 1L, 0L)]

fisher_by_sex <- rbindlist(lapply(c("F", "M"), function(s) {
  tab <- table(clin[sex == s, drug_meth], clin[sex == s, response_binary])
  ft <- fisher.test(tab)
  data.table(sex = s, n = sum(tab), odds_ratio = unname(ft$estimate), p_value = ft$p.value)
}))
cat("\nDrug x response, Fisher's exact test, within each sex:\n"); print(fisher_by_sex)

## does drug's effect on response differ by sex? (drug x sex interaction, all 80 patients)
m_interaction <- glm(response_binary_encoded ~ drug_encoded * sex_encoded, data = clin, family = binomial())
co <- summary(m_interaction)$coefficients
drug_sex_interaction <- data.table(
  term = rownames(co), estimate = co[, "Estimate"], p_value = co[, "Pr(>|z|)"]
)
cat("\nDrug x Sex interaction on response (all 80 patients):\n"); print(drug_sex_interaction)

fwrite(fisher_by_sex, file.path(resdir, "05_drug_response_association.csv"))
fwrite(drug_sex_interaction, file.path(resdir, "05_drug_sex_interaction_on_response.csv"))

## =======================================================================
## B. Feature x drug interaction, per sex, on that sex's own candidate
##    panel (mirrors the feature x sex test in script 03)
## =======================================================================
cat("\n\n=== B. Feature x Drug interaction (per sex, own panel) ===\n")

run_feature_drug_interaction <- function(path, gene_cols, sex_label) {
  dt <- fread(path)
  cpg_cols <- grep("^cg", names(dt), value = TRUE)
  feats <- c(gene_cols, cpg_cols)
  rbindlist(lapply(feats, function(feat) {
    form <- as.formula(sprintf("response_binary_encoded ~ %s * drug_encoded", feat))
    m <- glm(form, data = dt, family = binomial())
    co <- summary(m)$coefficients
    int_row <- grep(":", rownames(co), value = TRUE)
    data.table(
      sex = sex_label,
      feature = feat,
      feature_type = if (feat %in% gene_cols) "Gene" else "CpG",
      interaction_term = int_row,
      estimate = co[int_row, "Estimate"],
      p_value = co[int_row, "Pr(>|z|)"]
    )
  }), fill = TRUE)
}

feat_drug_f <- run_feature_drug_interaction(
  file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"), female_genes, "Female")
feat_drug_m <- run_feature_drug_interaction(
  file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"), male_genes, "Male")

feat_drug_all <- rbind(feat_drug_f, feat_drug_m)
setorder(feat_drug_all, p_value)
fwrite(feat_drug_all, file.path(resdir, "05_feature_drug_interaction.csv"))
cat("\nTop feature x drug interactions (lowest p, both sexes pooled for display):\n")
print(head(feat_drug_all, 10))

## =======================================================================
## C. glmnet elastic net with drug_encoded added as a covariate
##    (compare to the drug-free baseline in 04_glmnet_performance.csv)
## =======================================================================
cat("\n\n=== C. Elastic-net logistic regression WITH drug covariate, per sex ===\n")

run_glmnet_with_drug <- function(path, gene_cols, sex_label, nperm = NPERM) {
  dt <- fread(path)
  cpg_cols <- grep("^cg", names(dt), value = TRUE)
  feat_cols <- c(gene_cols, cpg_cols, "drug_encoded")
  Xmat <- as.matrix(dt[, ..feat_cols])
  y <- dt$response_binary_encoded
  n <- length(y)

  loocv_ber <- function(Xm, yv) {
    preds <- integer(length(yv))
    for (i in seq_along(yv)) {
      cvfit <- cv.glmnet(Xm[-i, , drop = FALSE], yv[-i], family = "binomial", alpha = 0.5, nfolds = 5)
      p <- predict(cvfit, newx = Xm[i, , drop = FALSE], s = "lambda.min", type = "response")
      preds[i] <- as.integer(p > 0.5)
    }
    tab <- table(factor(preds, levels = c(0, 1)), factor(yv, levels = c(0, 1)))
    sens <- tab[2, 2] / sum(tab[, 2]); spec <- tab[1, 1] / sum(tab[, 1])
    1 - mean(c(sens, spec), na.rm = TRUE)
  }

  observed_ber <- loocv_ber(Xmat, y)

  perm_ber <- unlist(mclapply(seq_len(nperm), function(i) {
    yp <- sample(y)
    tryCatch(loocv_ber(Xmat, yp), error = function(e) NA_real_)
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  full_fit <- cv.glmnet(Xmat, y, family = "binomial", alpha = 0.5, nfolds = 5)
  co <- as.matrix(coef(full_fit, s = "lambda.min"))
  nonzero <- data.table(sex = sex_label, feature = rownames(co)[co[, 1] != 0], coef = co[co[, 1] != 0, 1])
  nonzero <- nonzero[feature != "(Intercept)"]

  list(sex = sex_label, n = n, observed_ber = observed_ber, pval = pval,
       n_valid_perms = length(perm_ber), nonzero = nonzero)
}

glmnet_drug_f <- run_glmnet_with_drug(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"), female_genes, "Female")
glmnet_drug_m <- run_glmnet_with_drug(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"), male_genes, "Male")

glmnet_drug_summary <- rbindlist(list(
  data.table(sex = "Female", n = glmnet_drug_f$n, observed_BER = glmnet_drug_f$observed_ber, perm_pvalue = glmnet_drug_f$pval, n_perms = glmnet_drug_f$n_valid_perms),
  data.table(sex = "Male",   n = glmnet_drug_m$n, observed_BER = glmnet_drug_m$observed_ber, perm_pvalue = glmnet_drug_m$pval, n_perms = glmnet_drug_m$n_valid_perms)
))
fwrite(glmnet_drug_summary, file.path(resdir, "05_glmnet_with_drug_covariate_performance.csv"))
fwrite(rbind(glmnet_drug_f$nonzero, glmnet_drug_m$nonzero), file.path(resdir, "05_glmnet_with_drug_covariate_selected_features.csv"))

cat("\nWITH-drug-covariate elastic-net performance:\n"); print(glmnet_drug_summary)
cat("\nFEMALE non-zero features (incl. drug):\n"); print(glmnet_drug_f$nonzero)
cat("MALE non-zero features (incl. drug):\n"); print(glmnet_drug_m$nonzero)

## =======================================================================
## D. block.plsda (DIABLO) predicting DRUG instead of response, per sex
##    -- exact same design/method as script 03's fit_sex_model, Y swapped
## =======================================================================
cat("\n\n=== D. block.plsda predicting DRUG (Etanercept vs Adalimumab), per sex ===\n")

fit_sex_model_drug <- function(path, gene_cols, sex_label, ncomp = 2, nperm = NPERM) {
  dt <- fread(path)
  cpg_cols <- grep("^cg", names(dt), value = TRUE)

  X <- list(
    expression  = as.matrix(dt[, ..gene_cols]),
    methylation = as.matrix(dt[, ..cpg_cols])
  )
  rownames(X$expression)  <- dt$patient_id
  rownames(X$methylation) <- dt$patient_id
  Y <- factor(dt$drug_encoded, levels = c(0, 1), labels = c("Adalimumab", "Etanercept"))

  design <- matrix(0.1, nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0

  fit <- block.plsda(X = X, Y = Y, ncomp = ncomp, design = design)
  perf_obs <- suppressMessages(perf(fit, validation = "loo", progressBar = FALSE))
  ber_by_comp <- perf_obs$WeightedVote.error.rate$centroids.dist["Overall.BER", ]
  observed_ber <- unname(ber_by_comp[ncomp])

  perm_ber <- unlist(mclapply(seq_len(nperm), function(i) {
    Yp <- sample(Y)
    fit_p <- tryCatch(block.plsda(X = X, Y = Yp, ncomp = ncomp, design = design), error = function(e) NULL)
    if (is.null(fit_p)) return(NA_real_)
    perf_p <- tryCatch(suppressMessages(perf(fit_p, validation = "loo", progressBar = FALSE)), error = function(e) NULL)
    if (is.null(perf_p)) return(NA_real_)
    unname(perf_p$WeightedVote.error.rate$centroids.dist["Overall.BER", ncomp])
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  loadings <- rbindlist(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    dt_ld <- as.data.table(ld, keep.rownames = "feature")
    dt_ld[, block := blk]
    dt_ld
  }), fill = TRUE)
  loadings[, sex := sex_label]

  list(sex = sex_label, n = nrow(dt), observed_ber = observed_ber, pval = pval,
       n_valid_perms = length(perm_ber), loadings = loadings)
}

drugdiablo_f <- fit_sex_model_drug(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"), female_genes, "Female")
drugdiablo_m <- fit_sex_model_drug(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"), male_genes, "Male")

drugdiablo_summary <- rbindlist(list(
  data.table(sex = "Female", n = drugdiablo_f$n, observed_BER = drugdiablo_f$observed_ber, perm_pvalue = drugdiablo_f$pval, n_valid_perms = drugdiablo_f$n_valid_perms),
  data.table(sex = "Male",   n = drugdiablo_m$n, observed_BER = drugdiablo_m$observed_ber, perm_pvalue = drugdiablo_m$pval, n_valid_perms = drugdiablo_m$n_valid_perms)
))
fwrite(drugdiablo_summary, file.path(resdir, "05_diablo_drug_outcome_performance.csv"))
fwrite(rbind(drugdiablo_f$loadings, drugdiablo_m$loadings, fill = TRUE), file.path(resdir, "05_diablo_drug_outcome_loadings.csv"))

cat("\nblock.plsda performance predicting DRUG (Y = Adalimumab vs Etanercept):\n"); print(drugdiablo_summary)

## =======================================================================
## Cross-comparison vs the drug-free baseline (script 04)
## =======================================================================
cat("\n\n================= DRUG-COVARIATE SUMMARY =================\n")
baseline_path <- file.path(resdir, "04_glmnet_performance.csv")
if (file.exists(baseline_path)) {
  baseline <- fread(baseline_path)
  cat("Elastic-net LOOCV BER, drug-free baseline (script 04) vs with drug covariate (script 05):\n")
  cmp <- merge(baseline[, .(sex, observed_BER, perm_pvalue)],
               glmnet_drug_summary[, .(sex, observed_BER, perm_pvalue)],
               by = "sex", suffixes = c("_no_drug", "_with_drug"))
  print(cmp)
} else {
  cat("(run script 04 first to see the drug-free baseline for comparison)\n")
}
cat("\nDrug <-> response association (within sex):\n"); print(fisher_by_sex)
cat("\nDrug x Sex interaction on response:\n"); print(drug_sex_interaction[term == "drug_encoded:sex_encoded"])
n_sig <- sum(feat_drug_all$p_value < 0.05, na.rm = TRUE)
cat(sprintf("\n%d / %d feature x drug interactions significant at p<0.05 (uncorrected).\n", n_sig, nrow(feat_drug_all)))
cat("\nblock.plsda predicting DRUG instead of response (part D):\n"); print(drugdiablo_summary)
cat("\nAll results written to:", resdir, "\n")
cat("Done.\n")
