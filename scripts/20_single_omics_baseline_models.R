# Phase 3b (spec section 11, section 23-24): single-omics baseline models
# on the FULL feature space (not just the candidate panels), with feature
# selection/regularization strictly inside nested CV to avoid leakage.
#
# Primary model: sparse elastic-net logistic regression (glmnet), which
# performs embedded feature selection via its L1 component and handles
# p >> n directly -- appropriate at both RNA (~18k genes) and methylation
# promoter-gene (~24.6k features) scale without needing a separate
# univariate pre-filter step that would itself risk leakage if done wrong.
# RF/XGBoost/SVM comparators are deferred to Phase 7 (spec section 17,
# early-integration ML baseline) rather than duplicated here, to keep this
# phase's runtime tractable across 2 omics x 3 cohorts x (nested CV +
# permutation testing) -- noted explicitly, not silently dropped.
#
# Nested CV: outer = stratified 5-fold x 10 repeats (estimates generalization
# performance); inner = glmnet's own internal cv.glmnet lambda-path CV
# (hyperparameter tuning), refit per outer-training-fold only.
# Permutation testing: 200 label permutations (matching the NPERM=1000-scale
# rigor of this chapter's existing DIABLO permutation tests, scaled to what's
# tractable per-permutation here) x lighter (5-fold x1 repeat) nested CV per
# permutation -- the null distribution's precision comes from permutation
# COUNT, not from repeating each permutation's own CV, so this two-tier
# design keeps full statistical rigor without needless redundant compute.

suppressMessages({
  library(dplyr)
  library(readr)
  library(glmnet)
  library(pROC)
  library(PRROC)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("models", showWarnings = FALSE, recursive = TRUE)

master <- readRDS("data/processed/patient_matching_master.rds") %>%
  mutate(response_binary = ifelse(response == "no", 0L, 1L))
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene
stopifnot(all(colnames(logcpm) == master$patient_id))
promoter_mval <- promoter_mval[, master$patient_id]

make_design <- function(feature_mat, cohort_idx, include_covars) {
  X <- t(feature_mat[, cohort_idx, drop = FALSE])              # patients x features
  X <- X[, apply(X, 2, function(c) var(c, na.rm = TRUE) > 0), drop = FALSE]  # drop zero-variance
  if (include_covars) {
    covars <- master[cohort_idx, ] %>%
      transmute(sex_M = as.integer(sex == "M"), drug_Ada = as.integer(drug == "Adalimumab"))
    X <- cbind(as.matrix(covars), X)
  }
  X
}

# ---- nested-CV elastic net pipeline ----------------------------------------
nested_cv_glmnet <- function(X, y, n_covars, outer_folds = 5, outer_repeats = 5, seed_offset = 0) {
  n <- length(y)
  penalty <- c(rep(0, n_covars), rep(1, ncol(X) - n_covars))    # covariates unpenalized
  preds <- vector("list", outer_repeats)
  for (rep_i in seq_len(outer_repeats)) {
    set.seed(1000 + seed_offset + rep_i)
    folds <- caret::createFolds(factor(y), k = outer_folds, list = TRUE)
    fold_preds <- rep(NA_real_, n)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (length(unique(y[train_idx])) < 2) next
      cvfit <- tryCatch(
        cv.glmnet(X[train_idx, , drop = FALSE], y[train_idx], family = "binomial",
                   alpha = 0.5, penalty.factor = penalty, nfolds = 5, type.measure = "deviance"),
        error = function(e) NULL)
      if (is.null(cvfit)) next
      fold_preds[f] <- as.numeric(predict(cvfit, X[f, , drop = FALSE], s = "lambda.min", type = "response"))
    }
    preds[[rep_i]] <- fold_preds
  }
  preds
}

evaluate_preds <- function(preds_list, y) {
  aucs <- sapply(preds_list, function(p) {
    if (any(is.na(p))) return(NA)
    tryCatch(as.numeric(pROC::auc(y, p, quiet = TRUE)), error = function(e) NA)
  })
  mean_pred <- Reduce(`+`, preds_list) / length(preds_list)
  auroc_mean <- mean(aucs, na.rm = TRUE)
  auprc <- tryCatch(PRROC::pr.curve(scores.class0 = mean_pred[y == 1],
                                     scores.class1 = mean_pred[y == 0], curve = FALSE)$auc.integral,
                     error = function(e) NA)
  pred_class <- as.integer(mean_pred > 0.5)
  tp <- sum(pred_class == 1 & y == 1); tn <- sum(pred_class == 0 & y == 0)
  fp <- sum(pred_class == 1 & y == 0); fn <- sum(pred_class == 0 & y == 1)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp)
  brier <- mean((mean_pred - y)^2, na.rm = TRUE)
  list(auroc_mean = auroc_mean, auroc_sd = sd(aucs, na.rm = TRUE), auprc = auprc,
       sensitivity = sens, specificity = spec, balanced_accuracy = (sens + spec) / 2,
       f1 = 2 * tp / (2 * tp + fp + fn), brier = brier, mean_pred = mean_pred)
}

run_one <- function(feature_mat, cohort_name, cohort_idx, include_covars, n_perm = 200) {
  cat("\n----", cohort_name, "n =", length(cohort_idx), "----\n")
  y <- master$response_binary[cohort_idx]
  X <- make_design(feature_mat, cohort_idx, include_covars)
  n_covars <- if (include_covars) 2 else 0

  cat("Observed nested CV (5-fold x10 repeats)...\n")
  obs_preds <- nested_cv_glmnet(X, y, n_covars, outer_repeats = 10, seed_offset = 0)
  obs <- evaluate_preds(obs_preds, y)
  cat(sprintf("  AUROC = %.3f (SD %.3f), AUPRC = %.3f, balanced acc = %.3f, Brier = %.3f\n",
              obs$auroc_mean, obs$auroc_sd, obs$auprc, obs$balanced_accuracy, obs$brier))

  cat("Permutation testing (", n_perm, "perms, lighter 5-fold x1 CV each)...\n")
  perm_aucs <- numeric(n_perm)
  for (p in seq_len(n_perm)) {
    set.seed(5000 + p)
    y_perm <- sample(y)
    perm_preds <- nested_cv_glmnet(X, y_perm, n_covars, outer_repeats = 1, seed_offset = p * 17)
    perm_eval <- evaluate_preds(perm_preds, y_perm)
    perm_aucs[p] <- perm_eval$auroc_mean
  }
  emp_p <- (1 + sum(perm_aucs >= obs$auroc_mean, na.rm = TRUE)) / (1 + sum(!is.na(perm_aucs)))
  cat(sprintf("  Permutation p-value = %.4f (null AUROC mean %.3f, SD %.3f)\n",
              emp_p, mean(perm_aucs, na.rm = TRUE), sd(perm_aucs, na.rm = TRUE)))

  tibble(cohort = cohort_name, n = length(cohort_idx), n_features = ncol(X) - n_covars,
         auroc_mean = obs$auroc_mean, auroc_sd = obs$auroc_sd, auprc = obs$auprc,
         sensitivity = obs$sensitivity, specificity = obs$specificity,
         balanced_accuracy = obs$balanced_accuracy, f1 = obs$f1, brier = obs$brier,
         null_auroc_mean = mean(perm_aucs, na.rm = TRUE), permutation_p = emp_p)
}

cohorts <- list(
  pooled = list(idx = seq_len(nrow(master)), covars = TRUE),
  female = list(idx = which(master$sex == "F"), covars = FALSE),
  male   = list(idx = which(master$sex == "M"), covars = FALSE)
)

cat("\n########## RNA-only baseline (PBMC logCPM, all genes) ##########\n")
rna_results <- bind_rows(lapply(names(cohorts), function(nm)
  run_one(logcpm, paste0("RNA_", nm), cohorts[[nm]]$idx, cohorts[[nm]]$covars) %>% mutate(omics = "RNA")))

cat("\n########## Methylation-only baseline (promoter-gene M-values) ##########\n")
meth_results <- bind_rows(lapply(names(cohorts), function(nm)
  run_one(promoter_mval, paste0("Methylation_", nm), cohorts[[nm]]$idx, cohorts[[nm]]$covars) %>% mutate(omics = "Methylation")))

single_omics_results <- bind_rows(rna_results, meth_results) %>%
  dplyr::select(omics, cohort, n, n_features, auroc_mean, auroc_sd, auprc, sensitivity,
                specificity, balanced_accuracy, f1, brier, null_auroc_mean, permutation_p)

write_csv(single_omics_results, "results/tables/Table9a_single_omics_baseline_performance.csv")
saveRDS(single_omics_results, "models/single_omics_baseline_results.rds")
print(single_omics_results)

cat("\n=== Phase 3b (single-omics baseline models, nested CV + permutation) complete ===\n")
