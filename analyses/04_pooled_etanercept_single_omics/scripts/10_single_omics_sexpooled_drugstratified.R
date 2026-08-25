#!/usr/bin/env Rscript
# Script 10: single-omics (methylation-only, transcriptomics-only) response
# classifiers, sex-POOLED, drug-stratified: Adalimumab (n~37) and Etanercept
# (n~42). This is the mirror image of script 06's Model A/B (which is
# sex-stratified with drug as an unpenalized covariate) -- here sex is the
# unpenalized covariate and drug defines the cohort split instead.
#
# Nested 5-fold x 5-repeat CV (both cells comfortably >= 15 per class), same
# leakage-safe discipline as every other classifier in this project: feature
# selection (limma moderated t-test, ~response + sex, drug-fixed within
# cohort) computed ONLY on each outer fold's training patients, elastic net
# (glmnet) fit on that fold's training data restricted to the selected
# features plus the unpenalized sex covariate, held-out fold predicted.

suppressMessages({
  library(limma)
  library(glmnet)
  library(pROC)
  library(caret)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 10: single-omics, sex-pooled, drug-stratified baselines =====\n")

TOP_K_EXPR <- 100; TOP_K_METH <- 200
OUTER_FOLDS <- 5; OUTER_REPEATS <- 5

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

get_cohort <- function(drug_filter) {
  cohort <- matching %>% filter(treatment == drug_filter, !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]  # NA preserved -- imputed per-fold (impute_fold_matrix), never globally, to avoid leaking held-out patients into the imputation statistic
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")),
       sex = factor(meta$sex))
}

rank_features_by_pvalue <- function(fit, coef_idx, top_k) { pvals <- fit$p.value[, coef_idx]; head(names(sort(pvals)), top_k) }

# Per-probe/gene mean-imputation, computed from TRAINING columns only,
# applied to both train and test columns -- the test set never contributes
# to the imputation statistic, so no held-out information leaks in. Applied
# generically to both the methylation matrix (has NAs) and the
# transcriptomics matrix (no NAs, so this is a no-op there).
impute_fold_matrix <- function(X, train_idx, test_idx) {
  X_train <- X[, train_idx, drop = FALSE]; X_test <- X[, test_idx, drop = FALSE]
  train_mean <- rowMeans(X_train, na.rm = TRUE)
  na_train <- which(rowSums(is.na(X_train)) > 0)
  for (i in na_train) { if (is.na(train_mean[i])) next; idx <- is.na(X_train[i, ]); X_train[i, idx] <- train_mean[i] }
  na_test <- which(rowSums(is.na(X_test)) > 0)
  for (i in na_test) { if (is.na(train_mean[i])) next; idx <- is.na(X_test[i, ]); X_test[i, idx] <- train_mean[i] }
  list(train = X_train, test = X_test)
}

run_omics_only <- function(co, omics_label, X_full, top_k, seed_base) {
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
  for (rep_i in seq_len(OUTER_REPEATS)) {
    set.seed(1000 + seed_base + rep_i)
    folds <- createFolds(co$responder, k = OUTER_FOLDS, list = TRUE)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (n_distinct(y_num[train_idx]) < 2) next
      Xf <- impute_fold_matrix(X_full, train_idx, f)
      sel <- tryCatch({
        design <- model.matrix(~ resp + sx, data = data.frame(resp = co$responder[train_idx], sx = co$sex[train_idx]))
        fit <- eBayes(lmFit(Xf$train, design))
        rank_features_by_pvalue(fit, 2, top_k)
      }, error = function(e) NULL)
      if (is.null(sel) || length(sel) < 3) next
      # NOTE: must NOT droplevels() -- a small test fold can by chance
      # contain only one sex; keeping the explicit levels= from sex_train
      # preserves correct dummy encoding even when a fold is single-sex
      # (same discipline as the archived drug_specific_models script's drug_train handling).
      sex_train <- co$sex[train_idx]
      sex_dummy_train <- model.matrix(~sex_train)[, -1, drop = FALSE]
      sex_dummy_test <- model.matrix(~ factor(co$sex[f], levels = levels(sex_train)))[, -1, drop = FALSE]
      X_train <- cbind(sex_dummy_train, t(Xf$train[sel, , drop = FALSE]))
      X_test <- cbind(sex_dummy_test, t(Xf$test[sel, , drop = FALSE]))
      penalty <- c(0, rep(1, length(sel)))
      nfolds_cv <- max(3, min(5, min(table(y_num[train_idx]))))
      cvfit <- tryCatch(cv.glmnet(X_train, y_num[train_idx], family = "binomial", alpha = 0.5, nfolds = nfolds_cv, penalty.factor = penalty), error = function(e) NULL)
      if (is.null(cvfit)) next
      oof[f, rep_i] <- as.numeric(predict(cvfit, X_test, s = "lambda.min", type = "response"))
    }
    gc(verbose = FALSE)
  }
  score <- rowMeans(oof, na.rm = TRUE)
  ok <- !is.na(score)
  roc_obj <- tryCatch(roc(y_num[ok], score[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
  scores_df <- tibble(patient_id = co$ids, sex = as.character(co$sex), response = co$meta$response, score = score)
  if (is.null(roc_obj)) {
    cat(sprintf("      %s: FAILED, no valid ROC.\n", omics_label))
    return(list(scores = scores_df, summary = tibble(omics = omics_label, auroc = NA, ci_lo = NA, ci_hi = NA)))
  }
  ci <- ci.auc(roc_obj)
  cat(sprintf("      %s: AUROC=%.3f, 95%% CI=[%.3f, %.3f], excludes chance: %s\n", omics_label, as.numeric(roc_obj$auc), ci[1], ci[3], (ci[1] > 0.5 | ci[3] < 0.5)))
  list(scores = scores_df, summary = tibble(omics = omics_label, auroc = as.numeric(roc_obj$auc), ci_lo = ci[1], ci_hi = ci[3], excludes_chance = (ci[1] > 0.5 | ci[3] < 0.5)))
}

run_drug <- function(drug_name, seed_meth, seed_expr) {
  co <- get_cohort(drug_name)
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  cat(sprintf("\n[%s, sex-pooled] n=%d (%d responder, %d nonresponder), %d female / %d male\n",
              drug_name, n, sum(y_num == 1), sum(y_num == 0), sum(co$sex == "f"), sum(co$sex == "m")))
  r_meth <- run_omics_only(co, "methylation", co$mval, TOP_K_METH, seed_meth)
  r_expr <- run_omics_only(co, "transcriptomics", co$logcpm, TOP_K_EXPR, seed_expr)
  list(scores = bind_rows(r_meth$scores %>% mutate(omics = "methylation", .before = 1),
                            r_expr$scores %>% mutate(omics = "transcriptomics", .before = 1)) %>% mutate(drug = drug_name, .before = 1),
       summary = bind_rows(r_meth$summary, r_expr$summary) %>% mutate(drug = drug_name, n = n, .before = 1))
}

res_ada <- run_drug("Adalimumab", 97000, 98000)
res_etn <- run_drug("Etanercept", 99000, 100000)

write_csv(bind_rows(res_ada$scores, res_etn$scores), "results/tables/Table33b_single_omics_sexpooled_drugstratified_scores.csv")
summary_tbl <- bind_rows(res_ada$summary, res_etn$summary)
write_csv(summary_tbl, "results/tables/Table33_single_omics_sexpooled_drugstratified_performance.csv")

cat("\n=== Sex-pooled, drug-stratified single-omics performance (items 3-4) ===\n")
print(summary_tbl)
cat("\nOutputs: results/tables/Table33_*.csv, Table33b_*.csv\n")
cat("=== Script 10 (single-omics, sex-pooled, drug-stratified) complete ===\n")
