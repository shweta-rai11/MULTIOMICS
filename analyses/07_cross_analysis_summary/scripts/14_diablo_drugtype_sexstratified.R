#!/usr/bin/env Rscript
# Script 14: DIABLO (mixOmics block.splsda), joint methylation +
# transcriptomics, sex-stratified, with DRUG TYPE (Adalimumab vs
# Etanercept) as the outcome instead of response -- female (n~56), male
# (n~23). Same cohort/CV/leakage discipline as script 11 (which predicts
# response, drug-pooled); here the two grouping variables swap roles: drug
# is now the label to predict, and response is the in-fold adjustment
# covariate. Revisits, at the rebuild's rigor, the question the old
# (deleted) 13b_diablo_textbook_drugtype_workflow.R asked on the pre-rebuild
# panel: does the joint expression+methylation profile separate by drug
# arm, within each sex.
#
# Nested 5-fold x 5-repeat CV (same threshold reasoning as script 11: both
# sexes' cohorts are above the n<15/n<20 LOOCV cutoff used elsewhere).
# Feature selection strictly in-fold (limma moderated t-test, ~drug +
# response, training patients only, per block).

suppressMessages({
  library(mixOmics)
  library(limma)
  library(pROC)
  library(caret)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 14: DIABLO multi-omics integration, sex-stratified, drug-type outcome =====\n")

DIABLO_TOP_EXPR <- 50
DIABLO_TOP_METH <- 100
NCOMP <- 2
OUTER_FOLDS <- 5
OUTER_REPEATS <- 5

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

get_cohort <- function(sex_label) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]  # NA preserved -- imputed per-fold (impute_fold_matrix), never globally, to avoid leaking held-out patients into the imputation statistic (matches script 11's discipline)
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       drug = factor(meta$treatment, levels = c("Adalimumab", "Etanercept")),
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")))
}

# Per-probe mean-imputation, computed from TRAINING columns only, applied to
# both train and test columns -- the test set never contributes to the
# imputation statistic, so no held-out information leaks in. Same function as
# script 11's impute_fold_matrix.
impute_fold_matrix <- function(X, train_idx, test_idx) {
  X_train <- X[, train_idx, drop = FALSE]; X_test <- X[, test_idx, drop = FALSE]
  train_mean <- rowMeans(X_train, na.rm = TRUE)
  na_train <- which(rowSums(is.na(X_train)) > 0)
  for (i in na_train) { if (is.na(train_mean[i])) next; idx <- is.na(X_train[i, ]); X_train[i, idx] <- train_mean[i] }
  na_test <- which(rowSums(is.na(X_test)) > 0)
  for (i in na_test) { if (is.na(train_mean[i])) next; idx <- is.na(X_test[i, ]); X_test[i, idx] <- train_mean[i] }
  list(train = X_train, test = X_test)
}

fit_diablo_fold <- function(co, train_idx, test_idx) {
  mv <- impute_fold_matrix(co$mval, train_idx, test_idx)
  design <- model.matrix(~ dr + resp, data = data.frame(dr = co$drug[train_idx], resp = co$responder[train_idx]))
  sel_e <- tryCatch(head(rownames(topTable(eBayes(lmFit(co$logcpm[, train_idx, drop = FALSE], design)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_EXPR), error = function(e) NULL)
  sel_m <- tryCatch(head(rownames(topTable(eBayes(lmFit(mv$train, design)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_METH), error = function(e) NULL)
  if (is.null(sel_e) || is.null(sel_m) || length(sel_e) < 5 || length(sel_m) < 5) return(NULL)

  X_train <- list(expression = t(co$logcpm[sel_e, train_idx, drop = FALSE]), methylation = t(mv$train[sel_m, , drop = FALSE]))
  X_test  <- list(expression = t(co$logcpm[sel_e, test_idx, drop = FALSE]),  methylation = t(mv$test[sel_m, , drop = FALSE]))
  X_train <- lapply(X_train, function(x) x[, apply(x, 2, function(col) var(col) > 0), drop = FALSE])
  X_test <- lapply(names(X_train), function(v) X_test[[v]][, colnames(X_train[[v]]), drop = FALSE]); names(X_test) <- names(X_train)
  y_train <- co$drug[train_idx]
  if (n_distinct(y_train) < 2 || any(sapply(X_train, ncol) < 5)) return(NULL)

  block_cor <- suppressWarnings(cor(rowMeans(scale(X_train$expression)), rowMeans(scale(X_train$methylation))))
  if (is.na(block_cor)) block_cor <- 0
  design_mat <- matrix(abs(block_cor), 2, 2); diag(design_mat) <- 0; rownames(design_mat) <- colnames(design_mat) <- names(X_train)
  keepX <- lapply(X_train, function(x) max(5, min(15, ncol(x) - 1)))

  fit <- tryCatch(block.splsda(X = X_train, Y = y_train, ncomp = NCOMP, keepX = keepX, design = design_mat), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  pred <- tryCatch(predict(fit, newdata = X_test), error = function(e) NULL)
  if (is.null(pred)) return(NULL)
  vote <- pred$WeightedVote$max.dist[, NCOMP]
  as.numeric(vote == "Adalimumab")
}

run_diablo_nested_cv <- function(sex_label) {
  co <- get_cohort(sex_label)
  n <- length(co$ids); y_num <- as.integer(co$drug == "Adalimumab")
  cat(sprintf("\n[%s, drug-type outcome] n=%d (%d Adalimumab, %d Etanercept), %d responder / %d nonresponder -- DIABLO nested CV\n",
              sex_label, n, sum(y_num == 1), sum(y_num == 0), sum(co$responder == "resp"), sum(co$responder == "non")))

  oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
  for (rep_i in seq_len(OUTER_REPEATS)) {
    set.seed(3000 + rep_i)
    folds <- createFolds(co$drug, k = OUTER_FOLDS, list = TRUE)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (n_distinct(co$drug[train_idx]) < 2 || n_distinct(co$responder[train_idx]) < 2) next
      pred_f <- tryCatch(fit_diablo_fold(co, train_idx, f), error = function(e) NULL)
      if (!is.null(pred_f)) oof[f, rep_i] <- pred_f
    }
    cat(sprintf("      repeat %d/%d done\n", rep_i, OUTER_REPEATS))
    gc(verbose = FALSE)
  }
  score <- rowMeans(oof, na.rm = TRUE)
  ok <- !is.na(score)
  roc_obj <- tryCatch(roc(y_num[ok], score[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
  perf <- if (is.null(roc_obj)) {
    cat("      FAILED: no valid ROC could be computed.\n")
    tibble(sex = sex_label, model = "DIABLO", auroc = NA, ci_lo = NA, ci_hi = NA, n = n, n_scored = sum(ok))
  } else {
    ci <- ci.auc(roc_obj)
    cat(sprintf("      AUROC=%.3f, 95%% CI=[%.3f, %.3f], excludes chance: %s (scored %d/%d)\n",
                as.numeric(roc_obj$auc), ci[1], ci[3], (ci[1] > 0.5 | ci[3] < 0.5), sum(ok), n))
    tibble(sex = sex_label, model = "DIABLO", auroc = as.numeric(roc_obj$auc), ci_lo = ci[1], ci_hi = ci[3], n = n, n_scored = sum(ok))
  }

  ## final full-data fit, descriptive panel only (not used for performance) --
  ## no train/test split exists here, so full-cohort mean-imputation is
  ## appropriate (there is no held-out patient to leak into).
  design_full <- model.matrix(~ co$drug + co$responder)
  mval_full <- co$mval
  na_full <- which(rowSums(is.na(mval_full)) > 0)
  for (i in na_full) { na_idx <- is.na(mval_full[i, ]); mval_full[i, na_idx] <- mean(mval_full[i, ], na.rm = TRUE) }
  full_sel_e <- head(rownames(topTable(eBayes(lmFit(co$logcpm, design_full)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_EXPR)
  full_sel_m <- head(rownames(topTable(eBayes(lmFit(mval_full, design_full)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_METH)
  X_full <- list(expression = t(co$logcpm[full_sel_e, ]), methylation = t(mval_full[full_sel_m, ]))
  block_cor_full <- suppressWarnings(cor(rowMeans(scale(X_full$expression)), rowMeans(scale(X_full$methylation))))
  if (is.na(block_cor_full)) block_cor_full <- 0
  design_mat_full <- matrix(abs(block_cor_full), 2, 2); diag(design_mat_full) <- 0; rownames(design_mat_full) <- colnames(design_mat_full) <- names(X_full)
  keepX_full <- lapply(X_full, function(x) max(5, min(15, ncol(x) - 1)))
  final_fit <- tryCatch(block.splsda(X = X_full, Y = co$drug, ncomp = NCOMP, keepX = keepX_full, design = design_mat_full), error = function(e) NULL)
  panel <- tibble()
  if (!is.null(final_fit)) {
    panel <- bind_rows(lapply(names(X_full), function(blk) {
      w <- selectVar(final_fit, comp = 1, block = blk)[[blk]]$value
      tibble(sex = sex_label, view = blk, feature = rownames(w), loading = w$value.var)
    }))
    saveRDS(final_fit, sprintf("results/diablo_drugtype_%s_fit.rds", sex_label))
  }

  scores <- tibble(patient_id = co$ids, sex = sex_label, drug = as.character(co$drug), response = co$meta$response, score = score)

  list(perf = perf, panel = panel, scores = scores)
}

result_female <- run_diablo_nested_cv("female")
result_male <- run_diablo_nested_cv("male")

perf_all <- bind_rows(result_female$perf, result_male$perf) %>% mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
panel_all <- bind_rows(result_female$panel, result_male$panel)
scores_all <- bind_rows(result_female$scores, result_male$scores)

write_csv(perf_all, "results/tables/Table40_diablo_drugtype_sexstratified_performance.csv")
write_csv(panel_all, "results/tables/Table41_diablo_drugtype_sexstratified_panel.csv")
write_csv(scores_all, "results/tables/Table40b_diablo_drugtype_sexstratified_scores.csv")

cat("\n=== DIABLO sex-stratified, drug-type outcome performance ===\n")
print(perf_all)
cat("\nOutputs: results/tables/Table40-41_*.csv, Table40b_*.csv, results/diablo_drugtype_*_fit.rds\n")
cat("=== Script 14 (DIABLO, sex-stratified, drug-type outcome) complete ===\n")
