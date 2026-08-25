#!/usr/bin/env Rscript
# Script 08: DIABLO (mixOmics block.splsda) -- the project's primary
# multi-omics integration method (Singh et al. 2019 Bioinformatics; see
# REFERENCES.md) -- fit jointly on methylation + transcriptomics, stratified
# by drug x sex: female-Adalimumab (n=27), male-Adalimumab (n=10),
# female-Etanercept (n=29), male-Etanercept (n=13). This is the drug x sex
# cross of script 11's sex-only DIABLO and completes the multi-omics half of
# the drug x sex matrix that script 07/07b/09 fill in with SNF.
#
# LOOCV (not repeated k-fold) at every cell, matching script 07's rationale:
# more stable than repeated k-fold at n=10-29, and DIABLO's per-fold "fit"
# (in-fold feature selection + a single block.splsda call) is cheap enough
# that LOOCV's larger fold count is not a compute burden.
#
# Feature selection is strictly in-fold (limma moderated t-test vs response,
# training patients only, per block) -- the same discipline used throughout
# this project since the leakage bug caught and fixed early on.
#
# male-Adalimumab (n=10, 5/5) is the smallest cell in the whole project.
# Treat any result here as the least reliable of the four, regardless of how
# it looks -- consistent with how the archived adalimumab_baseline_both_omics
# script flagged the same cell.

suppressMessages({
  library(mixOmics)
  library(limma)
  library(pROC)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 08: DIABLO multi-omics integration, drug x sex stratified =====\n")

DIABLO_TOP_EXPR <- 50
DIABLO_TOP_METH <- 100
NCOMP <- 2

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

get_cohort <- function(sex_label, drug_filter) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), treatment == drug_filter, !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]  # NA preserved -- imputed per-fold (impute_fold_matrix), never globally, to avoid leaking held-out patients into the imputation statistic
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")))
}

# Per-probe mean-imputation, computed from TRAINING columns only, applied to
# both train and test columns -- the test set never contributes to the
# imputation statistic, so no held-out information leaks in.
impute_fold_matrix <- function(X, train_idx, test_idx) {
  X_train <- X[, train_idx, drop = FALSE]; X_test <- X[, test_idx, drop = FALSE]
  train_mean <- rowMeans(X_train, na.rm = TRUE)
  na_train <- which(rowSums(is.na(X_train)) > 0)
  for (i in na_train) { if (is.na(train_mean[i])) next; idx <- is.na(X_train[i, ]); X_train[i, idx] <- train_mean[i] }
  na_test <- which(rowSums(is.na(X_test)) > 0)
  for (i in na_test) { if (is.na(train_mean[i])) next; idx <- is.na(X_test[i, ]); X_test[i, idx] <- train_mean[i] }
  list(train = X_train, test = X_test)
}

## in-fold selection + block.splsda fit + held-out prediction (one LOOCV fold)
fit_diablo_fold <- function(co, train_idx, test_idx) {
  mv <- impute_fold_matrix(co$mval, train_idx, test_idx)
  design <- model.matrix(~ resp, data = data.frame(resp = co$responder[train_idx]))
  sel_e <- tryCatch(head(rownames(topTable(eBayes(lmFit(co$logcpm[, train_idx, drop = FALSE], design)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_EXPR), error = function(e) NULL)
  sel_m <- tryCatch(head(rownames(topTable(eBayes(lmFit(mv$train, design)), coef = 2, number = Inf, sort.by = "P")), DIABLO_TOP_METH), error = function(e) NULL)
  if (is.null(sel_e) || is.null(sel_m) || length(sel_e) < 5 || length(sel_m) < 5) return(NA_real_)

  X_train <- list(expression = t(co$logcpm[sel_e, train_idx, drop = FALSE]), methylation = t(mv$train[sel_m, , drop = FALSE]))
  X_test  <- list(expression = t(co$logcpm[sel_e, test_idx, drop = FALSE]),  methylation = t(mv$test[sel_m, , drop = FALSE]))
  X_train <- lapply(X_train, function(x) x[, apply(x, 2, function(col) var(col) > 0), drop = FALSE])
  X_test <- lapply(names(X_train), function(v) X_test[[v]][, colnames(X_train[[v]]), drop = FALSE]); names(X_test) <- names(X_train)
  y_train <- co$responder[train_idx]
  if (n_distinct(y_train) < 2 || any(sapply(X_train, ncol) < 5)) return(NA_real_)

  block_cor <- suppressWarnings(cor(rowMeans(scale(X_train$expression)), rowMeans(scale(X_train$methylation))))
  if (is.na(block_cor)) block_cor <- 0
  design_mat <- matrix(abs(block_cor), 2, 2); diag(design_mat) <- 0; rownames(design_mat) <- colnames(design_mat) <- names(X_train)
  keepX <- lapply(X_train, function(x) max(5, min(15, ncol(x) - 1)))

  fit <- tryCatch(block.splsda(X = X_train, Y = y_train, ncomp = NCOMP, keepX = keepX, design = design_mat), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  pred <- tryCatch(predict(fit, newdata = X_test), error = function(e) NULL)
  if (is.null(pred)) return(NA_real_)
  vote <- pred$WeightedVote$max.dist[, NCOMP]
  as.numeric(vote == "resp")
}

run_diablo_loocv <- function(sex_label, drug_name) {
  co <- get_cohort(sex_label, drug_name)
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  cat(sprintf("\n[%s / %s] n=%d (%d responder, %d nonresponder) -- DIABLO LOOCV\n", sex_label, drug_name, n, sum(y_num == 1), sum(y_num == 0)))

  score <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    train_idx <- setdiff(seq_len(n), i)
    score[i] <- tryCatch(fit_diablo_fold(co, train_idx, i), error = function(e) NA_real_)
  }
  ok <- !is.na(score)
  roc_obj <- tryCatch(roc(y_num[ok], score[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
  perf <- if (is.null(roc_obj)) {
    cat("      FAILED: no valid ROC could be computed.\n")
    tibble(sex = sex_label, drug = drug_name, model = "DIABLO", auroc = NA, ci_lo = NA, ci_hi = NA, n = n, n_scored = sum(ok))
  } else {
    ci <- ci.auc(roc_obj)
    cat(sprintf("      AUROC=%.3f, 95%% CI=[%.3f, %.3f], excludes chance: %s (scored %d/%d)\n",
                as.numeric(roc_obj$auc), ci[1], ci[3], (ci[1] > 0.5 | ci[3] < 0.5), sum(ok), n))
    tibble(sex = sex_label, drug = drug_name, model = "DIABLO", auroc = as.numeric(roc_obj$auc), ci_lo = ci[1], ci_hi = ci[3], n = n, n_scored = sum(ok))
  }

  ## final full-data fit, descriptive panel only (not used for performance) --
  ## no train/test split exists here, so full-cohort mean-imputation is
  ## appropriate (there is no held-out patient to leak into), matching
  ## script 17's treatment of this same kind of descriptive-only fit.
  design_full <- model.matrix(~ co$responder)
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
  final_fit <- tryCatch(block.splsda(X = X_full, Y = co$responder, ncomp = NCOMP, keepX = keepX_full, design = design_mat_full), error = function(e) NULL)
  panel <- tibble()
  if (!is.null(final_fit)) {
    panel <- bind_rows(lapply(names(X_full), function(blk) {
      w <- selectVar(final_fit, comp = 1, block = blk)[[blk]]$value
      tibble(sex = sex_label, drug = drug_name, view = blk, feature = rownames(w), loading = w$value.var)
    }))
    saveRDS(final_fit, sprintf("results/diablo_drugsex_%s_%s_fit.rds", toupper(sex_label), drug_name))
  }

  scores <- tibble(patient_id = co$ids, sex = sex_label, drug = drug_name, response = co$meta$response, score = score)

  list(perf = perf, panel = panel, scores = scores)
}

cells <- list(
  list(sex = "female", drug = "Adalimumab"),
  list(sex = "male",   drug = "Adalimumab"),
  list(sex = "female", drug = "Etanercept"),
  list(sex = "male",   drug = "Etanercept")
)
results <- lapply(cells, function(c) run_diablo_loocv(c$sex, c$drug))

perf_all <- bind_rows(lapply(results, `[[`, "perf")) %>% mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
panel_all <- bind_rows(lapply(results, `[[`, "panel"))
scores_all <- bind_rows(lapply(results, `[[`, "scores"))

write_csv(perf_all, "results/tables/Table29_diablo_drugsex_performance.csv")
write_csv(panel_all, "results/tables/Table30_diablo_drugsex_panel.csv")
write_csv(scores_all, "results/tables/Table29b_diablo_drugsex_scores.csv")

cat("\n=== DIABLO drug x sex performance summary (items 1-2) ===\n")
print(perf_all)
cat("\nOutputs: results/tables/Table29-30_*.csv, Table29b_*.csv, results/diablo_drugsex_*_fit.rds\n")
cat("=== Script 08 (DIABLO, drug x sex stratified) complete ===\n")
