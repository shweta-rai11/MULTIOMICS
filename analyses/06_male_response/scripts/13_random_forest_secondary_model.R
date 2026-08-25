#!/usr/bin/env Rscript
# Script 13: Random Forest as a secondary classifier across all six items,
# added alongside DIABLO/SNF (scripts 08, 09, 11) and elastic net (script
# 10) -- RF is the method Tao et al. 2021 (the source study, see
# REFERENCES.md) used themselves, so it is a natural cross-check that also
# ties back to the published benchmark (script 06's Table8).
#
# Deep learning was deliberately NOT added anywhere in this project: the
# smallest cells here have n=10-13 patients against 50-200 candidate
# features even after in-fold selection. A neural net has far more
# parameters than samples in every cell of this analysis, so it cannot be
# meaningfully validated at this scale -- any AUROC it produced would
# reflect optimization noise, not a learnable signal. This is a statistical
# constraint of the data, not a tooling limitation; excluding deep learning
# here is the methodologically defensible choice (the same reasoning
# script 07 already used to prefer SNF over a neural net for integration).
#
# Same leakage-safe discipline as every other model in this project:
# in-fold feature ranking (limma), features selected on training-fold
# patients only, RF trained on the training fold restricted to those
# features (+ the relevant covariate), held-out fold predicted with the
# probability of the "resp" class. Same CV scheme per cell as the
# corresponding primary-model script (LOOCV for drug x sex cells matching
# scripts 08/09; nested 5-fold x 5-repeat for sex-pooled/drug-stratified
# and sex-stratified/drug-pooled cells matching scripts 10/11).

suppressMessages({
  library(randomForest)
  library(limma)
  library(pROC)
  library(caret)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 13: Random Forest secondary model (items 1-6) =====\n")

TOP_K_EXPR <- 100; TOP_K_METH <- 200
TOP_K_EXPR_INT <- 50; TOP_K_METH_INT <- 100  # per-block share when concatenating both omics
OUTER_FOLDS <- 5; OUTER_REPEATS <- 5
NTREE <- 500

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

get_cohort <- function(sex_label = NULL, drug_filter = NULL) {
  cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  if (!is.null(sex_label)) cohort <- cohort %>% filter(sex == substr(sex_label, 1, 1))
  if (!is.null(drug_filter)) cohort <- cohort %>% filter(treatment == drug_filter)
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]  # NA preserved -- imputed per-fold (impute_fold_matrix), never globally, to avoid leaking held-out patients into the imputation statistic
  list(ids = ids, meta = meta, logcpm = rna_pbmc$logcpm[, ids], mval = mval,
       responder = factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp")),
       drug = factor(meta$treatment), sex = factor(meta$sex))
}

rank_by_pvalue <- function(fit, coef_idx, top_k) head(names(sort(fit$p.value[, coef_idx])), top_k)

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

rf_fit_predict <- function(X_train, y_train, X_test) {
  if (n_distinct(y_train) < 2 || nrow(X_train) < 4) return(rep(NA_real_, nrow(X_test)))
  fit <- tryCatch(randomForest(x = X_train, y = y_train, ntree = NTREE), error = function(e) NULL)
  if (is.null(fit)) return(rep(NA_real_, nrow(X_test)))
  as.numeric(predict(fit, X_test, type = "prob")[, "resp"])
}

compute_auc <- function(y_num, score) {
  ok <- !is.na(score)
  roc_obj <- tryCatch(roc(y_num[ok], score[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
  if (is.null(roc_obj)) return(list(auroc = NA, ci_lo = NA, ci_hi = NA, n_scored = sum(ok)))
  ci <- ci.auc(roc_obj)
  list(auroc = as.numeric(roc_obj$auc), ci_lo = ci[1], ci_hi = ci[3], n_scored = sum(ok))
}

## ---------------------------------------------------------------------
## Items 1-2: drug x sex stratified, both omics (concatenated top features), LOOCV
## ---------------------------------------------------------------------
run_rf_drugsex <- function(sex_label, drug_name) {
  co <- get_cohort(sex_label, drug_name)
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  cat(sprintf("\n[Items 1-2, %s / %s] n=%d -- RF LOOCV (integrated features)\n", sex_label, drug_name, n))
  score <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    train_idx <- setdiff(seq_len(n), i)
    mv <- impute_fold_matrix(co$mval, train_idx, i)
    design <- model.matrix(~ resp, data = data.frame(resp = co$responder[train_idx]))
    sel_e <- tryCatch(rank_by_pvalue(eBayes(lmFit(co$logcpm[, train_idx, drop = FALSE], design)), 2, TOP_K_EXPR_INT), error = function(e) NULL)
    sel_m <- tryCatch(rank_by_pvalue(eBayes(lmFit(mv$train, design)), 2, TOP_K_METH_INT), error = function(e) NULL)
    if (is.null(sel_e) || is.null(sel_m) || length(sel_e) < 3 || length(sel_m) < 3) next
    X_train <- cbind(t(co$logcpm[sel_e, train_idx, drop = FALSE]), t(mv$train[sel_m, , drop = FALSE]))
    X_test <- cbind(t(co$logcpm[sel_e, i, drop = FALSE]), t(mv$test[sel_m, , drop = FALSE]))
    score[i] <- rf_fit_predict(X_train, co$responder[train_idx], X_test)
  }
  m <- compute_auc(y_num, score)
  cat(sprintf("      RF AUROC=%.3f [%.3f, %.3f] (scored %d/%d)\n", m$auroc, m$ci_lo, m$ci_hi, m$n_scored, n))
  list(perf = tibble(item = ifelse(drug_name == "Adalimumab", 1L, 2L), sex = sex_label, drug = drug_name, method = "RandomForest", n = n,
                      auroc = m$auroc, ci_lo = m$ci_lo, ci_hi = m$ci_hi),
       scores = tibble(item = ifelse(drug_name == "Adalimumab", 1L, 2L), patient_id = co$ids, sex = sex_label, drug = drug_name, response = co$meta$response, score = score))
}

## ---------------------------------------------------------------------
## Items 3-4: sex-pooled, single-omics, drug-stratified, nested 5-fold x 5-repeat
## ---------------------------------------------------------------------
run_rf_single_omics <- function(co, drug_name, omics_label, X_full, top_k, seed_base) {
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  cat(sprintf("\n[Items 3-4, %s / %s] n=%d -- RF nested CV\n", drug_name, omics_label, n))
  oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
  for (rep_i in seq_len(OUTER_REPEATS)) {
    set.seed(1000 + seed_base + rep_i)
    folds <- createFolds(co$responder, k = OUTER_FOLDS, list = TRUE)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (n_distinct(y_num[train_idx]) < 2) next
      Xf <- impute_fold_matrix(X_full, train_idx, f)
      design <- model.matrix(~ resp + sx, data = data.frame(resp = co$responder[train_idx], sx = co$sex[train_idx]))
      sel <- tryCatch(rank_by_pvalue(eBayes(lmFit(Xf$train, design)), 2, top_k), error = function(e) NULL)
      if (is.null(sel) || length(sel) < 3) next
      X_train <- cbind(t(Xf$train[sel, , drop = FALSE]), sex = as.integer(co$sex[train_idx]))
      X_test <- cbind(t(Xf$test[sel, , drop = FALSE]), sex = as.integer(co$sex[f]))
      oof[f, rep_i] <- rf_fit_predict(X_train, co$responder[train_idx], X_test)
    }
    gc(verbose = FALSE)
  }
  score <- rowMeans(oof, na.rm = TRUE)
  m <- compute_auc(y_num, score)
  cat(sprintf("      RF AUROC=%.3f [%.3f, %.3f] (scored %d/%d)\n", m$auroc, m$ci_lo, m$ci_hi, m$n_scored, n))
  list(perf = tibble(item = ifelse(drug_name == "Adalimumab", 3L, 4L), sex = "pooled", drug = drug_name, omics = omics_label, method = "RandomForest", n = n,
                      auroc = m$auroc, ci_lo = m$ci_lo, ci_hi = m$ci_hi))
}

## ---------------------------------------------------------------------
## Items 5-6: sex-stratified, drug-pooled, both omics (concatenated), nested 5-fold x 5-repeat
## ---------------------------------------------------------------------
run_rf_response <- function(sex_label, seed_base) {
  co <- get_cohort(sex_label, NULL)
  n <- length(co$ids); y_num <- as.integer(co$responder == "resp")
  cat(sprintf("\n[Items 5-6, %s] n=%d -- RF nested CV (integrated features)\n", sex_label, n))
  oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
  for (rep_i in seq_len(OUTER_REPEATS)) {
    set.seed(1000 + seed_base + rep_i)
    folds <- createFolds(co$responder, k = OUTER_FOLDS, list = TRUE)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (n_distinct(y_num[train_idx]) < 2 || n_distinct(co$drug[train_idx]) < 2) next
      mv <- impute_fold_matrix(co$mval, train_idx, f)
      design <- model.matrix(~ resp + dr, data = data.frame(resp = co$responder[train_idx], dr = co$drug[train_idx]))
      sel_e <- tryCatch(rank_by_pvalue(eBayes(lmFit(co$logcpm[, train_idx, drop = FALSE], design)), 2, TOP_K_EXPR_INT), error = function(e) NULL)
      sel_m <- tryCatch(rank_by_pvalue(eBayes(lmFit(mv$train, design)), 2, TOP_K_METH_INT), error = function(e) NULL)
      if (is.null(sel_e) || is.null(sel_m) || length(sel_e) < 3 || length(sel_m) < 3) next
      X_train <- cbind(t(co$logcpm[sel_e, train_idx, drop = FALSE]), t(mv$train[sel_m, , drop = FALSE]), drug = as.integer(co$drug[train_idx]))
      X_test <- cbind(t(co$logcpm[sel_e, f, drop = FALSE]), t(mv$test[sel_m, , drop = FALSE]), drug = as.integer(co$drug[f]))
      oof[f, rep_i] <- rf_fit_predict(X_train, co$responder[train_idx], X_test)
    }
    gc(verbose = FALSE)
  }
  score <- rowMeans(oof, na.rm = TRUE)
  m <- compute_auc(y_num, score)
  cat(sprintf("      RF AUROC=%.3f [%.3f, %.3f] (scored %d/%d)\n", m$auroc, m$ci_lo, m$ci_hi, m$n_scored, n))
  list(perf = tibble(item = ifelse(sex_label == "female", 5L, 6L), sex = sex_label, drug = "pooled(ADA+ETN)", method = "RandomForest", n = n,
                      auroc = m$auroc, ci_lo = m$ci_lo, ci_hi = m$ci_hi))
}

items12 <- lapply(list(c("female", "Adalimumab"), c("male", "Adalimumab"), c("female", "Etanercept"), c("male", "Etanercept")),
                   function(x) run_rf_drugsex(x[1], x[2]))
## build each drug's cohort once, reuse across both omics -- get_cohort()
## previously ran a second time per omics type (and a third time inside
## run_rf_single_omics itself) purely to re-extract a different matrix from
## an otherwise-identical cohort object.
co_ada <- get_cohort(NULL, "Adalimumab")
co_etn <- get_cohort(NULL, "Etanercept")
items34 <- list(
  run_rf_single_omics(co_ada, "Adalimumab", "methylation", co_ada$mval, TOP_K_METH, 40000),
  run_rf_single_omics(co_ada, "Adalimumab", "transcriptomics", co_ada$logcpm, TOP_K_EXPR, 41000),
  run_rf_single_omics(co_etn, "Etanercept", "methylation", co_etn$mval, TOP_K_METH, 42000),
  run_rf_single_omics(co_etn, "Etanercept", "transcriptomics", co_etn$logcpm, TOP_K_EXPR, 43000)
)
items56 <- list(run_rf_response("female", 50000), run_rf_response("male", 51000))

perf_12 <- bind_rows(lapply(items12, `[[`, "perf")) %>% mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
scores_12 <- bind_rows(lapply(items12, `[[`, "scores"))
perf_34 <- bind_rows(lapply(items34, `[[`, "perf")) %>% mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
perf_56 <- bind_rows(lapply(items56, `[[`, "perf")) %>% mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)

write_csv(perf_12, "results/tables/Table37_rf_drugsex_performance.csv")
write_csv(scores_12, "results/tables/Table37b_rf_drugsex_scores.csv")
write_csv(perf_34, "results/tables/Table38_rf_single_omics_sexpooled_performance.csv")
write_csv(perf_56, "results/tables/Table39_rf_response_sexstratified_performance.csv")

cat("\n=== Random Forest secondary-model summary, all six items ===\n")
print(bind_rows(perf_12 %>% select(item, sex, drug, method, n, auroc, ci_lo, ci_hi, excludes_chance),
                 perf_34 %>% select(item, sex, drug, method, n, auroc, ci_lo, ci_hi, excludes_chance),
                 perf_56 %>% select(item, sex, drug, method, n, auroc, ci_lo, ci_hi, excludes_chance)), n = Inf)

cat("\nNote: deep learning was not run anywhere in this project -- see header comment for the sample-size justification (n=10-13 in the smallest cells).\n")
cat("\nOutputs: results/tables/Table37-39_*.csv\n")
cat("=== Script 13 (Random Forest secondary model) complete ===\n")
