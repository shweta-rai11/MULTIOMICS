#!/usr/bin/env Rscript
# Script 07b: SNF integration (see script 07 for method rationale), the
# Adalimumab arm of the drug x sex matrix, both sexes: female (n=27) and
# male (n=10) -- identical design to script 07's Etanercept arm (same two
# omics layers, same LOOCV, same two feature-selection variants, same
# K/alpha/t) so the two drugs are directly comparable. Script
# 09_multiomics_drugsex_matrix.R then assembles both drugs' SNF results
# alongside DIABLO (script 08) into the full drug x sex comparison matrix.
#
# male-Adalimumab (n=10, 5/5) is the smallest cell in the whole project.
# Treat any result from that cohort as the least reliable of the four,
# regardless of how it looks -- consistent with how the archived
# adalimumab_baseline_both_omics script and script 08 flag the same cell.
# Both sexes here use per-fold mean-imputation (impute_fold_matrix,
# computed on TRAINING columns only) for the methylation matrix -- the
# leakage-safe discipline used throughout this project. The original
# female-only version of this script used a whole-cohort mean-fill before
# the LOOCV loop; unifying both sexes onto the per-fold version here closes
# that inconsistency with the male cell.

suppressMessages({
  library(SNFtool)
  library(limma)
  library(pROC)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 07b: SNF integration, Adalimumab, both sexes =====\n")

VAR_TOP_EXPR <- 2000; VAR_TOP_METH <- 5000
RESP_TOP_EXPR <- 100; RESP_TOP_METH <- 200
SNF_T <- 20; SNF_ALPHA <- 0.5

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

get_cohort <- function(sex_label, drug_filter) {
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), treatment == drug_filter, !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  mval <- meth_qc$mvalue[, ids]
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

# Replicates SNFtool::groupPredict()'s internals (confirmed via source) but
# returns the continuous propagated score for the responder class instead
# of the hard argmax label.
snf_predict_score <- function(train_views, test_views, groups_int, K, alpha = SNF_ALPHA, t = SNF_T) {
  Wi <- vector("list", length(train_views))
  for (i in seq_along(train_views)) {
    view <- standardNormalization(rbind(train_views[[i]], test_views[[i]]))
    Dist1 <- dist2(view, view)
    Wi[[i]] <- affinityMatrix(Dist1, K, alpha)
  }
  W <- SNF(Wi, K, t)
  n_train <- length(groups_int)
  Y0 <- matrix(0, nrow(W), max(groups_int))
  for (i in seq_len(n_train)) Y0[i, groups_int[i]] <- 1
  Y <- SNFtool:::.csPrediction(W, Y0, method = 1)
  Y[(n_train + 1):nrow(Y), 2]  # continuous score for group 2 = responder, held-out rows only
}

run_snf_loocv <- function(co, variant, drug_name, sex_label) {
  n <- length(co$ids)
  y_int <- as.integer(co$responder)  # 1 = non, 2 = resp
  score <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    train_idx <- setdiff(seq_len(n), i)
    mv <- impute_fold_matrix(co$mval, train_idx, i)
    if (variant == "unsupervised") {
      top_expr <- names(sort(apply(co$logcpm[, train_idx, drop = FALSE], 1, var), decreasing = TRUE))[1:min(VAR_TOP_EXPR, nrow(co$logcpm))]
      top_meth <- names(sort(apply(mv$train, 1, var), decreasing = TRUE))[1:min(VAR_TOP_METH, nrow(mv$train))]
    } else {
      design <- model.matrix(~ co$responder[train_idx])
      fit_e <- eBayes(lmFit(co$logcpm[, train_idx, drop = FALSE], design))
      fit_m <- eBayes(lmFit(mv$train, design))
      top_expr <- head(names(sort(fit_e$p.value[, 2])), RESP_TOP_EXPR)
      top_meth <- head(names(sort(fit_m$p.value[, 2])), RESP_TOP_METH)
    }
    train_views <- list(t(co$logcpm[top_expr, train_idx, drop = FALSE]), t(mv$train[top_meth, , drop = FALSE]))
    test_views  <- list(t(co$logcpm[top_expr, i, drop = FALSE]),          t(mv$test[top_meth, , drop = FALSE]))
    K <- max(3, floor(length(train_idx) / 3))
    s <- tryCatch(snf_predict_score(train_views, test_views, y_int[train_idx], K), error = function(e) NA_real_)
    score[i] <- s[1]
  }
  ok <- !is.na(score)
  roc_obj <- tryCatch(roc(as.integer(co$responder[ok]) - 1, score[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
  if (is.null(roc_obj)) return(tibble(sex = sex_label, drug = drug_name, variant = variant, auroc = NA, ci_lo = NA, ci_hi = NA, n = n, n_scored = sum(ok)))
  ci <- ci.auc(roc_obj)
  tibble(sex = sex_label, drug = drug_name, variant = variant, auroc = as.numeric(roc_obj$auc), ci_lo = ci[1], ci_hi = ci[3], n = n, n_scored = sum(ok))
}

cat("\n[Female, Adalimumab-only, n=27] Running SNF LOOCV (both variants)...\n")
co_f <- get_cohort("female", "Adalimumab")
res_f_unsup <- run_snf_loocv(co_f, "unsupervised", "Adalimumab", "female")
cat(sprintf("      Unsupervised (variance-filtered): AUROC=%.3f [%.3f, %.3f]\n", res_f_unsup$auroc, res_f_unsup$ci_lo, res_f_unsup$ci_hi))
res_f_resp <- run_snf_loocv(co_f, "response_informed", "Adalimumab", "female")
cat(sprintf("      Response-informed: AUROC=%.3f [%.3f, %.3f]\n", res_f_resp$auroc, res_f_resp$ci_lo, res_f_resp$ci_hi))

cat("\n[Male, Adalimumab-only, n=10] Running SNF LOOCV (both variants)...\n")
co_m <- get_cohort("male", "Adalimumab")
res_m_unsup <- run_snf_loocv(co_m, "unsupervised", "Adalimumab", "male")
cat(sprintf("      Unsupervised (variance-filtered): AUROC=%.3f [%.3f, %.3f]\n", res_m_unsup$auroc, res_m_unsup$ci_lo, res_m_unsup$ci_hi))
res_m_resp <- run_snf_loocv(co_m, "response_informed", "Adalimumab", "male")
cat(sprintf("      Response-informed: AUROC=%.3f [%.3f, %.3f]\n", res_m_resp$auroc, res_m_resp$ci_lo, res_m_resp$ci_hi))

results <- bind_rows(res_f_unsup, res_f_resp, res_m_unsup, res_m_resp) %>%
  mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
write_csv(results, "results/tables/Table22b_snf_integration_adalimumab.csv")

cat("\n=== Adalimumab, both sexes vs script 07's Etanercept, both sexes ===\n")
print(results, n = Inf)

cat("\nOutputs: results/tables/Table22b_snf_integration_adalimumab.csv\n")
cat("=== Script 07b (SNF integration, Adalimumab) complete ===\n")
