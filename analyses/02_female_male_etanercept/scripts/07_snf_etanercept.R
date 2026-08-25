#!/usr/bin/env Rscript
# Script 07: Similarity Network Fusion (SNF, Wang et al. 2014, Nature
# Methods) as a third, genuinely different multi-omics integration strategy
# -- after early integration (concatenation, script 06 and the archived
# drug-specific-models script, consistently lost to single-omics) and joint
# latent-factor/sparse discriminant methods (MOFA2/DIABLO, the archived
# mofa_and_sparse_integration script). SNF builds a patient-similarity network per
# omics layer, then iteratively fuses them into one combined network --
# a fundamentally different mechanism (graph-based, not feature-weight-based)
# that does not increase model parameter count with sample size the way
# concatenation or a neural network would, making it a more defensible
# choice than a neural net at this n (13-29 patients).
#
# Covers the Etanercept arm of the drug x sex matrix, both sexes: female
# (n=29) and male (n=13). The Adalimumab arm (female n=27, male n=10) is the
# mirror-image script, 07b_snf_adalimumab.R -- identical design (same two
# omics layers, same LOOCV, same two feature-selection variants, same
# K/alpha/t) so the two drugs are directly comparable. Script
# 09_multiomics_drugsex_matrix.R then assembles both drugs' SNF results
# alongside DIABLO (script 08) into the full drug x sex comparison matrix.
#
# SNFtool::groupPredict() implements supervised label propagation on the
# fused network but only returns hard class labels (argmax) -- this script
# replicates its internals (confirmed via source inspection) to extract the
# continuous propagated score instead, for AUROC comparability with every
# other model in this project.
#
# Leave-one-out cross-validation (not 5-fold) is used given the very small
# subgroup sizes (n=29 female-ETN, n=13 male-ETN) -- more stable than
# repeated k-fold at this scale, and SNF's per-fold "fit" (a distance
# matrix + fusion, no iterative optimization) is cheap enough that LOOCV's
# larger fold count is not a compute burden.
#
# Two feature-selection variants per sex, both leakage-safe:
#   Variant A (unsupervised): features ranked by variance on the TRAINING
#     patients only (response-blind, but keeps the "clean" classic SNF
#     workflow).
#   Variant B (response-informed): features ranked by the same per-fold
#     moderated t-test (limma) used throughout this project's supervised
#     models, computed on TRAINING patients only.
# Fusion itself uses both train and held-out patients' X values at the
# SELECTED loci (standard for graph-based semi-supervised methods -- no Y
# information from the held-out patient is used anywhere).
#
# Methylation NAs are per-fold mean-imputed (impute_fold_matrix, computed on
# TRAINING columns only) -- the same leakage-safe discipline used in
# 07b_snf_adalimumab.R and throughout this project. This mirrors 07b's fix
# for the Adalimumab arm, which was previously imputed on the whole cohort
# before the LOOCV loop.

suppressMessages({
  library(SNFtool)
  library(limma)
  library(pROC)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 07: SNF integration, Etanercept, both sexes =====\n")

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

cat("\n[Female, Etanercept-only, n=29] Running SNF LOOCV (both variants)...\n")
co_f <- get_cohort("female", "Etanercept")
res_f_unsup <- run_snf_loocv(co_f, "unsupervised", "Etanercept", "female")
cat(sprintf("      Unsupervised (variance-filtered): AUROC=%.3f [%.3f, %.3f]\n", res_f_unsup$auroc, res_f_unsup$ci_lo, res_f_unsup$ci_hi))
res_f_resp <- run_snf_loocv(co_f, "response_informed", "Etanercept", "female")
cat(sprintf("      Response-informed: AUROC=%.3f [%.3f, %.3f]\n", res_f_resp$auroc, res_f_resp$ci_lo, res_f_resp$ci_hi))

cat("\n[Male, Etanercept-only, n=13] Running SNF LOOCV (both variants)...\n")
co_m <- get_cohort("male", "Etanercept")
res_m_unsup <- run_snf_loocv(co_m, "unsupervised", "Etanercept", "male")
cat(sprintf("      Unsupervised (variance-filtered): AUROC=%.3f [%.3f, %.3f]\n", res_m_unsup$auroc, res_m_unsup$ci_lo, res_m_unsup$ci_hi))
res_m_resp <- run_snf_loocv(co_m, "response_informed", "Etanercept", "male")
cat(sprintf("      Response-informed: AUROC=%.3f [%.3f, %.3f]\n", res_m_resp$auroc, res_m_resp$ci_lo, res_m_resp$ci_hi))

results <- bind_rows(res_f_unsup, res_f_resp, res_m_unsup, res_m_resp) %>%
  mutate(excludes_chance = ci_lo > 0.5 | ci_hi < 0.5)
write_csv(results, "results/tables/Table22_snf_integration_performance.csv")

cat("\n=== Comparison against existing single-omics methylation-only baseline ===\n")
cat("      Female methylation-only (elastic net):  AUROC=0.712 [0.509, 0.914]\n")
cat("      Male methylation-only (elastic net):    AUROC=0.881 [0.640, 1.000]\n")
print(results)

cat("\nOutputs: results/tables/Table22_snf_integration_performance.csv\n")
cat("=== Script 07 (SNF integration) complete ===\n")
