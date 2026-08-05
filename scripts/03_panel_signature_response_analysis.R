#!/usr/bin/env Rscript
## Research question:
## Does the sex-stratified multi-omic signature (LASSO+Boruta candidate
## panel: 19/23 genes, 42/28 CpGs), measured at baseline as paired
## expression + methylation, predict anti-TNF (EULAR) treatment response --
## and does that predictive relationship differ between male and female
## patients?
##
## Three complementary analyses per sex (panel is small enough now that all
## three are cheap -- this was NOT true at genome-wide scale):
##  A. Joint multi-omic signature: block.plsda (mixOmics DIABLO, 2 blocks,
##     NO sparsity -- panel is the candidate signature under test, not a
##     search space). Exact LOOCV BER + label-permutation significance.
##  B. Per-feature univariate response association (drug-adjusted logistic
##     regression), FDR-corrected within sex -- tells us WHICH features (if
##     any) drive a joint signal.
##  C. Composite risk score: elastic-net logistic regression combining both
##     omics blocks into a single per-patient score, nested LOOCV (inner CV
##     picks lambda on training folds only), AUC + label-permutation test.
##     Often more stable than block.plsda when n is small and features
##     already pre-selected.

suppressMessages({
  library(data.table)
  library(mixOmics)
  library(glmnet)
  library(parallel)
})
RNGkind("L'Ecuyer-CMRG")
set.seed(42)

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

NCOMP    <- 2
NPERM    <- as.integer(Sys.getenv("NPERM", "1000"))
MC_CORES <- max(1, detectCores() - 2)
cat("CONFIG: NPERM=", NPERM, " MC_CORES=", MC_CORES, "\n")

residualize_on_drug <- function(mat, drug) {
  out <- mat
  for (lv in levels(drug)) {
    idx <- drug == lv
    out[idx, ] <- sweep(mat[idx, , drop = FALSE], 2, colMeans(mat[idx, , drop = FALSE]), "-")
  }
  out
}
balanced_error_rate <- function(true_y, pred_y) {
  mean(sapply(levels(true_y), function(lv) mean(pred_y[true_y == lv] != lv, na.rm = TRUE)))
}
## manual rank-based AUC (Mann-Whitney U), no external dependency
auc_manual <- function(scores, labels_pos) {
  r <- rank(scores)
  n1 <- sum(labels_pos); n0 <- sum(!labels_pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[labels_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## --- (A) joint block.plsda, manual CV (mixOmics perf()/perf.assess() bug --
## see script 03 in the earlier full-feature run) ---
cv_ber_by_comp <- function(X, Y, keepX, design, ncomp, fold_id, mc_cores = 1, dist = "max.dist") {
  folds <- sort(unique(fold_id))
  fold_out <- mclapply(folds, function(k) {
    test <- which(fold_id == k); train <- which(fold_id != k)
    Xtr <- lapply(X, function(m) m[train, , drop = FALSE]); Ytr <- Y[train]
    fit_k <- tryCatch(block.plsda(X = Xtr, Y = Ytr, ncomp = ncomp, design = design), error = function(e) NULL)
    if (is.null(fit_k)) return(NULL)
    Xte <- lapply(X, function(m) m[test, , drop = FALSE])
    p <- tryCatch(predict(fit_k, newdata = Xte)$WeightedVote[[dist]], error = function(e) NULL)
    if (is.null(p)) return(NULL)
    list(idx = test, pred = p)
  }, mc.cores = mc_cores, mc.set.seed = TRUE)
  fold_out <- Filter(Negate(is.null), fold_out)
  pred_mat <- matrix(NA_character_, nrow = length(Y), ncol = ncomp)
  for (fo in fold_out) pred_mat[fo$idx, ] <- fo$pred
  sapply(seq_len(ncomp), function(cc) balanced_error_rate(Y, factor(pred_mat[, cc], levels = levels(Y))))
}
loocv_ber_by_comp <- function(X, Y, design, ncomp, mc_cores = 1)
  cv_ber_by_comp(X, Y, NULL, design, ncomp, fold_id = seq_along(Y), mc_cores = mc_cores)

## --- (C) composite elastic-net score, nested nested-CV ---
composite_loocv_score <- function(Xmat, Y, drug_encoded, mc_cores = 1) {
  n <- length(Y)
  pf <- c(0, rep(1, ncol(Xmat)))  ## force drug in unpenalized
  preds <- unlist(mclapply(seq_len(n), function(i) {
    train <- setdiff(seq_len(n), i)
    Xtr <- cbind(drug = drug_encoded[train], Xmat[train, , drop = FALSE])
    Xte <- cbind(drug = drug_encoded[i],     Xmat[i,     , drop = FALSE])
    cv <- tryCatch(cv.glmnet(Xtr, Y[train], family = "binomial", alpha = 0.5,
                              penalty.factor = pf, nfolds = min(10, length(train)), type.measure = "deviance"),
                    error = function(e) NULL)
    if (is.null(cv)) return(NA_real_)
    unname(predict(cv, newx = matrix(Xte, nrow = 1), s = "lambda.1se", type = "response")[, 1])
  }, mc.cores = mc_cores, mc.set.seed = TRUE))
  preds
}

fit_sex <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- t(readRDS(file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", sex_label))))
  meth <- t(readRDS(file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", sex_label))))
  meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
  meta_s <- meta[sex == sex_code]; setorder(meta_s, patient_id)
  expr <- expr[meta_s$patient_id, , drop = FALSE]; meth <- meth[meta_s$patient_id, , drop = FALSE]
  stopifnot(identical(rownames(expr), meta_s$patient_id), identical(rownames(meth), meta_s$patient_id))

  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  Y01 <- as.integer(Y == "Responder")
  drug <- factor(meta_s$drug); drug_encoded <- as.integer(drug)

  X <- list(expression = residualize_on_drug(expr, drug), methylation = residualize_on_drug(meth, drug))
  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0

  cat(sprintf("\n=== [%s] n=%d | %d genes, %d CpGs ===\n", sex_label, nrow(expr), ncol(expr), ncol(meth)))

  ## --- A: joint signature ---
  cat("  [A] joint block.plsda: exact LOOCV...\n")
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, NCOMP, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[NCOMP])
  cat("  [A] LOOCV BER (comp", NCOMP, "):", round(observed_ber, 3), "| running", NPERM, "permutations...\n")
  perm_ber_A <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y)
    loocv_ber_by_comp(X, Yp, design, NCOMP, mc_cores = 1)[NCOMP]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  pval_A <- (1 + sum(perm_ber_A <= observed_ber)) / (1 + length(perm_ber_A))
  cat("  [A] permutation p =", round(pval_A, 4), "\n")

  fit_full <- block.plsda(X = X, Y = Y, ncomp = NCOMP, design = design)
  loadings <- rbindlist(lapply(names(X), function(blk) {
    ld <- fit_full$loadings[[blk]]
    dt_ld <- as.data.table(ld, keep.rownames = "feature"); dt_ld[, block := blk]; dt_ld
  }), fill = TRUE)
  setnames(loadings, paste0("comp", seq_len(NCOMP)), paste0("comp", seq_len(NCOMP)))
  loadings[, sex := sex_label]

  ## --- B: univariate ---
  cat("  [B] univariate per-feature response association...\n")
  uni <- rbindlist(lapply(c("expression", "methylation"), function(blk) {
    mat <- X[[blk]]  ## drug-residualized already, but include drug anyway for exactness
    rbindlist(lapply(colnames(mat), function(feat) {
      m <- tryCatch(glm(Y01 ~ mat[, feat] + drug_encoded, family = binomial()), error = function(e) NULL)
      if (is.null(m)) return(NULL)
      co <- summary(m)$coefficients
      data.table(sex = sex_label, block = blk, feature = feat,
                 estimate = co[2, "Estimate"], p_value = co[2, "Pr(>|z|)"])
    }))
  }))
  uni[, p_fdr := p.adjust(p_value, method = "BH")]
  setorder(uni, p_value)

  ## --- C: composite score ---
  cat("  [C] composite elastic-net score: nested LOOCV...\n")
  Xmat <- cbind(X$expression, X$methylation)
  loo_prob <- composite_loocv_score(Xmat, Y01, drug_encoded, mc_cores = MC_CORES)
  observed_auc <- auc_manual(loo_prob, Y01 == 1)
  observed_ber_c <- balanced_error_rate(Y, factor(ifelse(loo_prob >= 0.5, "Responder", "NonResponder"), levels = levels(Y)))
  cat("  [C] LOOCV AUC =", round(observed_auc, 3), "| BER =", round(observed_ber_c, 3),
      "| running", NPERM, "permutations...\n")
  perm_auc_C <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp01 <- sample(Y01)
    p <- composite_loocv_score(Xmat, Yp01, drug_encoded, mc_cores = 1)
    auc_manual(p, Yp01 == 1)
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_auc_C <- perm_auc_C[!is.na(perm_auc_C)]
  pval_C <- (1 + sum(perm_auc_C >= observed_auc)) / (1 + length(perm_auc_C))
  cat("  [C] permutation p =", round(pval_C, 4), "(", length(perm_auc_C), "/", NPERM, "valid )\n")

  list(sex = sex_label, n = nrow(expr),
       A = list(ber_by_comp = ber_by_comp, observed_ber = observed_ber, perm_ber = perm_ber_A, pval = pval_A, loadings = loadings),
       B = uni,
       C = list(loo_prob = loo_prob, observed_auc = observed_auc, observed_ber = observed_ber_c,
                 perm_auc = perm_auc_C, pval = pval_C),
       X = X, Y = Y, meta = meta_s)
}

res_f <- fit_sex("FEMALE"); saveRDS(res_f, file.path(resdir, "panel_FEMALE_fit.rds"))
res_m <- fit_sex("MALE");   saveRDS(res_m, file.path(resdir, "panel_MALE_fit.rds"))

## ---------------------------------------------------------------------
## Consolidated outputs
## ---------------------------------------------------------------------
summary_dt <- data.table(
  sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
  A_LOOCV_BER = c(res_f$A$observed_ber, res_m$A$observed_ber),
  A_perm_pvalue = c(res_f$A$pval, res_m$A$pval),
  C_LOOCV_AUC = c(res_f$C$observed_auc, res_m$C$observed_auc),
  C_LOOCV_BER = c(res_f$C$observed_ber, res_m$C$observed_ber),
  C_perm_pvalue = c(res_f$C$pval, res_m$C$pval)
)
fwrite(summary_dt, file.path(resdir, "panel_performance_summary.csv"))
cat("\n=== PERFORMANCE SUMMARY ===\n"); print(summary_dt)

fwrite(rbind(res_f$A$loadings, res_m$A$loadings, fill = TRUE), file.path(resdir, "panel_signature_loadings.csv"))
fwrite(rbind(res_f$B, res_m$B, fill = TRUE), file.path(resdir, "panel_univariate_response_association.csv"))

cat("\n=== Univariate hits, p<0.05 (uncorrected) ===\n")
uni_all <- rbind(res_f$B, res_m$B, fill = TRUE)
print(uni_all[p_value < 0.05])
cat(sprintf("\n%d / %d features nominally significant (p<0.05); %d survive FDR<0.10\n",
            sum(uni_all$p_value < 0.05), nrow(uni_all), sum(uni_all$p_fdr < 0.10)))

cat("\n\n================= SUMMARY =================\n")
cat(sprintf("FEMALE (n=%d): [A] joint BER=%.3f p=%.4f | [C] composite AUC=%.3f BER=%.3f p=%.4f\n",
            res_f$n, res_f$A$observed_ber, res_f$A$pval, res_f$C$observed_auc, res_f$C$observed_ber, res_f$C$pval))
cat(sprintf("MALE   (n=%d): [A] joint BER=%.3f p=%.4f | [C] composite AUC=%.3f BER=%.3f p=%.4f\n",
            res_m$n, res_m$A$observed_ber, res_m$A$pval, res_m$C$observed_auc, res_m$C$observed_ber, res_m$C$pval))
cat("\nAll results written to:", resdir, "\nDone.\n")
