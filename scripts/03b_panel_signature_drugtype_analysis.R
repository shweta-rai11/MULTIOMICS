#!/usr/bin/env Rscript
## Same three analyses as script 03, but with the outcome swapped:
## drug assigned (Adalimumab vs Etanercept) INSTEAD OF EULAR response.
## Drug can no longer be a covariate/residualization target here since it
## IS the outcome being predicted -- there is no other nuisance covariate
## to adjust for in this cohort.
##
## Question: does the LASSO+Boruta candidate panel (paired baseline
## expression + methylation) distinguish which anti-TNF drug a patient was
## on, and does that differ by sex? (Useful as a check on whether the panel
## reflects drug-channeling / prescribing patterns rather than -- or in
## addition to -- treatment response.)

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

balanced_error_rate <- function(true_y, pred_y) {
  mean(sapply(levels(true_y), function(lv) mean(pred_y[true_y == lv] != lv, na.rm = TRUE)))
}
auc_manual <- function(scores, labels_pos) {
  r <- rank(scores); n1 <- sum(labels_pos); n0 <- sum(!labels_pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[labels_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cv_ber_by_comp <- function(X, Y, design, ncomp, fold_id, mc_cores = 1, dist = "max.dist") {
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
  cv_ber_by_comp(X, Y, design, ncomp, fold_id = seq_along(Y), mc_cores = mc_cores)

composite_loocv_score <- function(Xmat, Y, mc_cores = 1) {
  n <- length(Y)
  preds <- unlist(mclapply(seq_len(n), function(i) {
    train <- setdiff(seq_len(n), i)
    cv <- tryCatch(cv.glmnet(Xmat[train, , drop = FALSE], Y[train], family = "binomial", alpha = 0.5,
                              nfolds = min(10, length(train)), type.measure = "deviance"),
                    error = function(e) NULL)
    if (is.null(cv)) return(NA_real_)
    unname(predict(cv, newx = matrix(Xmat[i, , drop = FALSE], nrow = 1), s = "lambda.1se", type = "response")[, 1])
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

  Y <- factor(meta_s$drug, levels = c("Ada", "Etn"))
  Y01 <- as.integer(Y == "Etn")
  cat(sprintf("\n=== [%s] n=%d | drug: %d Ada / %d Etn | %d genes, %d CpGs ===\n",
              sex_label, nrow(expr), sum(Y == "Ada"), sum(Y == "Etn"), ncol(expr), ncol(meth)))

  X <- list(expression = expr, methylation = meth)
  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0

  cat("  [A] joint block.plsda: exact LOOCV...\n")
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, NCOMP, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[NCOMP])
  cat("  [A] LOOCV BER:", round(observed_ber, 3), "| running", NPERM, "permutations...\n")
  perm_ber_A <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y); loocv_ber_by_comp(X, Yp, design, NCOMP, mc_cores = 1)[NCOMP]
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

  cat("  [B] univariate per-feature drug-type association...\n")
  uni <- rbindlist(lapply(c("expression", "methylation"), function(blk) {
    mat <- X[[blk]]
    rbindlist(lapply(colnames(mat), function(feat) {
      m <- tryCatch(glm(Y01 ~ mat[, feat], family = binomial()), error = function(e) NULL)
      if (is.null(m)) return(NULL)
      co <- summary(m)$coefficients
      data.table(sex = sex_label, block = blk, feature = feat, estimate = co[2, "Estimate"], p_value = co[2, "Pr(>|z|)"])
    }))
  }))
  uni[, p_fdr := p.adjust(p_value, method = "BH")]; setorder(uni, p_value)

  cat("  [C] composite elastic-net score: nested LOOCV...\n")
  Xmat <- cbind(X$expression, X$methylation)
  loo_prob <- composite_loocv_score(Xmat, Y01, mc_cores = MC_CORES)
  observed_auc <- auc_manual(loo_prob, Y01 == 1)
  observed_ber_c <- balanced_error_rate(Y, factor(ifelse(loo_prob >= 0.5, "Etn", "Ada"), levels = levels(Y)))
  cat("  [C] LOOCV AUC =", round(observed_auc, 3), "| BER =", round(observed_ber_c, 3),
      "| running", NPERM, "permutations...\n")
  perm_auc_C <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp01 <- sample(Y01); p <- composite_loocv_score(Xmat, Yp01, mc_cores = 1); auc_manual(p, Yp01 == 1)
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_auc_C <- perm_auc_C[!is.na(perm_auc_C)]
  pval_C <- (1 + sum(perm_auc_C >= observed_auc)) / (1 + length(perm_auc_C))
  cat("  [C] permutation p =", round(pval_C, 4), "(", length(perm_auc_C), "/", NPERM, "valid )\n")

  list(sex = sex_label, n = nrow(expr),
       A = list(ber_by_comp = ber_by_comp, observed_ber = observed_ber, perm_ber = perm_ber_A, pval = pval_A, loadings = loadings),
       B = uni,
       C = list(loo_prob = loo_prob, observed_auc = observed_auc, observed_ber = observed_ber_c, perm_auc = perm_auc_C, pval = pval_C),
       X = X, Y = Y, meta = meta_s)
}

res_f <- fit_sex("FEMALE"); saveRDS(res_f, file.path(resdir, "panel_drugtype_FEMALE_fit.rds"))
res_m <- fit_sex("MALE");   saveRDS(res_m, file.path(resdir, "panel_drugtype_MALE_fit.rds"))

summary_dt <- data.table(
  sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
  A_LOOCV_BER = c(res_f$A$observed_ber, res_m$A$observed_ber),
  A_perm_pvalue = c(res_f$A$pval, res_m$A$pval),
  C_LOOCV_AUC = c(res_f$C$observed_auc, res_m$C$observed_auc),
  C_LOOCV_BER = c(res_f$C$observed_ber, res_m$C$observed_ber),
  C_perm_pvalue = c(res_f$C$pval, res_m$C$pval)
)
fwrite(summary_dt, file.path(resdir, "panel_drugtype_performance_summary.csv"))
fwrite(rbind(res_f$B, res_m$B, fill = TRUE), file.path(resdir, "panel_drugtype_univariate_association.csv"))
fwrite(rbind(res_f$A$loadings, res_m$A$loadings, fill = TRUE), file.path(resdir, "panel_drugtype_signature_loadings.csv"))

cat("\n=== DRUG-TYPE (Ada vs Etn) PERFORMANCE SUMMARY ===\n"); print(summary_dt)
uni_all <- rbind(res_f$B, res_m$B, fill = TRUE)
cat(sprintf("\n%d / %d features nominally significant (p<0.05); %d survive FDR<0.10\n",
            sum(uni_all$p_value < 0.05), nrow(uni_all), sum(uni_all$p_fdr < 0.10)))
cat("\n\n================= SUMMARY =================\n")
cat(sprintf("FEMALE (n=%d): [A] joint BER=%.3f p=%.4f | [C] composite AUC=%.3f BER=%.3f p=%.4f\n",
            res_f$n, res_f$A$observed_ber, res_f$A$pval, res_f$C$observed_auc, res_f$C$observed_ber, res_f$C$pval))
cat(sprintf("MALE   (n=%d): [A] joint BER=%.3f p=%.4f | [C] composite AUC=%.3f BER=%.3f p=%.4f\n",
            res_m$n, res_m$A$observed_ber, res_m$A$pval, res_m$C$observed_auc, res_m$C$observed_ber, res_m$C$pval))
cat("Done.\n")
