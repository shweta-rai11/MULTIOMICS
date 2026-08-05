#!/usr/bin/env Rscript
## Research question:
## Does the FULL baseline paired expression + methylation profile (all
## QC-passing genes/CpGs, no pre-selected candidate panel) predict anti-TNF
## (EULAR) treatment response -- and does that predictive relationship
## differ between male and female patients?
##
## Design (per sex):
##  1. mixOmics sparse DIABLO (block.splsda, 2 blocks: expression, methylation)
##     over the FULL QC'd feature space. Unlike a fixed candidate panel, the
##     feature-search space here genuinely is everything -- sparsity
##     (keepX) is tuned by cross-validation so the model itself decides how
##     many / which genes and CpGs to use (Singh et al. 2019 Bioinformatics;
##     Rohart et al. 2017 PLOS Comp Biol).
##  2. Predictive performance: exact leave-one-out CV balanced error rate
##     (BER) of the tuned model.
##  3. Significance: label-permutation test against the null of no
##     association between the full omic profile and response, using the
##     SAME tuned sparsity level (keepX held fixed across permutations --
##     re-tuning per permutation is both circular w.r.t. Y and computationally
##     infeasible at this feature count).
##  4. Signature: per-block component loadings of the tuned model (which
##     genes/CpGs the sparse model actually selected) + gene-CpG correlation
##     among selected features.
##  5. Sex comparison: descriptive BER/p-value side-by-side, plus a formal
##     feature x sex interaction test (script 04) on features selected in
##     BOTH sex-specific models.

suppressMessages({
  library(data.table)
  library(mixOmics)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(42)

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

NCOMP        <- 2
## Grid deliberately small. Two timing facts drove this: (1) a single
## block.splsda fit on this cohort takes ~10-11s regardless of keepX; (2)
## mclapply-based fork parallelism on this host measured only ~1.4x real
## speedup on 8 requested cores (85s serial vs 59s parallel for 8 identical
## fits) -- NOT the ~8x `detectCores()` would suggest. All budgets below are
## sized against that measured ~1.4x, not the nominal core count.
TUNE_KEEPX   <- list(expression  = c(20, 100),
                      methylation = c(20, 100))
TUNE_FOLDS   <- as.integer(Sys.getenv("TUNE_FOLDS", "5"))
TUNE_NREPEAT <- as.integer(Sys.getenv("TUNE_NREPEAT", "1"))
NPERM        <- as.integer(Sys.getenv("NPERM", "100"))
PERM_FOLDS   <- as.integer(Sys.getenv("PERM_FOLDS", "3"))
MC_CORES     <- max(1, detectCores() - 2)

cat("CONFIG: TUNE_FOLDS=", TUNE_FOLDS, " TUNE_NREPEAT=", TUNE_NREPEAT,
    " NPERM=", NPERM, " PERM_FOLDS=", PERM_FOLDS, " MC_CORES=", MC_CORES, "\n")

## fast, exact equivalent of column-wise lm(feature ~ drug)$residuals for a
## single categorical predictor: group-mean centering (avoids looping lm()
## over hundreds of thousands of columns)
residualize_on_drug <- function(mat, drug) {
  out <- mat
  for (lv in levels(drug)) {
    idx <- drug == lv
    out[idx, ] <- sweep(mat[idx, , drop = FALSE], 2, colMeans(mat[idx, , drop = FALSE]), "-")
  }
  out
}

## mixOmics' own perf()/perf.assess() for block.splsda throws
## "Error in error.mat[[1]] : subscript out of bounds" (or hangs) under
## validation="loo" at this feature count with an unequal per-component
## keepX (reproduced directly against mixOmics 6.37.0 -- an internal
## aggregation bug, not a modeling error). Cross-validation is instead
## implemented manually here: refit block.splsda on the training fold,
## predict the held-out fold via predict.block.spls's weighted-vote
## max.dist classifier (the same rule DIABLO uses internally), and compute
## the balanced error rate ourselves. Folds are dispatched in parallel.
balanced_error_rate <- function(true_y, pred_y) {
  mean(sapply(levels(true_y), function(lv) mean(pred_y[true_y == lv] != lv, na.rm = TRUE)))
}

## one fit per fold; predict() returns a prediction for EVERY component in a
## single call, so BER-per-component (comp1, comp1+2, ...) is extracted
## without refitting once per component
cv_ber_by_comp <- function(X, Y, keepX, design, ncomp, fold_id, mc_cores = 1, dist = "max.dist") {
  folds <- sort(unique(fold_id))
  fold_out <- mclapply(folds, function(k) {
    test  <- which(fold_id == k)
    train <- which(fold_id != k)
    Xtr <- lapply(X, function(m) m[train, , drop = FALSE]); Ytr <- Y[train]
    fit_k <- tryCatch(block.splsda(X = Xtr, Y = Ytr, ncomp = ncomp, keepX = keepX, design = design),
                       error = function(e) NULL)
    if (is.null(fit_k)) return(NULL)
    Xte <- lapply(X, function(m) m[test, , drop = FALSE])
    p <- tryCatch(predict(fit_k, newdata = Xte)$WeightedVote[[dist]], error = function(e) NULL)  ## length(test) x ncomp
    if (is.null(p)) return(NULL)
    list(idx = test, pred = p)
  }, mc.cores = mc_cores, mc.set.seed = TRUE)
  fold_out <- Filter(Negate(is.null), fold_out)

  pred_mat <- matrix(NA_character_, nrow = length(Y), ncol = ncomp)
  for (fo in fold_out) pred_mat[fo$idx, ] <- fo$pred

  sapply(seq_len(ncomp), function(cc) {
    preds_f <- factor(pred_mat[, cc], levels = levels(Y))
    balanced_error_rate(Y, preds_f)
  })
}

loocv_ber_by_comp <- function(X, Y, keepX, design, ncomp, mc_cores = 1) {
  cv_ber_by_comp(X, Y, keepX, design, ncomp, fold_id = seq_along(Y), mc_cores = mc_cores)
}

kfold_ber_by_comp <- function(X, Y, keepX, design, ncomp, folds, mc_cores = 1) {
  fold_id <- sample(rep(seq_len(folds), length.out = length(Y)))
  cv_ber_by_comp(X, Y, keepX, design, ncomp, fold_id = fold_id, mc_cores = mc_cores)
}

fit_sex_model <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- t(readRDS(file.path(datadir, sprintf("expression_logCPM_%s.rds", sex_label))))   ## patients x genes
  meth <- t(readRDS(file.path(datadir, sprintf("methylation_Mvalue_%s.rds", sex_label))))  ## patients x CpGs
  meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
  meta_s <- meta[sex == sex_code]
  setorder(meta_s, patient_id)
  expr <- expr[meta_s$patient_id, ]
  meth <- meth[meta_s$patient_id, ]
  stopifnot(identical(rownames(expr), meta_s$patient_id),
            identical(rownames(meth), meta_s$patient_id))

  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  drug <- factor(meta_s$drug)

  X <- list(
    expression  = residualize_on_drug(expr, drug),
    methylation = residualize_on_drug(meth, drug)
  )
  design <- matrix(0.1, nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0

  cat("\n=== [", sex_label, "] n =", nrow(expr), "| tuning keepX over full feature space",
      "(", ncol(X$expression), "genes,", ncol(X$methylation), "CpGs ) ===\n")
  t0 <- Sys.time()
  tune <- tune.block.splsda(
    X = X, Y = Y, ncomp = NCOMP, test.keepX = TUNE_KEEPX, design = design,
    validation = "Mfold", folds = TUNE_FOLDS, nrepeat = TUNE_NREPEAT,
    dist = "max.dist", measure = "BER", progressBar = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(MC_CORES)
  )
  cat("  tuning took", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  keepX_opt <- tune$choice.keepX
  cat("  chosen keepX:", paste(sprintf("%s=[%s]", names(keepX_opt), sapply(keepX_opt, paste, collapse = ",")), collapse = "; "), "\n")

  fit <- block.splsda(X = X, Y = Y, ncomp = NCOMP, keepX = keepX_opt, design = design)

  ## exact LOOCV of the tuned (fixed-sparsity) model (manual CV -- see note
  ## above on the built-in perf()/perf.assess() bug)
  cat("  running exact LOOCV (", nrow(expr), "folds) ...\n")
  t0 <- Sys.time()
  ber_by_comp <- loocv_ber_by_comp(X, Y, keepX_opt, design, NCOMP, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[NCOMP])
  cat("  LOOCV took", round(difftime(Sys.time(), t0, units = "mins"), 1),
      "min | observed LOOCV BER (comp", NCOMP, "):", round(observed_ber, 3), "\n")

  ## permutation-consistent CV estimate of the OBSERVED model (same
  ## PERM_FOLDS k-fold scheme used for the null below) so observed vs null
  ## is apples-to-apples
  observed_ber_mfold <- kfold_ber_by_comp(X, Y, keepX_opt, design, NCOMP, folds = PERM_FOLDS, mc_cores = MC_CORES)[NCOMP]

  ## label-permutation null: SAME fixed keepX (no re-tuning per permutation --
  ## re-tuning would itself use Y and be circular, and is computationally
  ## infeasible at this feature count over hundreds of permutations),
  ## evaluated by k-fold CV (LOO-per-permutation is infeasible at this scale)
  cat("  running", NPERM, "label permutations (", PERM_FOLDS, "-fold CV each,",
      MC_CORES, "cores) ...\n")
  t0 <- Sys.time()
  perm_ber <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y)
    kfold_ber_by_comp(X, Yp, keepX_opt, design, NCOMP, folds = PERM_FOLDS, mc_cores = 1)[NCOMP]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  cat("  permutations took", round(difftime(Sys.time(), t0, units = "mins"), 1), "min (",
      length(perm_ber), "/", NPERM, "valid )\n")

  pval <- (1 + sum(perm_ber <= observed_ber_mfold)) / (1 + length(perm_ber))

  loadings <- rbindlist(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    ld <- ld[apply(ld, 1, function(r) any(r != 0)), , drop = FALSE]
    dt_ld <- as.data.table(ld, keep.rownames = "feature")
    dt_ld[, block := blk]
    dt_ld
  }), fill = TRUE)
  setnames(loadings, paste0("comp", seq_len(NCOMP)), paste0("comp", seq_len(NCOMP)))
  loadings[, sex := sex_label]

  list(
    sex = sex_label, n = nrow(expr), keepX = keepX_opt,
    ber_by_comp = ber_by_comp, observed_ber_loocv = observed_ber,
    observed_ber_mfold = observed_ber_mfold,
    perm_ber = perm_ber, pval = pval, loadings = loadings, fit = fit,
    gene_cols = colnames(X$expression), cpg_cols = colnames(X$methylation),
    X = X, Y = Y, meta = meta_s
  )
}

cat("=== Fitting FEMALE model ===\n")
res_f <- fit_sex_model("FEMALE")
saveRDS(res_f, file.path(resdir, "diablo_full_FEMALE_fit.rds"))

cat("\n=== Fitting MALE model ===\n")
res_m <- fit_sex_model("MALE")
saveRDS(res_m, file.path(resdir, "diablo_full_MALE_fit.rds"))

## ---------------------------------------------------------------------
## 1. Predictive performance summary
## ---------------------------------------------------------------------
perf_summary <- rbindlist(list(
  data.table(sex = "Female", n = res_f$n, ncomp = seq_len(NCOMP), LOOCV_BER = res_f$ber_by_comp),
  data.table(sex = "Male",   n = res_m$n, ncomp = seq_len(NCOMP), LOOCV_BER = res_m$ber_by_comp)
))
final_summary <- data.table(
  sex = c("Female", "Male"),
  n = c(res_f$n, res_m$n),
  keepX_expression = c(paste(res_f$keepX$expression, collapse = ","), paste(res_m$keepX$expression, collapse = ",")),
  keepX_methylation = c(paste(res_f$keepX$methylation, collapse = ","), paste(res_m$keepX$methylation, collapse = ",")),
  n_genes_selected = c(sum(res_f$loadings[block == "expression", comp1 != 0 | comp2 != 0]),
                        sum(res_m$loadings[block == "expression", comp1 != 0 | comp2 != 0])),
  n_cpgs_selected = c(sum(res_f$loadings[block == "methylation", comp1 != 0 | comp2 != 0]),
                       sum(res_m$loadings[block == "methylation", comp1 != 0 | comp2 != 0])),
  observed_LOOCV_BER = c(res_f$observed_ber_loocv, res_m$observed_ber_loocv),
  observed_Mfold_BER = c(res_f$observed_ber_mfold, res_m$observed_ber_mfold),
  null_mean_BER = c(mean(res_f$perm_ber), mean(res_m$perm_ber)),
  null_sd_BER = c(sd(res_f$perm_ber), sd(res_m$perm_ber)),
  perm_pvalue = c(res_f$pval, res_m$pval),
  n_valid_perms = c(length(res_f$perm_ber), length(res_m$perm_ber))
)
fwrite(perf_summary, file.path(resdir, "diablo_full_loocv_ber_by_component.csv"))
fwrite(final_summary, file.path(resdir, "diablo_full_final_performance_summary.csv"))

cat("\n=== FINAL PREDICTIVE PERFORMANCE (full feature space, tuned sparse DIABLO) ===\n")
print(final_summary)

## ---------------------------------------------------------------------
## 2. Signature: selected features + loadings per sex
## ---------------------------------------------------------------------
all_loadings <- rbind(res_f$loadings, res_m$loadings, fill = TRUE)
fwrite(all_loadings, file.path(resdir, "diablo_full_signature_loadings.csv"))

top_by_sex <- function(res, top_n = 20) {
  ld <- copy(res$loadings)
  ld[, absload := abs(comp1)]
  setorder(ld, -absload)
  head(ld[, .(sex, block, feature, comp1, comp2)], top_n)
}
cat("\n=== TOP 20 FEMALE component-1 features ===\n"); print(top_by_sex(res_f))
cat("\n=== TOP 20 MALE component-1 features ===\n");   print(top_by_sex(res_m))

cat("\n\n================= SUMMARY =================\n")
cat(sprintf("FEMALE (n=%d): %d genes + %d CpGs selected | LOOCV BER=%.3f | perm p=%.4f (%d perms)\n",
            res_f$n, final_summary$n_genes_selected[1], final_summary$n_cpgs_selected[1],
            res_f$observed_ber_loocv, res_f$pval, length(res_f$perm_ber)))
cat(sprintf("MALE   (n=%d): %d genes + %d CpGs selected | LOOCV BER=%.3f | perm p=%.4f (%d perms)\n",
            res_m$n, final_summary$n_genes_selected[2], final_summary$n_cpgs_selected[2],
            res_m$observed_ber_loocv, res_m$pval, length(res_m$perm_ber)))
cat("\nAll results written to:", resdir, "\n")
cat("Done.\n")
