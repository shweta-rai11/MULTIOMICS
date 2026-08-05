#!/usr/bin/env Rscript
## Standard mixOmics DIABLO workflow (Singh et al. 2019; mixOmics DIABLO
## case-study vignette), applied per sex to the LASSO+Boruta candidate
## panel. Departures from the earlier ad hoc scripts (03/03b/10/12) in
## this conversation:
##   1. DESIGN MATRIX estimated from the data (pairwise PLS correlation
##      between block score vectors), not a fixed arbitrary 0.1.
##   2. NCOMP chosen by cross-validated performance across a component
##      screen (1..5), not assumed to be 2.
##   3. Sparsity (keepX) tuned via tune.block.splsda with a proper CV
##      budget (folds=10, nrepeat=25) -- affordable now the panel is small
##      (19-42 features), unlike the full-genome run earlier in this
##      project where compute forced folds=5/nrepeat=1.
##   4. Standard DIABLO diagnostic outputs: plotDiablo (block correlation),
##      circosPlot (between-block feature correlation network),
##      cimDiablo (clustered image map), plotLoadings (per-block feature
##      importance).
##   5. Performance assessed via mixOmics::perf() with repeated CV where it
##      runs cleanly; cross-checked against the manual LOOCV+permutation
##      routine validated earlier in this project (perf()/perf.assess()
##      has a reproducible internal bug at unequal per-component keepX --
##      see script 03's header comment -- so the manual routine remains
##      the authoritative significance test; perf() is reported alongside
##      as the standard-workflow point estimate whenever it succeeds).

suppressMessages({
  library(data.table)
  library(mixOmics)
  library(parallel)
})
RNGkind("L'Ecuyer-CMRG"); set.seed(42)

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
figdir  <- file.path(resdir, "figures_diablo_textbook")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

NPERM <- as.integer(Sys.getenv("NPERM", "1000"))
TUNE_FOLDS <- as.integer(Sys.getenv("TUNE_FOLDS", "10"))
TUNE_NREPEAT <- as.integer(Sys.getenv("TUNE_NREPEAT", "25"))
MC_CORES <- max(1, detectCores() - 2)
MAXCOMP <- 5

balanced_error_rate <- function(true_y, pred_y) mean(sapply(levels(true_y), function(lv) mean(pred_y[true_y == lv] != lv, na.rm = TRUE)))
cv_ber_by_comp <- function(X, Y, design, ncomp, fold_id, keepX = NULL, mc_cores = 1, dist = "max.dist") {
  folds <- sort(unique(fold_id))
  fold_out <- mclapply(folds, function(k) {
    test <- which(fold_id == k); train <- which(fold_id != k)
    Xtr <- lapply(X, function(m) m[train, , drop = FALSE]); Ytr <- Y[train]
    fit_k <- tryCatch(
      if (is.null(keepX)) block.plsda(X = Xtr, Y = Ytr, ncomp = ncomp, design = design)
      else block.splsda(X = Xtr, Y = Ytr, ncomp = ncomp, keepX = keepX, design = design),
      error = function(e) NULL)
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
loocv_ber_by_comp <- function(X, Y, design, ncomp, keepX = NULL, mc_cores = 1)
  cv_ber_by_comp(X, Y, design, ncomp, fold_id = seq_along(Y), keepX = keepX, mc_cores = mc_cores)

residualize_on_drug <- function(mat, drug) {
  out <- mat
  for (lv in levels(drug)) { idx <- drug == lv; out[idx, ] <- sweep(mat[idx, , drop = FALSE], 2, colMeans(mat[idx, , drop = FALSE]), "-") }
  out
}

run_diablo_textbook <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- t(readRDS(file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", sex_label))))
  meth <- t(readRDS(file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", sex_label))))
  meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
  meta_s <- meta[sex == sex_code]; setorder(meta_s, patient_id)
  expr <- expr[meta_s$patient_id, , drop = FALSE]; meth <- meth[meta_s$patient_id, , drop = FALSE]
  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  drug <- factor(meta_s$drug)

  X <- list(expression = residualize_on_drug(expr, drug), methylation = residualize_on_drug(meth, drug))
  n <- nrow(expr)
  cat(sprintf("\n========== [%s] n=%d | %d genes, %d CpGs ==========\n", sex_label, n, ncol(expr), ncol(meth)))

  ## ---------------------------------------------------------------
  ## STEP 1: data-driven design matrix (pairwise PLS block correlation)
  ## ---------------------------------------------------------------
  pls_fit <- pls(X$expression, X$methylation, ncomp = 1)
  block_cor <- cor(pls_fit$variates$X[, 1], pls_fit$variates$Y[, 1])
  cat(sprintf("  [Step 1] Data-driven expression<->methylation block correlation: r = %.3f\n", block_cor))
  design <- matrix(abs(block_cor), nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0

  ## ---------------------------------------------------------------
  ## STEP 2: choose ncomp via CV performance screen (unsparsified model)
  ## ---------------------------------------------------------------
  maxcomp_feasible <- min(MAXCOMP, n - 2)
  cat(sprintf("  [Step 2] Screening ncomp = 1..%d (unsparsified block.plsda, exact LOOCV)...\n", maxcomp_feasible))
  screen_ber <- loocv_ber_by_comp(X, Y, design, maxcomp_feasible, mc_cores = MC_CORES)
  print(round(screen_ber, 3))
  ncomp_opt <- which.min(screen_ber)
  cat(sprintf("  [Step 2] Chosen ncomp = %d (lowest LOOCV BER = %.3f)\n", ncomp_opt, screen_ber[ncomp_opt]))

  ## ---------------------------------------------------------------
  ## STEP 3: tune sparsity (keepX) via tune.block.splsda
  ## ---------------------------------------------------------------
  grid_max_expr <- ncol(X$expression); grid_max_meth <- ncol(X$methylation)
  keepX_grid <- list(
    expression  = unique(pmin(c(5, 10, 15, 20, grid_max_expr), grid_max_expr)),
    methylation = unique(pmin(c(5, 10, 15, 20, 25, grid_max_meth), grid_max_meth))
  )
  cat(sprintf("  [Step 3] Tuning keepX (grid expr=%s, meth=%s; folds=%d, nrepeat=%d)...\n",
              paste(keepX_grid$expression, collapse = ","), paste(keepX_grid$methylation, collapse = ","),
              TUNE_FOLDS, TUNE_NREPEAT))
  t0 <- Sys.time()
  tune <- tryCatch(tune.block.splsda(
    X = X, Y = Y, ncomp = ncomp_opt, test.keepX = keepX_grid, design = design,
    validation = "Mfold", folds = min(TUNE_FOLDS, n), nrepeat = TUNE_NREPEAT,
    dist = "max.dist", measure = "BER", progressBar = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(MC_CORES)
  ), error = function(e) { cat("  tune.block.splsda failed:", conditionMessage(e), "\n"); NULL })
  cat("  [Step 3] tuning took", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")
  keepX_opt <- if (!is.null(tune)) tune$choice.keepX else setNames(list(rep(grid_max_expr, ncomp_opt), rep(grid_max_meth, ncomp_opt)), names(X))
  cat("  [Step 3] chosen keepX:", paste(sprintf("%s=[%s]", names(keepX_opt), sapply(keepX_opt, paste, collapse = ",")), collapse = "; "), "\n")

  ## ---------------------------------------------------------------
  ## STEP 4: final sparse model + performance (perf() attempt + manual)
  ## ---------------------------------------------------------------
  fit <- block.splsda(X = X, Y = Y, ncomp = ncomp_opt, keepX = keepX_opt, design = design)

  perf_std <- tryCatch(suppressMessages(perf(fit, validation = "Mfold", folds = min(TUNE_FOLDS, n),
                                              nrepeat = TUNE_NREPEAT, progressBar = FALSE)),
                        error = function(e) { cat("  [Step 4] standard perf() failed (known mixOmics bug):", conditionMessage(e), "\n"); NULL })
  perf_std_ber <- if (!is.null(perf_std)) unname(perf_std$WeightedVote.error.rate$centroids.dist["Overall.BER", ncomp_opt]) else NA_real_

  cat("  [Step 4] manual exact LOOCV (validated, authoritative)...\n")
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, ncomp_opt, keepX = keepX_opt, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[ncomp_opt])
  cat(sprintf("  [Step 4] LOOCV BER=%.3f | perf() Mfold BER=%s\n", observed_ber, ifelse(is.na(perf_std_ber), "NA", round(perf_std_ber, 3))))

  cat("  [Step 4] running", NPERM, "label permutations (manual LOOCV each)...\n")
  perm_ber <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y); loocv_ber_by_comp(X, Yp, design, ncomp_opt, keepX = keepX_opt, mc_cores = 1)[ncomp_opt]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))
  cat(sprintf("  [Step 4] permutation p = %.4f (LOOCV-matched null, %d perms)\n", pval, length(perm_ber)))

  ## ---------------------------------------------------------------
  ## STEP 5: standard diagnostic plots
  ## ---------------------------------------------------------------
  cat("  [Step 5] standard DIABLO diagnostics...\n")
  tryCatch({
    png(file.path(figdir, sprintf("plotDiablo_%s.png", sex_label)), width = 8, height = 8, units = "in", res = 200)
    plotDiablo(fit, ncomp = 1)
    dev.off()
  }, error = function(e) cat("    plotDiablo failed:", conditionMessage(e), "\n"))
  tryCatch({
    pdf(file.path(figdir, sprintf("circosPlot_%s.pdf", sex_label)), width = 8, height = 8)
    circosPlot(fit, cutoff = 0.5, line = TRUE, size.labels = 1)
    dev.off()
  }, error = function(e) cat("    circosPlot failed:", conditionMessage(e), "\n"))
  tryCatch({
    pdf(file.path(figdir, sprintf("cimDiablo_%s.pdf", sex_label)), width = 9, height = 9)
    cimDiablo(fit, size.legend = 1)
    dev.off()
  }, error = function(e) cat("    cimDiablo failed:", conditionMessage(e), "\n"))
  for (blk in names(X)) {
    tryCatch({
      png(file.path(figdir, sprintf("plotLoadings_%s_%s.png", sex_label, blk)), width = 7, height = 6, units = "in", res = 200)
      plotLoadings(fit, block = blk, comp = 1, contrib = "max", method = "median")
      dev.off()
    }, error = function(e) cat("    plotLoadings", blk, "failed:", conditionMessage(e), "\n"))
  }

  loadings <- rbindlist(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    ld <- ld[apply(ld, 1, function(r) any(r != 0)), , drop = FALSE]
    dt_ld <- as.data.table(ld, keep.rownames = "feature"); dt_ld[, block := blk]; dt_ld
  }), fill = TRUE)
  loadings[, sex := sex_label]

  list(sex = sex_label, n = n, block_cor = block_cor, ncomp_opt = ncomp_opt, screen_ber = screen_ber,
       keepX = keepX_opt, observed_ber = observed_ber, perf_std_ber = perf_std_ber, pval = pval,
       perm_ber = perm_ber, loadings = loadings, fit = fit)
}

res_f <- run_diablo_textbook("FEMALE"); saveRDS(res_f, file.path(resdir, "diablo_textbook_FEMALE_fit.rds"))
res_m <- run_diablo_textbook("MALE");   saveRDS(res_m, file.path(resdir, "diablo_textbook_MALE_fit.rds"))

summary_dt <- data.table(
  sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
  block_correlation = c(res_f$block_cor, res_m$block_cor),
  ncomp_chosen = c(res_f$ncomp_opt, res_m$ncomp_opt),
  keepX_expression = c(paste(res_f$keepX$expression, collapse = ","), paste(res_m$keepX$expression, collapse = ",")),
  keepX_methylation = c(paste(res_f$keepX$methylation, collapse = ","), paste(res_m$keepX$methylation, collapse = ",")),
  LOOCV_BER = c(res_f$observed_ber, res_m$observed_ber),
  perf_Mfold_BER = c(res_f$perf_std_ber, res_m$perf_std_ber),
  perm_pvalue = c(res_f$pval, res_m$pval)
)
fwrite(summary_dt, file.path(resdir, "diablo_textbook_performance_summary.csv"))
fwrite(rbind(res_f$loadings, res_m$loadings, fill = TRUE), file.path(resdir, "diablo_textbook_signature_loadings.csv"))

cat("\n\n================= DIABLO TEXTBOOK WORKFLOW SUMMARY =================\n")
print(summary_dt)
cat("\nDiagnostic plots written to:", figdir, "\n")
cat("Done.\n")
