#!/usr/bin/env Rscript
## Phase 5, DIABLO variant C (spec section 13): overlapping genes only.
## The candidate-PANEL overlap (Table 4) is a single gene (BRD2) -- too
## degenerate for a 2-block sPLS-DA -- so this variant instead uses the
## broader, statistically-grounded overlap from Phase 4: all 731 genes
## with a significant (FDR<0.05) methylation<->expression relationship in
## this cohort (results/tables/Table5_methylation_expression_associations.csv).
## Both RNA expression and promoter methylation for these genes are used
## as the two DIABLO blocks. Same methodology as scripts/22_diablo_rebuild.R
## (data-driven design, CV-selected ncomp, tuned keepX, manual exact LOOCV +
## label-permutation significance).

suppressMessages({
  library(mixOmics)
  library(parallel)
  library(dplyr)
  library(readr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})
RNGkind("L'Ecuyer-CMRG"); set.seed(42)

resdir <- "results"
figdir <- file.path(resdir, "figures_diablo_rebuild", "C")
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

master <- readRDS("data/processed/patient_matching_master.rds") %>%
  mutate(response_binary = ifelse(response == "no", "NonResponder", "Responder"))
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm[, master$patient_id]
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]

sym2ens <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(logcpm),
                                                   keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  filter(!is.na(SYMBOL)) %>% distinct(ENSEMBL, SYMBOL)

sig_genes <- read_csv("results/tables/Table5_methylation_expression_associations.csv", show_col_types = FALSE) %>%
  filter(fdr < 0.05) %>% pull(gene)
cat("Variant C: using", length(sig_genes), "genes with significant (FDR<0.05) methylation<->expression association\n")

ens_sig <- sym2ens %>% filter(SYMBOL %in% sig_genes) %>% pull(ENSEMBL) %>% intersect(rownames(logcpm))
expr_all <- t(logcpm[ens_sig, , drop = FALSE])
meth_all <- t(promoter_mval[intersect(sig_genes, rownames(promoter_mval)), , drop = FALSE])

run_diablo <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  idx <- master$sex == sex_code
  meta_s <- master[idx, ]
  expr <- expr_all[meta_s$patient_id, , drop = FALSE]
  meth <- meth_all[meta_s$patient_id, , drop = FALSE]
  expr <- expr[, apply(expr, 2, function(c) var(c) > 0), drop = FALSE]
  meth <- meth[, apply(meth, 2, function(c) var(c) > 0), drop = FALSE]

  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  drug <- factor(meta_s$drug)
  X <- list(expression = residualize_on_drug(expr, drug), methylation = residualize_on_drug(meth, drug))
  n <- nrow(expr)
  cat(sprintf("\n========== [variant C | %s] n=%d | %d genes, %d meth features ==========\n",
              sex_label, n, ncol(expr), ncol(meth)))

  pls_fit <- pls(X$expression, X$methylation, ncomp = 1)
  block_cor <- cor(pls_fit$variates$X[, 1], pls_fit$variates$Y[, 1])
  design <- matrix(abs(block_cor), nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0
  cat(sprintf("  block correlation: r = %.3f\n", block_cor))

  maxcomp_feasible <- min(MAXCOMP, n - 2)
  screen_ber <- loocv_ber_by_comp(X, Y, design, maxcomp_feasible, mc_cores = MC_CORES)
  print(round(screen_ber, 3))
  ncomp_opt <- which.min(screen_ber)
  cat(sprintf("  chosen ncomp = %d (LOOCV BER = %.3f)\n", ncomp_opt, screen_ber[ncomp_opt]))

  grid_max_expr <- ncol(X$expression); grid_max_meth <- ncol(X$methylation)
  keepX_grid <- list(
    expression  = unique(pmin(c(5, 10, 20, 50, min(100, grid_max_expr), grid_max_expr), grid_max_expr)),
    methylation = unique(pmin(c(5, 10, 20, 50, min(100, grid_max_meth), grid_max_meth), grid_max_meth))
  )
  t0 <- Sys.time()
  tune <- tryCatch(tune.block.splsda(
    X = X, Y = Y, ncomp = ncomp_opt, test.keepX = keepX_grid, design = design,
    validation = "Mfold", folds = min(TUNE_FOLDS, n), nrepeat = TUNE_NREPEAT,
    dist = "max.dist", measure = "BER", progressBar = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(MC_CORES)
  ), error = function(e) { cat("  tune failed:", conditionMessage(e), "\n"); NULL })
  cat("  tuning took", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")
  keepX_opt <- if (!is.null(tune)) tune$choice.keepX else setNames(list(rep(min(20, grid_max_expr), ncomp_opt), rep(min(20, grid_max_meth), ncomp_opt)), names(X))
  cat("  chosen keepX:", paste(sprintf("%s=[%s]", names(keepX_opt), sapply(keepX_opt, paste, collapse = ",")), collapse = "; "), "\n")

  fit <- block.splsda(X = X, Y = Y, ncomp = ncomp_opt, keepX = keepX_opt, design = design)
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, ncomp_opt, keepX = keepX_opt, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[ncomp_opt])
  cat(sprintf("  LOOCV BER = %.3f\n", observed_ber))

  perm_ber <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y); loocv_ber_by_comp(X, Yp, design, ncomp_opt, keepX = keepX_opt, mc_cores = 1)[ncomp_opt]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))
  cat(sprintf("  permutation p = %.4f (%d perms)\n", pval, length(perm_ber)))

  tryCatch({
    png(file.path(figdir, sprintf("plotDiablo_%s.png", sex_label)), width = 8, height = 8, units = "in", res = 200)
    plotDiablo(fit, ncomp = 1); dev.off()
  }, error = function(e) NULL)
  tryCatch({
    pdf(file.path(figdir, sprintf("circosPlot_%s.pdf", sex_label)), width = 8, height = 8)
    circosPlot(fit, cutoff = 0.5, line = TRUE, size.labels = 1); dev.off()
  }, error = function(e) NULL)

  loadings <- bind_rows(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    ld <- ld[apply(ld, 1, function(r) any(r != 0)), , drop = FALSE]
    as.data.frame(ld) %>% mutate(feature = rownames(ld), block = blk)
  })) %>% mutate(sex = sex_label, variant = "C")

  list(sex = sex_label, n = n, n_expr_features = ncol(expr), n_meth_features = ncol(meth),
       block_cor = block_cor, ncomp_opt = ncomp_opt, observed_ber = observed_ber,
       pval = pval, perm_ber = perm_ber, loadings = loadings)
}

res_f <- run_diablo("FEMALE"); saveRDS(res_f, "results/diablo_rebuild_C_FEMALE_fit.rds")
res_m <- run_diablo("MALE");   saveRDS(res_m, "results/diablo_rebuild_C_MALE_fit.rds")

summary_tbl <- tibble(
  variant = "C", sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
  n_expr_features = c(res_f$n_expr_features, res_m$n_expr_features),
  n_meth_features = c(res_f$n_meth_features, res_m$n_meth_features),
  block_correlation = c(res_f$block_cor, res_m$block_cor),
  ncomp_chosen = c(res_f$ncomp_opt, res_m$ncomp_opt),
  LOOCV_BER = c(res_f$observed_ber, res_m$observed_ber),
  perm_pvalue = c(res_f$pval, res_m$pval)
)
write_csv(summary_tbl, "results/tables/Table6_diablo_variantC_performance.csv")
write_csv(bind_rows(res_f$loadings, res_m$loadings), "results/tables/Table6_diablo_variantC_loadings.csv")
cat("\n\n================= DIABLO REBUILD [variant C] SUMMARY =================\n")
print(summary_tbl)
cat("Done.\n")
