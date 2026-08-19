#!/usr/bin/env Rscript
## Phase 5 (spec section 12-13): DIABLO on the full-rebuild matched cohort
## (n=79, raw-GEO derived), generalizing this chapter's existing rigorous
## "textbook" DIABLO methodology (scripts/13_diablo_textbook_workflow.R --
## data-driven design matrix, CV-selected ncomp, tuned sparse keepX via
## tune.block.splsda, manual exact-LOOCV BER + label-permutation
## significance test because mixOmics::perf() has a known reproducible bug
## at unequal per-component keepX) across the four feature-set variants
## spec section 13 asks for, run sex-stratified (primary, per this
## chapter's design) via a command-line variant argument so each variant
## can be launched/monitored as its own background job:
##
##   Rscript scripts/22_diablo_rebuild.R <variant>
##   variant in: A (full feature space), B (candidate panels),
##               D (promoter-methylation + tx candidates)
##
## Variant C (overlapping genes only) is handled separately
## (scripts/22c_diablo_overlap_variant.R) because the candidate-panel
## overlap is a single gene (BRD2, Phase 4) -- too degenerate for a
## 2-block sPLS-DA -- so C instead uses Phase 4's broader FDR<0.05
## cross-omic significant-gene set once available.

suppressMessages({
  library(mixOmics)
  library(parallel)
  library(dplyr)
  library(readr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})
RNGkind("L'Ecuyer-CMRG"); set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
variant <- if (length(args) >= 1) args[[1]] else stop("usage: Rscript 22_diablo_rebuild.R <A|B|D>")
stopifnot(variant %in% c("A", "B", "D"))

resdir <- "results"
figdir <- file.path(resdir, "figures_diablo_rebuild", variant)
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

# ---- load full-rebuild data -------------------------------------------------
master <- readRDS("data/processed/patient_matching_master.rds") %>%
  mutate(response_binary = ifelse(response == "no", "NonResponder", "Responder"))
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm[, master$patient_id]
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]

sym2ens <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(logcpm),
                                                   keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  filter(!is.na(SYMBOL)) %>% distinct(ENSEMBL, SYMBOL)

read_panel <- function(f) trimws(readLines(f)); read_panel <- function(f) { x <- readLines(f); x <- trimws(x); x[x != ""] }

build_features <- function(variant, sex_label) {
  if (variant == "A") {
    expr <- t(logcpm)  # patient x gene, ALL genes
    meth <- t(promoter_mval)  # patient x gene, ALL promoter-gene features
  } else if (variant == "B") {
    tx_genes <- read_panel(sprintf("data/panels/tx_panel_%s.txt", tolower(sex_label)))
    meth_cpgs <- read_panel(sprintf("data/panels/meth_panel_%s.txt", tolower(sex_label)))
    ens <- sym2ens %>% filter(SYMBOL %in% tx_genes) %>% pull(ENSEMBL) %>% intersect(rownames(logcpm))
    expr <- t(logcpm[ens, , drop = FALSE])
    meth_qc <- readRDS("data/processed/methylation_qc.rds")
    cpg_present <- intersect(meth_cpgs, rownames(meth_qc$mval))
    meth <- t(meth_qc$mval[cpg_present, master$patient_id, drop = FALSE])
  } else if (variant == "D") {
    tx_genes <- read_panel(sprintf("data/panels/tx_panel_%s.txt", tolower(sex_label)))
    ens <- sym2ens %>% filter(SYMBOL %in% tx_genes) %>% pull(ENSEMBL) %>% intersect(rownames(logcpm))
    expr <- t(logcpm[ens, , drop = FALSE])
    meth <- t(promoter_mval)  # all biologically annotated (promoter-level) methylation features
  }
  list(expr = expr, meth = meth)
}

run_diablo <- function(sex_label, variant) {
  sex_code <- substr(sex_label, 1, 1)
  feats <- build_features(variant, sex_label)
  idx <- master$sex == sex_code
  meta_s <- master[idx, ]
  expr <- feats$expr[meta_s$patient_id, , drop = FALSE]
  meth <- feats$meth[meta_s$patient_id, , drop = FALSE]
  # drop zero-variance features (can occur in small sex-stratified subsets)
  expr <- expr[, apply(expr, 2, function(c) var(c) > 0), drop = FALSE]
  meth <- meth[, apply(meth, 2, function(c) var(c) > 0), drop = FALSE]

  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  drug <- factor(meta_s$drug)
  X <- list(expression = residualize_on_drug(expr, drug), methylation = residualize_on_drug(meth, drug))
  n <- nrow(expr)
  cat(sprintf("\n========== [variant %s | %s] n=%d | %d genes, %d meth features ==========\n",
              variant, sex_label, n, ncol(expr), ncol(meth)))

  pls_fit <- pls(X$expression, X$methylation, ncomp = 1)
  block_cor <- cor(pls_fit$variates$X[, 1], pls_fit$variates$Y[, 1])
  cat(sprintf("  [Step 1] block correlation: r = %.3f\n", block_cor))
  design <- matrix(abs(block_cor), nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0

  maxcomp_feasible <- min(MAXCOMP, n - 2)
  cat(sprintf("  [Step 2] screening ncomp = 1..%d ...\n", maxcomp_feasible))
  screen_ber <- loocv_ber_by_comp(X, Y, design, maxcomp_feasible, mc_cores = MC_CORES)
  print(round(screen_ber, 3))
  ncomp_opt <- which.min(screen_ber)
  cat(sprintf("  [Step 2] chosen ncomp = %d (LOOCV BER = %.3f)\n", ncomp_opt, screen_ber[ncomp_opt]))

  grid_max_expr <- ncol(X$expression); grid_max_meth <- ncol(X$methylation)
  keepX_grid <- list(
    expression  = unique(pmin(c(5, 10, 20, 50, min(100, grid_max_expr), grid_max_expr), grid_max_expr)),
    methylation = unique(pmin(c(5, 10, 20, 50, min(100, grid_max_meth), grid_max_meth), grid_max_meth))
  )
  cat(sprintf("  [Step 3] tuning keepX (folds=%d, nrepeat=%d)...\n", TUNE_FOLDS, TUNE_NREPEAT))
  t0 <- Sys.time()
  tune <- tryCatch(tune.block.splsda(
    X = X, Y = Y, ncomp = ncomp_opt, test.keepX = keepX_grid, design = design,
    validation = "Mfold", folds = min(TUNE_FOLDS, n), nrepeat = TUNE_NREPEAT,
    dist = "max.dist", measure = "BER", progressBar = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(MC_CORES)
  ), error = function(e) { cat("  tune.block.splsda failed:", conditionMessage(e), "\n"); NULL })
  cat("  [Step 3] tuning took", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")
  keepX_opt <- if (!is.null(tune)) tune$choice.keepX else setNames(list(rep(min(20, grid_max_expr), ncomp_opt), rep(min(20, grid_max_meth), ncomp_opt)), names(X))
  cat("  [Step 3] chosen keepX:", paste(sprintf("%s=[%s]", names(keepX_opt), sapply(keepX_opt, paste, collapse = ",")), collapse = "; "), "\n")

  fit <- block.splsda(X = X, Y = Y, ncomp = ncomp_opt, keepX = keepX_opt, design = design)

  cat("  [Step 4] manual exact LOOCV...\n")
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, ncomp_opt, keepX = keepX_opt, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[ncomp_opt])
  cat(sprintf("  [Step 4] LOOCV BER = %.3f\n", observed_ber))

  cat("  [Step 4]", NPERM, "label permutations...\n")
  perm_ber <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y); loocv_ber_by_comp(X, Yp, design, ncomp_opt, keepX = keepX_opt, mc_cores = 1)[ncomp_opt]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))
  cat(sprintf("  [Step 4] permutation p = %.4f (%d perms)\n", pval, length(perm_ber)))

  tryCatch({
    png(file.path(figdir, sprintf("plotDiablo_%s.png", sex_label)), width = 8, height = 8, units = "in", res = 200)
    plotDiablo(fit, ncomp = 1); dev.off()
  }, error = function(e) cat("    plotDiablo failed:", conditionMessage(e), "\n"))
  tryCatch({
    pdf(file.path(figdir, sprintf("circosPlot_%s.pdf", sex_label)), width = 8, height = 8)
    circosPlot(fit, cutoff = 0.5, line = TRUE, size.labels = 1); dev.off()
  }, error = function(e) cat("    circosPlot failed:", conditionMessage(e), "\n"))
  for (blk in names(X)) {
    tryCatch({
      png(file.path(figdir, sprintf("plotLoadings_%s_%s.png", sex_label, blk)), width = 7, height = 6, units = "in", res = 200)
      plotLoadings(fit, block = blk, comp = 1, contrib = "max", method = "median"); dev.off()
    }, error = function(e) cat("    plotLoadings", blk, "failed:", conditionMessage(e), "\n"))
  }

  loadings <- bind_rows(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    ld <- ld[apply(ld, 1, function(r) any(r != 0)), , drop = FALSE]
    as.data.frame(ld) %>% mutate(feature = rownames(ld), block = blk)
  })) %>% mutate(sex = sex_label, variant = variant)

  list(variant = variant, sex = sex_label, n = n, n_expr_features = ncol(expr), n_meth_features = ncol(meth),
       block_cor = block_cor, ncomp_opt = ncomp_opt, keepX = keepX_opt,
       observed_ber = observed_ber, pval = pval, perm_ber = perm_ber, loadings = loadings)
}

res_f <- run_diablo("FEMALE", variant); saveRDS(res_f, sprintf("results/diablo_rebuild_%s_FEMALE_fit.rds", variant))
res_m <- run_diablo("MALE", variant);   saveRDS(res_m, sprintf("results/diablo_rebuild_%s_MALE_fit.rds", variant))

summary_tbl <- tibble(
  variant = variant, sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
  n_expr_features = c(res_f$n_expr_features, res_m$n_expr_features),
  n_meth_features = c(res_f$n_meth_features, res_m$n_meth_features),
  block_correlation = c(res_f$block_cor, res_m$block_cor),
  ncomp_chosen = c(res_f$ncomp_opt, res_m$ncomp_opt),
  LOOCV_BER = c(res_f$observed_ber, res_m$observed_ber),
  perm_pvalue = c(res_f$pval, res_m$pval)
)
write_csv(summary_tbl, sprintf("results/tables/Table6_diablo_variant%s_performance.csv", variant))
write_csv(bind_rows(res_f$loadings, res_m$loadings), sprintf("results/tables/Table6_diablo_variant%s_loadings.csv", variant))

cat("\n\n================= DIABLO REBUILD [variant", variant, "] SUMMARY =================\n")
print(summary_tbl)
cat("Done.\n")
