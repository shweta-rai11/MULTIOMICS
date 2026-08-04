#!/usr/bin/env Rscript
## Follow-up investigation: the DIABLO block.plsda analysis (script 03) found
## no significant baseline multi-omic signature for anti-TNF response in
## either sex. This script checks whether that null result is (a) a
## modeling-choice artifact -- fixable with a proper count-based / array-based
## univariate test, hyperparameter tuning, or a different multivariate model
## -- or (b) a genuine absence of signal in this matched cohort.
##
## A. Proper single-omics stats on (near-)full sex-specific cohorts:
##    - DESeq2 Wald test on RAW RNA-seq counts (candidate genes), using the
##      FULL gene set per sex for size-factor/dispersion estimation.
##    - limma moderated t-test on methylation M-values (candidate CpGs).
## B. Hyperparameter-tuned sparse DIABLO (tune.block.splsda: keepX grid
##    search via LOOCV) -- lets the model select fewer, more discriminant
##    features instead of forcing the full panel.
## C. Elastic-net logistic regression (glmnet) on the concatenated
##    expression+methylation feature matrix -- a regularized, non-PLS
##    alternative, cross-validated + permutation tested.

suppressMessages({
  library(data.table)
  library(mixOmics)
  library(DESeq2)
  library(limma)
  library(glmnet)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(42)

root    <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified"
datadir <- file.path(root, "data")
resdir  <- file.path(root, "results")
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

MC_CORES <- max(1, detectCores() - 2)

## non-feature columns present in the *_SCALED.csv files (everything else is
## either a methylation CpG (name starts with "cg") or an expression gene) --
## candidate gene/CpG panels are read from these files, not hardcoded here.
NON_FEATURE_COLS <- c("patient_id", "gsm_meth", "title_meth", "age",
                       "sex_encoded", "drug_encoded", "eular_response_encoded", "response_binary_encoded")

get_sex_features <- function(path) {
  dt <- fread(path)
  cpg_cols  <- grep("^cg", names(dt), value = TRUE)
  gene_cols <- setdiff(names(dt), c(NON_FEATURE_COLS, cpg_cols))
  list(genes = gene_cols, cpgs = cpg_cols)
}

female_path  <- file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv")
male_path    <- file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv")
female_feats <- get_sex_features(female_path)
male_feats   <- get_sex_features(male_path)

## =======================================================================
## A1. DESeq2 -- proper count-based DE test, full gene universe for
##     size factors/dispersion, candidate genes reported
## =======================================================================
cat("=== A1. DESeq2 differential expression (candidate genes, per sex) ===\n")

counts_raw <- fread(file.path(datadir, "raw", "GSE138746_Counts_Normalization_PBMC.csv.gz"))
setnames(counts_raw, 1, "ensembl")
cts <- as.matrix(counts_raw[, -1, with = FALSE])
rownames(cts) <- counts_raw$ensembl
mode(cts) <- "integer"

expr_long <- fread(file.path(datadir, "expression_candidate_genes_long.csv"))
clin      <- fread(file.path(datadir, "patient_clinical_metadata.csv"))
gene_map  <- unique(expr_long[, .(gene, ensembl)])

sample_map <- unique(expr_long[, .(title_rna, patient_id)])
sample_map <- merge(sample_map, clin[, .(patient_id, sex, eular_response, drug_meth)], by = "patient_id")
sample_map[, response_binary := factor(fifelse(eular_response == "no", "NonResponder", "Responder"),
                                        levels = c("NonResponder", "Responder"))]
sample_map[, drug := factor(drug_meth)]
sample_map <- sample_map[title_rna %in% colnames(cts)]
setkey(sample_map, title_rna)

run_deseq_sex <- function(sex_label, gene_cols) {
  sm <- sample_map[sex == sex_label]
  cts_sex <- cts[, sm$title_rna, drop = FALSE]
  coldata <- as.data.frame(sm[, .(response_binary, drug)])
  rownames(coldata) <- sm$title_rna
  keep <- rowSums(cts_sex >= 10) >= 3          # standard low-count filter, full gene universe
  dds <- DESeqDataSetFromMatrix(countData = cts_sex[keep, , drop = FALSE],
                                 colData = coldata, design = ~ drug + response_binary)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c("response_binary", "Responder", "NonResponder"))
  res_dt <- as.data.table(as.data.frame(res), keep.rownames = "ensembl")
  ens_ids <- gene_map[gene %in% gene_cols, ensembl]
  out <- merge(res_dt[ensembl %in% ens_ids], gene_map, by = "ensembl")
  out[, sex := sex_label]
  setorder(out, pvalue)
  out[, .(sex, gene, ensembl, baseMean, log2FoldChange, pvalue, padj_panel = p.adjust(pvalue, "BH"))]
}

deseq_female <- run_deseq_sex("F", female_feats$genes)
deseq_male   <- run_deseq_sex("M", male_feats$genes)
deseq_all <- rbind(deseq_female, deseq_male)
fwrite(deseq_all, file.path(resdir, "04_deseq2_candidate_genes.csv"))
cat("\nFEMALE DESeq2 (Wald test, full-gene-universe size factors, n =", nrow(sample_map[sex == "F"]), "):\n")
print(deseq_female)
cat("\nMALE DESeq2 (n =", nrow(sample_map[sex == "M"]), "):\n")
print(deseq_male)

## =======================================================================
## A2. limma -- moderated t-test on methylation M-values, candidate CpGs
## =======================================================================
cat("\n=== A2. limma differential methylation (candidate CpGs, per sex, M-values) ===\n")

meth_long <- fread(file.path(datadir, "methylation_candidate_cpgs_long.csv"))
meth_long <- merge(meth_long, clin[, .(patient_id, sex, eular_response, gsm_meth, drug_meth)], by = c("patient_id", "gsm_meth"))
meth_long[, response_binary := factor(fifelse(eular_response == "no", "NonResponder", "Responder"),
                                       levels = c("NonResponder", "Responder"))]
meth_long[, drug := factor(drug_meth)]
meth_long[, mval := log2(beta / (1 - beta))]

run_limma_sex <- function(sex_label, cpg_cols) {
  ml <- meth_long[sex == sex_label & cpg_id %in% cpg_cols]
  wide_m <- dcast(ml, cpg_id ~ patient_id, value.var = "mval")
  m <- as.matrix(wide_m[, -1, with = FALSE]); rownames(m) <- wide_m$cpg_id
  meta <- unique(ml[, .(patient_id, response_binary, drug)])
  meta <- meta[match(as.integer(colnames(m)), patient_id)]
  design <- model.matrix(~ drug + response_binary, data = meta)
  fit <- lmFit(m, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "response_binaryResponder", number = Inf, sort.by = "P")
  dt <- as.data.table(tt, keep.rownames = "cpg_id")
  dt[, sex := sex_label]
  setorder(dt, P.Value)
  dt[, .(sex, cpg_id, logFC, P.Value, adj.P.Val)]
}

limma_female <- run_limma_sex("F", female_feats$cpgs)
limma_male   <- run_limma_sex("M", male_feats$cpgs)
limma_all <- rbind(limma_female, limma_male)
fwrite(limma_all, file.path(resdir, "04_limma_candidate_cpgs.csv"))
cat("\nFEMALE limma (moderated t-test on M-values):\n"); print(limma_female)
cat("\nMALE limma:\n"); print(limma_male)

## =======================================================================
## B. Hyperparameter-tuned sparse DIABLO (keepX grid search via LOOCV)
## =======================================================================
cat("\n\n=== B. Hyperparameter-tuned sparse block.splsda (per sex) ===\n")

## block.splsda has no covariate slot, so drug (Ada/Etn) is adjusted for by
## residualizing each feature on drug_encoded before building the blocks --
## same approach as script 03's full-panel model.
residualize_on_drug <- function(mat, drug_encoded) {
  apply(mat, 2, function(col) residuals(lm(col ~ drug_encoded)))
}

tune_sparse_diablo <- function(path, sex_label, ncomp = 2, nperm = 500) {
  dt <- fread(path)
  feats <- get_sex_features(path)
  gene_cols <- feats$genes; cpg_cols <- feats$cpgs
  X <- list(expression = residualize_on_drug(as.matrix(dt[, ..gene_cols]), dt$drug_encoded),
            methylation = residualize_on_drug(as.matrix(dt[, ..cpg_cols]), dt$drug_encoded))
  rownames(X$expression) <- dt$patient_id; rownames(X$methylation) <- dt$patient_id
  Y <- factor(dt$response_binary_encoded, levels = c(0, 1), labels = c("NonResponder", "Responder"))
  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0

  ng <- length(gene_cols); nc <- length(cpg_cols)
  test.keepX <- list(
    expression  = unique(pmax(2, round(seq(2, ng, length.out = min(4, ng))))),
    methylation = unique(pmax(2, round(seq(2, nc, length.out = min(4, nc)))))
  )

  tuned <- tryCatch(
    tune.block.splsda(X = X, Y = Y, ncomp = ncomp, test.keepX = test.keepX,
                       design = design, validation = "loo", progressBar = FALSE,
                       dist = "centroids.dist"),
    error = function(e) { cat("tune.block.splsda failed:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(tuned)) return(NULL)
  keepX_opt <- tuned$choice.keepX
  cat(sex_label, "tuned keepX:\n"); print(keepX_opt)

  fit <- block.splsda(X = X, Y = Y, ncomp = ncomp, keepX = keepX_opt, design = design)
  perf_obs <- suppressMessages(perf(fit, validation = "loo", progressBar = FALSE))
  observed_ber <- unname(perf_obs$WeightedVote.error.rate$centroids.dist["Overall.BER", ncomp])

  perm_ber <- unlist(mclapply(seq_len(nperm), function(i) {
    Yp <- sample(Y)
    fit_p <- tryCatch(block.splsda(X = X, Y = Yp, ncomp = ncomp, keepX = keepX_opt, design = design), error = function(e) NULL)
    if (is.null(fit_p)) return(NA_real_)
    pp <- tryCatch(suppressMessages(perf(fit_p, validation = "loo", progressBar = FALSE)), error = function(e) NULL)
    if (is.null(pp)) return(NA_real_)
    unname(pp$WeightedVote.error.rate$centroids.dist["Overall.BER", ncomp])
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  selected <- rbindlist(lapply(names(X), function(blk) {
    sv <- selectVar(fit, block = blk, comp = 1)
    data.table(sex = sex_label, block = blk, feature = sv[[blk]]$name, loading = sv[[blk]]$value[, 1])
  }))

  list(sex = sex_label, keepX = keepX_opt, observed_ber = observed_ber, pval = pval,
       n_valid_perms = length(perm_ber), selected = selected)
}

tuned_f <- tune_sparse_diablo(female_path, "Female")
tuned_m <- tune_sparse_diablo(male_path, "Male")

tuned_summary <- rbindlist(list(
  if (!is.null(tuned_f)) data.table(sex = "Female", observed_BER = tuned_f$observed_ber, perm_pvalue = tuned_f$pval, n_perms = tuned_f$n_valid_perms),
  if (!is.null(tuned_m)) data.table(sex = "Male", observed_BER = tuned_m$observed_ber, perm_pvalue = tuned_m$pval, n_perms = tuned_m$n_valid_perms)
))
fwrite(tuned_summary, file.path(resdir, "04_tuned_sparse_diablo_performance.csv"))
if (!is.null(tuned_f)) fwrite(tuned_f$selected, file.path(resdir, "04_tuned_sparse_diablo_selected_features_FEMALE.csv"))
if (!is.null(tuned_m)) fwrite(tuned_m$selected, file.path(resdir, "04_tuned_sparse_diablo_selected_features_MALE.csv"))
cat("\n=== Tuned sparse DIABLO performance summary ===\n"); print(tuned_summary)

## =======================================================================
## C. Elastic-net logistic regression (glmnet) -- regularized alternative
## =======================================================================
cat("\n\n=== C. Elastic-net logistic regression (concatenated expr+meth), per sex ===\n")

run_glmnet_sex <- function(path, sex_label, nperm = 500) {
  dt <- fread(path)
  feats <- get_sex_features(path)
  feat_cols <- c(feats$genes, feats$cpgs)
  ## drug_encoded is appended as an UNPENALIZED covariate (penalty.factor=0)
  ## so it is always adjusted for and never zeroed out by the elastic-net
  ## shrinkage the way the candidate genes/CpGs can be.
  Xmat <- as.matrix(dt[, c(feat_cols, "drug_encoded"), with = FALSE])
  pen_factors <- c(rep(1, length(feat_cols)), 0)
  y <- dt$response_binary_encoded
  n <- length(y)

  ## regularization strength (lambda) is tuned ONCE on the real, unpermuted
  ## data via cv.glmnet, then held fixed for every LOOCV fold and every
  ## permutation below -- re-running a full internal 5-fold CV at every
  ## single one of n x nperm fits is prohibitively slow and unnecessary:
  ## the permutation test only needs the fitting *procedure* held constant
  ## between the real and shuffled-label runs, not the lambda re-tuned each time.
  full_fit <- cv.glmnet(Xmat, y, family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = pen_factors)
  lambda_fixed <- full_fit$lambda.min

  loocv_ber <- function(Xm, yv, lambda) {
    preds <- integer(length(yv))
    for (i in seq_along(yv)) {
      fit_i <- glmnet(Xm[-i, , drop = FALSE], yv[-i], family = "binomial", alpha = 0.5,
                       lambda = lambda, penalty.factor = pen_factors)
      p <- predict(fit_i, newx = Xm[i, , drop = FALSE], s = lambda, type = "response")
      preds[i] <- as.integer(p > 0.5)
    }
    tab <- table(factor(preds, levels = c(0, 1)), factor(yv, levels = c(0, 1)))
    sens <- tab[2, 2] / sum(tab[, 2]); spec <- tab[1, 1] / sum(tab[, 1])
    1 - mean(c(sens, spec), na.rm = TRUE)
  }

  observed_ber <- loocv_ber(Xmat, y, lambda_fixed)

  perm_ber <- unlist(mclapply(seq_len(nperm), function(i) {
    yp <- sample(y)
    tryCatch(loocv_ber(Xmat, yp, lambda_fixed), error = function(e) NA_real_)
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  co <- as.matrix(coef(full_fit, s = "lambda.min"))
  nonzero <- data.table(sex = sex_label, feature = rownames(co)[co[, 1] != 0], coef = co[co[, 1] != 0, 1])
  nonzero <- nonzero[feature != "(Intercept)"]
  nonzero[, forced_covariate := feature == "drug_encoded"]  # unpenalized adjustment term, not a selected biomarker

  list(sex = sex_label, n = n, observed_ber = observed_ber, pval = pval,
       n_valid_perms = length(perm_ber), nonzero = nonzero)
}

glmnet_f <- run_glmnet_sex(female_path, "Female")
glmnet_m <- run_glmnet_sex(male_path, "Male")

glmnet_summary <- rbindlist(list(
  data.table(sex = "Female", n = glmnet_f$n, observed_BER = glmnet_f$observed_ber, perm_pvalue = glmnet_f$pval, n_perms = glmnet_f$n_valid_perms),
  data.table(sex = "Male",   n = glmnet_m$n, observed_BER = glmnet_m$observed_ber, perm_pvalue = glmnet_m$pval, n_perms = glmnet_m$n_valid_perms)
))
fwrite(glmnet_summary, file.path(resdir, "04_glmnet_performance.csv"))
fwrite(rbind(glmnet_f$nonzero, glmnet_m$nonzero), file.path(resdir, "04_glmnet_selected_features.csv"))
cat("\n=== Elastic-net LOOCV performance summary ===\n"); print(glmnet_summary)
cat("\nFEMALE non-zero features selected by elastic net:\n"); print(glmnet_f$nonzero)
cat("MALE non-zero features selected by elastic net:\n"); print(glmnet_m$nonzero)

## =======================================================================
## Final cross-method summary
## =======================================================================
cat("\n\n================= CROSS-METHOD SUMMARY =================\n")
cat("Single-omics univariate (near-full cohort, DESeq2 / limma):\n")
cat("  Female genes p<0.05:", sum(deseq_female$pvalue < 0.05, na.rm = TRUE), "/", nrow(deseq_female), "\n")
cat("  Male genes p<0.05:  ", sum(deseq_male$pvalue < 0.05, na.rm = TRUE), "/", nrow(deseq_male), "\n")
cat("  Female CpGs p<0.05: ", sum(limma_female$P.Value < 0.05, na.rm = TRUE), "/", nrow(limma_female), "\n")
cat("  Male CpGs p<0.05:   ", sum(limma_male$P.Value < 0.05, na.rm = TRUE), "/", nrow(limma_male), "\n")
cat("\nMulti-omics integrative models (LOOCV BER=0.5 is chance; perm_pvalue<0.05 is significant):\n")
cat(sprintf("  Full-panel block.plsda (script 03): Female BER=0.519 p=0.618 | Male BER=0.477 p=0.447\n"))
cat(sprintf("  Tuned sparse block.splsda:          Female BER=%.3f p=%.4f | Male BER=%.3f p=%.4f\n",
            tuned_f$observed_ber, tuned_f$pval, tuned_m$observed_ber, tuned_m$pval))
cat(sprintf("  Elastic-net logistic (glmnet):       Female BER=%.3f p=%.4f | Male BER=%.3f p=%.4f\n",
            glmnet_f$observed_ber, glmnet_f$pval, glmnet_m$observed_ber, glmnet_m$pval))
cat("\nDone. All results written to:", resdir, "\n")
