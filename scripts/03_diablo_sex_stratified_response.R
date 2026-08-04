#!/usr/bin/env Rscript
## Research question:
## Does the sex-stratified multi-omic signature (Tier 1 genes + diagnostic
## CpG panel), measured at baseline as paired expression + methylation,
## predict anti-TNF (EULAR) treatment response -- and does that predictive
## relationship differ between male and female patients?
##
## Design:
##  1. Per sex: block.plsda (mixOmics DIABLO, 2 blocks: expression, methylation)
##     on the FULL curated panel (no further sparsification -- the panel is
##     already the candidate signature under test, not a feature-search space).
##  2. Predictive performance: leave-one-out CV balanced error rate (BER).
##  3. Significance: label-permutation test (parallelized) against the null
##     of no association between the omic signature and response.
##  4. Signature: per-block component loadings (which genes/CpGs drive the
##     discriminant axis) + gene-CpG correlation matrix per sex.
##  5. Sex comparison: (a) descriptive side-by-side of the two sex-specific
##     models' BER/p-value, and (b) a formal test on the FEATURES SHARED
##     across both sex panels -- logistic regression with a feature x sex
##     interaction term, pooling both sexes -- to test whether the
##     feature-response relationship itself differs by sex.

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

NPERM   <- 1000
NCOMP   <- 2
MC_CORES <- max(1, detectCores() - 2)

## non-feature columns present in the *_SCALED.csv files (everything else is
## either a methylation CpG (name starts with "cg") or an expression gene)
NON_FEATURE_COLS <- c("patient_id", "gsm_meth", "title_meth", "age",
                       "sex_encoded", "drug_encoded", "eular_response_encoded", "response_binary_encoded")

## block.plsda takes a single categorical Y and has no slot for an extra
## covariate, so drug (Ada/Etn) is adjusted for by residualizing each
## feature on drug_encoded BEFORE building the blocks -- this removes
## drug-attributable variance while leaving the response-relevant signal
## (and everything else about the block-to-block / block-to-Y modeling)
## unchanged.
residualize_on_drug <- function(mat, drug_encoded) {
  apply(mat, 2, function(col) residuals(lm(col ~ drug_encoded)))
}

## ---------------------------------------------------------------------
## helper: build blocks, fit block.plsda, LOOCV BER, permutation p-value,
## per-component loadings
## ---------------------------------------------------------------------
fit_sex_model <- function(path, sex_label, ncomp = NCOMP, nperm = NPERM) {
  dt <- fread(path)
  cpg_cols  <- grep("^cg", names(dt), value = TRUE)
  gene_cols <- setdiff(names(dt), c(NON_FEATURE_COLS, cpg_cols))

  X <- list(
    expression  = residualize_on_drug(as.matrix(dt[, ..gene_cols]), dt$drug_encoded),
    methylation = residualize_on_drug(as.matrix(dt[, ..cpg_cols]), dt$drug_encoded)
  )
  rownames(X$expression)  <- dt$patient_id
  rownames(X$methylation) <- dt$patient_id
  Y <- factor(dt$response_binary_encoded, levels = c(0, 1), labels = c("NonResponder", "Responder"))

  design <- matrix(0.1, nrow = 2, ncol = 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0

  fit <- block.plsda(X = X, Y = Y, ncomp = ncomp, design = design)
  perf_obs <- suppressMessages(perf(fit, validation = "loo", progressBar = FALSE))
  ber_by_comp <- perf_obs$WeightedVote.error.rate$centroids.dist["Overall.BER", ]
  observed_ber <- unname(ber_by_comp[ncomp])

  ## label-permutation null distribution (parallel)
  perm_ber <- unlist(mclapply(seq_len(nperm), function(i) {
    Yp <- sample(Y)
    fit_p <- tryCatch(block.plsda(X = X, Y = Yp, ncomp = ncomp, design = design), error = function(e) NULL)
    if (is.null(fit_p)) return(NA_real_)
    perf_p <- tryCatch(suppressMessages(perf(fit_p, validation = "loo", progressBar = FALSE)), error = function(e) NULL)
    if (is.null(perf_p)) return(NA_real_)
    unname(perf_p$WeightedVote.error.rate$centroids.dist["Overall.BER", ncomp])
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]

  ## one-sided: is the observed model better (lower BER) than the permuted null?
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  ## signature: per-block loadings for each component
  loadings <- rbindlist(lapply(names(X), function(blk) {
    ld <- fit$loadings[[blk]]
    dt_ld <- as.data.table(ld, keep.rownames = "feature")
    dt_ld[, block := blk]
    dt_ld
  }), fill = TRUE)
  setnames(loadings, paste0("comp", seq_len(ncomp)), paste0("comp", seq_len(ncomp)))
  loadings[, sex := sex_label]

  list(
    sex = sex_label,
    n = nrow(dt),
    ber_by_comp = ber_by_comp,
    observed_ber = observed_ber,
    perm_ber = perm_ber,
    pval = pval,
    loadings = loadings,
    fit = fit,
    dt = dt,
    gene_cols = gene_cols,
    cpg_cols = cpg_cols
  )
}

cat("=== Fitting FEMALE model (n permutations =", NPERM, ", cores =", MC_CORES, ") ===\n")
res_f <- fit_sex_model(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv"), "Female")

cat("=== Fitting MALE model ===\n")
res_m <- fit_sex_model(file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv"), "Male")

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
  observed_BER = c(res_f$observed_ber, res_m$observed_ber),
  null_mean_BER = c(mean(res_f$perm_ber), mean(res_m$perm_ber)),
  null_sd_BER = c(sd(res_f$perm_ber), sd(res_m$perm_ber)),
  perm_pvalue = c(res_f$pval, res_m$pval),
  n_valid_perms = c(length(res_f$perm_ber), length(res_m$perm_ber))
)
fwrite(perf_summary, file.path(resdir, "diablo_loocv_ber_by_component.csv"))
fwrite(final_summary, file.path(resdir, "diablo_final_performance_summary.csv"))

cat("\n=== FINAL PREDICTIVE PERFORMANCE (LOOCV, ncomp =", NCOMP, ") ===\n")
print(final_summary)

## ---------------------------------------------------------------------
## 2. Signature: component loadings per sex
## ---------------------------------------------------------------------
all_loadings <- rbind(res_f$loadings, res_m$loadings, fill = TRUE)
fwrite(all_loadings, file.path(resdir, "diablo_signature_loadings.csv"))

top_by_sex <- function(res, top_n = 5) {
  ld <- copy(res$loadings)
  ld[, absload := abs(comp1)]
  setorder(ld, -absload)
  head(ld[, .(sex, block, feature, comp1, comp2)], top_n)
}
cat("\n=== TOP FEMALE component-1 features ===\n"); print(top_by_sex(res_f))
cat("\n=== TOP MALE component-1 features ===\n");   print(top_by_sex(res_m))

## ---------------------------------------------------------------------
## 3. Gene-CpG correlation matrix per sex
## ---------------------------------------------------------------------
corr_table <- function(res) {
  gene_cols <- res$gene_cols
  cpg_cols  <- res$cpg_cols
  g <- res$dt[, ..gene_cols]
  cpg_dt <- res$dt[, ..cpg_cols]
  cm <- cor(g, cpg_dt, method = "pearson")
  dt_cm <- as.data.table(cm, keep.rownames = "gene")
  melt_cm <- melt(dt_cm, id.vars = "gene", variable.name = "cpg", value.name = "pearson_r")
  melt_cm[, sex := res$sex]
  melt_cm
}
corr_all <- rbind(corr_table(res_f), corr_table(res_m))
fwrite(corr_all, file.path(resdir, "diablo_gene_cpg_correlations.csv"))

## ---------------------------------------------------------------------
## 4. Formal sex-difference test on SHARED features (feature x sex interaction)
## ---------------------------------------------------------------------
shared_genes <- intersect(res_f$gene_cols, res_m$gene_cols)
shared_cpgs  <- intersect(res_f$cpg_cols, res_m$cpg_cols)
shared_feats <- c(shared_genes, shared_cpgs)

pooled <- rbind(
  res_f$dt[, c("patient_id", "response_binary_encoded", "sex_encoded", "drug_encoded", shared_feats), with = FALSE],
  res_m$dt[, c("patient_id", "response_binary_encoded", "sex_encoded", "drug_encoded", shared_feats), with = FALSE]
)

interaction_test <- rbindlist(lapply(shared_feats, function(feat) {
  form <- as.formula(sprintf("response_binary_encoded ~ %s * sex_encoded + drug_encoded", feat))
  m <- glm(form, data = pooled, family = binomial())
  co <- summary(m)$coefficients
  int_row <- grep(":", rownames(co), value = TRUE)
  data.table(
    feature = feat,
    feature_type = if (feat %in% shared_genes) "Gene" else "CpG",
    interaction_term = int_row,
    estimate = co[int_row, "Estimate"],
    p_value = co[int_row, "Pr(>|z|)"]
  )
}), fill = TRUE)
setorder(interaction_test, p_value)
fwrite(interaction_test, file.path(resdir, "diablo_sex_interaction_shared_features.csv"))

cat("\n=== Shared features (", length(shared_feats), "): ", paste(shared_feats, collapse = ", "), " ===\n")
cat("=== Feature x Sex interaction test (does the feature-response relationship differ by sex?) ===\n")
print(interaction_test)

## ---------------------------------------------------------------------
## 5. High-level answer to the research question
## ---------------------------------------------------------------------
cat("\n\n================= SUMMARY =================\n")
cat(sprintf("FEMALE (n=%d): LOOCV BER = %.3f | permutation p = %.4f (%d perms)\n",
            res_f$n, res_f$observed_ber, res_f$pval, length(res_f$perm_ber)))
cat(sprintf("MALE   (n=%d): LOOCV BER = %.3f | permutation p = %.4f (%d perms)\n",
            res_m$n, res_m$observed_ber, res_m$pval, length(res_m$perm_ber)))
cat("\nInterpretation guide: BER=0.5 is chance for a balanced binary outcome; lower is better.\n")
cat("perm_pvalue < 0.05 => signature predicts response significantly better than random labels for that sex.\n")
n_sig_interaction <- sum(interaction_test$p_value < 0.05)
cat(sprintf("\n%d / %d shared features show a significant feature x sex interaction (p<0.05) --\n", n_sig_interaction, nrow(interaction_test)))
cat("i.e. evidence the feature-response relationship itself differs between male and female patients.\n")

cat("\nAll results written to:", resdir, "\n")
cat("Done.\n")
