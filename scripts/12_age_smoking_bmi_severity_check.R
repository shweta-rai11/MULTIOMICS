#!/usr/bin/env Rscript
## O4: adjust the panel-response models for age, smoking status, and BMI
## (in addition to drug + RF/anti-CCP, per O3), and separately test whether
## panel features/signature track baseline INFLAMMATORY BURDEN (proxied by
## leucocyte count -- the best available field; this GEO deposit has no
## DAS28/CRP/ESR) rather than response specifically.
##
## INPUT: patient_clinical_metadata.csv (+ newly extracted age [already
##   present], smokingstatus, height, weight -> BMI, leucocytencount, from
##   the raw GSE138653 header) + expression_panel_logCPM_*.rds /
##   methylation_panel_Mvalue_*.rds (LASSO+Boruta panel).
## OUTPUT: results/fully_adjusted_univariate_response_association.csv
##   (drug+RF+anti-CCP+age+smoking+BMI-adjusted), results/
##   severity_leucocyte_association.csv (feature ~ leucocyte count, does a
##   feature track baseline inflammatory burden rather than response).

suppressMessages({
  library(data.table)
  library(mixOmics)
  library(parallel)
})
RNGkind("L'Ecuyer-CMRG"); set.seed(42)

rawdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data/raw"
datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
NPERM <- as.integer(Sys.getenv("NPERM", "1000")); NCOMP <- 2
MC_CORES <- max(1, detectCores() - 2)

## ---------------------------------------------------------------------
## 1. INPUT: extract smoking, height, weight, leucocyte count; compute BMI
## ---------------------------------------------------------------------
lines <- readLines(file.path(rawdir, "GSE138653_header.txt"))
get_row <- function(lines, tag) { ln <- grep(paste0("^", tag, "\t"), lines, value = TRUE)[1]; gsub('^"|"$', "", strsplit(ln, "\t")[[1]][-1]) }
get_char_row <- function(lines, key) {
  rows <- grep("^!Sample_characteristics_ch1\t", lines, value = TRUE)
  for (r in rows) {
    parts <- gsub('^"|"$', "", strsplit(r, "\t")[[1]][-1])
    if (any(grepl(paste0("^", key, ":"), parts))) return(trimws(sub(paste0("^", key, ":"), "", parts)))
  }
  stop(paste("key not found:", key))
}
title <- get_row(lines, "!Sample_title")
pid <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", title)))
extra <- data.table(
  patient_id = pid,
  smoking_status = get_char_row(lines, "smokingstatus"),
  height_cm = as.numeric(get_char_row(lines, "height")),
  weight_kg = as.numeric(get_char_row(lines, "weight")),
  leucocyte_count = as.numeric(get_char_row(lines, "leucocytencount"))
)
extra[, bmi := weight_kg / (height_cm / 100)^2]

meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
meta <- merge(meta, extra, by = "patient_id")
fwrite(meta, file.path(datadir, "patient_clinical_metadata.csv"))

cat("=== INPUT: age/smoking/BMI/leucocyte merged into metadata ===\n")
print(meta[, .(n = .N, age_mean = round(mean(age), 1), bmi_mean = round(mean(bmi), 1),
                leuco_mean = round(mean(leucocyte_count), 1)), by = sex])
print(table(meta$sex, meta$smoking_status))

## ---------------------------------------------------------------------
## helpers (manual CV, same as scripts 03/10)
## ---------------------------------------------------------------------
balanced_error_rate <- function(true_y, pred_y) mean(sapply(levels(true_y), function(lv) mean(pred_y[true_y == lv] != lv, na.rm = TRUE)))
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
loocv_ber_by_comp <- function(X, Y, design, ncomp, mc_cores = 1) cv_ber_by_comp(X, Y, design, ncomp, fold_id = seq_along(Y), mc_cores = mc_cores)
residualize_on_covars <- function(mat, covar_df) apply(mat, 2, function(col) residuals(lm(col ~ ., data = covar_df)))

fit_sex <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- t(readRDS(file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", sex_label))))
  meth <- t(readRDS(file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", sex_label))))
  meta_s <- meta[sex == sex_code]; setorder(meta_s, patient_id)
  expr <- expr[meta_s$patient_id, , drop = FALSE]; meth <- meth[meta_s$patient_id, , drop = FALSE]

  Y <- factor(meta_s$response_binary, levels = c("NonResponder", "Responder"))
  ## fully adjusted: drug + RF + anti-CCP + age + smoking + BMI
  covar_df <- data.frame(drug = factor(meta_s$drug), rf = factor(meta_s$rf_positive), accp = factor(meta_s$accp_positive),
                          age = meta_s$age, smoking = factor(meta_s$smoking_status), bmi = meta_s$bmi)
  cat(sprintf("\n=== [%s] n=%d | fully-adjusted (drug+RF+anti-CCP+age+smoking+BMI) ===\n", sex_label, nrow(expr)))

  X <- list(expression = residualize_on_covars(expr, covar_df), methylation = residualize_on_covars(meth, covar_df))
  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0

  cat("  [A] joint block.plsda (fully adjusted): exact LOOCV...\n")
  ber_by_comp <- loocv_ber_by_comp(X, Y, design, NCOMP, mc_cores = MC_CORES)
  observed_ber <- unname(ber_by_comp[NCOMP])
  perm_ber <- unlist(mclapply(seq_len(NPERM), function(i) {
    Yp <- sample(Y); loocv_ber_by_comp(X, Yp, design, NCOMP, mc_cores = 1)[NCOMP]
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))
  cat("  [A] LOOCV BER =", round(observed_ber, 3), "| permutation p =", round(pval, 4), "\n")

  ## univariate: feature ~ response, fully adjusted
  Y01 <- as.integer(Y == "Responder")
  uni <- rbindlist(lapply(c("expression", "methylation"), function(blk) {
    mat <- if (blk == "expression") expr else meth
    rbindlist(lapply(colnames(mat), function(feat) {
      d <- data.frame(y = Y01, x = mat[, feat], covar_df)
      m <- tryCatch(glm(y ~ ., data = d, family = binomial()), error = function(e) NULL)
      if (is.null(m)) return(NULL)
      co <- summary(m)$coefficients
      if (!"x" %in% rownames(co)) return(NULL)
      data.table(sex = sex_label, block = blk, feature = feat, estimate = co["x", "Estimate"], p_value = co["x", "Pr(>|z|)"])
    }))
  }))
  uni[, p_fdr := p.adjust(p_value, method = "BH")]; setorder(uni, p_value)

  ## severity check: feature ~ leucocyte_count (linear), unadjusted for response --
  ## does the feature track baseline inflammatory burden rather than response?
  sev <- rbindlist(lapply(c("expression", "methylation"), function(blk) {
    mat <- if (blk == "expression") expr else meth
    rbindlist(lapply(colnames(mat), function(feat) {
      m <- tryCatch(lm(mat[, feat] ~ meta_s$leucocyte_count), error = function(e) NULL)
      if (is.null(m)) return(NULL)
      co <- summary(m)$coefficients
      data.table(sex = sex_label, block = blk, feature = feat,
                 estimate = co[2, "Estimate"], p_value = co[2, "Pr(>|t|)"])
    }))
  }))
  sev[, p_fdr := p.adjust(p_value, method = "BH")]; setorder(sev, p_value)

  list(sex = sex_label, n = nrow(expr), observed_ber = observed_ber, pval = pval, uni = uni, sev = sev)
}

res_f <- fit_sex("FEMALE")
res_m <- fit_sex("MALE")

## ---------------------------------------------------------------------
## OUTPUT: compare drug-only -> +serostatus -> +age/smoking/BMI
## ---------------------------------------------------------------------
before2 <- fread(file.path(resdir, "serostatus_covariate_comparison.csv"))
after <- data.table(sex = c("Female", "Male"), n = c(res_f$n, res_m$n),
                     A_LOOCV_BER_fully_adj = c(res_f$observed_ber, res_m$observed_ber),
                     A_perm_pvalue_fully_adj = c(res_f$pval, res_m$pval))
compare <- merge(before2, after, by = c("sex", "n"))
fwrite(compare, file.path(resdir, "fully_adjusted_covariate_comparison.csv"))
cat("\n=== OUTPUT: progressive covariate adjustment comparison ===\n"); print(compare)

uni_all <- rbind(res_f$uni, res_m$uni, fill = TRUE)
fwrite(uni_all, file.path(resdir, "fully_adjusted_univariate_response_association.csv"))
cat(sprintf("\nFully-adjusted univariate: %d/%d nominally significant (p<0.05); %d survive FDR<0.10\n",
            sum(uni_all$p_value < 0.05), nrow(uni_all), sum(uni_all$p_fdr < 0.10)))
print(uni_all[p_value < 0.05])

sev_all <- rbind(res_f$sev, res_m$sev, fill = TRUE)
fwrite(sev_all, file.path(resdir, "severity_leucocyte_association.csv"))
cat(sprintf("\nSeverity (leucocyte count) association: %d/%d nominally significant (p<0.05); %d survive FDR<0.10\n",
            sum(sev_all$p_value < 0.05), nrow(sev_all), sum(sev_all$p_fdr < 0.10)))
print(sev_all[p_value < 0.05])

cat("\n\n================= SUMMARY =================\n")
cat(sprintf("FEMALE (n=%d): fully-adjusted joint BER=%.3f p=%.4f\n", res_f$n, res_f$observed_ber, res_f$pval))
cat(sprintf("MALE   (n=%d): fully-adjusted joint BER=%.3f p=%.4f\n", res_m$n, res_m$observed_ber, res_m$pval))
cat("\nDone.\n")
