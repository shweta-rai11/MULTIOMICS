#!/usr/bin/env Rscript
## Follow-up to scripts 03/04/05: the primary sex-stratified multi-omic
## signature (block.plsda / tuned sparse DIABLO / glmnet, all on the FULL
## candidate panel) showed NO significant association with anti-TNF response
## in either sex -- observed BER ranged ~0.39-0.69 (chance = 0.5) against
## permutation p-values of 0.33-0.83 (see diablo_final_performance_summary.csv,
## 04_tuned_sparse_diablo_performance.csv, 04_glmnet_performance.csv). There is
## no validated predictive signature to "confound" here; O3-O5 below are run
## as diagnostic/exploratory follow-ups on that null, not as covariate
## adjustment of a confirmed finding.
##
## Serostatus (RF, anti-CCP), smoking status, height and weight are present
## in the raw GEO series-matrix characteristics but were never extracted by
## script 01. This script pulls them out (same title->patient_id derivation
## as script 01), joins them to the existing per-sex SCALED panels, and runs:
##  O3. Feature (gene/CpG) x response, adjusted for seropositivity, per sex.
##  O4. Sex x serostatus interaction on response, POOLED across all 80
##      patients (not split into 4 subgroups: male-seronegative n=4 is too
##      small to model on its own -- see cell-size table printed below).
##  O5. (a) Per-sex elastic-net response models adjusted for age + smoking +
##      BMI, alongside the drug-adjusted model already in script 05.
##      (b) Severity-proxy check: do Tier-1 genes track baseline hemoglobin /
##      leucocyte / platelet count (the only severity-adjacent measures in
##      this dataset -- no CRP/ESR/DAS28 available) rather than response?

suppressMessages({
  library(data.table)
  library(glmnet)
})

set.seed(42)

root    <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified"
datadir <- file.path(root, "data")
resdir  <- file.path(root, "results")
rawdir  <- file.path(root, "data/raw")
dir.create(resdir, recursive = TRUE, showWarnings = FALSE)

## non-feature columns present in the *_SCALED.csv files (matches script 03's
## NON_FEATURE_COLS) -- gene panel is whatever's left after removing these
## and the CpG columns (cg*), so male/female panels are read from each file
## rather than retyped here.
NON_FEATURE_COLS <- c("patient_id", "gsm_meth", "title_meth", "age",
                       "sex_encoded", "drug_encoded", "eular_response_encoded", "response_binary_encoded")

panel_cols <- function(path) {
  dt <- fread(path, nrows = 0)
  cpg_cols  <- grep("^cg", names(dt), value = TRUE)
  gene_cols <- setdiff(names(dt), c(NON_FEATURE_COLS, cpg_cols))
  list(gene_cols = gene_cols, cpg_cols = cpg_cols)
}

female_path <- file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE_SCALED.csv")
male_path   <- file.path(datadir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE_SCALED.csv")
female_genes <- panel_cols(female_path)$gene_cols
male_genes   <- panel_cols(male_path)$gene_cols

## =======================================================================
## 0. Extract rfposneg / anticcpposneg / smokingstatus / height / weight /
##    hemoglobinecount / leucocytencount / trombocytencount from the raw
##    GEO characteristics, keyed to patient_id exactly as script 01 does.
## =======================================================================
get_row <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "\t"), lines, value = TRUE)[1]
  parts <- strsplit(ln, "\t")[[1]][-1]
  gsub('^"|"$', "", parts)
}
get_char_row <- function(lines, key) {
  rows <- grep("^!Sample_characteristics_ch1\t", lines, value = TRUE)
  for (r in rows) {
    parts <- gsub('^"|"$', "", strsplit(r, "\t")[[1]][-1])
    if (any(grepl(paste0("^", key, ":"), parts))) {
      return(trimws(sub(paste0("^", key, ":"), "", parts)))
    }
  }
  stop(paste("key not found:", key))
}

meth_lines <- readLines(file.path(rawdir, "GSE138653_series_matrix_METADATA_HEADER_ONLY.txt"))
title <- get_row(meth_lines, "!Sample_title")
pid   <- as.integer(sub(".*_(\\d+)$", "\\1", title))

extended <- data.table(
  patient_id     = pid,
  rf             = get_char_row(meth_lines, "rfposneg"),
  anticcp        = get_char_row(meth_lines, "anticcpposneg"),
  smokingstatus  = get_char_row(meth_lines, "smokingstatus"),
  height_cm      = as.numeric(get_char_row(meth_lines, "height")),
  weight_kg      = as.numeric(get_char_row(meth_lines, "weight")),
  hemoglobin     = suppressWarnings(as.numeric(get_char_row(meth_lines, "hemoglobinecount"))),
  leucocytes     = suppressWarnings(as.numeric(get_char_row(meth_lines, "leucocytencount"))),
  platelets      = suppressWarnings(as.numeric(get_char_row(meth_lines, "trombocytencount")))
)
stopifnot(nrow(extended) == 80, uniqueN(extended$patient_id) == 80)

extended[, bmi := weight_kg / (height_cm / 100)^2]
extended[, seropositive := fifelse(rf == "y" | anticcp == "y", "pos", "neg")]

## encodings, matching script 02's convention (nominal 0/1, documented inline)
extended[, rf_encoded           := fifelse(rf == "y", 1L, 0L)]                 # neg=0, pos=1
extended[, anticcp_encoded      := fifelse(anticcp == "y", 1L, 0L)]            # neg=0, pos=1
extended[, seropositive_encoded := fifelse(seropositive == "pos", 1L, 0L)]     # neg=0, pos=1
extended[, smoking_encoded      := fcase(                                     # ordinal: increasing exposure
  smokingstatus == "never", 0L,
  smokingstatus == "stopped", 1L,
  smokingstatus == "yes", 2L
)]

fwrite(extended, file.path(datadir, "patient_extended_clinical_covariates.csv"))

clin <- fread(file.path(datadir, "patient_clinical_metadata.csv"))
clin[, sex_encoded := fifelse(sex == "M", 1L, 0L)]
clin[, response_binary_encoded := fifelse(eular_response == "no", 0L, 1L)]
clin <- merge(clin, extended, by = "patient_id")

cat("=== Serostatus / smoking / BMI extracted for all", nrow(extended), "patients ===\n\n")
cat("Seropositive (RF+ or anti-CCP+) by sex:\n"); print(table(clin$sex, clin$seropositive))
cat("\nSmoking status by sex:\n"); print(table(clin$sex, clin$smokingstatus))
cat("\nBMI by sex:\n"); print(clin[, .(n = .N, mean_bmi = round(mean(bmi), 1),
                                        min_bmi = round(min(bmi), 1), max_bmi = round(max(bmi), 1)), by = sex])

## =======================================================================
## O4. Sex x serostatus interaction on response, POOLED (n=80).
##     Male-seronegative is n=4 -- reported here as an explicit caveat,
##     NOT split into per-cell subgroup models (see header comment).
## =======================================================================
cat("\n\n=== O4. Sex x Serostatus cell sizes (why no subgroup split) ===\n")
print(table(clin$sex, clin$seropositive, clin$eular_response))

m_o4 <- glm(response_binary_encoded ~ sex_encoded * seropositive_encoded, data = clin, family = binomial())
co4 <- summary(m_o4)$coefficients
o4_interaction <- data.table(term = rownames(co4), estimate = co4[, "Estimate"], p_value = co4[, "Pr(>|z|)"])
cat("\nSex x Serostatus interaction on response (pooled, n=80):\n"); print(o4_interaction)
fwrite(o4_interaction, file.path(resdir, "06_sex_serostatus_interaction_on_response.csv"))

## =======================================================================
## O3. Per-sex feature (gene/CpG) ~ response, adjusted for serostatus.
##     Reports both the serostatus-adjusted feature main effect and the
##     feature x serostatus interaction (does serostatus modulate a given
##     feature's association with response).
## =======================================================================
cat("\n\n=== O3. Feature x Response, adjusted for / interacting with serostatus ===\n")

run_feature_serostatus <- function(path, gene_cols, sex_label, clin_extended) {
  dt <- fread(path)
  dt <- merge(dt, clin_extended[, .(patient_id, seropositive_encoded)], by = "patient_id")
  cpg_cols <- grep("^cg", names(dt), value = TRUE)
  feats <- c(gene_cols, cpg_cols)
  rbindlist(lapply(feats, function(feat) {
    m_adj <- glm(as.formula(sprintf("response_binary_encoded ~ %s + seropositive_encoded", feat)),
                 data = dt, family = binomial())
    co_adj <- summary(m_adj)$coefficients
    m_int <- glm(as.formula(sprintf("response_binary_encoded ~ %s * seropositive_encoded", feat)),
                 data = dt, family = binomial())
    co_int <- summary(m_int)$coefficients
    int_row <- grep(":", rownames(co_int), value = TRUE)
    data.table(
      sex = sex_label, feature = feat,
      feature_type = if (feat %in% gene_cols) "Gene" else "CpG",
      adjusted_estimate = co_adj[feat, "Estimate"], adjusted_p_value = co_adj[feat, "Pr(>|z|)"],
      interaction_estimate = co_int[int_row, "Estimate"], interaction_p_value = co_int[int_row, "Pr(>|z|)"]
    )
  }), fill = TRUE)
}

o3_f <- run_feature_serostatus(female_path, female_genes, "Female", extended)
o3_m <- run_feature_serostatus(male_path, male_genes, "Male", extended)
o3_all <- rbind(o3_f, o3_m)
setorder(o3_all, adjusted_p_value)
fwrite(o3_all, file.path(resdir, "06_feature_serostatus_adjusted_response.csv"))
cat("\nTop serostatus-adjusted feature x response associations (lowest adjusted p):\n")
print(head(o3_all, 10))

## =======================================================================
## O5(a). Per-sex glmnet response model, adjusted for age + smoking + BMI
##        (mirrors script 05's drug-covariate design; LOOCV BER + permutation).
## =======================================================================
cat("\n\n=== O5(a). Elastic-net response model, adjusted for age + smoking + BMI ===\n")

MC_CORES <- max(1, parallel::detectCores() - 2)
NPERM <- 500

run_glmnet_adjusted <- function(path, gene_cols, sex_label, clin_extended, nperm = NPERM) {
  dt <- fread(path)
  dt <- merge(dt, clin_extended[, .(patient_id, smoking_encoded, bmi)], by = "patient_id")
  cpg_cols <- grep("^cg", names(dt), value = TRUE)
  feat_cols <- c(gene_cols, cpg_cols, "age", "smoking_encoded", "bmi")
  Xmat <- as.matrix(dt[, ..feat_cols])
  y <- dt$response_binary_encoded
  n <- length(y)

  loocv_ber <- function(Xm, yv) {
    preds <- integer(length(yv))
    for (i in seq_along(yv)) {
      cvfit <- cv.glmnet(Xm[-i, , drop = FALSE], yv[-i], family = "binomial", alpha = 0.5, nfolds = 5)
      p <- predict(cvfit, newx = Xm[i, , drop = FALSE], s = "lambda.min", type = "response")
      preds[i] <- as.integer(p > 0.5)
    }
    tab <- table(factor(preds, levels = c(0, 1)), factor(yv, levels = c(0, 1)))
    sens <- tab[2, 2] / sum(tab[, 2]); spec <- tab[1, 1] / sum(tab[, 1])
    1 - mean(c(sens, spec), na.rm = TRUE)
  }

  observed_ber <- loocv_ber(Xmat, y)
  perm_ber <- unlist(parallel::mclapply(seq_len(nperm), function(i) {
    yp <- sample(y)
    tryCatch(loocv_ber(Xmat, yp), error = function(e) NA_real_)
  }, mc.cores = MC_CORES, mc.set.seed = TRUE))
  perm_ber <- perm_ber[!is.na(perm_ber)]
  pval <- (1 + sum(perm_ber <= observed_ber)) / (1 + length(perm_ber))

  full_fit <- cv.glmnet(Xmat, y, family = "binomial", alpha = 0.5, nfolds = 5)
  co <- as.matrix(coef(full_fit, s = "lambda.min"))
  nonzero <- data.table(sex = sex_label, feature = rownames(co)[co[, 1] != 0], coef = co[co[, 1] != 0, 1])
  nonzero <- nonzero[feature != "(Intercept)"]

  list(sex = sex_label, n = n, observed_ber = observed_ber, pval = pval,
       n_valid_perms = length(perm_ber), nonzero = nonzero)
}

o5a_f <- run_glmnet_adjusted(female_path, female_genes, "Female", extended)
o5a_m <- run_glmnet_adjusted(male_path, male_genes, "Male", extended)

o5a_summary <- rbindlist(list(
  data.table(sex = "Female", n = o5a_f$n, observed_BER = o5a_f$observed_ber, perm_pvalue = o5a_f$pval, n_perms = o5a_f$n_valid_perms),
  data.table(sex = "Male",   n = o5a_m$n, observed_BER = o5a_m$observed_ber, perm_pvalue = o5a_m$pval, n_perms = o5a_m$n_valid_perms)
))
fwrite(o5a_summary, file.path(resdir, "06_glmnet_age_smoking_bmi_adjusted_performance.csv"))
fwrite(rbind(o5a_f$nonzero, o5a_m$nonzero), file.path(resdir, "06_glmnet_age_smoking_bmi_adjusted_selected_features.csv"))
cat("\nAge+smoking+BMI-adjusted elastic-net performance:\n"); print(o5a_summary)

## =======================================================================
## O5(b). Do Tier-1 genes track baseline severity proxies (hemoglobin,
##        leucocytes, platelets -- the only severity-adjacent measures
##        available; no CRP/ESR/DAS28 in this dataset) rather than response?
## =======================================================================
cat("\n\n=== O5(b). Tier-1 gene expression vs baseline severity proxies (per sex) ===\n")

run_severity_check <- function(path, gene_cols, sex_label, clin_extended) {
  dt <- fread(path)
  dt <- merge(dt, clin_extended[, .(patient_id, hemoglobin, leucocytes, platelets)], by = "patient_id")
  rbindlist(lapply(gene_cols, function(g) {
    rbindlist(lapply(c("hemoglobin", "leucocytes", "platelets"), function(proxy) {
      ok <- !is.na(dt[[proxy]])
      ct <- cor.test(dt[[g]][ok], dt[[proxy]][ok])
      data.table(sex = sex_label, gene = g, severity_proxy = proxy, n = sum(ok),
                 pearson_r = unname(ct$estimate), p_value = ct$p.value)
    }))
  }))
}

o5b_f <- run_severity_check(female_path, female_genes, "Female", extended)
o5b_m <- run_severity_check(male_path, male_genes, "Male", extended)
o5b_all <- rbind(o5b_f, o5b_m)
setorder(o5b_all, p_value)
fwrite(o5b_all, file.path(resdir, "06_tier1_gene_severity_proxy_correlation.csv"))
cat("\nTop Tier-1 gene x severity-proxy correlations (lowest p):\n")
print(head(o5b_all, 10))

cat("\nAll results written to:", resdir, "\n")
cat("Done.\n")
