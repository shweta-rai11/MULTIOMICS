#!/usr/bin/env Rscript
## Formal test of whether the predictive relationship between the omic
## signature and EULAR response differs by sex.
##
## The sparse DIABLO models (script 03) are fit separately per sex (features
## are allowed to differ), so their BER/permutation p-values are only a
## descriptive side-by-side comparison. This script adds the formal test:
## for every gene/CpG that the FULL-FEATURE search independently selected
## in BOTH the male and female models, fit a pooled logistic regression
##   response ~ feature * sex + drug
## and test the feature x sex interaction term -- a significant interaction
## is direct evidence the feature-response relationship itself differs
## between male and female patients (not just that the two sex-specific
## models differ in overall fit).

suppressMessages(library(data.table))

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"

res_f <- readRDS(file.path(resdir, "diablo_full_FEMALE_fit.rds"))
res_m <- readRDS(file.path(resdir, "diablo_full_MALE_fit.rds"))

sel_f <- res_f$loadings[comp1 != 0 | comp2 != 0, .(feature, block)]
sel_m <- res_m$loadings[comp1 != 0 | comp2 != 0, .(feature, block)]
shared <- merge(sel_f, sel_m, by = c("feature", "block"))
cat("Female-selected features:", nrow(sel_f), "| Male-selected features:", nrow(sel_m),
    "| Shared (selected in BOTH sex models):", nrow(shared), "\n")

if (nrow(shared) == 0) {
  cat("\nNo features were independently selected by both sex-specific sparse models --\n")
  cat("this is itself informative: it means the full-feature search converged on\n")
  cat("largely NON-OVERLAPPING signatures per sex, i.e. sex-specific predictive\n")
  cat("architecture at the feature-selection level, not just at the coefficient level.\n")
  fwrite(data.table(feature = character(), feature_type = character(),
                     interaction_term = character(), estimate = numeric(), p_value = numeric()),
         file.path(resdir, "diablo_full_sex_interaction_shared_features.csv"))
  fwrite(shared, file.path(resdir, "diablo_full_shared_selected_features.csv"))
  quit(save = "no")
}
fwrite(shared, file.path(resdir, "diablo_full_shared_selected_features.csv"))

## pull RAW (non-drug-residualized) processed values for the pooled model --
## drug is entered as an explicit covariate in the formula instead
expr_f <- readRDS(file.path(datadir, "expression_logCPM_FEMALE.rds"))
expr_m <- readRDS(file.path(datadir, "expression_logCPM_MALE.rds"))
meth_f <- readRDS(file.path(datadir, "methylation_Mvalue_FEMALE.rds"))
meth_m <- readRDS(file.path(datadir, "methylation_Mvalue_MALE.rds"))
meta   <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))

build_long <- function(mat_f, mat_m, feats) {
  feats <- intersect(feats, rownames(mat_f))
  dt_f <- as.data.table(t(mat_f[feats, , drop = FALSE]), keep.rownames = "patient_id")
  dt_m <- as.data.table(t(mat_m[feats, , drop = FALSE]), keep.rownames = "patient_id")
  rbind(dt_f, dt_m)
}

gene_feats <- shared[block == "expression", feature]
cpg_feats  <- shared[block == "methylation", feature]
gene_wide <- if (length(gene_feats)) build_long(expr_f, expr_m, gene_feats) else NULL
cpg_wide  <- if (length(cpg_feats))  build_long(meth_f, meth_m, cpg_feats)  else NULL

pooled <- meta[, .(patient_id, sex, drug, response_binary)]
if (!is.null(gene_wide)) pooled <- merge(pooled, gene_wide, by = "patient_id")
if (!is.null(cpg_wide))  pooled <- merge(pooled, cpg_wide,  by = "patient_id")
pooled[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]
pooled[, sex_encoded  := fifelse(sex == "F", 1L, 0L)]
pooled[, drug_encoded := as.integer(factor(drug))]

interaction_test <- rbindlist(lapply(shared$feature, function(feat) {
  form <- as.formula(sprintf("response_binary_encoded ~ `%s` * sex_encoded + drug_encoded", feat))
  m <- tryCatch(glm(form, data = pooled, family = binomial()), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  co <- summary(m)$coefficients
  int_row <- grep(":", rownames(co), value = TRUE)
  if (!length(int_row)) return(NULL)
  data.table(
    feature = feat,
    feature_type = if (feat %in% gene_feats) "Gene" else "CpG",
    interaction_term = int_row,
    estimate = co[int_row, "Estimate"],
    p_value = co[int_row, "Pr(>|z|)"]
  )
}), fill = TRUE)
setorder(interaction_test, p_value)
fwrite(interaction_test, file.path(resdir, "diablo_full_sex_interaction_shared_features.csv"))

cat("\n=== Feature x Sex interaction test (", nrow(interaction_test), "shared features ) ===\n")
print(interaction_test)
n_sig <- sum(interaction_test$p_value < 0.05, na.rm = TRUE)
cat(sprintf("\n%d / %d shared features show a significant feature x sex interaction (p<0.05)\n",
            n_sig, nrow(interaction_test)))
cat("Done.\n")
