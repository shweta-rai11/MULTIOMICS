#!/usr/bin/env Rscript
## Formal feature x sex interaction test on genes/CpGs present in BOTH the
## male and female LASSO+Boruta candidate panels (15 shared genes, 1 shared
## CpG -- unlike the full-genome run, this panel has real overlap by
## construction, so this test is actually informative here).

suppressMessages(library(data.table))

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"
paneldir <- file.path(datadir, "panels")

## single source of truth in data/panels/, see data/panels/README.md
read_panel <- function(f) readLines(file.path(paneldir, f))
tx_genes <- list(FEMALE = read_panel("tx_panel_female.txt"), MALE = read_panel("tx_panel_male.txt"))
meth_cpgs <- list(FEMALE = read_panel("meth_panel_female.txt"), MALE = read_panel("meth_panel_male.txt"))
shared_genes <- intersect(tx_genes$FEMALE, tx_genes$MALE)
shared_cpgs  <- intersect(meth_cpgs$FEMALE, meth_cpgs$MALE)
cat("Shared genes (", length(shared_genes), "):", paste(shared_genes, collapse = ", "), "\n")
cat("Shared CpGs (", length(shared_cpgs), "):", paste(shared_cpgs, collapse = ", "), "\n")

expr_f <- readRDS(file.path(datadir, "expression_panel_logCPM_FEMALE.rds"))
expr_m <- readRDS(file.path(datadir, "expression_panel_logCPM_MALE.rds"))
meth_f <- readRDS(file.path(datadir, "methylation_panel_Mvalue_FEMALE.rds"))
meth_m <- readRDS(file.path(datadir, "methylation_panel_Mvalue_MALE.rds"))
meta   <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))

build_long <- function(mat_f, mat_m, feats) {
  feats <- intersect(feats, rownames(mat_f))
  dt_f <- as.data.table(t(mat_f[feats, , drop = FALSE]), keep.rownames = "patient_id")
  dt_m <- as.data.table(t(mat_m[feats, , drop = FALSE]), keep.rownames = "patient_id")
  rbind(dt_f, dt_m)
}
gene_wide <- if (length(shared_genes)) build_long(expr_f, expr_m, shared_genes) else NULL
cpg_wide  <- if (length(shared_cpgs))  build_long(meth_f, meth_m, shared_cpgs)  else NULL

pooled <- meta[, .(patient_id, sex, drug, response_binary)]
if (!is.null(gene_wide)) pooled <- merge(pooled, gene_wide, by = "patient_id")
if (!is.null(cpg_wide))  pooled <- merge(pooled, cpg_wide,  by = "patient_id")
pooled[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]
pooled[, sex_encoded  := fifelse(sex == "F", 1L, 0L)]
pooled[, drug_encoded := as.integer(factor(drug))]

all_shared <- c(shared_genes, shared_cpgs)
interaction_test <- rbindlist(lapply(all_shared, function(feat) {
  form <- as.formula(sprintf("response_binary_encoded ~ `%s` * sex_encoded + drug_encoded", feat))
  m <- tryCatch(glm(form, data = pooled, family = binomial()), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  co <- summary(m)$coefficients
  int_row <- grep(":", rownames(co), value = TRUE)
  if (!length(int_row)) return(NULL)
  data.table(feature = feat, feature_type = if (feat %in% shared_genes) "Gene" else "CpG",
             interaction_term = int_row, estimate = co[int_row, "Estimate"], p_value = co[int_row, "Pr(>|z|)"])
}), fill = TRUE)
interaction_test[, p_fdr := p.adjust(p_value, method = "BH")]
setorder(interaction_test, p_value)
fwrite(interaction_test, file.path(resdir, "panel_sex_interaction_shared_features.csv"))

cat("\n=== Feature x Sex interaction test (", nrow(interaction_test), "shared features ) ===\n")
print(interaction_test)
cat(sprintf("\n%d / %d shared features show a significant feature x sex interaction (p<0.05); %d survive FDR<0.10\n",
            sum(interaction_test$p_value < 0.05), nrow(interaction_test), sum(interaction_test$p_fdr < 0.10)))
cat("Done.\n")
