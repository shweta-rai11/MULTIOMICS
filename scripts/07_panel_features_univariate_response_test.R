#!/usr/bin/env Rscript
## Direct, per-feature test: does each independently-derived RA-DIAGNOSIS
## panel gene/CpG (noMHC consensus panel / diagnostic ML panel; MR/Tier1
## genes excluded) show a univariate association with anti-TNF (EULAR)
## RESPONSE in this cohort, per sex?
##
## This is a lower bar than "survived full-feature sparse multivariate
## selection" (script 06, which found zero overlap) -- a marker can have a
## real marginal response association yet be dropped by an aggressive joint
## sparse model. Logistic regression: response ~ feature + drug, per sex.

suppressMessages({
  library(data.table)
  library(org.Hs.eg.db)
})

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"

panel_genes <- list(
  FEMALE = c("CDC37", "IKZF3", "MED1", "SH2B1", "SMARCC2"),
  MALE   = c("AP4B1", "INPP5B", "MED1", "NCOA5", "PHF19", "SMARCC2", "TAB1")
)
panel_cpgs <- list(
  FEMALE = c("cg21740204","cg10437627","cg26793226","cg15478005","cg12089985","cg08212230",
             "cg00322319","cg02120739","cg19157140","cg25598086","cg20639658","cg18924222"),
  MALE   = c("cg14004673","cg15643574","cg22560837","cg23881902","cg10186232","cg19657380",
             "cg06999776","cg27301343","cg17484629")
)
sym2ens <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys = unique(unlist(panel_genes)),
                                                keytype = "SYMBOL", columns = "ENSEMBL"))

meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))

run_sex <- function(sex_label) {
  sex_code <- substr(sex_label, 1, 1)
  expr <- readRDS(file.path(datadir, sprintf("expression_logCPM_%s.rds", sex_label)))
  meth <- readRDS(file.path(datadir, sprintf("methylation_Mvalue_%s.rds", sex_label)))
  meta_s <- meta[sex == sex_code]
  setorder(meta_s, patient_id)
  meta_s[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]
  meta_s[, drug_encoded := as.integer(factor(drug))]

  ens <- sym2ens[SYMBOL %in% panel_genes[[sex_label]] & !is.na(ENSEMBL)]
  gene_res <- rbindlist(lapply(seq_len(nrow(ens)), function(i) {
    ensg <- ens$ENSEMBL[i]; sym <- ens$SYMBOL[i]
    if (!ensg %in% rownames(expr)) return(NULL)
    x <- expr[ensg, meta_s$patient_id]
    m <- glm(meta_s$response_binary_encoded ~ x + meta_s$drug_encoded, family = binomial())
    co <- summary(m)$coefficients
    data.table(sex = sex_label, feature_type = "Gene", feature = ensg, gene_symbol = sym,
               estimate = co["x", "Estimate"], se = co["x", "Std. Error"], p_value = co["x", "Pr(>|z|)"])
  }))

  cpgs <- intersect(panel_cpgs[[sex_label]], rownames(meth))
  cpg_res <- rbindlist(lapply(cpgs, function(cg) {
    x <- meth[cg, meta_s$patient_id]
    m <- glm(meta_s$response_binary_encoded ~ x + meta_s$drug_encoded, family = binomial())
    co <- summary(m)$coefficients
    data.table(sex = sex_label, feature_type = "CpG", feature = cg, gene_symbol = NA_character_,
               estimate = co["x", "Estimate"], se = co["x", "Std. Error"], p_value = co["x", "Pr(>|z|)"])
  }))

  rbind(gene_res, cpg_res, fill = TRUE)
}

res <- rbindlist(lapply(c("FEMALE", "MALE"), run_sex))
res[, p_fdr := p.adjust(p_value, method = "BH"), by = sex]
setorder(res, p_value)
fwrite(res, file.path(resdir, "diagnosis_panel_univariate_response_association.csv"))

cat("=== Univariate response association, RA-diagnosis-panel features (per sex, drug-adjusted) ===\n")
print(res[, .(sex, feature_type, feature, gene_symbol, estimate, p_value, p_fdr)])
cat(sprintf("\n%d / %d tests nominally significant at p<0.05 (uncorrected); %d survive FDR<0.10\n",
            sum(res$p_value < 0.05), nrow(res), sum(res$p_fdr < 0.10)))
cat("\nDone.\n")
