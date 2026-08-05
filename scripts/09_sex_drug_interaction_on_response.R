#!/usr/bin/env Rscript
## Is the sex-specific pattern found so far (panel discriminates DRUG TYPE
## in females, p=0.033; no panel discriminates RESPONSE in either sex)
## general to anti-TNF as a class, or specific to one drug (Ada/Etn)?
##
## Two tests, both on RESPONSE as outcome, using ALL 79 patients (both
## sexes) so the interaction terms have full power:
##  1. Population-level: response ~ drug * sex  (no feature) -- does drug
##     choice's effect on response depend on sex, independent of the omic
##     panel altogether?
##  2. Feature-level: for every panel gene/CpG (union of both sex panels,
##     each feature's value pulled for ALL 79 patients, not just its own
##     sex's subset), response ~ feature * drug * sex -- extract the
##     3-way feature:drug:sex term. A significant 3-way term means that
##     feature's response-association is BOTH drug-specific AND
##     sex-specific (not a general anti-TNF-class effect). A significant
##     feature:sex term (dropping drug) but null 3-way means sex-specific
##     but drug-general. Power is limited (smallest cell ~10 patients:
##     male x Ada), so this is reported as exploratory.

suppressMessages({
  library(data.table)
  library(org.Hs.eg.db)
})

rawdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data/raw"
datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
resdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"

meta <- fread(file.path(datadir, "patient_clinical_metadata.csv"), colClasses = c(patient_id = "character"))
meta[, drug_encoded := fifelse(drug == "Etn", 1L, 0L)]
meta[, sex_encoded  := fifelse(sex == "F", 1L, 0L)]
meta[, response_binary_encoded := fifelse(response_binary == "Responder", 1L, 0L)]

## ---------------------------------------------------------------------
## 1. Population-level: does drug's effect on response depend on sex?
## ---------------------------------------------------------------------
m_pop <- glm(response_binary_encoded ~ drug_encoded * sex_encoded, data = meta, family = binomial())
co_pop <- summary(m_pop)$coefficients
cat("=== Population-level: response ~ drug * sex (n=", nrow(meta), ") ===\n")
print(co_pop)
pop_interaction_p <- co_pop["drug_encoded:sex_encoded", "Pr(>|z|)"]
cat(sprintf("\ndrug x sex interaction on RESPONSE: p = %.4f\n\n", pop_interaction_p))

## response rate by drug x sex, descriptive
desc <- meta[, .(n = .N, responder_rate = round(mean(response_binary == "Responder"), 3)), by = .(sex, drug)]
setorder(desc, sex, drug)
cat("Responder rate by sex x drug:\n"); print(desc)
fwrite(desc, file.path(resdir, "response_rate_by_sex_drug.csv"))

## ---------------------------------------------------------------------
## 2. Feature-level: pull panel features for ALL 79 patients, fit 3-way
## ---------------------------------------------------------------------
paneldir <- file.path(datadir, "panels")
read_panel <- function(f) readLines(file.path(paneldir, f))
all_genes <- unique(c(read_panel("tx_panel_female.txt"), read_panel("tx_panel_male.txt")))
all_cpgs  <- unique(c(read_panel("meth_panel_female.txt"), read_panel("meth_panel_male.txt")))

## expression: pull all panel genes for ALL patients from raw PBMC counts
suppressMessages(library(edgeR))
sym2ens <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys = all_genes, keytype = "SYMBOL", columns = "ENSEMBL"))
sym2ens <- sym2ens[!is.na(ENSEMBL)]
pbmc <- fread(file.path(rawdir, "PBMC_counts.csv")); setnames(pbmc, 1, "ensembl")
titles <- setdiff(names(pbmc), "ensembl")
pid_rna <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", titles)))
sub_pbmc <- pbmc[ensembl %in% sym2ens$ENSEMBL]
expr_mat <- as.matrix(sub_pbmc[, ..titles]); rownames(expr_mat) <- sub_pbmc$ensembl; colnames(expr_mat) <- pid_rna
expr_mat <- expr_mat[, intersect(meta$patient_id, colnames(expr_mat))]
dge <- DGEList(counts = round(expr_mat)); dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 1)
rownames(logcpm) <- sym2ens$SYMBOL[match(rownames(logcpm), sym2ens$ENSEMBL)]

## methylation: re-grep the union CpG set across all patients
pattern_file <- tempfile()
writeLines(paste0('^"', all_cpgs, '"\t'), pattern_file)
meth_gz <- file.path(rawdir, "GSE138653_series_matrix.txt.gz")
header_line <- system(paste("gzcat", shQuote(meth_gz), "| sed -n '79p'"), intern = TRUE)
extracted <- system(paste("gzcat", shQuote(meth_gz), "| grep -E -f", shQuote(pattern_file)), intern = TRUE)
meth_raw <- fread(text = c(header_line, extracted)); setnames(meth_raw, 1, "cpg_id")
meth_raw[, cpg_id := gsub('"', "", cpg_id)]
gsm_cols <- setdiff(names(meth_raw), "cpg_id")
meth_mat <- as.matrix(meth_raw[, ..gsm_cols]); rownames(meth_mat) <- meth_raw$cpg_id
meth_meta_lines <- readLines(file.path(rawdir, "GSE138653_header.txt"))
get_row <- function(lines, tag) { ln <- grep(paste0("^", tag, "\t"), lines, value = TRUE)[1]; gsub('^"|"$', "", strsplit(ln, "\t")[[1]][-1]) }
gsm_to_pid <- setNames(sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", get_row(meth_meta_lines, "!Sample_title")))),
                        get_row(meth_meta_lines, "!Sample_geo_accession"))
colnames(meth_mat) <- gsm_to_pid[colnames(meth_mat)]
meth_mat <- meth_mat[, intersect(meta$patient_id, colnames(meth_mat))]
beta_clipped <- pmin(pmax(meth_mat, 0.001), 0.999)
mval_mat <- log2(beta_clipped / (1 - beta_clipped))

cat("\nPooled feature extraction: ", nrow(logcpm), "/", length(all_genes), "genes,",
    nrow(mval_mat), "/", length(all_cpgs), "CpGs, across", ncol(logcpm), "patients\n\n")

meta_ord <- meta[patient_id %in% intersect(colnames(logcpm), colnames(mval_mat))]
setorder(meta_ord, patient_id)
logcpm <- logcpm[, meta_ord$patient_id]; mval_mat <- mval_mat[, meta_ord$patient_id]

run_3way <- function(feat, mat, block) {
  x <- mat[feat, ]
  d <- data.table(y = meta_ord$response_binary_encoded, x = x,
                   drug = meta_ord$drug_encoded, sex = meta_ord$sex_encoded)
  m <- tryCatch(glm(y ~ x * drug * sex, data = d, family = binomial()), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  co <- summary(m)$coefficients
  get_p <- function(term) if (term %in% rownames(co)) co[term, "Pr(>|z|)"] else NA_real_
  get_e <- function(term) if (term %in% rownames(co)) co[term, "Estimate"] else NA_real_
  data.table(block = block, feature = feat,
             p_feature_x_sex = get_p("x:sex"), est_feature_x_sex = get_e("x:sex"),
             p_feature_x_drug = get_p("x:drug"), est_feature_x_drug = get_e("x:drug"),
             p_feature_x_drug_x_sex = get_p("x:drug:sex"), est_feature_x_drug_x_sex = get_e("x:drug:sex"))
}
res_genes <- rbindlist(lapply(rownames(logcpm), run_3way, mat = logcpm, block = "expression"), fill = TRUE)
res_cpgs  <- rbindlist(lapply(rownames(mval_mat), run_3way, mat = mval_mat, block = "methylation"), fill = TRUE)
res_all <- rbind(res_genes, res_cpgs, fill = TRUE)
res_all[, p_feature_x_sex_fdr := p.adjust(p_feature_x_sex, method = "BH")]
res_all[, p_feature_x_drug_x_sex_fdr := p.adjust(p_feature_x_drug_x_sex, method = "BH")]
setorder(res_all, p_feature_x_drug_x_sex)
fwrite(res_all, file.path(resdir, "panel_feature_drug_sex_3way_interaction.csv"))

cat("=== Feature-level drug x sex interaction on RESPONSE (n=", nrow(meta_ord), "pooled) ===\n")
cat("Top 10 by 3-way feature:drug:sex p-value:\n")
print(head(res_all[, .(block, feature, p_feature_x_sex, p_feature_x_drug, p_feature_x_drug_x_sex, p_feature_x_drug_x_sex_fdr)], 10))
cat(sprintf("\n3-way (feature:drug:sex) nominal p<0.05: %d/%d | FDR<0.10: %d\n",
            sum(res_all$p_feature_x_drug_x_sex < 0.05, na.rm = TRUE), nrow(res_all),
            sum(res_all$p_feature_x_drug_x_sex_fdr < 0.10, na.rm = TRUE)))
cat(sprintf("feature:sex (drug-general) nominal p<0.05: %d/%d | FDR<0.10: %d\n",
            sum(res_all$p_feature_x_sex < 0.05, na.rm = TRUE), nrow(res_all),
            sum(res_all$p_feature_x_sex_fdr < 0.10, na.rm = TRUE)))
cat("\nDone.\n")
