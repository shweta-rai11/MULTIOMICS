#!/usr/bin/env Rscript
## Cross-check: do the genes/CpGs the full-feature sparse DIABLO model
## independently selected (predicting anti-TNF RESPONSE, this cohort) overlap
## with the ML-selected RA-DIAGNOSIS panels from the transcriptomics/
## methylomics chapters (noMHC consensus panel / diagnostic panel;
## MR/Tier1 causal-convergence genes excluded on purpose)?
##
## These panels were derived independently: different cohorts (GSE93272/
## GSE110169 for expression, GSE42861 for methylation), different outcome
## (RA-vs-control, not treatment response), different patients (no overlap
## with this 79-patient GSE138653/GSE138746 response cohort). So overlap
## here is a genuine convergence signal, not circularity -- a feature that
## independently marks RA diagnosis in other cohorts AND falls out of a
## response-predictive search in THIS cohort is a stronger sex-stratified
## biomarker candidate than either signal alone.

suppressMessages({
  library(data.table)
  library(org.Hs.eg.db)
})

resdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results"

## ML-only (non-MR/Tier1) diagnosis-panel genes and CpGs, per sex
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

## map panel gene SYMBOLs -> ENSEMBL (to match this cohort's expression rownames)
all_symbols <- unique(unlist(panel_genes))
sym2ens <- AnnotationDbi::select(org.Hs.eg.db, keys = all_symbols, keytype = "SYMBOL", columns = "ENSEMBL")
sym2ens <- as.data.table(sym2ens)
cat("Symbol -> Ensembl mapping:\n"); print(sym2ens)

loadings <- fread(file.path(resdir, "diablo_full_signature_loadings.csv"))
selected <- loadings[comp1 != 0 | comp2 != 0]

overlap_all <- rbindlist(lapply(c("FEMALE", "MALE"), function(s) {
  sel_s <- selected[sex == s]
  ens_ids <- sym2ens[SYMBOL %in% panel_genes[[s]], ENSEMBL]
  ens_ids <- ens_ids[!is.na(ens_ids)]

  gene_hits <- sel_s[block == "expression" & feature %in% ens_ids]
  if (nrow(gene_hits)) gene_hits <- merge(gene_hits, sym2ens, by.x = "feature", by.y = "ENSEMBL", all.x = TRUE)
  cpg_hits  <- sel_s[block == "methylation" & feature %in% panel_cpgs[[s]]]

  cat(sprintf("\n[%s] response-model selected %d genes (of %d panel genes tested) and %d CpGs (of %d panel CpGs tested)\n",
              s, nrow(gene_hits), length(panel_genes[[s]]), nrow(cpg_hits), length(panel_cpgs[[s]])))

  rbindlist(list(
    if (nrow(gene_hits)) gene_hits[, .(sex = s, block, feature, gene_symbol = SYMBOL, comp1, comp2)] else NULL,
    if (nrow(cpg_hits))  cpg_hits[,  .(sex = s, block, feature, gene_symbol = NA_character_, comp1, comp2)] else NULL
  ), fill = TRUE)
}))

if (nrow(overlap_all) > 0) {
  overlap_all[, absload := abs(comp1)]
  setorder(overlap_all, -absload)
}
fwrite(overlap_all, file.path(resdir, "diablo_full_overlap_with_diagnosis_panels.csv"))

cat("\n=== FULL OVERLAP TABLE (panel feature independently re-selected by the response model) ===\n")
if (nrow(overlap_all) > 0) {
  print(overlap_all[, .(sex, block, feature, gene_symbol, comp1, comp2)])
} else {
  cat("(empty -- no panel gene/CpG was selected by the response model in either sex)\n")
}

cat("\n=== Panel genes/CpGs tested but NOT selected by the response model ===\n")
for (s in c("FEMALE", "MALE")) {
  ens_ids <- sym2ens[SYMBOL %in% panel_genes[[s]], ENSEMBL]
  hit_genes <- if (nrow(overlap_all)) overlap_all[sex == s & block == "expression", gene_symbol] else character(0)
  hit_cpgs  <- if (nrow(overlap_all)) overlap_all[sex == s & block == "methylation", feature] else character(0)
  cat(sprintf("[%s] genes not selected: %s\n", s, paste(setdiff(panel_genes[[s]], hit_genes), collapse = ", ")))
  cat(sprintf("[%s] CpGs not selected: %s\n", s, paste(setdiff(panel_cpgs[[s]], hit_cpgs), collapse = ", ")))
}
cat("\nDone.\n")
