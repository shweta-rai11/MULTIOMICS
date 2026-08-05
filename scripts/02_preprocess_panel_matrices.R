#!/usr/bin/env Rscript
## Preprocess the LASSO+Boruta candidate-panel matrices: TMM-normalized
## log2-CPM for expression, M-value transform for methylation beta values.
## No additional feature filtering -- the panel is already small and
## pre-selected (not a search space), so there's nothing to QC-filter away.

suppressMessages({
  library(data.table)
  library(edgeR)
})

datadir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"

for (s in c("FEMALE", "MALE")) {
  expr <- readRDS(file.path(datadir, sprintf("expression_panel_%s.rds", s)))   ## genes x patients (raw counts)
  meth <- readRDS(file.path(datadir, sprintf("methylation_panel_%s.rds", s))) ## CpGs x patients (beta)

  ## TMM + log2-CPM. Library size factors are computed from this SAME small
  ## panel (not the whole transcriptome) since that's all we extracted --
  ## acceptable here because the panel-level analysis only cares about
  ## relative differences across patients within these genes, not absolute
  ## expression; this mirrors treating the panel as a fixed candidate assay.
  dge <- DGEList(counts = round(expr))
  dge <- calcNormFactors(dge, method = "TMM")
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)

  beta_clipped <- pmin(pmax(meth, 0.001), 0.999)
  mval <- log2(beta_clipped / (1 - beta_clipped))

  saveRDS(logcpm, file.path(datadir, sprintf("expression_panel_logCPM_%s.rds", s)))
  saveRDS(mval,   file.path(datadir, sprintf("methylation_panel_Mvalue_%s.rds", s)))
  saveRDS(meth,   file.path(datadir, sprintf("methylation_panel_beta_%s.rds", s)))

  cat(sprintf("%s: %d genes x %d patients (logCPM) | %d CpGs x %d patients (M-value)\n",
              s, nrow(logcpm), ncol(logcpm), nrow(mval), ncol(mval)))
}
cat("Done.\n")
