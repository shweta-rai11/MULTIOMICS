# Phase 9a (spec section 27): GO/KEGG/Reactome pathway enrichment on the
# genes with a significant methylation<->expression relationship (Phase 4,
# Table 5, FDR<0.05) -- the strongest mechanistically-grounded gene set
# produced so far (concordant cross-omic signal, not just single-omics
# significance). Re-run once Phase 9b's consensus gene list is finalized
# to additionally enrich that set specifically.

suppressMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(readr)
  library(ggplot2)
})
dir.create("results/tables", showWarnings = FALSE)
dir.create("results/figures", showWarnings = FALSE)

table5 <- read_csv("results/tables/Table5_methylation_expression_associations.csv", show_col_types = FALSE)
sig_genes <- table5 %>% filter(fdr < 0.05) %>% pull(gene) %>% unique()
cat("Enrichment gene set: genes with significant methylation<->expression relationship, n =", length(sig_genes), "\n")

entrez <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = sig_genes, keytype = "SYMBOL", columns = "ENTREZID")) %>%
  filter(!is.na(ENTREZID)) %>% pull(ENTREZID) %>% unique()
universe_genes <- rownames(readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm)
universe_entrez <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = universe_genes, keytype = "ENSEMBL", columns = "ENTREZID")) %>%
  filter(!is.na(ENTREZID)) %>% pull(ENTREZID) %>% unique()

cat("Running GO (BP) enrichment...\n")
go_res <- tryCatch(enrichGO(gene = entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                             ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE),
                    error = function(e) { cat("  GO enrichment failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(go_res) && nrow(go_res@result) > 0) {
  write_csv(go_res@result, "results/tables/PathwayEnrichment_GO_BP.csv")
  tryCatch({ p <- dotplot(go_res, showCategory = 15) + ggtitle("GO Biological Process enrichment")
    ggsave("results/figures/PathwayEnrichment_GO_BP.png", p, width = 8, height = 7, dpi = 150) }, error = function(e) NULL)
  cat("  ", nrow(go_res@result), "significant GO BP terms\n")
} else cat("  no significant GO BP terms\n")

cat("Running KEGG enrichment...\n")
kegg_res <- tryCatch(enrichKEGG(gene = entrez, universe = universe_entrez, organism = "hsa",
                                 pAdjustMethod = "BH", pvalueCutoff = 0.05),
                      error = function(e) { cat("  KEGG enrichment failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(kegg_res) && nrow(kegg_res@result) > 0) {
  write_csv(kegg_res@result, "results/tables/PathwayEnrichment_KEGG.csv")
  cat("  ", nrow(kegg_res@result), "significant KEGG pathways\n")
} else cat("  no significant KEGG pathways\n")

cat("Running Reactome enrichment...\n")
reactome_res <- tryCatch(enrichPathway(gene = entrez, universe = universe_entrez, organism = "human",
                                        pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE),
                          error = function(e) { cat("  Reactome enrichment failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(reactome_res) && nrow(reactome_res@result) > 0) {
  write_csv(reactome_res@result, "results/tables/PathwayEnrichment_Reactome.csv")
  cat("  ", nrow(reactome_res@result), "significant Reactome pathways\n")
} else cat("  no significant Reactome pathways\n")

# RA / immune-specific pathway check: does the significant set overlap
# curated TNF-signaling / RA-relevant terms if present in GO/KEGG/Reactome results?
immune_kw <- c("immune", "TNF", "cytokine", "T cell", "leukocyte", "interferon", "NF-kappaB", "inflammat")
flag_immune <- function(df, col) {
  if (is.null(df) || nrow(df) == 0) return(tibble())
  df %>% filter(grepl(paste(immune_kw, collapse = "|"), .data[[col]], ignore.case = TRUE))
}
immune_go <- flag_immune(if (!is.null(go_res)) go_res@result else NULL, "Description")
cat("\nImmune/TNF/inflammation-related GO BP terms among significant results:", nrow(immune_go), "\n")
if (nrow(immune_go) > 0) print(immune_go %>% select(Description, p.adjust) %>% head(15))

cat("\n=== Phase 9a (pathway enrichment) complete ===\n")
