#!/usr/bin/env Rscript
# Script 16: GO/KEGG/Reactome enrichment on the male-Etanercept
# (statistically supported) and female-Etanercept (exploratory) DIABLO
# panels from script 08/15 -- answers "which pathways" for the follow-up
# study design discussion. Background/universe = all PBMC-expressed genes
# used throughout this chapter (consistent with script 05's genome-wide
# approach), not the whole genome.
#
# HONESTY NOTE: each panel is only 15 genes -- clusterProfiler's
# hypergeometric test has very limited power at this list size. Reporting
# both FDR-significant results (if any) and the top nominal (uncorrected)
# hits for interpretability, exactly as script 05 did for its genome-wide
# null result -- a disappointing enrichment result is reported as such, not
# hidden.

suppressMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(readr)
})

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
cat("\n===== Script 16: pathway enrichment, male/female-Etanercept candidate panels =====\n")

rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
universe_ensembl <- rownames(rna_pbmc$logcpm)
panel <- read_csv("results/tables/Table30_diablo_drugsex_panel.csv", show_col_types = FALSE)

run_enrichment <- function(sex_label, drug_name) {
  genes <- panel %>% filter(sex == sex_label, drug == drug_name, view == "expression") %>% pull(feature)
  cat(sprintf("\n[%s-%s] %d panel genes\n", sex_label, drug_name, length(genes)))

  entrez_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = genes, keytype = "ENSEMBL", columns = "ENTREZID")) %>%
    filter(!is.na(ENTREZID)) %>% distinct(ENSEMBL, .keep_all = TRUE)
  universe_entrez <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = universe_ensembl, keytype = "ENSEMBL", columns = "ENTREZID")) %>%
    filter(!is.na(ENTREZID)) %>% pull(ENTREZID) %>% unique()

  go_res <- tryCatch(enrichGO(gene = entrez_map$ENTREZID, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                                ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
                      error = function(e) NULL)
  kegg_res <- tryCatch(enrichKEGG(gene = entrez_map$ENTREZID, universe = universe_entrez, organism = "hsa",
                                    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)
  reactome_res <- tryCatch(enrichPathway(gene = entrez_map$ENTREZID, universe = universe_entrez, organism = "human",
                                           pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE), error = function(e) NULL)

  fmt <- function(res, source) {
    if (is.null(res) || nrow(res@result) == 0) return(tibble())
    as_tibble(res@result) %>% mutate(sex = sex_label, drug = drug_name, source = source, .before = 1) %>%
      select(sex, drug, source, ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count) %>%
      arrange(pvalue)
  }
  all_res <- bind_rows(fmt(go_res, "GO_BP"), fmt(kegg_res, "KEGG"), fmt(reactome_res, "Reactome"))

  n_sig <- sum(all_res$p.adjust < 0.1, na.rm = TRUE)
  cat(sprintf("      %d/%d ENSEMBL genes mapped to Entrez. %d pathways FDR<0.1. Top nominal hit: %s (p=%.4f)\n",
              nrow(entrez_map), length(genes), n_sig,
              ifelse(nrow(all_res) > 0, all_res$Description[1], "none"), ifelse(nrow(all_res) > 0, all_res$pvalue[1], NA)))
  all_res
}

male_enrich <- run_enrichment("male", "Etanercept")
female_enrich <- run_enrichment("female", "Etanercept")
combined <- bind_rows(male_enrich, female_enrich)

write_csv(combined, "results/tables/Table43_pathway_enrichment_male_female_ETN_panels.csv")

cat("\n=== Top 5 nominal hits per sex (GO_BP/KEGG/Reactome combined, uncorrected p) ===\n")
cat("\n[Male-Etanercept]\n"); print(male_enrich %>% arrange(pvalue) %>% slice_head(n = 5) %>% select(source, Description, pvalue, p.adjust, geneID), n = Inf, width = Inf)
cat("\n[Female-Etanercept]\n"); print(female_enrich %>% arrange(pvalue) %>% slice_head(n = 5) %>% select(source, Description, pvalue, p.adjust, geneID), n = Inf, width = Inf)

cat("\nOutputs: results/tables/Table43_pathway_enrichment_male_female_ETN_panels.csv\n")
cat("=== Script 16 (pathway enrichment) complete ===\n")
