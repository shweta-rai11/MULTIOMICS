# Phase 2c (spec section 7): map QC-passing CpGs to genes/regions and build
# the four feature-representation levels. Uses the EPIC manifest annotation
# (UCSC_RefGene_Name / UCSC_RefGene_Group, Relation_to_Island) already loaded
# in Phase 2b (data/processed/methylation_qc.rds).
#
# Level 1: CpG-level beta/M matrix (already produced by script 17).
# Level 2: Promoter-level per gene -- mean M-value across TSS200 + TSS1500 +
#   5'UTR + 1stExon CpGs only (the biologically meaningful promoter/TSS set),
#   NOT an arbitrary average of every CpG mapped to the gene.
# Level 3: Gene-level summary -- mean M-value across ALL CpGs annotated to
#   the gene regardless of region, kept separately for comparison against
#   Level 2 (per spec section 7's explicit instruction not to conflate them).
# Level 4: Region-level -- CpG-island-relation-stratified summary per gene
#   (Island-only promoter CpGs vs Shore vs OpenSea), the most granular
#   biologically interpretable regional signal.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(matrixStats)
})

set.seed(1)
qc <- readRDS("data/processed/methylation_qc.rds")
mval <- qc$mval          # CpG x patient
ann  <- qc$annotation     # aligned to same CpG order as mval's rows... verify below
stopifnot(identical(rownames(mval), rownames(ann)))

# --- parse the semicolon-delimited parallel gene-name / gene-region lists --
# each row can annotate to multiple transcripts of possibly multiple genes;
# expand to one (CpG, gene, region) row per transcript annotation.
cat("Expanding CpG -> gene/region annotations (semicolon-delimited parallel lists)...\n")
expand_annotation <- function(ann) {
  genes  <- str_split(ann$UCSC_RefGene_Name, ";")
  groups <- str_split(ann$UCSC_RefGene_Group, ";")
  cpg_id <- rownames(ann)
  island <- ann$Relation_to_Island

  n <- lengths(genes)
  keep <- n > 0
  tibble(
    cpg = rep(cpg_id[keep], n[keep]),
    gene = unlist(genes[keep]),
    region = unlist(groups[keep]),
    island_rel = rep(island[keep], n[keep])
  ) %>%
    filter(gene != "") %>%
    distinct(cpg, gene, region, island_rel)
}
cpg_gene <- expand_annotation(ann)
cat("CpG-gene-region rows:", nrow(cpg_gene), "| unique genes:", n_distinct(cpg_gene$gene),
    "| unique CpGs with >=1 gene annotation:", n_distinct(cpg_gene$cpg), "\n")

promoter_regions <- c("TSS200", "TSS1500", "5'UTR", "1stExon")

# --- Level 2: promoter-level gene summary -----------------------------------
cat("\nBuilding Level 2 (promoter-level) gene summary...\n")
promoter_cpgs <- cpg_gene %>% filter(region %in% promoter_regions) %>% distinct(cpg, gene)
genes_with_promoter <- promoter_cpgs %>% count(gene, name = "n_promoter_cpgs")

promoter_matrix <- function() {
  gene_list <- unique(promoter_cpgs$gene)
  out <- matrix(NA_real_, nrow = length(gene_list), ncol = ncol(mval),
                dimnames = list(gene_list, colnames(mval)))
  split_cpgs <- split(promoter_cpgs$cpg, promoter_cpgs$gene)
  for (g in gene_list) {
    cpgs <- intersect(split_cpgs[[g]], rownames(mval))
    if (length(cpgs) == 0) next
    out[g, ] <- if (length(cpgs) == 1) mval[cpgs, ] else colMeans(mval[cpgs, , drop = FALSE], na.rm = TRUE)
  }
  out
}
promoter_mval <- promoter_matrix()
cat("Promoter-level gene x patient matrix:", nrow(promoter_mval), "genes\n")

# --- Level 3: gene-level (ALL CpGs regardless of region) --------------------
cat("\nBuilding Level 3 (gene-level, all CpGs) summary...\n")
all_gene_cpgs <- cpg_gene %>% distinct(cpg, gene)
gene_matrix <- function() {
  gene_list <- unique(all_gene_cpgs$gene)
  out <- matrix(NA_real_, nrow = length(gene_list), ncol = ncol(mval),
                dimnames = list(gene_list, colnames(mval)))
  split_cpgs <- split(all_gene_cpgs$cpg, all_gene_cpgs$gene)
  for (g in gene_list) {
    cpgs <- intersect(split_cpgs[[g]], rownames(mval))
    if (length(cpgs) == 0) next
    out[g, ] <- if (length(cpgs) == 1) mval[cpgs, ] else colMeans(mval[cpgs, , drop = FALSE], na.rm = TRUE)
  }
  out
}
gene_mval_all <- gene_matrix()
cat("Gene-level (all-CpG) matrix:", nrow(gene_mval_all), "genes\n")

# --- Level 4: region-stratified (Island-relation x gene) --------------------
cat("\nBuilding Level 4 (CpG-island-relation-stratified) summary for promoter CpGs...\n")
promoter_island <- cpg_gene %>% filter(region %in% promoter_regions) %>% distinct(cpg, gene, island_rel)
region_matrix <- function(island_filter) {
  sub <- promoter_island %>% filter(island_rel == island_filter)
  gene_list <- unique(sub$gene)
  if (length(gene_list) == 0) return(NULL)
  out <- matrix(NA_real_, nrow = length(gene_list), ncol = ncol(mval),
                dimnames = list(gene_list, colnames(mval)))
  split_cpgs <- split(sub$cpg, sub$gene)
  for (g in gene_list) {
    cpgs <- intersect(split_cpgs[[g]], rownames(mval))
    if (length(cpgs) == 0) next
    out[g, ] <- if (length(cpgs) == 1) mval[cpgs, ] else colMeans(mval[cpgs, , drop = FALSE], na.rm = TRUE)
  }
  out
}
promoter_island_mval <- region_matrix("Island")
cat("Promoter-Island-only gene matrix:", nrow(promoter_island_mval), "genes\n")

# --- save all levels ---------------------------------------------------------
dir.create("data/processed", showWarnings = FALSE)
saveRDS(list(
  level1_cpg = mval,
  level2_promoter_gene = promoter_mval,
  level3_gene_all = gene_mval_all,
  level4_promoter_island_gene = promoter_island_mval,
  cpg_gene_annotation = cpg_gene
), "data/processed/methylation_gene_levels.rds")

write.csv(t(promoter_mval), "data/processed/methylation_Mvalue_promoter_gene_patient_by_gene.csv")
write.csv(t(gene_mval_all), "data/processed/methylation_Mvalue_allCpG_gene_patient_by_gene.csv")

summary_tbl <- tibble(
  level = c("Level 1: CpG", "Level 2: Promoter-gene", "Level 3: Gene (all CpG)", "Level 4: Promoter-Island-gene"),
  n_features = c(nrow(mval), nrow(promoter_mval), nrow(gene_mval_all), nrow(promoter_island_mval))
)
write_csv(summary_tbl, "results/tables/Methylation_feature_levels_summary.csv")
print(summary_tbl)

cat("\n=== Phase 2c (methylation gene/region annotation) complete ===\n")
