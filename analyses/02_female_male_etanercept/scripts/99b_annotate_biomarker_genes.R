#!/usr/bin/env Rscript
# Script 99b: Annotate every gene/CpG list this analysis folder produced
# with a human-readable gene symbol -- the DIABLO panel (Table30, ensembl
# IDs + bare CpGs, no symbols) and the joint-SNF NMI biomarker rankings
# (Table_SNFjoint_biomarker_ranking_*, expression already has symbols,
# methylation does not) -- so every table in results/tables/ that lists a
# feature also lists its gene. Purely a reporting step -- annotates
# existing results, computes nothing new. Run AFTER 08 and 99 (needs
# Table30_diablo_panel_etanercept.csv) and 07c (needs the NMI tables).

suppressMessages({
  # org.Hs.eg.db/AnnotationDbi first -- see script 07c/05 for why (they
  # mask dplyr's select()/rename() if loaded after).
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(readr)
})

out_tab <- "analyses/02_female_male_etanercept/results/tables"
TOP_BIOMARKERS <- 25  # matches script 07c's TOP_BIOMARKERS -- top-N-by-NMI cutoff used for the joint-SNF biomarker shortlist

cat("\n===== Script 99b: Annotate biomarker gene/CpG lists =====\n")

ensembl_to_symbol <- function(ids) {
  suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = "SYMBOL")
  ) %>% distinct(ENSEMBL, .keep_all = TRUE)
}

## CpG -> gene/region annotation, same source as script 05's Table4b
## (analyses/data_preparation/scripts/04_methylation_cpg_annotation.R).
## ~15% of CpGs (126,340/847,084) carry more than one annotation row --
## same CpG, same gene, but a different transcript feature (e.g. one row
## "1stExon", another "5'UTR" for the same gene). A naive left_join
## against the raw table is a many-to-many join and silently duplicates
## every biomarker row that hits one of these CpGs. Collapse to one row
## per CpG first, joining multiple genes/regions with ";" in the rare case
## they really do differ.
cpg_ann <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv", show_col_types = FALSE) %>%
  group_by(CpG) %>%
  summarise(Gene = paste(sort(unique(na.omit(Gene))), collapse = ";"),
            Region = paste(sort(unique(na.omit(Region))), collapse = ";"),
            Island = first(Island), Chromosome = first(Chromosome), .groups = "drop") %>%
  mutate(Gene = na_if(Gene, ""), Region = na_if(Region, ""))

## ---------------------------------------------------------------------
## 1. DIABLO panel (Table30) -- in-fold-selection-blind, full-cohort
## descriptive fit loadings, both sexes, both blocks.
## ---------------------------------------------------------------------
diablo_panel <- read_csv(file.path(out_tab, "Table30_diablo_panel_etanercept.csv"), show_col_types = FALSE)

diablo_expr <- diablo_panel %>% filter(view == "expression") %>%
  left_join(ensembl_to_symbol((.)$feature), by = c("feature" = "ENSEMBL")) %>%
  transmute(sex, drug, view, ensembl_id = feature, gene_symbol = SYMBOL, loading) %>%
  arrange(sex, desc(abs(loading)))

diablo_meth <- diablo_panel %>% filter(view == "methylation") %>%
  left_join(cpg_ann, by = c("feature" = "CpG")) %>%
  transmute(sex, drug, view, cpg = feature, gene_symbol = Gene, region = Region, island = Island, chromosome = Chromosome, loading) %>%
  arrange(sex, desc(abs(loading)))

write_csv(diablo_expr, file.path(out_tab, "Table30_diablo_panel_etanercept_ANNOTATED_expression.csv"))
write_csv(diablo_meth, file.path(out_tab, "Table30_diablo_panel_etanercept_ANNOTATED_methylation.csv"))

cat("\n=== DIABLO panel, female-Etanercept, expression (top |loading|) ===\n")
print(diablo_expr %>% filter(sex == "female"), n = Inf)
cat("\n=== DIABLO panel, female-Etanercept, methylation (top |loading|) ===\n")
print(diablo_meth %>% filter(sex == "female"), n = Inf)
cat("\n=== DIABLO panel, male-Etanercept, expression (top |loading|) ===\n")
print(diablo_expr %>% filter(sex == "male"), n = Inf)
cat("\n=== DIABLO panel, male-Etanercept, methylation (top |loading|) ===\n")
print(diablo_meth %>% filter(sex == "male"), n = Inf)

## ---------------------------------------------------------------------
## 2. Joint-SNF NMI biomarker ranking (script 07c) -- expression table
## already carries gene_symbol; methylation table does not. Add
## gene/region/island/chromosome the same way as above.
## ---------------------------------------------------------------------
snf_expr <- read_csv(file.path(out_tab, "Table_SNFjoint_biomarker_ranking_transcriptomics_etanercept.csv"), show_col_types = FALSE)
## select() the canonical original columns before joining -- this script
## writes its annotated result back to the SAME filename it reads (so a
## rerun regenerates cleanly rather than needing 07c re-run first); without
## this select(), rerunning against an already-annotated file would carry
## forward the previous run's Gene/Region/Island/Chromosome columns and
## collide with the freshly-joined ones at the rename() step.
snf_meth <- read_csv(file.path(out_tab, "Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv"), show_col_types = FALSE) %>%
  select(sex, drug, omics, cpg, nmi_score, nmi_rank, in_response_driven_top200) %>%
  left_join(cpg_ann, by = c("cpg" = "CpG")) %>%
  rename(gene_symbol = Gene, region = Region, island = Island, chromosome = Chromosome)

write_csv(snf_meth, file.path(out_tab, "Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv"))  # overwrite in place with annotation added

cat("\n=== Joint-SNF top-15-by-NMI, female-Etanercept, transcriptomics ===\n")
print(snf_expr %>% filter(sex == "female") %>% arrange(nmi_rank) %>% slice_head(n = 15), n = Inf)
cat("\n=== Joint-SNF top-15-by-NMI, female-Etanercept, methylation ===\n")
print(snf_meth %>% filter(sex == "female") %>% arrange(nmi_rank) %>% slice_head(n = 15), n = Inf)

## ---------------------------------------------------------------------
## 3. Sex-stratified comparison -- the actual point of this analysis
## folder: is each candidate biomarker sex-SPECIFIC (only shows up in one
## sex's panel) or sex-CONCORDANT (shows up in both)? Done at the GENE
## level (not CpG/Ensembl ID), since female and male never share the same
## patients or feature-selection draw, so identical CpG/gene IDs would not
## be expected even for a truly shared biological signal -- gene symbol is
## the right level to ask "did the same locus come up in both sexes".
## ---------------------------------------------------------------------
gene_sets <- function(tbl) {
  list(female = tbl %>% filter(sex == "female") %>% pull(gene_symbol) %>% na.omit() %>% unique(),
       male   = tbl %>% filter(sex == "male")   %>% pull(gene_symbol) %>% na.omit() %>% unique())
}

compare_panel <- function(expr_tbl, meth_tbl, source_label) {
  ge <- gene_sets(expr_tbl); gm <- gene_sets(meth_tbl)
  all_genes <- bind_rows(
    tibble(gene_symbol = union(ge$female, ge$male), omics = "transcriptomics"),
    tibble(gene_symbol = union(gm$female, gm$male), omics = "methylation")
  )
  all_genes %>% rowwise() %>% mutate(
    in_female = gene_symbol %in% if (omics == "transcriptomics") ge$female else gm$female,
    in_male   = gene_symbol %in% if (omics == "transcriptomics") ge$male   else gm$male,
    status = case_when(in_female & in_male ~ "shared (both sexes)",
                        in_female ~ "female-specific", TRUE ~ "male-specific")
  ) %>% ungroup() %>% mutate(source = source_label) %>%
    select(source, omics, gene_symbol, in_female, in_male, status)
}

diablo_comparison <- compare_panel(diablo_expr, diablo_meth, "DIABLO panel (supervised, in-fold-selected)")
snf_comparison <- compare_panel(
  snf_expr %>% slice_head(n = TOP_BIOMARKERS, by = sex),
  snf_meth %>% slice_head(n = TOP_BIOMARKERS, by = sex),
  "Joint-SNF top-25-by-NMI (unsupervised, response-blind)"
)
sex_comparison <- bind_rows(diablo_comparison, snf_comparison) %>% arrange(source, omics, status, gene_symbol)
write_csv(sex_comparison, file.path(out_tab, "Table_SexStratified_biomarker_comparison_etanercept.csv"))

cat("\n=== Sex-stratified biomarker comparison: shared vs. sex-specific genes ===\n")
print(sex_comparison %>% count(source, omics, status), n = Inf)
n_shared_diablo <- diablo_comparison %>% filter(status == "shared (both sexes)") %>% nrow()
cat(sprintf("\nDIABLO panel: %d gene(s) shared between female and male across both omics blocks\n", n_shared_diablo))
cat("(0 would mean every DIABLO-selected candidate is sex-specific at this n). See\n")
cat("Table_SexStratified_biomarker_comparison_etanercept.csv for the full gene-by-gene breakdown.\n")

cat("\n=== Script 99b (annotate biomarker gene/CpG lists) complete ===\n")
cat("Outputs: Table30_diablo_panel_etanercept_ANNOTATED_{expression,methylation}.csv\n")
cat("         Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv (Gene/Region/Island/Chromosome columns added)\n")
cat("         Table_SexStratified_biomarker_comparison_etanercept.csv\n")
