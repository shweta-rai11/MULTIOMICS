# Phase 3a (spec section 8, Questions A & B): test the EXISTING externally-
# derived candidate biomarker panels (data/panels/{tx,meth}_panel_{female,
# male}.txt -- LASSO/Boruta selected in independent Q2/Q3 thesis-chapter
# cohorts) for association with anti-TNF response in THIS matched
# multi-omics cohort. These panels are prior knowledge, not ground truth
# (per spec section 8) -- this script asks whether they replicate here.
#
# Primary target: pretreatment EULAR response, responder (moderate+good) vs
# non-responder (no), using only baseline/pretreatment omics (no leakage).
# Both sex-stratified (primary, consistent with the rest of this thesis
# chapter) and pooled-with-sex-covariate (secondary) models are run.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

master <- readRDS("data/processed/patient_matching_master.rds") %>%
  mutate(response_binary = ifelse(response == "no", 0L, 1L))

rna_qc  <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm  <- rna_qc$logcpm                                  # Ensembl gene x patient
meth_qc <- readRDS("data/processed/methylation_qc.rds")
mval    <- meth_qc$mval                                   # CpG x patient
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")

stopifnot(all(colnames(logcpm) == master$patient_id))
mval <- mval[, master$patient_id]

read_panel <- function(f) readLines(f) %>% str_trim() %>% .[. != ""]
tx_female   <- read_panel("data/panels/tx_panel_female.txt")
tx_male     <- read_panel("data/panels/tx_panel_male.txt")
meth_female <- read_panel("data/panels/meth_panel_female.txt")
meth_male   <- read_panel("data/panels/meth_panel_male.txt")

# ---- gene symbol -> Ensembl mapping (1:many; keep all, dedupe on test) ----
all_syms <- unique(c(tx_female, tx_male))
sym2ens <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_syms,
                                                   keytype = "SYMBOL", columns = "ENSEMBL")) %>%
  filter(!is.na(ENSEMBL))

# ---- univariate test helper: Wilcoxon (responder vs non-responder), plus
# a sex+drug covariate-adjusted logistic regression p-value -----------------
test_feature <- function(values, response_binary, sex, drug, subset_idx = NULL) {
  if (!is.null(subset_idx)) {
    values <- values[subset_idx]; response_binary <- response_binary[subset_idx]
    sex <- sex[subset_idx]; drug <- drug[subset_idx]
  }
  if (all(is.na(values)) || length(unique(na.omit(values))) < 2) {
    return(tibble(n = sum(!is.na(values)), wilcox_p = NA, direction = NA_character_, adj_logit_p = NA))
  }
  df <- tibble(v = values, r = response_binary, sex = sex, drug = drug) %>% na.omit()
  wp <- tryCatch(wilcox.test(v ~ r, data = df)$p.value, error = function(e) NA)
  dir <- if (!is.na(wp)) {
    m1 <- mean(df$v[df$r == 1]); m0 <- mean(df$v[df$r == 0])
    if (m1 > m0) "higher_in_responder" else "higher_in_nonresponder"
  } else NA_character_
  adj_p <- tryCatch({
    covars <- if (n_distinct(df$sex) > 1) "sex + drug" else "drug"
    fit <- glm(as.formula(paste("r ~ v +", covars)), data = df, family = binomial())
    summary(fit)$coefficients["v", "Pr(>|z|)"]
  }, error = function(e) NA)
  tibble(n = nrow(df), wilcox_p = wp, direction = dir, adj_logit_p = adj_p)
}

# ---- Table 2: transcriptomic candidate biomarkers -------------------------
run_tx_panel <- function(genes, panel_sex) {
  map_sub <- sym2ens %>% filter(SYMBOL %in% genes)
  results <- lapply(genes, function(g) {
    ens_ids <- map_sub$ENSEMBL[map_sub$SYMBOL == g]
    ens_present <- intersect(ens_ids, rownames(logcpm))
    if (length(ens_present) == 0) {
      return(tibble(gene = g, ensembl_id = NA_character_, present_in_data = FALSE,
                     n = NA, wilcox_p = NA, direction = NA_character_, adj_logit_p = NA))
    }
    expr <- if (length(ens_present) == 1) logcpm[ens_present, ] else colMeans(logcpm[ens_present, , drop = FALSE])
    sex_idx <- if (panel_sex == "pooled") rep(TRUE, nrow(master)) else master$sex == panel_sex
    r <- test_feature(expr, master$response_binary, master$sex, master$drug, subset_idx = sex_idx)
    bind_cols(tibble(gene = g, ensembl_id = paste(ens_present, collapse = ";"), present_in_data = TRUE), r)
  })
  bind_rows(results) %>% mutate(panel_sex = panel_sex)
}

tx_results <- bind_rows(
  run_tx_panel(tx_female, "F") %>% mutate(panel = "female"),
  run_tx_panel(tx_male, "M") %>% mutate(panel = "male")
) %>%
  group_by(panel) %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  ungroup() %>%
  arrange(panel, fdr)

write_csv(tx_results, "results/tables/Table2_transcriptomic_biomarkers.csv")
cat("Table 2 (transcriptomic candidate panel validation):\n")
print(tx_results %>% dplyr::select(gene, panel, present_in_data, n, wilcox_p, fdr, direction))

# ---- Table 3: methylomic candidate biomarkers ------------------------------
run_meth_panel <- function(cpgs, panel_sex) {
  results <- lapply(cpgs, function(cg) {
    if (!cg %in% rownames(mval)) {
      return(tibble(cpg = cg, present_in_data = FALSE, n = NA, wilcox_p = NA,
                     direction = NA_character_, adj_logit_p = NA))
    }
    sex_idx <- if (panel_sex == "pooled") rep(TRUE, nrow(master)) else master$sex == panel_sex
    r <- test_feature(mval[cg, ], master$response_binary, master$sex, master$drug, subset_idx = sex_idx)
    bind_cols(tibble(cpg = cg, present_in_data = TRUE), r)
  })
  bind_rows(results) %>% mutate(panel_sex = panel_sex)
}

meth_results <- bind_rows(
  run_meth_panel(meth_female, "F") %>% mutate(panel = "female"),
  run_meth_panel(meth_male, "M") %>% mutate(panel = "male")
) %>%
  group_by(panel) %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  ungroup() %>%
  arrange(panel, fdr)

# annotate CpGs with their gene (from Phase 2c mapping) for the overlap analysis below
cpg_gene_map <- gene_levels$cpg_gene_annotation %>% distinct(cpg, gene)
meth_results <- meth_results %>% left_join(cpg_gene_map, by = "cpg", relationship = "many-to-many")

write_csv(meth_results, "results/tables/Table3_methylomic_biomarkers.csv")
cat("\nTable 3 (methylomic candidate panel validation):\n")
print(meth_results %>% dplyr::select(cpg, gene, panel, present_in_data, n, wilcox_p, fdr, direction) %>% head(20))

# ---- Table 4: overlap sets (spec section 8 items 1-6) ----------------------
tx_genes_all <- unique(c(tx_female, tx_male))
meth_genes_all <- meth_results %>% filter(!is.na(gene), gene != "") %>% pull(gene) %>% unique()

overlap_genes    <- intersect(tx_genes_all, meth_genes_all)
tx_only_genes    <- setdiff(tx_genes_all, meth_genes_all)
meth_only_genes  <- setdiff(meth_genes_all, tx_genes_all)
multi_cpg_genes  <- meth_results %>% filter(!is.na(gene)) %>% dplyr::count(gene, name = "n_cpgs") %>% filter(n_cpgs > 1)

table4 <- bind_rows(
  tibble(set = "Overlapping genes (in both tx and meth candidate panels)", gene = overlap_genes),
  tibble(set = "Transcript-only genes", gene = tx_only_genes),
  tibble(set = "Methylation-only genes", gene = meth_only_genes)
)
write_csv(table4, "results/tables/Table4_overlapping_genes.csv")
write_csv(multi_cpg_genes, "results/tables/Table4b_genes_with_multiple_CpGs.csv")

cat("\nTable 4 summary:\n")
cat("  Overlapping genes:", length(overlap_genes), "->", paste(overlap_genes, collapse = ", "), "\n")
cat("  Transcript-only genes:", length(tx_only_genes), "\n")
cat("  Methylation-only genes:", length(meth_only_genes), "\n")
cat("  Genes with >1 candidate CpG:", nrow(multi_cpg_genes), "\n")

cat("\n=== Phase 3a (candidate panel validation) complete ===\n")
