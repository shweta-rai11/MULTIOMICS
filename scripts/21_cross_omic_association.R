# Phase 4 (spec section 9-10, Question D): methylation <-> expression
# cross-omic association, genome-wide across every gene present in BOTH
# the RNA-seq PBMC matrix and the methylation promoter-gene (Level 2)
# matrix -- not restricted to the single gene (BRD2) that happens to
# overlap between the two independently-derived candidate panels, since
# that panel-overlap is too thin (n=1) to power the Class I/II/III
# framework spec section 10 asks for. BRD2 is still highlighted separately
# as the panel-derived case of specific interest.
#
# Model: Expression_gene ~ Methylation_gene + Sex + Age + Drug (cell type
# is fixed at PBMC for this analysis; no sequencing-batch covariate exists
# per Phase 2a). Pearson + Spearman correlation reported alongside the
# covariate-adjusted regression coefficient.
#
# Relationship typing (simplified, documented explicitly rather than left
# ambiguous): Type 1 = significant negative correlation (canonical
# repressive promoter methylation); Type 2 = significant positive
# correlation; Type 3 = no significant relationship after FDR correction;
# Type 4 = complex/nonlinear (Pearson and Spearman disagree in sign, or
# Pearson non-significant while a quadratic term is significant).

suppressMessages({
  library(dplyr)
  library(readr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

master <- readRDS("data/processed/patient_matching_master.rds")
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm                                   # Ensembl gene x patient
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]  # SYMBOL gene x patient
stopifnot(all(colnames(logcpm) == master$patient_id))

# ---- map RNA Ensembl IDs -> gene symbol, collapse multi-transcript genes --
ens_ids <- rownames(logcpm)
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = ens_ids,
                                               keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  filter(!is.na(SYMBOL)) %>% distinct(ENSEMBL, SYMBOL)

shared_genes <- intersect(unique(map$SYMBOL), rownames(promoter_mval))
cat("Genes with both RNA expression and promoter-level methylation data:", length(shared_genes), "\n")

expr_by_gene <- function(g) {
  ens <- map$ENSEMBL[map$SYMBOL == g]
  ens <- intersect(ens, rownames(logcpm))
  if (length(ens) == 0) return(NULL)
  if (length(ens) == 1) logcpm[ens, ] else colMeans(logcpm[ens, , drop = FALSE])
}

covars <- master %>% transmute(sex = sex, age = age, drug = drug)

test_gene <- function(g) {
  expr <- expr_by_gene(g)
  meth <- promoter_mval[g, ]
  if (is.null(expr) || all(is.na(meth))) return(NULL)
  df <- bind_cols(tibble(expr = expr, meth = meth), covars) %>% na.omit()
  if (nrow(df) < 20 || sd(df$meth) == 0 || sd(df$expr) == 0) return(NULL)

  pear <- suppressWarnings(cor.test(df$expr, df$meth, method = "pearson"))
  spear <- suppressWarnings(cor.test(df$expr, df$meth, method = "spearman"))
  adj_fit <- tryCatch(lm(expr ~ meth + sex + age + drug, data = df), error = function(e) NULL)
  quad_fit <- tryCatch(lm(expr ~ poly(meth, 2) + sex + age + drug, data = df), error = function(e) NULL)
  quad_p <- if (!is.null(quad_fit)) tryCatch(summary(quad_fit)$coefficients["poly(meth, 2)2", "Pr(>|t|)"],
                                              error = function(e) NA) else NA

  tibble(
    gene = g, n = nrow(df),
    pearson_r = unname(pear$estimate), pearson_p = pear$p.value,
    spearman_rho = unname(spear$estimate), spearman_p = spear$p.value,
    adj_beta_meth = if (!is.null(adj_fit)) coef(adj_fit)["meth"] else NA,
    adj_p_meth = if (!is.null(adj_fit)) summary(adj_fit)$coefficients["meth", "Pr(>|t|)"] else NA,
    adj_ci_low = if (!is.null(adj_fit)) tryCatch(confint(adj_fit)["meth", 1], error = function(e) NA) else NA,
    adj_ci_high = if (!is.null(adj_fit)) tryCatch(confint(adj_fit)["meth", 2], error = function(e) NA) else NA,
    quadratic_p = quad_p
  )
}

cat("Testing methylation<->expression association for", length(shared_genes), "genes...\n")
results <- bind_rows(lapply(shared_genes, test_gene))
results <- results %>%
  mutate(fdr = p.adjust(adj_p_meth, method = "BH")) %>%
  mutate(
    relationship_type = case_when(
      fdr >= 0.05 ~ "Type 3: no significant relationship",
      sign(pearson_r) != sign(spearman_rho) ~ "Type 4: complex/nonlinear (sign disagreement)",
      !is.na(quadratic_p) & quadratic_p < 0.05 & adj_p_meth >= 0.05 ~ "Type 4: complex/nonlinear (quadratic)",
      adj_beta_meth < 0 ~ "Type 1: negative (hypermethylation -> reduced expression)",
      adj_beta_meth > 0 ~ "Type 2: positive (hypermethylation -> increased expression)",
      TRUE ~ "Type 3: no significant relationship"
    ),
    is_panel_overlap_gene = gene == "BRD2"
  ) %>%
  arrange(fdr)

write_csv(results, "results/tables/Table5_methylation_expression_associations.csv")

cat("\nRelationship type summary:\n")
print(table(results$relationship_type))

cat("\nBRD2 (candidate-panel overlap gene) result:\n")
print(results %>% filter(gene == "BRD2"))

n_class1 <- sum(results$fdr < 0.05, na.rm = TRUE)
cat("\nGenes with a significant (FDR<0.05) methylation<->expression association:", n_class1, "/", nrow(results), "\n")

cat("\n=== Phase 4 (cross-omic methylation<->expression association) complete ===\n")
