# Phase 6c (spec section 16): iClusterPlus joint latent-variable patient
# clustering. iClusterPlus's EM fitting does not scale to genome-wide
# feature counts the way MOFA's variational inference does, so -- standard
# practice per the iClusterPlus vignette -- this uses the top 2000
# most-variable features per omics layer (documented reduction, not a
# silent cap: spec's "no silent caps" principle, so the dropped-feature
# count is logged). Pooled cohort (n=79), matching SNF's pooled design.

suppressMessages({
  library(iClusterPlus)
  library(dplyr)
  library(readr)
  library(ggplot2)
})
set.seed(1)
dir.create("results/tables", showWarnings = FALSE)
dir.create("results/figures", showWarnings = FALSE)

master <- readRDS("data/processed/patient_matching_master.rds")
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm[, master$patient_id]
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]

TOP_N <- 2000
top_var_features <- function(m, n) {
  v <- apply(m, 1, var)
  m[order(v, decreasing = TRUE)[seq_len(min(n, nrow(m)))], , drop = FALSE]
}
rna_top <- top_var_features(logcpm[apply(logcpm, 1, function(r) var(r) > 0), ], TOP_N)
meth_top <- top_var_features(promoter_mval[apply(promoter_mval, 1, function(r) var(r) > 0), ], TOP_N)
cat("Reduced to top", nrow(rna_top), "most-variable genes and", nrow(meth_top),
    "most-variable methylation features (of", nrow(logcpm), "and", nrow(promoter_mval), "QC-passing) for iClusterPlus tractability.\n")

dt1 <- t(rna_top)[master$patient_id, ]     # patient x gene (continuous -> gaussian)
dt2 <- t(meth_top)[master$patient_id, ]    # patient x CpG-gene (continuous -> gaussian)

cat("\nTuning K (clusters) via BIC across K=2..5, single lambda point estimate per K...\n")
fits <- list()
for (k in 2:5) {
  cat("  K =", k, "...\n")
  fit <- tryCatch(iClusterPlus(dt1 = dt1, dt2 = dt2, type = c("gaussian", "gaussian"),
                                K = k - 1, lambda = c(0.03, 0.03), maxiter = 20),
                   error = function(e) { cat("    failed:", conditionMessage(e), "\n"); NULL })
  fits[[as.character(k)]] <- fit
}
bics <- sapply(fits, function(f) if (!is.null(f)) f$BIC else NA)
cat("\nBIC by K:\n"); print(bics)
best_k <- as.integer(names(which.min(bics)))
cat("Selected K =", best_k, "(lowest BIC)\n")

best_fit <- fits[[as.character(best_k)]]
clusters <- best_fit$clusters
names(clusters) <- master$patient_id

cluster_df <- master %>% mutate(icluster = factor(clusters[patient_id]))
cat("\nCluster sizes:\n"); print(table(cluster_df$icluster))

assoc_test <- function(var) {
  tab <- table(cluster_df$icluster, cluster_df[[var]])
  p <- tryCatch(fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value, error = function(e) NA)
  tibble(covariate = var, p_value = p)
}
assoc_results <- bind_rows(lapply(c("response", "drug", "sex", "rf_positive", "accp_positive"), assoc_test))
age_aov_p <- tryCatch(summary(aov(age ~ icluster, data = cluster_df))[[1]][["Pr(>F)"]][1], error = function(e) NA)
assoc_results <- bind_rows(assoc_results, tibble(covariate = "age", p_value = age_aov_p))
cat("\niCluster <-> covariate association:\n"); print(assoc_results)

# compare against SNF clusters (Phase 6b) if available
snf_res <- tryCatch(readRDS("data/processed/snf_result.rds"), error = function(e) NULL)
ari <- NA
if (!is.null(snf_res)) {
  snf_clusters <- snf_res$clusters[master$patient_id]
  ari <- tryCatch({
    tab <- table(clusters, snf_clusters)
    mclust::adjustedRandIndex(clusters, snf_clusters)
  }, error = function(e) NA)
  cat("\nAdjusted Rand Index (iCluster vs SNF):", round(ari, 3), "\n")
}

write_csv(cluster_df %>% select(patient_id, icluster, sex, drug, response, age, rf_positive, accp_positive),
          "results/tables/Table8c_icluster_patient_clusters.csv")
write_csv(assoc_results, "results/tables/Table8d_icluster_covariate_associations.csv")
write_csv(tibble(K = as.integer(names(bics)), BIC = bics, ari_vs_snf = c(ari, rep(NA, length(bics)-1))),
          "results/tables/Table8e_icluster_model_selection.csv")

saveRDS(list(best_fit = best_fit, clusters = clusters, best_k = best_k, bics = bics, ari_vs_snf = ari),
        "data/processed/icluster_result.rds")

cat("\n=== Phase 6c (iClusterPlus) complete ===\n")
