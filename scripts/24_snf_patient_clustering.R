# Phase 6b (spec section 15): Similarity Network Fusion patient clustering.
# Run POOLED (n=79) -- SNF's purpose is discovering molecular patient
# subgroups, including whether they cut across or align with sex, so
# sex-stratifying at this step (unlike the supervised DIABLO/semi-targeted
# MOFA analyses) would defeat the point; sex is instead tested as one of
# the covariates a cluster can associate with, per spec Question G.

suppressMessages({
  library(SNFtool)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(pheatmap)
})
set.seed(1)
dir.create("results/figures", showWarnings = FALSE)
dir.create("results/tables", showWarnings = FALSE)

master <- readRDS("data/processed/patient_matching_master.rds")
rna_qc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
logcpm <- rna_qc$logcpm[, master$patient_id]
gene_levels <- readRDS("data/processed/methylation_gene_levels.rds")
promoter_mval <- gene_levels$level2_promoter_gene[, master$patient_id]

# standardize features (z-score per feature) before computing distances,
# standard SNF practice so no single feature's scale dominates
std <- function(m) t(scale(t(m)))
rna_std <- std(logcpm[apply(logcpm, 1, function(r) var(r) > 0), ])
meth_std <- std(promoter_mval[apply(promoter_mval, 1, function(r) var(r) > 0), ])

K <- 20        # neighbors for affinity matrix (SNFtool default recommendation range 10-30)
ALPHA <- 0.5   # variance for local model
T_ITER <- 20   # fusion iterations

cat("Building RNA and methylation patient similarity networks...\n")
dist_rna  <- (SNFtool::dist2(t(rna_std), t(rna_std)))^0.5
dist_meth <- (SNFtool::dist2(t(meth_std), t(meth_std)))^0.5
W_rna  <- affinityMatrix(dist_rna, K, ALPHA)
W_meth <- affinityMatrix(dist_meth, K, ALPHA)

cat("Fusing networks (SNF)...\n")
W_fused <- SNF(list(W_rna, W_meth), K, T_ITER)
rownames(W_fused) <- colnames(W_fused) <- master$patient_id

# choose number of clusters via eigengap heuristic across a small range
cat("Selecting number of clusters via eigengap heuristic (k=2..6)...\n")
eig_est <- estimateNumberOfClustersGivenGraph(W_fused, NUMC = 2:6)
cat("Eigengap best k (1st):", eig_est$`Eigen-gap best`, "| (2nd):", eig_est$`Eigen-gap 2nd best`, "\n")
best_k <- eig_est$`Eigen-gap best`

clusters <- spectralClustering(W_fused, best_k)
names(clusters) <- master$patient_id

cluster_df <- master %>% mutate(snf_cluster = factor(clusters[patient_id]))

cat("\nCluster sizes:\n"); print(table(cluster_df$snf_cluster))

assoc_test <- function(var) {
  tab <- table(cluster_df$snf_cluster, cluster_df[[var]])
  p <- tryCatch(fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value, error = function(e) NA)
  tibble(covariate = var, p_value = p)
}
assoc_results <- bind_rows(lapply(c("response", "drug", "sex", "rf_positive", "accp_positive"), assoc_test))
age_aov_p <- tryCatch(summary(aov(age ~ snf_cluster, data = cluster_df))[[1]][["Pr(>F)"]][1], error = function(e) NA)
assoc_results <- bind_rows(assoc_results, tibble(covariate = "age", p_value = age_aov_p))

cat("\nSNF cluster <-> covariate association (Fisher/ANOVA):\n")
print(assoc_results)

write_csv(cluster_df %>% select(patient_id, snf_cluster, sex, drug, response, age, rf_positive, accp_positive),
          "results/tables/Table8_snf_patient_clusters.csv")
write_csv(assoc_results, "results/tables/Table8b_snf_cluster_covariate_associations.csv")

# heatmap of the fused similarity matrix ordered by cluster
ord <- order(clusters)
png("results/figures/SNF_similarity_heatmap.png", width = 900, height = 800, res = 150)
pheatmap(W_fused[ord, ord], cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE, show_colnames = FALSE,
         annotation_row = data.frame(cluster = factor(clusters[ord]), row.names = master$patient_id[ord]),
         main = "SNF fused patient similarity (ordered by cluster)")
dev.off()

pca_rna <- prcomp(t(rna_std), scale. = FALSE)
p <- ggplot(data.frame(PC1 = pca_rna$x[, 1], PC2 = pca_rna$x[, 2], cluster = factor(clusters), response = master$response),
            aes(PC1, PC2, color = cluster, shape = response)) +
  geom_point(size = 2.5) + theme_bw() + labs(title = "SNF clusters projected on RNA PCA")
ggsave("results/figures/SNF_clusters_on_RNA_PCA.png", p, width = 6.5, height = 5, dpi = 150)

saveRDS(list(W_fused = W_fused, clusters = clusters, best_k = best_k, eig_est = eig_est),
        "data/processed/snf_result.rds")

cat("\n=== Phase 6b (SNF patient clustering) complete ===\n")
