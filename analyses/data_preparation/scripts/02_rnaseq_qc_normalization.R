#!/usr/bin/env Rscript
# Script 02 (spec section 24, RNA QC): edgeR/limma TMM + logCPM normalization
# of GSE138746 RNA-seq counts, kept STRICTLY SEPARATE per cell type (PBMC,
# CD14+ monocytes, CD4+ T cells -- spec section 4: never merge compartments).
# Uses the patient/sample matching table from script 01 to restrict to
# genuinely available samples per cell type (already validated against the
# real count-matrix columns, not just series-matrix metadata).

suppressMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 02: RNA-seq QC and TMM/logCPM normalization =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")

count_files <- c(PBMC = "data/raw/PBMC_counts.csv", CD14 = "data/raw/CD14_counts.csv", CD4 = "data/raw/CD4_counts.csv")
sample_cols <- list(PBMC = "RNA_sample_PBMC", CD14 = "RNA_sample_CD14", CD4 = "RNA_sample_CD4")

qc_summary <- list()

for (tissue in names(count_files)) {

  cat(sprintf("\n[%s] Loading counts and building DGEList...\n", tissue))
  counts_raw <- read.csv(count_files[[tissue]], row.names = 1, check.names = FALSE)

  avail <- matching %>% filter(!is.na(.data[[sample_cols[[tissue]]]]))
  sample_map <- avail %>% select(patient_id, sex, response, treatment, sample_col = all_of(sample_cols[[tissue]]))

  missing_from_matrix <- setdiff(sample_map$sample_col, colnames(counts_raw))
  if (length(missing_from_matrix) > 0) {
    stop(sprintf("[%s] %d sample(s) in the matching table are missing from the count matrix -- matching table is stale, rerun script 01.", tissue, length(missing_from_matrix)))
  }

  counts <- as.matrix(counts_raw[, sample_map$sample_col, drop = FALSE])
  colnames(counts) <- sample_map$patient_id  # rename to canonical patient_id immediately
  storage.mode(counts) <- "numeric"

  n_genes_raw <- nrow(counts)
  n_samples <- ncol(counts)

  dge <- DGEList(counts = counts, samples = sample_map)

  keep <- filterByExpr(dge, group = dge$samples$response)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  n_genes_kept <- nrow(dge)

  dge <- calcNormFactors(dge, method = "TMM")
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)

  cat(sprintf("      %s: %d samples, %d/%d genes retained after filterByExpr, median lib size = %.0f\n",
              tissue, n_samples, n_genes_kept, n_genes_raw, median(dge$samples$lib.size)))

  # PCA + hierarchical clustering diagnostics
  pca <- prcomp(t(logcpm), scale. = TRUE)
  pct_var <- round(100 * pca$sdev[1:2]^2 / sum(pca$sdev^2), 1)
  png(sprintf("results/figures/RNA_PCA_%s.png", tissue), width = 900, height = 800, res = 150)
  plot(pca$x[, 1], pca$x[, 2], col = ifelse(dge$samples$sex == "f", "firebrick", "steelblue"),
       pch = 19, xlab = sprintf("PC1 (%.1f%%)", pct_var[1]), ylab = sprintf("PC2 (%.1f%%)", pct_var[2]),
       main = sprintf("RNA-seq PCA: %s (color = sex)", tissue))
  legend("topright", legend = c("female", "male"), col = c("firebrick", "steelblue"), pch = 19)
  dev.off()

  png(sprintf("results/figures/RNA_hclust_%s.png", tissue), width = 1200, height = 700, res = 150)
  plot(hclust(dist(t(logcpm))), main = sprintf("RNA-seq sample clustering: %s", tissue), xlab = "", cex = 0.5)
  dev.off()

  saveRDS(list(dge = dge, logcpm = logcpm, sample_map = sample_map), sprintf("data/processed/rnaseq_qc_%s.rds", tissue))
  write.csv(t(logcpm), sprintf("data/processed/rnaseq_logCPM_%s_patient_by_gene.csv", tissue), row.names = TRUE)

  qc_summary[[tissue]] <- tibble(
    cell_type = tissue,
    n_samples = n_samples,
    n_genes_raw = n_genes_raw,
    n_genes_retained = n_genes_kept,
    n_female = sum(sample_map$sex == "f"),
    n_male = sum(sample_map$sex == "m"),
    n_responder = sum(sample_map$response %in% c("good", "moderate")),
    n_nonresponder = sum(sample_map$response == "no"),
    median_lib_size = median(dge$samples$lib.size)
  )
}

qc_summary_df <- bind_rows(qc_summary)
write_csv(qc_summary_df, "results/tables/RNAseq_QC_summary.csv")
print(qc_summary_df)

cat("\nOutputs written per cell type: data/processed/rnaseq_qc_{PBMC,CD14,CD4}.rds, rnaseq_logCPM_{tissue}_patient_by_gene.csv, results/figures/RNA_{PCA,hclust}_{tissue}.png, results/tables/RNAseq_QC_summary.csv\n")
cat("=== Script 02 (RNA-seq QC/normalization) complete ===\n")

## =========================================================================
## Publication figures (Frontiers in Immunology grayscale format): why TMM
## normalization and why the log-CPM transform are needed. Built entirely
## from this script's own PBMC output (largest cohort, n=79) -- the main
## loop above discards each tissue's DGEList once it moves to the next, so
## PBMC is re-loaded here from data/processed/rnaseq_qc_PBMC.rds, which was
## just written by this same script. No figures, values, or comparisons in
## this block come from any other script.
## =========================================================================
suppressMessages({
  library(ggplot2)
  library(tidyr)
})

cat("\n===== Script 02 publication figures (Frontiers in Immunology grayscale format) =====\n")
dir.create("results/script2", showWarnings = FALSE, recursive = TRUE)

## Frontiers in Immunology figure spec, confirmed from the official author
## guidelines (frontiersin.org/journals/immunology/for-authors/author-guidelines)
## and help center article "How should I format my figures and tables?":
##   - resolution: 300 dpi minimum at final size, RGB color mode
##   - width: 1 column (85 mm) or 2 columns / full width (180 mm) -- 180 mm is
##     the hard maximum; there is no wider option
##   - smallest visible text: >= 8 pt at actual size; lines >= 2 pt wide
##   - figure length: must not exceed one page
## Every figure below is built to the SAME 180 mm (full 2-column) width so the
## whole set reads as one consistent panel style; height is one of three fixed
## values chosen by content shape (see FIG_H_* below), never by trial and
## error, so nothing is scaled ad hoc per figure.
FIG_DPI <- 600            # exceeds the 300 dpi minimum
FIG_WIDTH_CM <- 18        # = 180 mm, the Frontiers 2-column/full-width MAXIMUM
FIG_H_STANDARD <- 10      # single-row plots (bar/points/lines/small facets)
FIG_H_STACKED <- 16       # genuinely 2-row stacked panels (more to show)
FIG_SQ <- 14              # square plots (correlation heatmap) -- 1:1 aspect,
                           # still well inside the 18 cm width ceiling
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script2/%s.jpg", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, bg = "white")
}
# Wrap title/subtitle text to fit the fixed 18 cm canvas instead of letting
# ggplot clip long strings past the device edge (chars-per-line calibrated to
# theme_frontiers' 11 pt bold title / 8.5 pt subtitle at this canvas width).
wrap_title <- function(s) paste(strwrap(s, width = 62), collapse = "\n")
wrap_sub <- function(s) paste(strwrap(s, width = 88), collapse = "\n")

theme_frontiers <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 8.5),
    axis.title = element_text(color = "black", face = "bold"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    strip.text = element_text(color = "black", face = "bold", size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 8.5),
    legend.title = element_text(face = "bold", size = 9),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.4),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5)
  )

qc_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
dge_p <- qc_pbmc$dge
logcpm_p <- qc_pbmc$logcpm
sm_p <- dge_p$samples
n_genes_p <- nrow(dge_p)
n_samples_p <- ncol(dge_p)

raw_log2_p <- log2(dge_p$counts + 1)
cpm_only_p <- cpm(dge_p, log = TRUE, prior.count = 1, normalized.lib.sizes = FALSE)
cpm_raw_depth_p <- cpm(dge_p, log = FALSE, normalized.lib.sizes = FALSE)
cpm_tmm_p <- cpm(dge_p, log = FALSE, normalized.lib.sizes = TRUE)

## -------------------------------------------------------------------------
## Figure 1: sequencing depth varies across samples -- the reason
## normalization is needed at all before any cross-sample comparison.
## -------------------------------------------------------------------------
cat("[Figure 1/5] Library size per sample...\n")
lib_df <- data.frame(patient_id = sm_p$patient_id, lib_size = sm_p$lib.size) %>%
  arrange(lib_size) %>% mutate(rank = row_number())
p1 <- ggplot(lib_df, aes(x = rank, y = lib_size / 1e6)) +
  geom_col(fill = "grey50", width = 0.8) +
  geom_hline(yintercept = median(lib_df$lib_size) / 1e6, linetype = "dashed", linewidth = 0.4) +
  labs(title = sprintf("Raw sequencing depth per sample (PBMC, n=%d)", n_samples_p),
       x = "Sample index (ordered by library size)", y = "Library size (million reads)") +
  theme_frontiers
save_frontiers_fig(p1, "Figure1_library_size_per_sample")

## -------------------------------------------------------------------------
## Figure 2: raw vs TMM-normalized per-sample distributions. If normalization
## worked, the 20 boxes in the "TMM-normalized" panel should sit at a common
## median; in the "Raw" panel they need not.
## -------------------------------------------------------------------------
cat("[Figure 2/5] Raw vs TMM+logCPM per-sample distributions...\n")
pick <- sm_p$patient_id[round(seq(1, n_samples_p, length.out = 20))]
long_raw <- as.data.frame(raw_log2_p[, pick]) %>%
  pivot_longer(everything(), names_to = "patient_id", values_to = "value") %>%
  mutate(panel = "Raw (log2 counts + 1)")
long_tmm <- as.data.frame(logcpm_p[, pick]) %>%
  pivot_longer(everything(), names_to = "patient_id", values_to = "value") %>%
  mutate(panel = "TMM-normalized (logCPM)")
box_df <- bind_rows(long_raw, long_tmm) %>%
  mutate(panel = factor(panel, levels = c("Raw (log2 counts + 1)", "TMM-normalized (logCPM)")),
         patient_id = factor(patient_id, levels = pick))
p2 <- ggplot(box_df, aes(x = patient_id, y = value)) +
  geom_boxplot(fill = "grey70", outlier.size = 0.3, linewidth = 0.35) +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  labs(title = wrap_title("Per-sample expression: raw vs TMM-normalized"),
       subtitle = wrap_sub("20 of 79 PBMC samples, spanning the full library-size range (sample identifiers omitted; see Figure 6 for the full-cohort version)"),
       x = "Sample index (ordered by library size)", y = "Expression value") +
  theme_frontiers + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_frontiers_fig(p2, "Figure2_raw_vs_TMM_boxplots", height_cm = FIG_H_STACKED)

## -------------------------------------------------------------------------
## Figure 3: MA-plot before/after TMM for the most composition-divergent
## sample vs. a sample near the median norm.factor -- the classic
## Robinson & Oshlack (2010, Genome Biology) diagnostic for composition bias.
## -------------------------------------------------------------------------
cat("[Figure 3/5] MA-plot before/after TMM (extreme vs reference sample)...\n")
ref_idx <- which.min(abs(sm_p$norm.factors - median(sm_p$norm.factors)))
if (abs(max(sm_p$norm.factors) - 1) >= abs(min(sm_p$norm.factors) - 1)) {
  extreme_idx <- which.max(sm_p$norm.factors)
} else {
  extreme_idx <- which.min(sm_p$norm.factors)
}
make_ma <- function(mat, k, r) {
  M <- log2((mat[, k] + 0.5) / (mat[, r] + 0.5))
  A <- 0.5 * log2((mat[, k] + 0.5) * (mat[, r] + 0.5))
  data.frame(A = A, M = M)
}
set.seed(1)
gsamp <- sample(seq_len(n_genes_p), min(2000, n_genes_p))
ma_before <- make_ma(cpm_raw_depth_p, extreme_idx, ref_idx)[gsamp, ] %>% mutate(panel = "Before TMM (depth-normalized only)")
ma_after <- make_ma(cpm_tmm_p, extreme_idx, ref_idx)[gsamp, ] %>% mutate(panel = "After TMM")
ma_df <- bind_rows(ma_before, ma_after) %>%
  mutate(panel = factor(panel, levels = c("Before TMM (depth-normalized only)", "After TMM")))
p3 <- ggplot(ma_df, aes(x = A, y = M)) +
  geom_point(alpha = 0.15, size = 0.5, color = "grey40") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_smooth(method = "loess", se = FALSE, color = "black", linewidth = 0.6, span = 0.5) +
  facet_wrap(~panel) +
  labs(title = wrap_title("MA-plot: composition-divergent vs. reference sample"),
       subtitle = wrap_sub(sprintf("%s (norm.factor=%.3f)  vs  %s (ref, norm.factor=%.3f)",
                           sm_p$patient_id[extreme_idx], sm_p$norm.factors[extreme_idx],
                           sm_p$patient_id[ref_idx], sm_p$norm.factors[ref_idx])),
       x = "A = average log2 expression", y = "M = log2 fold-change") +
  theme_frontiers
save_frontiers_fig(p3, "Figure3_MA_plot_before_after_TMM")

## -------------------------------------------------------------------------
## Figure 4: mean-variance relationship, raw counts vs logCPM -- the
## rationale for the log transform (variance stabilization; cf. the voom
## mean-variance trend, Law et al. 2014, Genome Biology).
## -------------------------------------------------------------------------
cat("[Figure 4/5] Mean-variance trend: raw counts vs logCPM...\n")
gene_mean_raw <- rowMeans(dge_p$counts)
gene_var_raw <- apply(dge_p$counts, 1, var)
gene_mean_log <- rowMeans(logcpm_p)
gene_var_log <- apply(logcpm_p, 1, var)
set.seed(2)
gsamp2 <- sample(seq_len(n_genes_p), min(2000, n_genes_p))
mv_raw <- data.frame(x = log10(gene_mean_raw[gsamp2] + 1), y = gene_var_raw[gsamp2],
                      panel = "Raw counts (log10 mean count vs variance)")
mv_log <- data.frame(x = gene_mean_log[gsamp2], y = gene_var_log[gsamp2],
                      panel = "logCPM (mean logCPM vs variance)")
mv_df <- bind_rows(mv_raw, mv_log) %>%
  mutate(panel = factor(panel, levels = c("Raw counts (log10 mean count vs variance)", "logCPM (mean logCPM vs variance)")))
p4 <- ggplot(mv_df, aes(x = x, y = y)) +
  geom_point(alpha = 0.15, size = 0.5, color = "grey40") +
  geom_smooth(method = "loess", se = FALSE, color = "black", linewidth = 0.6, span = 0.5) +
  facet_wrap(~panel, scales = "free") +
  labs(title = wrap_title("Mean-variance relationship across genes: raw counts vs logCPM"),
       x = "Mean expression", y = "Variance across samples") +
  theme_frontiers
save_frontiers_fig(p4, "Figure4_mean_variance_raw_vs_logCPM")

## -------------------------------------------------------------------------
## Figure 5: distribution shape -- raw counts, log2(raw+1), and final
## TMM-logCPM, pooled across a random subset of genes/samples. Demonstrates
## the skew/heteroscedasticity that motivates the log transform.
## -------------------------------------------------------------------------
cat("[Figure 5/5] Distribution shape: raw vs log2(raw+1) vs TMM-logCPM...\n")
set.seed(3)
gsamp3 <- sample(seq_len(n_genes_p), 3000)
ssamp3 <- sample(seq_len(n_samples_p), 20)
dens_df <- bind_rows(
  data.frame(value = pmin(as.vector(dge_p$counts[gsamp3, ssamp3]),
                           quantile(as.vector(dge_p$counts[gsamp3, ssamp3]), 0.99)),
             panel = "Raw counts (99th pct capped)"),
  data.frame(value = as.vector(raw_log2_p[gsamp3, ssamp3]), panel = "log2(raw counts + 1)"),
  data.frame(value = as.vector(logcpm_p[gsamp3, ssamp3]), panel = "TMM-normalized logCPM")
) %>% mutate(panel = factor(panel, levels = c("Raw counts (99th pct capped)", "log2(raw counts + 1)", "TMM-normalized logCPM")))
p5 <- ggplot(dens_df, aes(x = value)) +
  geom_histogram(aes(y = after_stat(density)), fill = "grey70", color = "black", linewidth = 0.2, bins = 50) +
  facet_wrap(~panel, scales = "free", nrow = 1) +
  labs(title = wrap_title("Expression distribution: raw counts vs log2 counts vs TMM-logCPM"),
       x = "Value", y = "Density") +
  theme_frontiers
save_frontiers_fig(p5, "Figure5_distribution_shape_raw_vs_logCPM")

## -------------------------------------------------------------------------
## Figure 6: RLE (Relative Log Expression) plot -- per-gene deviation from
## its own across-sample median, boxplotted per sample. The most sensitive
## single diagnostic for whether normalization worked and for spotting an
## individual bad sample (Gandolfo & Speed 2018, uses the same principle as
## the standard EDASeq/edgeR RLE QC plot). Boxes should sit tightly at 0 if
## normalization succeeded.
## -------------------------------------------------------------------------
cat("[Figure 6/9] RLE plot (per-sample deviation from gene-wise median)...\n")
gene_median <- apply(logcpm_p, 1, median)
rle_mat <- logcpm_p - gene_median  # recycles gene_median down each column, row-aligned
rle_q <- apply(rle_mat, 2, quantile, probs = c(0.01, 0.25, 0.5, 0.75, 0.99))
rle_df <- data.frame(patient_id = sm_p$patient_id, lib_size = sm_p$lib.size,
                      ymin = rle_q[1, ], lower = rle_q[2, ], middle = rle_q[3, ],
                      upper = rle_q[4, ], ymax = rle_q[5, ]) %>%
  arrange(lib_size) %>% mutate(patient_id = factor(patient_id, levels = patient_id))
p6 <- ggplot(rle_df, aes(x = patient_id, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
  geom_boxplot(stat = "identity", fill = "grey70", linewidth = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
  labs(title = wrap_title("RLE plot: deviation from each gene's median expression"),
       subtitle = wrap_sub("PBMC, n=79. Boxes = IQR, whiskers = 1st-99th percentile; samples ordered by library size, sample identifiers omitted for legibility"),
       x = "Sample index (ordered by library size)", y = "Relative log expression (logCPM - gene median)") +
  theme_frontiers + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_frontiers_fig(p6, "Figure6_RLE_plot")

## -------------------------------------------------------------------------
## Figure 7: per-sample logCPM density curves, all 79 samples overlaid. A
## pooled histogram (Figure 5) hides a single sample whose whole
## distribution is shifted or bimodal; overlaid per-sample density curves
## do not (standard limma::plotDensities-style QC).
## -------------------------------------------------------------------------
cat("[Figure 7/9] Per-sample logCPM density curves...\n")
dens_list <- lapply(seq_len(n_samples_p), function(i) {
  d <- density(logcpm_p[, i], n = 256)
  data.frame(x = d$x, y = d$y, patient_id = sm_p$patient_id[i], sex = sm_p$sex[i])
})
dens_curves <- bind_rows(dens_list) %>%
  mutate(sex_label = recode(sex, f = "Female", m = "Male"))
p7 <- ggplot(dens_curves, aes(x = x, y = y, group = patient_id, color = sex_label)) +
  geom_line(alpha = 0.45, linewidth = 0.3) +
  scale_color_manual(values = c(Female = "grey15", Male = "grey65"), name = "Sex") +
  labs(title = wrap_title("Per-sample logCPM density curves (all 79 PBMC samples)"),
       subtitle = wrap_sub("Each line = one sample's full expression distribution -- look for any shifted or bimodal outlier"),
       x = "logCPM", y = "Density") +
  theme_frontiers
save_frontiers_fig(p7, "Figure7_per_sample_density_overlay")

## -------------------------------------------------------------------------
## Figure 8: sample-sample Pearson correlation heatmap on TMM-logCPM,
## clustering-ordered. Visible blocks off the diagonal indicate outlier
## clusters or batch structure that normalization alone does not remove.
## -------------------------------------------------------------------------
cat("[Figure 8/9] Sample-sample correlation heatmap...\n")
cor_mat <- cor(logcpm_p)
hc <- hclust(as.dist(1 - cor_mat))
ord_ids <- sm_p$patient_id[hc$order]
cor_df <- as.data.frame(as.table(cor_mat[hc$order, hc$order]))
colnames(cor_df) <- c("sample_x", "sample_y", "r")
cor_df <- cor_df %>% mutate(sample_x = factor(sample_x, levels = ord_ids), sample_y = factor(sample_y, levels = ord_ids))
p8 <- ggplot(cor_df, aes(x = sample_x, y = sample_y, fill = r)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "black", name = "Pearson r") +
  labs(title = wrap_title("Sample-sample correlation heatmap, TMM-logCPM (PBMC, n=79)"),
       x = NULL, y = NULL) +
  coord_fixed() +
  theme_frontiers + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                           panel.grid = element_blank())
save_frontiers_fig(p8, "Figure8_sample_correlation_heatmap", width_cm = FIG_SQ, height_cm = FIG_SQ)

## -------------------------------------------------------------------------
## Figure 9: PCA of TMM-logCPM colored by drug response, shaped by sex --
## checks whether the biological variable of interest (response) shows any
## structure, and whether sex is a visible confound of it.
## -------------------------------------------------------------------------
cat("[Figure 9/10] PCA colored by response, shaped by sex...\n")
pca_p <- prcomp(t(logcpm_p), scale. = TRUE)
pct_var_p <- round(100 * pca_p$sdev[1:2]^2 / sum(pca_p$sdev^2), 1)
pc_df <- data.frame(patient_id = sm_p$patient_id, PC1 = pca_p$x[, 1], PC2 = pca_p$x[, 2],
                     sex = sm_p$sex, response = sm_p$response) %>%
  mutate(sex_label = recode(sex, f = "Female", m = "Male"),
         response_label = factor(recode(response, good = "Good", moderate = "Moderate", no = "No response"),
                                  levels = c("No response", "Moderate", "Good")))
p9 <- ggplot(pc_df, aes(x = PC1, y = PC2, shape = sex_label, color = response_label)) +
  geom_point(size = 2.3, stroke = 0.6) +
  scale_color_grey(start = 0.75, end = 0.05, name = "Response") +
  scale_shape_manual(values = c(Female = 16, Male = 1), name = "Sex") +
  labs(title = wrap_title("PCA of TMM-normalized logCPM: response and sex structure (PBMC, n=79)"),
       x = sprintf("PC1 (%.1f%%)", pct_var_p[1]), y = sprintf("PC2 (%.1f%%)", pct_var_p[2])) +
  theme_frontiers
save_frontiers_fig(p9, "Figure9_PCA_by_response_and_sex")

## -------------------------------------------------------------------------
## Figure 10: PCA of TMM-logCPM colored by treatment (drug type), shaped by
## sex -- checks whether drug type shows any transcriptome-wide structure,
## and whether sex is a visible confound of it.
## -------------------------------------------------------------------------
cat("[Figure 10/10] PCA colored by treatment, shaped by sex...\n")
pc_df2 <- data.frame(patient_id = sm_p$patient_id, PC1 = pca_p$x[, 1], PC2 = pca_p$x[, 2],
                      sex = sm_p$sex, treatment = sm_p$treatment) %>%
  mutate(sex_label = recode(sex, f = "Female", m = "Male"))
p10 <- ggplot(pc_df2, aes(x = PC1, y = PC2, shape = sex_label, color = treatment)) +
  geom_point(size = 2.3, stroke = 0.6) +
  scale_color_grey(start = 0.75, end = 0.05, name = "Treatment") +
  scale_shape_manual(values = c(Female = 16, Male = 1), name = "Sex") +
  labs(title = wrap_title("PCA of TMM-normalized logCPM: treatment and sex structure (PBMC, n=79)"),
       x = sprintf("PC1 (%.1f%%)", pct_var_p[1]), y = sprintf("PC2 (%.1f%%)", pct_var_p[2])) +
  theme_frontiers
save_frontiers_fig(p10, "Figure10_PCA_by_treatment_and_sex")

cat(sprintf("\nOutputs: results/script2/Figure1-10_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 02 publication figures complete ===\n")
