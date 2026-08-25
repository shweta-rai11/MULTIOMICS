#!/usr/bin/env Rscript
# Script 03 (spec section 24, Methylation QC): QC and normalization of
# GSE138653 EPIC-array methylation data, from the submitter-processed beta
# matrix + raw signal/detection-p-value matrix. No per-sample IDAT files are
# available in this GEO deposit (confirmed: data/raw/idat/ is empty; only
# GSE138653_RAW.tar's manifest, MatrixSignal.csv.gz, and
# MatrixProcessed_Raw.csv.gz are present) -- this precludes minfi's full
# raw-intensity preprocessing (background correction, Noob, dye-bias
# correction), a documented limitation carried through to interpretation.
# QC here is detection-p-value-based probe/sample filtering applied on top of
# the submitter-normalized beta values, plus a manual raw-signal-based beta
# recomputation as an independent cross-check of the provided AVG_Beta column.
# All samples are PBMC (spec section 4: no CD14/CD4 methylation exists in
# this dataset).

suppressMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

set.seed(1)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 03: methylation QC and normalization =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
sample_map <- matching %>% filter(!is.na(methylation_sample)) %>%
  select(patient_id, sex, response, treatment, sample_id = methylation_sample)
cat(sprintf("[1/6] %d matched patients with methylation data (from script 01).\n", nrow(sample_map)))

## ---------------------------------------------------------------------
## 1. Load submitter-processed beta + detection p-values
## ---------------------------------------------------------------------
cat("[2/6] Reading GSE138653_MatrixProcessed_Raw.csv.gz (beta values + detection p)...\n")
beta_cols <- paste0(sample_map$sample_id, "__AVG_Beta")
pval_cols <- paste0(sample_map$sample_id, "__DectionPval")  # note: matches the (misspelled) column suffix in the raw file
processed <- fread(cmd = "gunzip -c data/raw/GSE138653_MatrixProcessed_Raw.csv.gz",
                    select = c("ID_REF", beta_cols, pval_cols))
stopifnot(all(beta_cols %in% names(processed)), all(pval_cols %in% names(processed)))
n_probes_raw <- nrow(processed)
cat(sprintf("      %d probes x %d samples loaded.\n", n_probes_raw, nrow(sample_map)))

probe_ids <- processed$ID_REF
beta_mat <- as.matrix(processed[, ..beta_cols]); colnames(beta_mat) <- sample_map$patient_id; rownames(beta_mat) <- probe_ids
pval_mat <- as.matrix(processed[, ..pval_cols]); colnames(pval_mat) <- sample_map$patient_id; rownames(pval_mat) <- probe_ids
rm(processed); gc(verbose = FALSE)

## ---------------------------------------------------------------------
## 2. Detection-p QC: per-sample failure rate, per-probe failure rate
## ---------------------------------------------------------------------
cat("[3/6] Detection p-value QC...\n")
DETP_THRESH <- 0.01
sample_fail_rate <- colMeans(pval_mat > DETP_THRESH, na.rm = TRUE)
probe_fail_rate  <- rowMeans(pval_mat > DETP_THRESH, na.rm = TRUE)

SAMPLE_FAIL_MAX <- 0.05   # exclude samples failing detection on >5% of probes
PROBE_FAIL_MAX  <- 0.01   # keep probes that fail detection in <=1% of samples

bad_samples <- names(sample_fail_rate)[sample_fail_rate > SAMPLE_FAIL_MAX]
if (length(bad_samples) > 0) {
  cat(sprintf("      WARNING: %d sample(s) exceed %.0f%% probe detection-failure rate and are dropped: %s\n",
              length(bad_samples), SAMPLE_FAIL_MAX * 100, paste(bad_samples, collapse = ", ")))
} else {
  cat("      OK: no samples exceed the detection-failure threshold.\n")
}
keep_samples <- setdiff(colnames(beta_mat), bad_samples)

keep_probes <- probe_fail_rate <= PROBE_FAIL_MAX
cat(sprintf("      %d/%d probes retained after per-probe detection filtering (threshold: fail in <=%.0f%% of samples).\n",
            sum(keep_probes), n_probes_raw, PROBE_FAIL_MAX * 100))

## Save the FULL pre-filter fail-rate vectors (all n_probes_raw probes, all
## patients with methylation data) separately, before beta_mat/pval_mat are
## subset below -- the main output RDS only keeps post-filter rates for the
## retained probes/samples, which is not enough to show what filtering
## actually did. This small artifact is what the sample/probe QC figures
## below are built from.
saveRDS(list(sample_fail_rate_all = sample_fail_rate, probe_fail_rate_all = probe_fail_rate,
             DETP_THRESH = DETP_THRESH, SAMPLE_FAIL_MAX = SAMPLE_FAIL_MAX, PROBE_FAIL_MAX = PROBE_FAIL_MAX,
             n_probes_raw = n_probes_raw, n_samples_raw = ncol(beta_mat), bad_samples = bad_samples),
        "data/processed/methylation_detection_rates_full.rds")

beta_mat <- beta_mat[keep_probes, keep_samples, drop = FALSE]
pval_mat <- pval_mat[keep_probes, keep_samples, drop = FALSE]
sample_map <- sample_map %>% filter(patient_id %in% keep_samples)

## ---------------------------------------------------------------------
## 3. Cross-check: recompute beta from raw signal for a probe subsample
##    (independent validation that provided AVG_Beta is Illumina-standard)
## ---------------------------------------------------------------------
cat("[4/6] Cross-checking provided beta against raw-signal-derived beta (subsample)...\n")
check_probes <- sample(rownames(beta_mat), min(2000, nrow(beta_mat)))
sig_cols_needed <- as.vector(rbind(paste0(sample_map$sample_id[1:5], "__UnmethylatedSignal"),
                                    paste0(sample_map$sample_id[1:5], "__MethylatedSignal")))
sig <- fread(cmd = "gunzip -c data/raw/GSE138653_MatrixSignal.csv.gz", select = c("ID_REF", sig_cols_needed))
sig <- sig[sig$ID_REF %in% check_probes, ]
recon_errs <- c()
recon_df_list <- list()
for (pid in sample_map$sample_id[1:5]) {
  U <- sig[[paste0(pid, "__UnmethylatedSignal")]]; M <- sig[[paste0(pid, "__MethylatedSignal")]]
  beta_recon <- M / (M + U + 100)
  patient <- sample_map$patient_id[sample_map$sample_id == pid]
  beta_given <- beta_mat[sig$ID_REF, patient]
  recon_errs <- c(recon_errs, mean(abs(beta_recon - beta_given), na.rm = TRUE))
  recon_df_list[[pid]] <- data.frame(patient_id = patient, probe_id = sig$ID_REF,
                                      beta_provided = as.numeric(beta_given),
                                      beta_recomputed = as.numeric(beta_recon))
}
recon_df <- bind_rows(recon_df_list)
cat(sprintf("      Mean |beta_recomputed - beta_provided| across 5 sampled patients x %d probes: %.4f (standard Illumina formula M/(M+U+100))\n",
            length(check_probes), mean(recon_errs)))
rm(sig); gc(verbose = FALSE)

## ---------------------------------------------------------------------
## 4. M-values
## ---------------------------------------------------------------------
cat("[5/6] Computing M-values (clipped beta to avoid +/-Inf)...\n")
beta_clipped <- pmin(pmax(beta_mat, 1e-4), 1 - 1e-4)
mval_mat <- log2(beta_clipped / (1 - beta_clipped))

saveRDS(list(beta = beta_mat, mvalue = mval_mat, detection_pval = pval_mat,
             sample_map = sample_map, probe_fail_rate = probe_fail_rate[keep_probes],
             sample_fail_rate = sample_fail_rate[keep_samples], beta_crosscheck = recon_df),
        "data/processed/methylation_qc.rds")
write.csv(t(beta_mat), "data/processed/methylation_beta_PBMC_patient_by_cpg.csv", row.names = TRUE)
write.csv(t(mval_mat), "data/processed/methylation_Mvalue_PBMC_patient_by_cpg.csv", row.names = TRUE)

## ---------------------------------------------------------------------
## 5. Summary
## ---------------------------------------------------------------------
cat("[6/6] Summary\n")
qc_summary <- tibble(
  n_probes_raw = n_probes_raw,
  n_probes_retained = nrow(beta_mat),
  n_samples_raw = nrow(matching %>% filter(!is.na(methylation_sample))),
  n_samples_retained = ncol(beta_mat),
  n_female = sum(sample_map$sex == "f"),
  n_male = sum(sample_map$sex == "m"),
  mean_sample_detection_fail_rate = mean(sample_fail_rate[keep_samples]),
  mean_beta_reconstruction_error = mean(recon_errs)
)
print(qc_summary)
write_csv(qc_summary, "results/tables/Methylation_QC_summary.csv")

cat(sprintf("\nOutputs: data/processed/methylation_qc.rds, methylation_beta_PBMC_patient_by_cpg.csv, methylation_Mvalue_PBMC_patient_by_cpg.csv, results/tables/Methylation_QC_summary.csv\n"))
cat("=== Script 03 (methylation QC/normalization) complete ===\n")

## =========================================================================
## Publication figures (Frontiers in Immunology grayscale format): same
## FIG_DPI/FIG_WIDTH_CM/theme_frontiers conventions as script 02's figure
## block, applied here to the methylation QC/normalization evidence instead
## of RNA-seq. Like script 02, this block explicitly RELOADS its inputs from
## this script's own just-written output (data/processed/methylation_qc.rds,
## results/tables/Methylation_QC_summary.csv) rather than depending on
## in-memory variables from the pipeline above -- so this block is
## self-contained and can be re-run on its own without repeating the
## detection-p QC / raw-signal cross-check steps above it. No figures,
## values, or comparisons in this block come from any other script.
## =========================================================================
suppressMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(readr)
})

cat("\n===== Script 03 publication figures (Frontiers in Immunology grayscale format) =====\n")
dir.create("results/script3", showWarnings = FALSE, recursive = TRUE)

qc_fig <- readRDS("data/processed/methylation_qc.rds")
beta_mat <- qc_fig$beta
mval_mat <- qc_fig$mvalue
sample_map <- qc_fig$sample_map
probe_fail_rate <- qc_fig$probe_fail_rate     # QC-passed probes only (post-filter)
sample_fail_rate <- qc_fig$sample_fail_rate   # QC-passed samples only (post-filter)
recon_df <- qc_fig$beta_crosscheck            # per-probe cross-check values from section 3 above
recon_errs <- recon_df %>% group_by(patient_id) %>%
  summarise(err = mean(abs(beta_recomputed - beta_provided), na.rm = TRUE), .groups = "drop") %>% pull(err)
check_probes_n <- length(unique(recon_df$probe_id))

qc_tab <- read_csv("results/tables/Methylation_QC_summary.csv", show_col_types = FALSE)
n_probes_raw_fig <- qc_tab$n_probes_raw
n_probes_retained_fig <- qc_tab$n_probes_retained
n_samples_raw_fig <- qc_tab$n_samples_raw
n_samples_retained_fig <- qc_tab$n_samples_retained

## Full PRE-filter detection fail-rate vectors (all n_probes_raw probes, all
## n_samples_raw patients, before either exclusion step) -- saved by section
## 2 above. Needed for figures 1-2 to show what filtering actually removed,
## which the post-filter-only fields in methylation_qc.rds cannot show.
qc_det <- readRDS("data/processed/methylation_detection_rates_full.rds")
sample_fail_rate_all <- qc_det$sample_fail_rate_all
probe_fail_rate_all <- qc_det$probe_fail_rate_all
DETP_THRESH_FIG <- qc_det$DETP_THRESH
SAMPLE_FAIL_MAX_FIG <- qc_det$SAMPLE_FAIL_MAX
PROBE_FAIL_MAX_FIG <- qc_det$PROBE_FAIL_MAX

## Frontiers in Immunology figure spec (frontiersin.org/journals/immunology/for-authors/author-guidelines):
##   300 dpi minimum at final size, RGB; width 85 mm (1 column) or 180 mm
##   (2 column/full width, hard maximum); smallest text >= 8 pt, lines >= 2 pt;
##   figure must not exceed one page. Same fixed 180 mm width and the same
##   three fixed heights as script 02, so the whole figure set (script 01-03)
##   reads as one consistent panel style.
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
FIG_SQ <- 14
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script3/%s.jpg", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, bg = "white")
}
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

n_probes_m <- nrow(beta_mat)
n_samples_m <- ncol(beta_mat)

## -------------------------------------------------------------------------
## Figure 1: per-sample detection p-value failure rate, ALL n_samples_raw
## patients with methylation data, ordered and split by pass/fail against
## the real SAMPLE_FAIL_MAX threshold. The reason sample-level QC was
## applied at all -- mirrors script 02 Figure 1 (library size per sample).
## -------------------------------------------------------------------------
cat("[Figure 1/9] Per-sample detection failure rate (all patients)...\n")
fail_df <- data.frame(patient_id = names(sample_fail_rate_all), fail_rate = sample_fail_rate_all) %>%
  arrange(fail_rate) %>%
  mutate(rank = row_number(), status = ifelse(fail_rate > SAMPLE_FAIL_MAX_FIG, "Excluded", "Retained"))
p1 <- ggplot(fail_df, aes(x = rank, y = fail_rate * 100, fill = status)) +
  geom_col(width = 0.8) +
  geom_hline(yintercept = SAMPLE_FAIL_MAX_FIG * 100, linetype = "dashed", linewidth = 0.4) +
  scale_fill_manual(values = c(Retained = "grey50", Excluded = "black"), name = NULL) +
  labs(title = sprintf("Per-sample detection p-value failure rate (all methylation patients, n=%d)", n_samples_raw_fig),
       subtitle = wrap_sub(sprintf("Dashed line = %.0f%% exclusion threshold (detection p > %.2f); %d/%d samples passed (%d excluded)",
                                    SAMPLE_FAIL_MAX_FIG * 100, DETP_THRESH_FIG,
                                    n_samples_raw_fig - length(qc_det$bad_samples), n_samples_raw_fig, length(qc_det$bad_samples))),
       x = "Sample index (ordered by failure rate)", y = "% probes failing detection") +
  theme_frontiers
save_frontiers_fig(p1, "Figure1_sample_detection_failure_rate")

## -------------------------------------------------------------------------
## Figure 2: per-probe detection p-value failure rate distribution, ALL
## n_probes_raw probes, split by pass/fail against the real PROBE_FAIL_MAX
## threshold -- shows exactly what probe-level QC filtering removed. Mirrors
## the filtering-rationale role of script 02 Figure 1.
## -------------------------------------------------------------------------
cat("[Figure 2/9] Per-probe detection failure rate distribution (all probes)...\n")
probe_fail_df <- data.frame(fail_rate = probe_fail_rate_all) %>%
  mutate(status = ifelse(fail_rate > PROBE_FAIL_MAX_FIG, "Excluded", "Retained"))
p2 <- ggplot(probe_fail_df, aes(x = fail_rate * 100, fill = status)) +
  geom_histogram(color = "black", linewidth = 0.15, bins = 60) +
  geom_vline(xintercept = PROBE_FAIL_MAX_FIG * 100, linetype = "dashed", linewidth = 0.5) +
  scale_fill_manual(values = c(Retained = "grey70", Excluded = "black"), name = NULL) +
  scale_y_log10() +
  labs(title = sprintf("Per-probe detection p-value failure rate (all probes, n=%s)", format(n_probes_raw_fig, big.mark = ",")),
       subtitle = wrap_sub(sprintf("Dashed line = %.0f%% exclusion threshold; %s/%s probes (%.1f%%) fail detection in more samples than this and are dropped",
                                    PROBE_FAIL_MAX_FIG * 100, format(sum(probe_fail_df$status == "Excluded"), big.mark = ","),
                                    format(n_probes_raw_fig, big.mark = ","), 100 * mean(probe_fail_df$status == "Excluded"))),
       x = "% samples failing detection", y = "Number of probes (log10 scale)") +
  theme_frontiers
save_frontiers_fig(p2, "Figure2_probe_detection_failure_rate")

## -------------------------------------------------------------------------
## Figure 3: cross-check validation -- distribution of (raw-signal-
## recomputed beta) minus (submitter-provided beta), the independent check
## built into section 3 of this script. A histogram tightly centered on 0
## confirms the provided AVG_Beta column is standard Illumina-formula beta
## (a scatterplot of near-identical values is uninformative here since the
## two agree almost exactly -- the error distribution is the real result).
## -------------------------------------------------------------------------
cat("[Figure 3/9] Beta cross-check: recomputed - provided error distribution...\n")
recon_df <- recon_df %>% mutate(error = beta_recomputed - beta_provided)
p3 <- ggplot(recon_df, aes(x = error)) +
  geom_histogram(fill = "grey70", color = "black", linewidth = 0.2, bins = 60) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_y_log10() +
  labs(title = wrap_title("Validation: raw-signal-recomputed beta minus submitter-provided beta"),
       subtitle = wrap_sub(sprintf("5 patients x %d probes (%s point comparisons); mean absolute error = %.2e; dashed line = zero error",
                                    check_probes_n, format(nrow(recon_df), big.mark = ","), mean(recon_errs))),
       x = "Recomputed beta - provided beta", y = "Number of probe/patient pairs (log10 scale)") +
  theme_frontiers
save_frontiers_fig(p3, "Figure3_beta_crosscheck_validation")

## -------------------------------------------------------------------------
## Figure 4: distribution shape -- beta values vs M-values, pooled across a
## random subset of probes/samples. Demonstrates why M-values (near-Gaussian,
## unbounded) are preferred for downstream statistics over bounded, bimodal
## beta values (Du et al. 2010, BMC Bioinformatics). Mirrors script 02 Fig 5.
## -------------------------------------------------------------------------
cat("[Figure 4/9] Distribution shape: beta vs M-value...\n")
set.seed(5)
psamp <- sample(seq_len(n_probes_m), min(3000, n_probes_m))
ssamp <- sample(seq_len(n_samples_m), min(20, n_samples_m))
dist_df <- bind_rows(
  data.frame(value = as.vector(beta_mat[psamp, ssamp]), panel = "Beta value (bounded [0,1])"),
  data.frame(value = as.vector(mval_mat[psamp, ssamp]), panel = "M-value (log2 ratio, unbounded)")
) %>% mutate(panel = factor(panel, levels = c("Beta value (bounded [0,1])", "M-value (log2 ratio, unbounded)")))
p4 <- ggplot(dist_df, aes(x = value)) +
  geom_histogram(aes(y = after_stat(density)), fill = "grey70", color = "black", linewidth = 0.2, bins = 60) +
  facet_wrap(~panel, scales = "free") +
  labs(title = wrap_title("Distribution shape: beta values vs M-values"),
       x = "Value", y = "Density") +
  theme_frontiers
save_frontiers_fig(p4, "Figure4_distribution_beta_vs_Mvalue")

## -------------------------------------------------------------------------
## Figure 5: mean-variance relationship across CpGs -- beta vs M-value. Beta
## variance collapses toward the [0,1] boundaries (heteroscedastic); M-value
## variance is comparatively stable, the statistical rationale for modeling
## on M-values. Mirrors script 02 Figure 4.
## -------------------------------------------------------------------------
cat("[Figure 5/9] Mean-variance relationship: beta vs M-value...\n")
set.seed(6)
psamp2 <- sample(seq_len(n_probes_m), min(3000, n_probes_m))
mean_beta <- rowMeans(beta_mat[psamp2, , drop = FALSE])
var_beta <- apply(beta_mat[psamp2, , drop = FALSE], 1, var)
mean_mval <- rowMeans(mval_mat[psamp2, , drop = FALSE])
var_mval <- apply(mval_mat[psamp2, , drop = FALSE], 1, var)
mv_df <- bind_rows(
  data.frame(x = mean_beta, y = var_beta, panel = "Beta value (mean vs variance)"),
  data.frame(x = mean_mval, y = var_mval, panel = "M-value (mean vs variance)")
) %>% mutate(panel = factor(panel, levels = c("Beta value (mean vs variance)", "M-value (mean vs variance)")))
p5 <- ggplot(mv_df, aes(x = x, y = y)) +
  geom_point(alpha = 0.15, size = 0.5, color = "grey40") +
  geom_smooth(method = "loess", se = FALSE, color = "black", linewidth = 0.6, span = 0.5) +
  facet_wrap(~panel, scales = "free") +
  labs(title = wrap_title("Mean-variance relationship across CpGs: beta vs M-value"),
       x = "Mean across samples", y = "Variance across samples") +
  theme_frontiers
save_frontiers_fig(p5, "Figure5_mean_variance_beta_vs_Mvalue")

## -------------------------------------------------------------------------
## Figure 6: per-sample beta-value density curves, all retained samples
## overlaid, colored by sex. The classic methylation-array QC plot: each
## curve should show the expected trimodal shape (unmethylated ~0,
## intermediate ~0.5, methylated ~1); a shifted or unimodal outlier flags a
## bad array. Mirrors script 02 Figure 7.
## -------------------------------------------------------------------------
cat("[Figure 6/9] Per-sample beta-value density curves...\n")
dens_list_m <- lapply(seq_len(n_samples_m), function(i) {
  d <- density(beta_mat[, i], n = 256, from = 0, to = 1, na.rm = TRUE)
  data.frame(x = d$x, y = d$y, patient_id = colnames(beta_mat)[i], sex = sample_map$sex[i])
})
dens_curves_m <- bind_rows(dens_list_m) %>% mutate(sex_label = recode(sex, f = "Female", m = "Male"))
p6 <- ggplot(dens_curves_m, aes(x = x, y = y, group = patient_id, color = sex_label)) +
  geom_line(alpha = 0.45, linewidth = 0.3) +
  scale_color_manual(values = c(Female = "grey15", Male = "grey65"), name = "Sex") +
  labs(title = wrap_title(sprintf("Per-sample beta-value density curves (all %d retained PBMC samples)", n_samples_m)),
       subtitle = wrap_sub("Each line = one sample's full beta distribution -- look for any shifted or non-trimodal outlier"),
       x = "Beta value", y = "Density") +
  theme_frontiers
save_frontiers_fig(p6, "Figure6_per_sample_beta_density_overlay")

## -------------------------------------------------------------------------
## Figure 7: sample-sample Pearson correlation heatmap on M-values,
## clustering-ordered. Visible off-diagonal blocks indicate outlier clusters
## or batch structure. Mirrors script 02 Figure 8.
## -------------------------------------------------------------------------
cat("[Figure 7/9] Sample-sample correlation heatmap (M-values)...\n")
mval_cc <- mval_mat[complete.cases(mval_mat), , drop = FALSE]  # cor()/prcomp() cannot take NA; ~0.44% of beta/M-values are NA even after QC (occasional per-sample probe dropout), so figures 7-9 use the complete-case CpG subset
cor_mat_m <- cor(mval_cc)
hc_m <- hclust(as.dist(1 - cor_mat_m))
ord_ids_m <- colnames(mval_mat)[hc_m$order]
cor_df_m <- as.data.frame(as.table(cor_mat_m[hc_m$order, hc_m$order]))
colnames(cor_df_m) <- c("sample_x", "sample_y", "r")
cor_df_m <- cor_df_m %>% mutate(sample_x = factor(sample_x, levels = ord_ids_m), sample_y = factor(sample_y, levels = ord_ids_m))
p7 <- ggplot(cor_df_m, aes(x = sample_x, y = sample_y, fill = r)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "black", name = "Pearson r") +
  labs(title = wrap_title(sprintf("Sample-sample correlation heatmap, M-values (PBMC, n=%d)", n_samples_m)),
       subtitle = wrap_sub(sprintf("%s complete-case CpGs (no missing values across all samples)", format(nrow(mval_cc), big.mark = ","))),
       x = NULL, y = NULL) +
  coord_fixed() +
  theme_frontiers + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                           panel.grid = element_blank())
save_frontiers_fig(p7, "Figure7_sample_correlation_heatmap", width_cm = FIG_SQ, height_cm = FIG_SQ)

## -------------------------------------------------------------------------
## Figure 8: PCA of M-values colored by drug response, shaped by sex --
## checks whether response shows methylome-wide structure, and whether sex
## is a visible confound of it. Mirrors script 02 Figure 9.
## -------------------------------------------------------------------------
cat("[Figure 8/9] PCA (M-values) colored by response, shaped by sex...\n")
pca_m <- prcomp(t(mval_cc), scale. = TRUE)
pct_var_m <- round(100 * pca_m$sdev[1:2]^2 / sum(pca_m$sdev^2), 1)
pc_df_m <- data.frame(patient_id = colnames(mval_cc), PC1 = pca_m$x[, 1], PC2 = pca_m$x[, 2],
                       sex = sample_map$sex, response = sample_map$response) %>%
  mutate(sex_label = recode(sex, f = "Female", m = "Male"),
         response_label = factor(recode(response, good = "Good", moderate = "Moderate", no = "No response"),
                                  levels = c("No response", "Moderate", "Good")))
p8 <- ggplot(pc_df_m, aes(x = PC1, y = PC2, shape = sex_label, color = response_label)) +
  geom_point(size = 2.3, stroke = 0.6) +
  scale_color_grey(start = 0.75, end = 0.05, name = "Response") +
  scale_shape_manual(values = c(Female = 16, Male = 1), name = "Sex") +
  labs(title = wrap_title(sprintf("PCA of M-values: response and sex structure (PBMC, n=%d)", n_samples_m)),
       subtitle = wrap_sub(sprintf("%s complete-case CpGs", format(nrow(mval_cc), big.mark = ","))),
       x = sprintf("PC1 (%.1f%%)", pct_var_m[1]), y = sprintf("PC2 (%.1f%%)", pct_var_m[2])) +
  theme_frontiers
save_frontiers_fig(p8, "Figure8_PCA_by_response_and_sex")

## -------------------------------------------------------------------------
## Figure 9: PCA of M-values colored by treatment (drug type), shaped by sex.
## Mirrors script 02 Figure 10.
## -------------------------------------------------------------------------
cat("[Figure 9/9] PCA (M-values) colored by treatment, shaped by sex...\n")
pc_df_m2 <- data.frame(patient_id = colnames(mval_cc), PC1 = pca_m$x[, 1], PC2 = pca_m$x[, 2],
                        sex = sample_map$sex, treatment = sample_map$treatment) %>%
  mutate(sex_label = recode(sex, f = "Female", m = "Male"))
p9 <- ggplot(pc_df_m2, aes(x = PC1, y = PC2, shape = sex_label, color = treatment)) +
  geom_point(size = 2.3, stroke = 0.6) +
  scale_color_grey(start = 0.75, end = 0.05, name = "Treatment") +
  scale_shape_manual(values = c(Female = 16, Male = 1), name = "Sex") +
  labs(title = wrap_title(sprintf("PCA of M-values: treatment and sex structure (PBMC, n=%d)", n_samples_m)),
       subtitle = wrap_sub(sprintf("%s complete-case CpGs", format(nrow(mval_cc), big.mark = ","))),
       x = sprintf("PC1 (%.1f%%)", pct_var_m[1]), y = sprintf("PC2 (%.1f%%)", pct_var_m[2])) +
  theme_frontiers
save_frontiers_fig(p9, "Figure9_PCA_by_treatment_and_sex")

cat(sprintf("\nOutputs: results/script3/Figure1-9_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 03 publication figures complete ===\n")
