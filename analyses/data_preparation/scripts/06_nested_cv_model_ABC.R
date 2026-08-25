#!/usr/bin/env Rscript
# Script 06 (the centerpiece rigor check): nested-CV Model A (transcriptomics
# only), B (methylomics only), C (integrated), sex-stratified, drug as an
# unpenalized covariate. Genome-wide FDR correction found nothing (script
# 05) -- but the original study's own approach did not rely on genome-wide
# FDR either; it used a nominal-threshold feature list plus a
# cross-validated classifier, and that is the design replicated here,
# properly leakage-safe:
#
#   For EVERY outer CV fold: (1) rank genes/CpGs by a moderated t-test
#   (limma, drug-adjusted) computed ONLY on that fold's training patients,
#   (2) keep the top K, (3) fit an elastic-net classifier (drug unpenalized)
#   on that fold's training data restricted to those K features, (4) predict
#   the held-out fold. Feature selection therefore NEVER sees the test fold
#   -- exactly the discipline the earlier candidate-panel pipeline used for
#   its Model A/B/C comparison, now applied to genome-wide, in-fold-selected
#   features instead of an externally-sourced panel.
#
# Benchmark: Tao et al. 2021 (PMID 32909363) report per-drug single-omics
# classifier accuracy of 79-88% (DEG-based) and 84.7-88% (DMP-based) using
# their own differential-feature + random-forest pipeline (not sex-stratified,
# not a joint multi-omics integration). Our AUROC is compared against those
# published accuracies as context, not as a statistically paired test (their
# per-drug models used a different validation scheme, so this is descriptive
# benchmarking, not a formal significance test against their result).

suppressMessages({
  library(limma)
  library(glmnet)
  library(pROC)
  library(PRROC)
  library(caret)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("models", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 06: nested-CV Model A/B/C (response-driven, in-fold feature selection) =====\n")

OUTER_FOLDS <- 5
OUTER_REPEATS <- 10
TOP_K_EXPR <- 100
TOP_K_METH <- 200

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")

# Per-probe/gene mean-imputation, computed from TRAINING columns only,
# applied to both train and test columns -- the test set never contributes
# to the imputation statistic, so no held-out information leaks in. A no-op
# for transcriptomics (Model A's logcpm has no NAs); applies for
# methylomics (Model B/C's mval).
impute_fold_matrix <- function(X, train_idx, test_idx) {
  X_train <- X[, train_idx, drop = FALSE]; X_test <- X[, test_idx, drop = FALSE]
  train_mean <- rowMeans(X_train, na.rm = TRUE)
  na_train <- which(rowSums(is.na(X_train)) > 0)
  for (i in na_train) { if (is.na(train_mean[i])) next; idx <- is.na(X_train[i, ]); X_train[i, idx] <- train_mean[i] }
  na_test <- which(rowSums(is.na(X_test)) > 0)
  for (i in na_test) { if (is.na(train_mean[i])) next; idx <- is.na(X_test[i, ]); X_test[i, idx] <- train_mean[i] }
  list(train = X_train, test = X_test)
}

nested_cv_response_driven <- function(X_full, sex_ids, responder, drug, top_k, seed_offset) {
  n <- length(sex_ids)
  y_num <- as.integer(responder == "resp")
  oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
  for (rep_i in seq_len(OUTER_REPEATS)) {
    set.seed(1000 + seed_offset + rep_i)
    folds <- createFolds(responder, k = OUTER_FOLDS, list = TRUE)
    for (f in folds) {
      train_idx <- setdiff(seq_len(n), f)
      if (n_distinct(y_num[train_idx]) < 2) next
      Xf <- impute_fold_matrix(X_full, train_idx, f)
      # feature selection strictly on train_idx columns only (fold discipline)
      sel_feats <- tryCatch({
        design <- model.matrix(~ resp + dr, data = data.frame(resp = responder[train_idx], dr = drug[train_idx]))
        fit <- eBayes(lmFit(Xf$train, design))
        tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
        head(rownames(tt), top_k)
      }, error = function(e) NULL)
      if (is.null(sel_feats) || length(sel_feats) < 2) next
      drug_dummy_train <- model.matrix(~ drug[train_idx])[, -1, drop = FALSE]
      drug_dummy_test <- model.matrix(~ drug)[f, -1, drop = FALSE]
      X_train <- cbind(drug_dummy_train, t(Xf$train[sel_feats, , drop = FALSE]))
      X_test <- cbind(drug_dummy_test, t(Xf$test[sel_feats, , drop = FALSE]))
      penalty <- c(rep(0, ncol(drug_dummy_train)), rep(1, length(sel_feats)))
      cvfit <- tryCatch(cv.glmnet(X_train, y_num[train_idx], family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = penalty),
                         error = function(e) NULL)
      if (is.null(cvfit)) next
      oof[f, rep_i] <- as.numeric(predict(cvfit, X_test, s = "lambda.min", type = "response"))
    }
  }
  rowMeans(oof, na.rm = TRUE)
}

compute_metrics <- function(y_num, prob) {
  ok <- !is.na(prob); y_num <- y_num[ok]; prob <- prob[ok]
  roc_obj <- roc(y_num, prob, quiet = TRUE, direction = "<")
  pr <- pr.curve(scores.class0 = prob[y_num == 1], scores.class1 = prob[y_num == 0], curve = FALSE)
  pred_class <- as.integer(prob >= 0.5)
  tp <- sum(pred_class == 1 & y_num == 1); tn <- sum(pred_class == 0 & y_num == 0)
  fp <- sum(pred_class == 1 & y_num == 0); fn <- sum(pred_class == 0 & y_num == 1)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp)
  accuracy <- (tp + tn) / (tp + tn + fp + fn)
  list(metrics = tibble(auroc = as.numeric(roc_obj$auc), auroc_ci_lo = ci.auc(roc_obj)[1], auroc_ci_hi = ci.auc(roc_obj)[3],
                          auprc = pr$auc.integral, accuracy = accuracy, sensitivity = sens, specificity = spec,
                          balanced_accuracy = (sens + spec) / 2, f1 = 2 * tp / (2 * tp + fp + fn)),
       roc_obj = roc_obj)
}

run_for_sex <- function(sex_label) {
  cat(sprintf("\n[%s]\n", sex_label))
  cohort <- matching %>% filter(sex == substr(sex_label, 1, 1), !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids))
  responder <- factor(ifelse(meta$response == "no", "non", "resp"), levels = c("non", "resp"))
  drug <- factor(meta$treatment)
  y_num <- as.integer(responder == "resp")

  logcpm <- rna_pbmc$logcpm[, ids]
  mval <- meth_qc$mvalue[, ids]  # NA preserved -- imputed per-fold (impute_fold_matrix), never globally, to avoid leaking held-out patients into the imputation statistic

  cat(sprintf("      n=%d (%d responder, %d nonresponder), %d ADA / %d ETN. Top-%d expr + top-%d meth features selected per fold.\n",
              length(ids), sum(y_num == 1), sum(y_num == 0), sum(drug == "Adalimumab"), sum(drug == "Etanercept"), TOP_K_EXPR, TOP_K_METH))

  prob_A <- nested_cv_response_driven(logcpm, ids, responder, drug, TOP_K_EXPR, 10000)
  prob_B <- nested_cv_response_driven(mval, ids, responder, drug, TOP_K_METH, 20000)
  # Model C: select top features independently per omics layer (same per-fold discipline), concatenate, single elastic net
  nested_cv_integrated <- function(seed_offset) {
    n <- length(ids)
    oof <- matrix(NA_real_, nrow = n, ncol = OUTER_REPEATS)
    for (rep_i in seq_len(OUTER_REPEATS)) {
      set.seed(1000 + seed_offset + rep_i)
      folds <- createFolds(responder, k = OUTER_FOLDS, list = TRUE)
      for (f in folds) {
        train_idx <- setdiff(seq_len(n), f)
        if (n_distinct(y_num[train_idx]) < 2) next
        mvf <- impute_fold_matrix(mval, train_idx, f)
        sel_e <- tryCatch({
          design <- model.matrix(~ resp + dr, data = data.frame(resp = responder[train_idx], dr = drug[train_idx]))
          tt <- topTable(eBayes(lmFit(logcpm[, train_idx, drop = FALSE], design)), coef = 2, number = Inf, sort.by = "P")
          head(rownames(tt), TOP_K_EXPR / 2)
        }, error = function(e) NULL)
        sel_m <- tryCatch({
          design <- model.matrix(~ resp + dr, data = data.frame(resp = responder[train_idx], dr = drug[train_idx]))
          tt <- topTable(eBayes(lmFit(mvf$train, design)), coef = 2, number = Inf, sort.by = "P")
          head(rownames(tt), TOP_K_METH / 2)
        }, error = function(e) NULL)
        if (is.null(sel_e) || is.null(sel_m) || length(sel_e) < 2 || length(sel_m) < 2) next
        drug_dummy_train <- model.matrix(~ drug[train_idx])[, -1, drop = FALSE]
        drug_dummy_test <- model.matrix(~ drug)[f, -1, drop = FALSE]
        X_train <- cbind(drug_dummy_train, t(logcpm[sel_e, train_idx, drop = FALSE]), t(mvf$train[sel_m, , drop = FALSE]))
        X_test <- cbind(drug_dummy_test, t(logcpm[sel_e, f, drop = FALSE]), t(mvf$test[sel_m, , drop = FALSE]))
        penalty <- c(rep(0, ncol(drug_dummy_train)), rep(1, length(sel_e) + length(sel_m)))
        cvfit <- tryCatch(cv.glmnet(X_train, y_num[train_idx], family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = penalty), error = function(e) NULL)
        if (is.null(cvfit)) next
        oof[f, rep_i] <- as.numeric(predict(cvfit, X_test, s = "lambda.min", type = "response"))
      }
    }
    rowMeans(oof, na.rm = TRUE)
  }
  prob_C <- nested_cv_integrated(30000)

  res_A <- compute_metrics(y_num, prob_A); res_B <- compute_metrics(y_num, prob_B); res_C <- compute_metrics(y_num, prob_C)
  cat(sprintf("      AUROC: A(expr)=%.3f, B(meth)=%.3f, C(integrated)=%.3f | Accuracy: A=%.3f, B=%.3f, C=%.3f\n",
              res_A$metrics$auroc, res_B$metrics$auroc, res_C$metrics$auroc, res_A$metrics$accuracy, res_B$metrics$accuracy, res_C$metrics$accuracy))

  test_AC <- tryCatch(roc.test(res_A$roc_obj, res_C$roc_obj, method = "delong"), error = function(e) NULL)
  test_BC <- tryCatch(roc.test(res_B$roc_obj, res_C$roc_obj, method = "delong"), error = function(e) NULL)
  stat_tests <- tibble(sex = sex_label, comparison = c("A_vs_C", "B_vs_C"),
                        delong_p = c(ifelse(is.null(test_AC), NA, test_AC$p.value), ifelse(is.null(test_BC), NA, test_BC$p.value)),
                        auc_diff = c(res_C$metrics$auroc - res_A$metrics$auroc, res_C$metrics$auroc - res_B$metrics$auroc))
  cat(sprintf("      DeLong A vs C: p=%.4f | B vs C: p=%.4f\n", stat_tests$delong_p[1], stat_tests$delong_p[2]))

  list(perf = bind_rows(res_A$metrics %>% mutate(sex = sex_label, model = "A_transcriptomics", .before = 1),
                          res_B$metrics %>% mutate(sex = sex_label, model = "B_methylomics", .before = 1),
                          res_C$metrics %>% mutate(sex = sex_label, model = "C_integrated", .before = 1)),
       stat_tests = stat_tests,
       oof = list(prob_A = prob_A, prob_B = prob_B, prob_C = prob_C, y = responder, drug = drug, ids = ids))
}

result_female <- run_for_sex("female")
result_male <- run_for_sex("male")

perf_all <- bind_rows(result_female$perf, result_male$perf)
stat_tests_all <- bind_rows(result_female$stat_tests, result_male$stat_tests)
oof_all <- list(female = result_female$oof, male = result_male$oof)

write_csv(perf_all, "results/tables/Table6_nested_cv_model_performance.csv")
write_csv(stat_tests_all, "results/tables/Table7_nested_cv_statistical_tests.csv")
saveRDS(oof_all, "models/nested_cv_results.rds")

benchmark <- tibble(
  source = c("Tao et al. 2021 (published)", "Tao et al. 2021 (published)", "This analysis", "This analysis"),
  sex = c("pooled/not stratified", "pooled/not stratified", "female", "male"),
  metric = c("DEG-based accuracy (per drug, range)", "DMP-based accuracy (per drug, range)", "Integrated model accuracy (nested CV, out-of-fold)", "Integrated model accuracy (nested CV, out-of-fold)"),
  value = c("0.79-0.89", "0.847-0.88", sprintf("%.3f", result_female$perf$accuracy[result_female$perf$model == "C_integrated"]), sprintf("%.3f", result_male$perf$accuracy[result_male$perf$model == "C_integrated"]))
)
write_csv(benchmark, "results/tables/Table8_benchmark_vs_published.csv")
cat("\n=== Benchmark vs published (Tao et al. 2021) ===\n")
print(benchmark)

cat("\nOutputs: results/tables/Table6-8_*.csv, models/nested_cv_results.rds\n")

## ===========================================================================
## Publication-quality figures (Frontiers in Immunology grayscale spec, same
## as scripts 02/03: 18 cm max width, 600 dpi, theme_frontiers) -- built
## directly from this script's already-computed outputs (perf_all,
## stat_tests_all, benchmark, oof_all), no disk round-trip, no new analysis.
## ===========================================================================
dir.create("results/script6", showWarnings = FALSE, recursive = TRUE)
cat("\n===== Script 06: nested-CV Model A/B/C publication figures (Frontiers in Immunology grayscale) =====\n")

## Frontiers in Immunology figure spec (see scripts/02, 03 for the source
## citation: frontiersin.org/journals/immunology/for-authors/author-guidelines):
##   - resolution: 300 dpi minimum at final size, RGB color mode
##   - width: 1 column (85 mm) or 2 columns / full width (180 mm, hard max)
##   - smallest visible text >= 8 pt at actual size; lines >= 2 pt wide
## Every figure is built to the SAME 18 cm width so the set reads as one
## consistent panel style; height is one of three fixed values chosen by
## content shape, never by trial and error.
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script6/%s.jpg", name), plot, width = width_cm, height = height_cm,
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

model_labels <- c(A_transcriptomics = "A: Transcriptomics", B_methylomics = "B: Methylomics", C_integrated = "C: Integrated")
perf_fig <- perf_all %>% mutate(model_label = factor(model_labels[model], levels = model_labels),
                                 sex_label = tools::toTitleCase(sex))

## -------------------------------------------------------------------------
## Figure 1: AUROC + 95% CI by model and sex -- the headline comparison of
## single-omics (A, B) vs integrated (C), against the chance line (0.5).
## -------------------------------------------------------------------------
cat("[Figure 1/5] AUROC with 95% CI, Model A vs B vs C, by sex...\n")
p1 <- ggplot(perf_fig, aes(x = model_label, y = auroc, fill = sex_label)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, color = "black") +
  geom_col(color = "black", width = 0.65, position = position_dodge(width = 0.75)) +
  geom_errorbar(aes(ymin = auroc_ci_lo, ymax = auroc_ci_hi), width = 0.15, linewidth = 0.4,
                position = position_dodge(width = 0.75)) +
  scale_fill_manual(values = c(Female = "grey75", Male = "grey35")) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(title = wrap_title("Nested-CV AUROC by model and sex (chance = 0.5)"),
       subtitle = wrap_sub("Out-of-fold AUROC, 5-fold x 10-repeat nested CV; feature selection performed strictly within training folds each repeat"),
       x = NULL, y = "AUROC (95% CI)", fill = "Sex") +
  theme_frontiers
save_frontiers_fig(p1, "Figure1_AUROC_model_comparison")

## -------------------------------------------------------------------------
## Figure 2: out-of-fold ROC curves, Model A/B/C, faceted by sex.
## -------------------------------------------------------------------------
cat("[Figure 2/5] ROC curves per model, by sex...\n")
roc_to_df <- function(r, label) {
  df <- data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities, group = label)
  df <- df[order(df$fpr, df$tpr), ]
  df <- rbind(data.frame(fpr = 0, tpr = 0, group = label), df, data.frame(fpr = 1, tpr = 1, group = label))
  df[!duplicated(df), ]
}
model_short <- c(A = "A: Transcriptomics", B = "B: Methylomics", C = "C: Integrated")
roc_df_all <- bind_rows(lapply(names(oof_all), function(sex_key) {
  d <- oof_all[[sex_key]]
  y_num <- as.integer(d$y == "resp")
  bind_rows(lapply(c("A", "B", "C"), function(m) {
    p <- d[[paste0("prob_", m)]]
    ok <- !is.na(p)
    r <- roc(y_num[ok], p[ok], quiet = TRUE, direction = "<")
    df <- roc_to_df(r, model_short[m])
    df$sex <- tools::toTitleCase(sex_key)
    df$auc <- as.numeric(r$auc)
    df
  }))
}))
roc_df_all$group <- factor(roc_df_all$group, levels = model_short)
roc_df_all$sex <- factor(roc_df_all$sex, levels = c("Female", "Male"))

auc_labels <- roc_df_all %>% distinct(sex, group, auc) %>%
  group_by(sex) %>%
  summarise(label = paste(sprintf("%s: %.2f", group, auc), collapse = "\n"), .groups = "drop")

p2 <- ggplot(roc_df_all, aes(x = fpr, y = tpr, linetype = group)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
  geom_step(direction = "vh", linewidth = 0.7, color = "black") +
  geom_text(data = auc_labels, aes(x = 0.6, y = 0.16, label = label), inherit.aes = FALSE,
            hjust = 0, size = 2.6, lineheight = 0.9) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  facet_wrap(~sex) +
  coord_equal() +
  labs(title = wrap_title("Out-of-fold ROC curves, Model A/B/C, by sex"),
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)", linetype = "Model") +
  theme_frontiers
save_frontiers_fig(p2, "Figure2_ROC_curves_by_sex")

## -------------------------------------------------------------------------
## Figure 3: full out-of-fold performance metrics (accuracy, sensitivity,
## specificity, balanced accuracy, F1) by model, faceted by sex.
## -------------------------------------------------------------------------
cat("[Figure 3/5] Full performance metrics (accuracy, sensitivity, specificity, balanced accuracy, F1)...\n")
metrics_long <- perf_fig %>%
  select(sex_label, model_label, accuracy, sensitivity, specificity, balanced_accuracy, f1) %>%
  pivot_longer(cols = c(accuracy, sensitivity, specificity, balanced_accuracy, f1), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, accuracy = "Accuracy", sensitivity = "Sensitivity", specificity = "Specificity",
                          balanced_accuracy = "Balanced\naccuracy", f1 = "F1"),
         metric = factor(metric, levels = c("Accuracy", "Sensitivity", "Specificity", "Balanced\naccuracy", "F1")))

p3 <- ggplot(metrics_long, aes(x = metric, y = value, fill = model_label)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, color = "black") +
  geom_col(color = "black", width = 0.7, position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("A: Transcriptomics" = "grey85", "B: Methylomics" = "grey55", "C: Integrated" = "grey20")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  facet_wrap(~sex_label, ncol = 1) +
  labs(title = wrap_title("Full out-of-fold performance metrics by model and sex"),
       x = NULL, y = "Value", fill = "Model") +
  theme_frontiers
save_frontiers_fig(p3, "Figure3_performance_metrics_by_model", height_cm = FIG_H_STACKED)

## -------------------------------------------------------------------------
## Figure 4: DeLong pairwise comparison of the integrated model (C) against
## each single-omics model (A, B) -- does integration significantly help?
## -------------------------------------------------------------------------
cat("[Figure 4/5] DeLong pairwise comparison (A vs C, B vs C)...\n")
stat_tests_fig <- stat_tests_all %>%
  mutate(sex_label = tools::toTitleCase(sex),
         comparison_label = recode(comparison,
                                    A_vs_C = "Integrated vs\nTranscriptomics",
                                    B_vs_C = "Integrated vs\nMethylomics"),
         sig = delong_p < 0.05)

p4 <- ggplot(stat_tests_fig, aes(x = comparison_label, y = auc_diff, fill = sex_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black") +
  geom_col(color = "black", width = 0.6, position = position_dodge(width = 0.7)) +
  geom_text(aes(label = sprintf("p=%.3f%s", delong_p, ifelse(sig, "*", "")),
                vjust = ifelse(auc_diff >= 0, -0.6, 1.5)),
            position = position_dodge(width = 0.7), size = 2.7) +
  scale_fill_manual(values = c(Female = "grey75", Male = "grey35")) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(title = wrap_title("DeLong test: integrated model (C) vs single-omics (A, B)"),
       subtitle = wrap_sub("AUC(integrated) minus AUC(single-omics); positive = integration improved AUROC. * indicates DeLong p < 0.05"),
       x = NULL, y = "Δ AUROC (Integrated − Single-omics)", fill = "Sex") +
  theme_frontiers
save_frontiers_fig(p4, "Figure4_delong_pairwise_comparison")

## -------------------------------------------------------------------------
## Figure 5: this analysis' integrated-model accuracy vs Tao et al. 2021
## published per-drug accuracy ranges -- descriptive benchmark context only.
## -------------------------------------------------------------------------
cat("[Figure 5/5] Benchmark vs Tao et al. 2021 (published)...\n")
bench2 <- benchmark %>%
  mutate(
    lo = ifelse(grepl("-", value), as.numeric(sub("-.*", "", value)), as.numeric(value)),
    hi = ifelse(grepl("-", value), as.numeric(sub(".*-", "", value)), as.numeric(value)),
    is_published = source == "Tao et al. 2021 (published)",
    # BUG FIX: both published rows (DEG-based, DMP-based) shared a label
    # (source + sex) since neither varies within them -- geom_col collapsed
    # them into one x-category and silently dropped a bar. Label must be
    # unique per row; fold the metric type in for published rows.
    label = ifelse(is_published,
                    paste0("Tao et al. 2021 (published)\n", sub(" \\(per drug.*", "", metric)),
                    paste0("This analysis\n(", tools::toTitleCase(sex), ")"))
  )

p5 <- ggplot(bench2, aes(x = reorder(label, lo), y = (lo + hi) / 2, fill = is_published)) +
  geom_col(color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.4) +
  scale_fill_manual(values = c(`TRUE` = "grey70", `FALSE` = "grey25"), guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  coord_flip() +
  labs(title = wrap_title("Integrated-model accuracy vs Tao et al. 2021 (published)"),
       subtitle = wrap_sub("Published: per-drug DEG/DMP-based accuracy range, sexes pooled, different validation scheme (descriptive comparison, not a paired test). This analysis: nested-CV out-of-fold accuracy, integrated model, sex-stratified"),
       x = NULL, y = "Accuracy") +
  theme_frontiers
save_frontiers_fig(p5, "Figure5_benchmark_vs_published", height_cm = FIG_H_STACKED)

cat(sprintf("\nOutputs: results/tables/Table6-8_*.csv, models/nested_cv_results.rds, results/script6/Figure1-5_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 06 (nested-CV Model A/B/C + publication figures) complete ===\n")
