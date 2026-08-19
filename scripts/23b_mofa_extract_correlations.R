# Fix-up for scripts/23_mofa_rebuild.R: correlate_factors_with_covariates()
# with return_data=TRUE returns a plain (factor x covariate) matrix in this
# MOFA2 version, not a list with $coeff as script 23 assumed (crashed at
# this step only, after all 3 models were already trained and saved -- no
# retraining needed here, just re-extracting from the saved fits).

suppressMessages({ library(dplyr); library(readr) })

extract_corr_table <- function(res) {
  if (is.null(res) || is.null(res$corr_data)) return(NULL)
  m <- res$corr_data
  as.data.frame(as.table(m)) %>%
    setNames(c("factor", "covariate", "neg_log10_pval")) %>%
    mutate(cohort = res$cohort, p_value = 10^(-neg_log10_pval))
}

res_pooled <- readRDS("results/mofa_rebuild_pooled_fit.rds")
res_f <- readRDS("results/mofa_rebuild_FEMALE_fit.rds")
res_m <- readRDS("results/mofa_rebuild_MALE_fit.rds")

corr_all <- bind_rows(lapply(list(res_pooled, res_f, res_m), extract_corr_table)) %>% arrange(p_value)
write_csv(corr_all, "results/tables/Table7_mofa_factor_covariate_pvalues.csv")

cat("=== MOFA+ rebuild: factor x covariate association p-values (top 20) ===\n")
print(head(corr_all %>% select(cohort, factor, covariate, p_value), 20))
resp_rows <- corr_all %>% filter(covariate == "response")
cat(sprintf("\nFactor <-> RESPONSE specifically: %d/%d nominal p<0.05\n",
            sum(resp_rows$p_value < 0.05, na.rm = TRUE), nrow(resp_rows)))
print(resp_rows %>% select(cohort, factor, p_value))

variance_by_cohort <- lapply(list(pooled = res_pooled, FEMALE = res_f, MALE = res_m), function(res) {
  MOFA2::calculate_variance_explained(res$fit)$r2_per_factor$group1
})
cat("\nVariance explained per view, Factor 1 (top factor), by cohort:\n")
for (nm in names(variance_by_cohort)) { cat(" ", nm, ":\n"); print(round(variance_by_cohort[[nm]][1, ], 3)) }

cat("\nDone.\n")
