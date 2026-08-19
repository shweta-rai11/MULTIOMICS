# Phase 1 (spec section 2-4): reconstruct patient/sample matching from raw
# GEO metadata for GSE138653 (methylation, PBMC only, EPIC array) and
# GSE138746 (RNA-seq, PBMC + CD14+ monocytes + CD4+ T cells).
#
# Patients are NOT matched by row order or GSM ID. GSE138746 carries an
# explicit `studysubjectid` field; GSE138653 does not, so patients are
# cross-matched between series via an exact-match clinical fingerprint
# (age, height, weight, RF, anti-CCP, hemoglobin count, leucocyte count,
# sex, drug, response, cell type) that is independently verified to be
# unique per patient before being trusted as a join key.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
})

set.seed(1)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("metadata", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

parse_series_matrix <- function(path) {
  lines <- readLines(gzfile(path))
  meta_lines <- lines[grepl("^!Sample_", lines)]
  split_row <- function(l) {
    parts <- str_split(l, "\t")[[1]]
    key <- parts[1]
    vals <- gsub('^"|"$', "", parts[-1])
    list(key = key, vals = vals)
  }
  rows <- lapply(meta_lines, split_row)
  n_samples <- length(rows[[1]]$vals)

  df <- tibble(.rows = n_samples)
  char_idx <- 0
  for (r in rows) {
    key <- r$key
    if (key == "!Sample_characteristics_ch1") {
      char_idx <- char_idx + 1
      # infer field name from the "field: value" pattern in this row
      field_names <- str_trim(str_extract(r$vals, "^[^:]+(?=:)"))
      field_name <- na.omit(unique(tolower(field_names)))[1]
      field_name <- gsub("[^a-z0-9]+", "_", field_name)
      values <- str_trim(str_remove(r$vals, "^[^:]+:\\s*"))
      colname <- paste0("chr_", char_idx, "_", field_name)
      df[[colname]] <- values
    } else {
      short <- gsub("^!Sample_", "", key)
      df[[short]] <- r$vals
    }
  }
  df
}

meth <- parse_series_matrix("data/raw/GSE138653_series_matrix.txt.gz")
rna  <- parse_series_matrix("data/raw/GSE138746_series_matrix.txt.gz")

cat("GSE138653 (methylation) columns:\n"); print(names(meth))
cat("\nGSE138746 (RNA-seq) columns:\n"); print(names(rna))
cat("\nGSE138653 n samples:", nrow(meth), "\n")
cat("GSE138746 n samples:", nrow(rna), "\n")

# --- standardize field names -------------------------------------------
meth_std <- meth %>%
  transmute(
    gsm_meth = geo_accession,
    title_meth = title,
    cell_type = chr_2_cell_type,
    sex = toupper(chr_3_sex),
    age = as.numeric(chr_4_age),
    drug = chr_5_drug,
    response = chr_6_response,
    height = as.numeric(chr_7_height),
    smoking_status = chr_8_smokingstatus,
    alcohol_units_week = suppressWarnings(as.numeric(chr_9_alcoholuseunitsweek)),
    weight = as.numeric(chr_10_weight),
    rf_positive = chr_11_rfposneg,
    accp_positive = chr_12_anticcpposneg,
    hemoglobin_count = as.numeric(chr_13_hemoglobinecount),
    leucocyte_count = as.numeric(chr_14_leucocytencount)
  )

rna_std <- rna %>%
  transmute(
    gsm_rna = geo_accession,
    title_rna = title,
    studysubjectid = chr_6_studysubjectid,
    cell_type = chr_2_cell_type,
    sex = toupper(chr_3_sex),
    age = as.numeric(chr_5_age),
    drug = chr_7_drug,
    response = chr_8_response,
    height = as.numeric(chr_9_height),
    smoking_status = chr_10_alcoholuseunitsweek,   # mislabeled field in GEO; values are smoking codes
    weight = as.numeric(chr_11_weight),
    rf_positive = chr_12_rf,
    accp_positive = chr_13_anti_ccp,
    hemoglobin_count = as.numeric(chr_14_hemoglobinecount),
    leucocyte_count = as.numeric(chr_15_leucocytencount),
    trombocyte_count = as.numeric(chr_16_trombocytencount)
  )

# normalize categorical codings to a common vocabulary
norm_drug <- function(x) case_when(
  str_detect(tolower(x), "^etn|etanercept") ~ "Etanercept",
  str_detect(tolower(x), "^ada|adalimumab") ~ "Adalimumab",
  TRUE ~ x
)
norm_rf <- function(x) case_when(
  tolower(x) %in% c("y", "positive") ~ "Positive",
  tolower(x) %in% c("n", "negative") ~ "Negative",
  TRUE ~ x
)
meth_std <- meth_std %>% mutate(drug = norm_drug(drug), rf_positive = norm_rf(rf_positive), accp_positive = norm_rf(accp_positive))
rna_std  <- rna_std  %>% mutate(drug = norm_drug(drug), rf_positive = norm_rf(rf_positive), accp_positive = norm_rf(accp_positive))

# GSE138746 has 3 cell types; keep only PBMC rows for cross-series matching
# (methylation is PBMC-only), but retain the full RNA table separately for
# the RNA-only / cell-type-specific analyses later.
rna_pbmc <- rna_std %>% filter(cell_type == "PBMC")

cat("\nGSE138746 PBMC-only samples:", nrow(rna_pbmc), "\n")
cat("GSE138653 samples (all PBMC):", nrow(meth_std), "\n")

# --- fingerprint match ---------------------------------------------------
fp_cols <- c("age", "height", "weight", "hemoglobin_count", "leucocyte_count",
             "sex", "drug", "response", "rf_positive", "accp_positive")

make_fp <- function(df) {
  df %>%
    mutate(fingerprint = paste(age, height, weight, hemoglobin_count,
                                leucocyte_count, sex, drug, response,
                                rf_positive, accp_positive, sep = "|"))
}
meth_fp <- make_fp(meth_std)
rna_fp  <- make_fp(rna_pbmc)

# sanity check: is the fingerprint unique per patient within each series?
cat("\nFingerprint uniqueness check:\n")
cat("  methylation: ", n_distinct(meth_fp$fingerprint), " unique / ", nrow(meth_fp), " samples\n", sep = "")
cat("  RNA (PBMC):  ", n_distinct(rna_fp$fingerprint), " unique / ", nrow(rna_fp), " samples\n", sep = "")

matched <- inner_join(rna_fp, meth_fp, by = "fingerprint", suffix = c("_rna", "_meth"))
cat("\nFingerprint-matched patients (RNA-PBMC <-> methylation):", nrow(matched), "\n")

unmatched_rna  <- anti_join(rna_fp, meth_fp, by = "fingerprint")
unmatched_meth <- anti_join(meth_fp, rna_fp, by = "fingerprint")
cat("Unmatched RNA-PBMC samples:", nrow(unmatched_rna), "\n")
cat("Unmatched methylation samples:", nrow(unmatched_meth), "\n")

# cross-check: does the title numeric suffix agree with the fingerprint match,
# where both are available? (independent corroboration, not the join key itself)
extract_num <- function(x) as.integer(str_extract(x, "\\d+$"))
matched <- matched %>%
  mutate(num_rna = extract_num(title_rna), num_meth = extract_num(title_meth),
         title_number_agrees = num_rna == num_meth)
cat("\nTitle-number agreement with fingerprint match:",
    sum(matched$title_number_agrees, na.rm = TRUE), "/", nrow(matched), "\n")

stopifnot(all(matched$title_number_agrees))  # if this fails, fingerprint join is unsafe -- stop and investigate

# --- assign a stable patient_id and pull in ALL RNA cell types ----------
patient_key <- matched %>%
  transmute(patient_num = num_rna, fingerprint,
            gsm_rna_pbmc = gsm_rna, gsm_meth,
            sex = sex_rna, age = age_rna, drug = drug_rna, response = response_rna,
            rf_positive = rf_positive_rna, accp_positive = accp_positive_rna,
            height = height_rna, weight = weight_rna,
            hemoglobin_count = hemoglobin_count_rna, leucocyte_count = leucocyte_count_rna,
            smoking_status = smoking_status_meth,           # only methylation series carries this cleanly
            alcohol_units_week) %>%
  arrange(patient_num) %>%
  mutate(patient_id = sprintf("RA%03d", patient_num))

# attach CD14 / CD4 RNA GSMs for the same patients (by fingerprint minus
# cell_type, i.e. same clinical profile, different cell_type)
fp_no_ct <- function(df) df %>% mutate(fp_ct = paste(age, height, weight, hemoglobin_count,
                                                       leucocyte_count, sex, drug, response,
                                                       rf_positive, accp_positive, sep = "|"))
rna_all_fp <- fp_no_ct(rna_std)
patient_key_fp <- patient_key %>%
  mutate(fp_ct = paste(age, height, weight, hemoglobin_count, leucocyte_count,
                        sex, drug, response, rf_positive, accp_positive, sep = "|"))

cd14 <- rna_all_fp %>% filter(cell_type == "Monocytes") %>% select(fp_ct, gsm_rna_cd14 = gsm_rna, title_rna_cd14 = title_rna)
cd4  <- rna_all_fp %>% filter(cell_type == "CD4+ T cells") %>% select(fp_ct, gsm_rna_cd4 = gsm_rna, title_rna_cd4 = title_rna)

master <- patient_key_fp %>%
  left_join(cd14, by = "fp_ct") %>%
  left_join(cd4, by = "fp_ct") %>%
  select(-fp_ct, -fingerprint)

cat("\nMaster table (GEO sample-record level): ", nrow(master), " patients\n")
cat("  with CD14 RNA sample record:", sum(!is.na(master$gsm_rna_cd14)), "\n")
cat("  with CD4  RNA sample record:", sum(!is.na(master$gsm_rna_cd4)), "\n")

# --- CRITICAL: a GEO sample record existing is not the same as the sample's
# read counts actually being present in the deposited count matrices. Check
# real data availability against the count-matrix column headers directly
# (do not assume GEO metadata presence implies usable RNA-seq data). -------
pbmc_counts_cols <- tolower(colnames(read.csv("data/raw/PBMC_counts.csv", nrows = 1))[-1])
cd14_counts_cols <- tolower(colnames(read.csv("data/raw/CD14_counts.csv", nrows = 1))[-1])
cd4_counts_cols  <- tolower(colnames(read.csv("data/raw/CD4_counts.csv",  nrows = 1))[-1])

master <- master %>%
  mutate(
    title_rna_pbmc = str_replace(title_rna_cd14, "^(?i)cd14", "PBMC"),
    has_pbmc_counts = tolower(title_rna_pbmc) %in% pbmc_counts_cols,
    has_cd14_counts = !is.na(gsm_rna_cd14) & tolower(title_rna_cd14) %in% cd14_counts_cols,
    has_cd4_counts  = !is.na(gsm_rna_cd4)  & tolower(title_rna_cd4)  %in% cd4_counts_cols
  )

cat("\nActual deposited RNA-seq count-matrix availability (the true usable N):\n")
cat("  PBMC counts present:", sum(master$has_pbmc_counts), "/", nrow(master), "\n")
cat("  CD14 counts present:", sum(master$has_cd14_counts), "/", nrow(master), "\n")
cat("  CD4  counts present:", sum(master$has_cd4_counts),  "/", nrow(master), "\n")

pbmc_gap <- master %>% filter(!has_pbmc_counts) %>% select(patient_id, gsm_meth, gsm_rna_pbmc, sex, age, drug, response)
if (nrow(pbmc_gap) > 0) {
  cat("\nPatients with a GEO PBMC RNA sample record but NO deposited PBMC counts",
      "(methylation-only for PBMC multi-omics purposes):\n")
  print(pbmc_gap)
}

# --- also record RNA-only and methylation-only samples (should be ~0 here
# given GSE138653/138746 are one matched SuperSeries, but check explicitly
# rather than assume) ------------------------------------------------------
rna_only  <- unmatched_rna  %>% select(gsm_rna, title_rna, sex, age, drug, response)
meth_only <- unmatched_meth %>% select(gsm_meth, title_meth, sex, age, drug, response)

write_csv(master, "metadata/patient_sample_matching_table.csv")
write_csv(rna_only, "metadata/rna_only_unmatched_samples.csv")
write_csv(meth_only, "metadata/methylation_only_unmatched_samples.csv")

# --- reconcile against existing chapter clinical metadata (data/patient_clinical_metadata.csv) ---
existing <- read_csv("data/patient_clinical_metadata.csv", show_col_types = FALSE)
cat("\nExisting patient_clinical_metadata.csv: ", nrow(existing), " rows\n")
cmp <- master %>% select(patient_id, gsm_meth, sex, age, drug, response) %>%
  full_join(existing %>% select(patient_id, gsm_meth, sex, age, drug, eular_response),
            by = "gsm_meth", suffix = c("_new", "_existing"))
n_gsm_mismatch <- cmp %>% filter(is.na(patient_id_new) | is.na(patient_id_existing)) %>% nrow()
cat("GSM-methylation join mismatches between rebuild and existing metadata:", n_gsm_mismatch, "\n")
write_csv(cmp, "metadata/reconciliation_vs_existing_clinical_metadata.csv")

# primary analysis cohort: matched PBMC RNA + methylation with ACTUAL
# deposited counts (not just a GEO sample record) -- this is the n that
# feeds every downstream PBMC-based analysis.
master_pbmc_matched <- master %>% filter(has_pbmc_counts)

# --- Table 1: patient/sample matching summary ----------------------------
table1 <- tibble(
  metric = c(
    "Total RNA-seq PBMC sample records (GSE138746 metadata)",
    "Total methylation PBMC samples (GSE138653)",
    "RNA-only patients (no methylation match)",
    "Methylation-only patients (no RNA sample record)",
    "GEO sample record matched, PBMC RNA + methylation",
    "  of which: PBMC RNA counts actually deposited (TRUE matched N)",
    "  of which: PBMC RNA sample record exists but counts missing (methylation-only in practice)",
    "Matched patients with CD14+ counts also deposited",
    "Matched patients with CD4+ counts also deposited",
    "Patients per drug: Adalimumab (PBMC-matched cohort)",
    "Patients per drug: Etanercept (PBMC-matched cohort)",
    "Patients per response: no (PBMC-matched cohort)",
    "Patients per response: moderate (PBMC-matched cohort)",
    "Patients per response: good (PBMC-matched cohort)",
    "Patients per sex: female (PBMC-matched cohort)",
    "Patients per sex: male (PBMC-matched cohort)"
  ),
  value = c(
    nrow(rna_pbmc), nrow(meth_std), nrow(rna_only), nrow(meth_only), nrow(master),
    sum(master$has_pbmc_counts), sum(!master$has_pbmc_counts),
    sum(master_pbmc_matched$has_cd14_counts), sum(master_pbmc_matched$has_cd4_counts),
    sum(master_pbmc_matched$drug == "Adalimumab"), sum(master_pbmc_matched$drug == "Etanercept"),
    sum(master_pbmc_matched$response == "no"), sum(master_pbmc_matched$response == "moderate"),
    sum(master_pbmc_matched$response == "good"),
    sum(master_pbmc_matched$sex == "F"), sum(master_pbmc_matched$sex == "M")
  )
)
write_csv(table1, "results/tables/Table1_patient_sample_matching.csv")
print(table1)

saveRDS(master, "data/processed/patient_matching_master_all80.rds")
saveRDS(master_pbmc_matched, "data/processed/patient_matching_master.rds")
cat("\nPrimary PBMC-matched analysis cohort N =", nrow(master_pbmc_matched), "\n")

cat("\n=== Phase 1 complete ===\n")
cat("Outputs: metadata/patient_sample_matching_table.csv, ",
    "results/tables/Table1_patient_sample_matching.csv, ",
    "data/processed/patient_matching_master.rds\n", sep = "")
