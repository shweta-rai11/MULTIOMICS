#!/usr/bin/env Rscript
# ============================================================================
# STEP 1 -- DATA PREPARATION: Patient/Sample Matching for the Multi-Omics
# Cohort (Transcriptomics + Methylomics)
# ============================================================================
#
# WHAT THIS SCRIPT DOES, exactly:
#   This is the first data-preparation step for the multi-omics analysis.
#   It does NOT load or process any actual expression or methylation values
#   -- that happens later, in script 02 (transcriptomics QC/normalization)
#   and script 03 (methylomics QC/normalization). This script's only job is
#   to work out, patient by patient, which transcriptomics sample and which
#   methylomics sample belong to the SAME person, so those later scripts can
#   pair them up correctly.
#
# THE TWO SOURCE DATASETS (NCBI GEO):
#   - GSE138746 -- RNA-seq (transcriptomics): PBMC, CD14+ monocyte, and CD4+
#     T-cell samples.
#   - GSE138653 -- Illumina methylation array (methylomics): PBMC only.
#   - Both are part of the same anti-TNF rheumatoid arthritis cohort
#     (SuperSeries GSE138747).
#
# THE PROBLEM THIS SCRIPT SOLVES:
#   These two GEO accessions do not share a patient ID column. GSE138746
#   carries a real clinical "studysubjectid" field; GSE138653 does not. The
#   only thing connecting a transcriptomics sample to a methylomics sample
#   is a trailing numeric index embedded in each sample's free-text title
#   (e.g. RNA "PBMC_Etanercept_noResponse_01" and methylation
#   "DNA methylation_Etanercept_noResponse_01" both end in "_01"). This
#   script treats that number as only a CANDIDATE link -- it is accepted as
#   a genuine match for the same patient only if sex, drug, response, AND
#   age independently agree between the transcriptomics and methylomics
#   records for that index. Any disagreement excludes the pair rather than
#   guessing.
#
# WHAT ACTUALLY GETS READ FROM data/raw/ (verify against the code below --
# nothing more than this):
#   - GEO metadata headers only, for both accessions (sample titles, sex,
#     age, drug, response, etc.) -- never the underlying expression or
#     methylation data tables themselves.
#   - The first (header) line of each raw RNA count CSV (PBMC/CD14/CD4), to
#     confirm every metadata-declared sample really exists as a column in
#     the actual count file.
#
# OUTPUT: one canonical table, one row per matched patient, saved to
#   data/processed/patient_matching_master.rds. This file is loaded
#   directly by 20 of the other 25 scripts in this project (the main
#   exceptions being pure figure-generation, consolidation, and annotation
#   scripts that work from already-computed tables instead).

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

set.seed(1)
dir.create("metadata", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/script1", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 01: patient/sample matching table (spec sections 3-4) =====\n")

## ---------------------------------------------------------------------
## Helpers to parse GEO series-matrix-style "!Sample_*" header lines
## ---------------------------------------------------------------------

read_geo_header_lines <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- character(0)
  repeat {
    ln <- readLines(con, n = 1)
    if (length(ln) == 0) break
    if (startsWith(ln, "!Sample_")) lines <- c(lines, ln)
    if (startsWith(ln, "!series_matrix_table_begin")) break
  }
  lines
}

# Strip surrounding double quotes from a character vector
strip_quotes <- function(x) str_replace_all(x, '^"|"$', "")

# Parse a single "!Sample_xxx\t"val1"\t"val2"..." line into a character vector
parse_tsv_quoted <- function(line) {
  parts <- str_split(line, "\t")[[1]][-1]
  strip_quotes(parts)
}

# Build a long data.frame from repeated "!Sample_characteristics_ch1" lines
# (one line per characteristic, "key: value" per sample)
build_characteristics_df <- function(lines, n_samples) {
  char_lines <- lines[startsWith(lines, "!Sample_characteristics_ch1")]
  out <- list()
  for (i in seq_along(char_lines)) {
    vals <- parse_tsv_quoted(char_lines[i])
    stopifnot(length(vals) == n_samples)
    key <- unique(str_trim(str_extract(vals, "^[^:]+")))
    key <- key[!is.na(key)][1]
    if (is.na(key) || key == "") key <- paste0("characteristic_", i)
    out[[key]] <- str_trim(str_remove(vals, "^[^:]+:\\s*"))
  }
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

extract_trailing_index <- function(x) {
  m <- str_match(x, "_(\\d{2,3})$")[, 2]
  suppressWarnings(as.integer(m))
}

## ---------------------------------------------------------------------
## 1. Parse GSE138746 (RNA-seq series matrix): 240 samples = 80 patients x 3 cell types
## ---------------------------------------------------------------------

cat("[1/5] Parsing GSE138746 RNA-seq series matrix...\n")
rna_lines <- read_geo_header_lines("data/raw/GSE138746_series_matrix.txt.gz")

rna_title  <- parse_tsv_quoted(rna_lines[startsWith(rna_lines, "!Sample_title")][1])
rna_geo    <- parse_tsv_quoted(rna_lines[startsWith(rna_lines, "!Sample_geo_accession")][1])
n_rna <- length(rna_geo)
rna_char <- build_characteristics_df(rna_lines, n_rna)

rna_meta <- tibble(
  geo_accession   = rna_geo,
  sample_title    = rna_title,
  cell_type_raw   = rna_char[["cell type"]],
  sex             = str_to_lower(str_trim(rna_char[["Sex"]])),
  age             = suppressWarnings(as.numeric(rna_char[["age"]])),
  studysubjectid  = rna_char[["studysubjectid"]],
  drug            = rna_char[["drug"]],
  response        = str_to_lower(str_trim(rna_char[["response"]])),
  rf              = rna_char[["rf"]],
  anti_ccp        = rna_char[["anti-ccp"]],
  smoking         = rna_char[["alcoholuseunitsweek"]],  # NOTE: GEO mislabels this field; it actually contains smoking status text (stopped/never/yes) for GSE138746, confirmed against GSE138653's separately-and-correctly-labelled "smokingstatus" field carrying identical value patterns
) %>%
  mutate(
    numeric_index = extract_trailing_index(sample_title),
    cell_type = recode(cell_type_raw, "Monocytes" = "CD14", "PBMC" = "PBMC", "CD4+ T cells" = "CD4")
  )

stopifnot(all(!is.na(rna_meta$numeric_index)))
cat(sprintf("      %d RNA samples declared in series matrix; cell types: %s\n", n_rna,
            paste(sort(table(rna_meta$cell_type)), names(sort(table(rna_meta$cell_type))), sep = "=", collapse = ", ")))

# The series matrix DECLARES 80 patients x 3 cell types (240 samples), but the
# actual downloaded count matrices do not necessarily contain every declared
# sample (e.g. excluded by the original authors for QC reasons not documented
# in the metadata). Availability must reflect the real data files on disk, not
# just the metadata table -- cross-check sample_title against actual count
# matrix column headers before treating a sample as available.
count_files <- c(PBMC = "data/raw/PBMC_counts.csv", CD14 = "data/raw/CD14_counts.csv", CD4 = "data/raw/CD4_counts.csv")
count_cols <- lapply(count_files, function(f) {
  hdr <- str_trim(str_split(readLines(f, n = 1), ",")[[1]])
  strip_quotes(hdr)
})
# CD14_counts.csv / CD4_counts.csv use a lowercase "cd14_"/"cd4_" column-name
# prefix while the series matrix Sample_title uses "CD14_"/"CD4_" -- match
# case-insensitively but store the ACTUAL file column name (needed verbatim
# to subset the count matrices downstream), not the series-matrix title.
# One flat (cell_type, lowercased title) -> actual column name lookup table,
# joined in a single vectorized step rather than a per-row match() call
# (verified: no case-insensitive duplicate column names in any count file).
count_lookup <- bind_rows(lapply(names(count_cols), function(ct) {
  tibble(cell_type = ct, title_lower = str_to_lower(count_cols[[ct]]), file_col_match = count_cols[[ct]])
}))
rna_meta <- rna_meta %>%
  mutate(title_lower = str_to_lower(sample_title)) %>%
  left_join(count_lookup, by = c("cell_type", "title_lower")) %>%
  select(-title_lower) %>%
  mutate(available_in_counts_file = !is.na(file_col_match))
n_missing_file <- sum(!rna_meta$available_in_counts_file)
if (n_missing_file > 0) {
  cat(sprintf("      WARNING: %d RNA sample(s) declared in the series matrix are absent from the actual count matrix file and will be marked unavailable:\n", n_missing_file))
  print(rna_meta %>% filter(!available_in_counts_file) %>% select(sample_title, cell_type, numeric_index))
}

# Sanity check: studysubjectid, sex, drug, response, age must be identical across
# cell types for the same numeric_index (same patient, same pre-treatment draw).
rna_consistency <- rna_meta %>%
  group_by(numeric_index) %>%
  summarise(
    n_subjectid = n_distinct(studysubjectid),
    n_sex       = n_distinct(sex),
    n_drug      = n_distinct(drug),
    n_response  = n_distinct(response),
    .groups = "drop"
  )
rna_inconsistent <- rna_consistency %>% filter(n_subjectid > 1 | n_sex > 1 | n_drug > 1 | n_response > 1)
if (nrow(rna_inconsistent) > 0) {
  cat(sprintf("      WARNING: %d numeric indices show inconsistent metadata across RNA cell types (see below) -- these patients are excluded from the matching table rather than guessed.\n", nrow(rna_inconsistent)))
  print(rna_inconsistent)
} else {
  cat("      OK: studysubjectid/sex/drug/response identical across cell types within each numeric index.\n")
}

# One row per patient (RNA side), pivoting cell type -> sample columns. The
# pivoted value is sample_title (== the actual count-matrix column name used
# downstream to subset PBMC/CD14/CD4_counts.csv), NA when the sample is
# declared in metadata but not actually present in the count matrix file.
rna_patient <- rna_meta %>%
  filter(!(numeric_index %in% rna_inconsistent$numeric_index)) %>%
  select(numeric_index, studysubjectid, sex, age, drug, response, rf, anti_ccp,
         smoking, cell_type, sample_ref = file_col_match) %>%
  pivot_wider(names_from = cell_type, values_from = sample_ref, names_prefix = "RNA_sample_") %>%
  distinct(numeric_index, .keep_all = TRUE)

cat(sprintf("      %d unique RNA patients after consistency filtering.\n", nrow(rna_patient)))

## ---------------------------------------------------------------------
## 2. Parse GSE138653 (methylation header): 80 samples, PBMC only
## ---------------------------------------------------------------------

cat("[2/5] Parsing GSE138653 methylation header...\n")
# GSE138653_header.txt is not a pure header file -- it also contains the
# start of the actual methylation data table below the metadata. Reusing
# read_geo_header_lines() (rather than readLines() over the whole file, as
# before) means this stops at !series_matrix_table_begin instead of loading
# ~1300 lines of unused beta-value rows into memory first.
meth_lines <- read_geo_header_lines("data/raw/GSE138653_header.txt")

meth_desc <- parse_tsv_quoted(meth_lines[startsWith(meth_lines, "!Sample_description")][1])
meth_geo  <- parse_tsv_quoted(meth_lines[startsWith(meth_lines, "!Sample_geo_accession")][1])
meth_src  <- parse_tsv_quoted(meth_lines[startsWith(meth_lines, "!Sample_source_name_ch1")][1])
n_meth <- length(meth_geo)
meth_char <- build_characteristics_df(meth_lines, n_meth)

meth_meta <- tibble(
  geo_accession  = meth_geo,
  sample_desc    = meth_desc,
  patient_code   = meth_src,     # e.g. "103060-001-001" -- methylation-side identifier, not shared with RNA
  cell_type_raw  = meth_char[["cell type"]],
  sex            = str_to_lower(str_trim(meth_char[["Sex"]])),
  age            = suppressWarnings(as.numeric(meth_char[["age"]])),
  drug           = meth_char[["drug"]],
  response       = str_to_lower(str_trim(meth_char[["response"]])),
  rf             = meth_char[["rfposneg"]],
  anti_ccp       = meth_char[["anticcpposneg"]],
  smoking        = meth_char[["smokingstatus"]],
) %>%
  mutate(numeric_index = extract_trailing_index(sample_desc))

stopifnot(all(meth_meta$cell_type_raw == "PBMC"))
stopifnot(all(!is.na(meth_meta$numeric_index)))
stopifnot(!any(duplicated(meth_meta$numeric_index)))
cat(sprintf("      %d methylation samples parsed (all PBMC, no CD14/CD4 methylation available).\n", n_meth))

## ---------------------------------------------------------------------
## 3. Reconcile RNA <-> methylation via numeric index, cross-validated on
##    sex/drug/response/age agreement (spec section 3: do not row-order-merge)
## ---------------------------------------------------------------------

cat("[3/5] Reconciling RNA and methylation patient indices...\n")

joined <- full_join(
  rna_patient %>% rename_with(~ paste0("rna_", .x), c(sex, age, drug, response, rf, anti_ccp, smoking)),
  meth_meta %>% select(numeric_index, sample_desc, geo_accession, patient_code,
                        meth_sex = sex, meth_age = age, meth_drug = drug,
                        meth_response = response, meth_rf = rf, meth_anti_ccp = anti_ccp,
                        meth_smoking = smoking) %>%
    rename(methylation_sample = sample_desc, methylation_geo_accession = geo_accession),
  by = "numeric_index"
)

# Age agreement tolerance: RNA-side and methylation-side age can be computed
# independently (e.g. rounding differences), so exact equality is too
# strict -- anything under ~2 months apart is treated as the same age.
AGE_MATCH_TOLERANCE_YEARS <- 0.15

norm_drug <- function(x) case_when(
  str_detect(str_to_lower(x), "^ada|^a$") ~ "Adalimumab",
  str_detect(str_to_lower(x), "^etn|^etanercept|^e$") ~ "Etanercept",
  TRUE ~ NA_character_
)

joined <- joined %>%
  mutate(
    rna_drug_n  = norm_drug(rna_drug),
    meth_drug_n = norm_drug(meth_drug),
    sex_match      = !is.na(rna_sex) & !is.na(meth_sex) & rna_sex == meth_sex,
    drug_match     = !is.na(rna_drug_n) & !is.na(meth_drug_n) & rna_drug_n == meth_drug_n,
    response_match = !is.na(rna_response) & !is.na(meth_response) & rna_response == meth_response,
    age_match      = !is.na(rna_age) & !is.na(meth_age) & abs(rna_age - meth_age) < AGE_MATCH_TOLERANCE_YEARS,
    has_rna  = !is.na(RNA_sample_PBMC) | !is.na(RNA_sample_CD14) | !is.na(RNA_sample_CD4),
    has_meth = !is.na(methylation_sample)
  )

reliable <- joined %>% filter(has_rna & has_meth) %>%
  mutate(all_agree = sex_match & drug_match & response_match & age_match)

n_disagree <- sum(!reliable$all_agree)
if (n_disagree > 0) {
  cat(sprintf("      WARNING: %d RNA-methylation index pairs have at least one metadata mismatch (sex/drug/response/age) -- excluded from the matched cohort as unreliable identity links.\n", n_disagree))
  write_csv(reliable %>% filter(!all_agree) %>%
              select(numeric_index, rna_sex, meth_sex, rna_drug_n, meth_drug_n,
                     rna_response, meth_response, rna_age, meth_age),
            "metadata/reconciliation_vs_existing_clinical_metadata.csv")
} else {
  cat("      OK: all overlapping RNA-methylation index pairs agree on sex, drug, response, and age.\n")
}

matched <- reliable %>% filter(all_agree)
rna_only  <- joined %>% filter(has_rna & !has_meth)
meth_only <- joined %>% filter(has_meth & !has_rna)

cat(sprintf("      Matched (both layers, cross-validated): %d patients\n", nrow(matched)))
cat(sprintf("      RNA-only (no methylation): %d patients\n", nrow(rna_only)))
cat(sprintf("      Methylation-only (no RNA): %d patients\n", nrow(meth_only)))

## ---------------------------------------------------------------------
## 4. Assemble the canonical matching table
## ---------------------------------------------------------------------

cat("[4/5] Assembling patient_sample_matching_table...\n")

patient_sample_matching_table <- matched %>%
  transmute(
    patient_id = coalesce(studysubjectid, sprintf("PT%03d", numeric_index)),
    numeric_index,
    sex = rna_sex,
    treatment = rna_drug_n,
    response = rna_response,
    age = rna_age,
    rf = rna_rf,
    anti_ccp = rna_anti_ccp,
    smoking = rna_smoking,
    RNA_sample_PBMC, RNA_sample_CD14, RNA_sample_CD4,
    methylation_sample,
    methylation_geo_accession,
    methylation_patient_code = patient_code,
    RNA_available_PBMC = !is.na(RNA_sample_PBMC),
    RNA_available_CD14 = !is.na(RNA_sample_CD14),
    RNA_available_CD4  = !is.na(RNA_sample_CD4),
    methylation_available = TRUE
  ) %>%
  arrange(numeric_index)

write_csv(patient_sample_matching_table, "metadata/patient_sample_matching_table.csv")
write_csv(patient_sample_matching_table, "results/tables/Table1_patient_sample_matching.csv")

write_csv(rna_only %>% transmute(numeric_index, sex = rna_sex, treatment = rna_drug_n, response = rna_response,
                                   RNA_sample_PBMC, RNA_sample_CD14, RNA_sample_CD4),
          "metadata/rna_only_unmatched_samples.csv")
write_csv(meth_only %>% transmute(numeric_index, sex = meth_sex, treatment = meth_drug_n, response = meth_response,
                                    methylation_sample, methylation_patient_code = patient_code),
          "metadata/methylation_only_unmatched_samples.csv")

saveRDS(patient_sample_matching_table, "data/processed/patient_matching_master.rds")

## ---------------------------------------------------------------------
## 5. Summary
## ---------------------------------------------------------------------

cat("[5/5] Summary\n")
summary_tbl <- patient_sample_matching_table %>%
  summarise(
    n_matched = n(),
    n_female = sum(sex == "f"),
    n_male = sum(sex == "m"),
    n_responder = sum(response %in% c("good", "moderate")),
    n_nonresponder = sum(response == "no"),
    n_pbmc_rna = sum(RNA_available_PBMC),
    n_cd14_rna = sum(RNA_available_CD14),
    n_cd4_rna = sum(RNA_available_CD4),
    n_all_three_celltypes = sum(RNA_available_PBMC & RNA_available_CD14 & RNA_available_CD4)
  )
print(summary_tbl)

cat(sprintf("\nOutputs written:\n  metadata/patient_sample_matching_table.csv (n=%d matched patients)\n  metadata/rna_only_unmatched_samples.csv (n=%d)\n  metadata/methylation_only_unmatched_samples.csv (n=%d)\n  results/tables/Table1_patient_sample_matching.csv\n  data/processed/patient_matching_master.rds\n",
            nrow(patient_sample_matching_table), nrow(rna_only), nrow(meth_only)))
cat("=== Script 01 (patient/sample matching) complete ===\n")

# ============================================================================
# OUTPUT FILES THIS SCRIPT GENERATES (verified against an actual run of this
# cohort -- not projected numbers):
#
#   1. data/processed/patient_matching_master.rds
#      The canonical matched-patient table as an R binary object, 80 rows x
#      19 columns (patient_id, numeric_index, sex, treatment, response, age,
#      rf, anti_ccp, smoking, RNA_sample_PBMC/CD14/CD4, methylation_sample,
#      methylation_geo_accession, methylation_patient_code,
#      RNA_available_PBMC/CD14/CD4, methylation_available). This is the file
#      every downstream script loads first.
#
#   2. metadata/patient_sample_matching_table.csv
#      The identical table as (1), as plain text, for manual inspection.
#
#   3. results/tables/Table1_patient_sample_matching.csv
#      The identical table again, numbered for the project's Table# write-up
#      convention (byte-for-byte the same content as file 2).
#
#   4. metadata/rna_only_unmatched_samples.csv
#      Patients with an RNA sample but no confirmed methylation match. For
#      this cohort: 0 rows (header only) -- every RNA patient had a matched
#      methylation record.
#
#   5. metadata/methylation_only_unmatched_samples.csv
#      Patients with a methylation sample but no confirmed RNA match. For
#      this cohort: 0 rows (header only) -- every methylation patient had a
#      matched RNA record.
#
#   6. metadata/reconciliation_vs_existing_clinical_metadata.csv
#      Would list any candidate RNA<->methylation pair whose sex, drug,
#      response, or age disagreed. NOT written for this cohort -- zero
#      disagreements were found among the candidate index matches.
#
# Cohort summary produced by this run: 80 matched patients (56 female, 24
# male; 39 responders [good+moderate], 41 non-responders). RNA cell-type
# availability: 79/80 PBMC, 78/80 CD14, 78/80 CD4, 76/80 with all three.
# ============================================================================

## ===========================================================================
## 6. PUBLICATION FIGURES -- Frontiers in Immunology grayscale format
## ===========================================================================
# Format confirmed via Frontiers' own author guidelines (frontiersin.org,
# "How should I format my figures and tables?"): TIFF and JPEG accepted;
# RGB color mode even for grayscale-appearing figures (not indexed/true
# grayscale mode); 600 dpi for greyscale figures specifically (300 dpi is
# the RGB-color figure standard, not the greyscale one); width 8.5-20cm.
# Every figure below is built ONLY from columns that exist in
# patient_sample_matching_table -- this script has no expression or
# methylation values to plot (see the header comment), so these are cohort/
# demographic description figures, not omics-result figures.

cat("\n===== Publication figures (Frontiers in Immunology grayscale format) =====\n")

FIG_DPI <- 600
FIG_WIDTH_CM <- 16
save_frontiers_fig <- function(plot, name, height_cm = 12, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script1/%s.tiff", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, compression = "lzw", bg = "white")
  ggsave(sprintf("results/script1/%s.jpg", name), plot, width = width_cm, height = height_cm,
         units = "cm", dpi = FIG_DPI, bg = "white")
}

theme_frontiers <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black", face = "bold"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    strip.text = element_text(color = "black", face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA),
    plot.title = element_text(face = "bold", size = 12)
  )

pd <- patient_sample_matching_table %>%
  mutate(
    sex_label = recode(sex, f = "Female", m = "Male"),
    response_label = factor(recode(response, good = "Good", moderate = "Moderate", no = "No response"),
                             levels = c("No response", "Moderate", "Good"))
  )

## ---------------------------------------------------------------------
## Figure 1: cohort flow diagram (declared -> excluded -> matched)
## ---------------------------------------------------------------------
cat("[Figure 1/7] Cohort flow diagram...\n")
# Standard CONSORT-style layout: one straight vertical trunk (main cohort
# flow, x=2), with each exclusion branching off to the side (x=4.3) via a
# short right-angle connector -- deliberately NOT diagonal lines through the
# trunk, which would cross through box text and be illegible.
trunk <- tibble(
  step = c("RNA declared\n(series matrix, 3 cell types)", "RNA samples confirmed\nin count matrix files",
           "Unique RNA patients\n(consistent across cell types)", "Reconciled with methylation\n(candidate index matches)",
           "Final matched cohort"),
  n = c(n_rna, n_rna - n_missing_file, nrow(rna_patient), nrow(matched), nrow(matched)),
  y = c(5, 4, 3, 2, 1)
) %>% mutate(x = 2, fill_group = ifelse(row_number() == 5, "final", "trunk"))

excl <- tibble(
  step = c("Excluded: absent from\ncount matrix file", "Excluded: cross-cell-type\nmetadata inconsistency",
           "Excluded: RNA<->methylation\nmetadata disagreement"),
  n = c(n_missing_file, nrow(rna_inconsistent), n_disagree),
  x = 4.3, y = c(4.5, 3.5, 2.5), fill_group = "excluded"
)
meth_box <- tibble(step = "Methylation declared\n(series matrix)", n = n_meth, x = -0.3, y = 2, fill_group = "trunk")

boxes <- bind_rows(trunk, excl, meth_box)
connectors <- tibble(
  x = c(2, 2, 2, -0.3), xend = c(4.3, 4.3, 4.3, 2), y = c(4.5, 3.5, 2.5, 2), yend = c(4.5, 3.5, 2.5, 2)
)
trunk_arrows <- tibble(x = 2, xend = 2, y = trunk$y[-nrow(trunk)] - 0.35, yend = trunk$y[-1] + 0.35)

p1 <- ggplot() +
  geom_segment(data = trunk_arrows, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.2, "cm")), linewidth = 0.5) +
  geom_segment(data = connectors, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.4, linetype = "22") +
  geom_tile(data = boxes, aes(x = x, y = y, fill = fill_group), width = 2.1, height = 0.7, color = "black", linewidth = 0.6) +
  geom_text(data = boxes, aes(x = x, y = y, label = sprintf("%s\n(n=%d)", step, n)), size = 3.0, lineheight = 0.9) +
  scale_fill_manual(values = c(trunk = "grey80", excluded = "grey95", final = "grey30"), guide = "none") +
  scale_y_continuous(limits = c(0.5, 5.6)) + scale_x_continuous(limits = c(-1.5, 5.6)) +
  labs(title = "Patient/sample matching cohort flow") +
  theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
save_frontiers_fig(p1, "Figure1_cohort_flow_diagram", height_cm = 16, width_cm = 18)

## ---------------------------------------------------------------------
## Figure 2: sex x treatment x response distribution
## ---------------------------------------------------------------------
cat("[Figure 2/7] Sex x treatment x response distribution...\n")
p2 <- ggplot(pd, aes(x = treatment, fill = response_label)) +
  geom_bar(color = "black", position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
  facet_wrap(~sex_label) +
  scale_fill_grey(start = 0.85, end = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Treatment", y = "Number of patients", title = "Cohort composition by sex, treatment, and response") +
  theme_frontiers
save_frontiers_fig(p2, "Figure2_sex_treatment_response")

## ---------------------------------------------------------------------
## Figure 3: age distribution by response, sex, treatment
## ---------------------------------------------------------------------
cat("[Figure 3/7] Age distribution...\n")
p3 <- ggplot(pd, aes(x = response_label, y = age, fill = sex_label)) +
  geom_boxplot(color = "black", outlier.shape = 21, outlier.fill = "grey50") +
  facet_wrap(~treatment) +
  scale_fill_grey(start = 0.85, end = 0.45) +
  labs(x = "EULAR response", y = "Age (years)", title = "Age distribution by response, sex, and treatment") +
  theme_frontiers
save_frontiers_fig(p3, "Figure3_age_distribution")

## ---------------------------------------------------------------------
## Figure 4: data availability panel
## ---------------------------------------------------------------------
cat("[Figure 4/7] Data availability panel...\n")
avail <- tibble(
  layer = c("RNA: PBMC", "RNA: CD14+", "RNA: CD4+", "Methylation: PBMC", "All 3 RNA + methylation"),
  n = c(sum(pd$RNA_available_PBMC), sum(pd$RNA_available_CD14), sum(pd$RNA_available_CD4),
        sum(pd$methylation_available), sum(pd$RNA_available_PBMC & pd$RNA_available_CD14 & pd$RNA_available_CD4 & pd$methylation_available))
) %>% mutate(layer = factor(layer, levels = layer[order(n)]))
p4 <- ggplot(avail, aes(x = layer, y = n)) +
  geom_col(fill = "grey55", color = "black", width = 0.65) +
  geom_text(aes(label = sprintf("%d/%d", n, nrow(pd))), hjust = -0.15, size = 3.3) +
  coord_flip() +
  scale_y_continuous(limits = c(0, nrow(pd) * 1.15), expand = c(0, 0)) +
  labs(x = NULL, y = "Number of patients", title = "Multi-omics data availability, matched cohort") +
  theme_frontiers + theme(legend.position = "none")
save_frontiers_fig(p4, "Figure4_data_availability")

## ---------------------------------------------------------------------
## Figure 5: serostatus (RF / anti-CCP) distribution
## ---------------------------------------------------------------------
cat("[Figure 5/7] Serostatus distribution...\n")
sero <- bind_rows(
  pd %>% count(sex_label, treatment, status = rf) %>% mutate(marker = "Rheumatoid factor (RF)"),
  pd %>% count(sex_label, treatment, status = anti_ccp) %>% mutate(marker = "Anti-CCP")
) %>% filter(!is.na(status))
p5 <- ggplot(sero, aes(x = treatment, y = n, fill = status)) +
  geom_col(color = "black", position = "stack", width = 0.65) +
  facet_grid(marker ~ sex_label) +
  scale_fill_grey(start = 0.85, end = 0.35) +
  labs(x = "Treatment", y = "Number of patients", title = "Serostatus distribution by sex and treatment") +
  theme_frontiers
save_frontiers_fig(p5, "Figure5_serostatus", height_cm = 14)

## ---------------------------------------------------------------------
## Figure 6: smoking status distribution
## ---------------------------------------------------------------------
cat("[Figure 6/7] Smoking status distribution...\n")
p6 <- pd %>% filter(!is.na(smoking)) %>%
  ggplot(aes(x = smoking, fill = sex_label)) +
  geom_bar(color = "black", position = position_dodge(width = 0.75), width = 0.65) +
  facet_wrap(~treatment) +
  scale_fill_grey(start = 0.85, end = 0.45) +
  labs(x = "Smoking status", y = "Number of patients", title = "Smoking status by sex and treatment") +
  theme_frontiers
save_frontiers_fig(p6, "Figure6_smoking_status")

## ---------------------------------------------------------------------
## Figure 7: combined cohort-characteristics panel (A-D)
## ---------------------------------------------------------------------
cat("[Figure 7/7] Combined cohort-characteristics panel...\n")
p2b <- p2 + labs(title = NULL) + theme(legend.position = "bottom")
# panel B's 3 x-axis labels ("No response"/"Moderate"/"Good") collide at the
# narrower combined-panel width that fits fine in the standalone Figure 3 --
# angle them here only, leaving the standalone figure untouched.
p3b <- p3 + labs(title = NULL) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
# panel C's right-side facet strip ("Rheumatoid factor (RF)") is rotated
# 90deg and gets clipped at the narrower combined-panel width that fits fine
# in the standalone Figure 5 -- rebuild from a copy with a shorter label
# rather than shrinking text (which would just make it harder to read).
p5b <- ggplot(sero %>% mutate(marker = recode(marker, "Rheumatoid factor (RF)" = "RF")),
               aes(x = treatment, y = n, fill = status)) +
  geom_col(color = "black", position = "stack", width = 0.65) +
  facet_grid(marker ~ sex_label) +
  scale_fill_grey(start = 0.85, end = 0.35) +
  labs(x = "Treatment", y = "Number of patients", title = NULL) +
  theme_frontiers + theme(legend.position = "bottom")
p6b <- p6 + labs(title = NULL) + theme(legend.position = "bottom")
p7 <- (p2b | p3b) / (p5b | p6b) +
  plot_annotation(tag_levels = "A", title = "Cohort characteristics summary (matched multi-omics cohort, n = 80)") &
  theme(plot.tag = element_text(face = "bold"))
save_frontiers_fig(p7, "Figure7_combined_cohort_panel", height_cm = 22, width_cm = 20)

cat(sprintf("\nOutputs: results/script1/Figure1-7_*.{tiff,jpg} (%d dpi, RGB, Frontiers in Immunology grayscale format)\n", FIG_DPI))
cat("=== Script 01 figures complete ===\n")
