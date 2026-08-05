#!/usr/bin/env Rscript
## Build patient-level FULL-feature multi-omics matrices (no candidate-gene /
## candidate-CpG restriction): all PBMC RNA-seq genes x all EPIC methylation
## CpGs, for every patient with BOTH omics layers at baseline.
##
## Source: GSE138746 (RNA-seq, PBMC/CD14/CD4 count matrices -- PBMC used here
## to match tissue with the methylation array) + GSE138653 (Illumina EPIC
## methylation, PBMC, beta values).

suppressMessages(library(data.table))

rawdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data/raw"
outdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

get_row <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "\t"), lines, value = TRUE)[1]
  parts <- strsplit(ln, "\t")[[1]][-1]
  gsub('^"|"$', "", parts)
}
get_char_row <- function(lines, key) {
  rows <- grep("^!Sample_characteristics_ch1\t", lines, value = TRUE)
  for (r in rows) {
    parts <- gsub('^"|"$', "", strsplit(r, "\t")[[1]][-1])
    if (any(grepl(paste0("^", key, ":"), parts))) {
      return(trimws(sub(paste0("^", key, ":"), "", parts)))
    }
  }
  stop(paste("key not found:", key))
}

## ---------- 1. Methylation (GSE138653) clinical metadata, all 80 patients ----------
meth_lines <- readLines(file.path(rawdir, "GSE138653_header.txt"))

geo_acc  <- get_row(meth_lines, "!Sample_geo_accession")
title    <- get_row(meth_lines, "!Sample_title")
sex      <- get_char_row(meth_lines, "Sex")
age      <- get_char_row(meth_lines, "age")
drug     <- get_char_row(meth_lines, "drug")
response <- get_char_row(meth_lines, "response")
rf       <- get_char_row(meth_lines, "rfposneg")
accp     <- get_char_row(meth_lines, "anticcpposneg")
smoking  <- get_char_row(meth_lines, "smokingstatus")
height   <- get_char_row(meth_lines, "height")
weight   <- get_char_row(meth_lines, "weight")

pid <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", title)))

meth_meta <- data.table(
  gsm_meth = geo_acc, title_meth = title, patient_id = pid,
  sex = toupper(sex), age = as.numeric(age), drug = drug,
  eular_response = response,
  rf_positive = rf, accp_positive = accp, smoking_status = smoking,
  height_cm = as.numeric(height), weight_kg = as.numeric(weight)
)
stopifnot(nrow(meth_meta) == 80, uniqueN(meth_meta$patient_id) == 80)
cat("Methylation clinical metadata:", nrow(meth_meta), "patients\n")

## ---------- 2. RNA-seq (GSE138746) PBMC counts, ALL genes ----------
pbmc <- fread(file.path(rawdir, "PBMC_counts.csv"))
setnames(pbmc, 1, "ensembl")
titles <- setdiff(names(pbmc), "ensembl")

pid_rna    <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", titles)))
drug_code  <- sub("^[A-Za-z0-9]+_([A-Za-z])_.*", "\\1", titles)
resp_code  <- sub("^[A-Za-z0-9]+_[A-Za-z]_([a-z])_.*", "\\1", titles)
stopifnot(!anyDuplicated(pid_rna))

expr_mat <- as.matrix(pbmc[, ..titles])
rownames(expr_mat) <- pbmc$ensembl
colnames(expr_mat) <- pid_rna
cat("Full PBMC expression matrix:", nrow(expr_mat), "genes x", ncol(expr_mat), "RNA-seq samples\n")

## sanity check patient linkage: RNA-seq title codes vs methylation clinical metadata
link_chk <- data.table(patient_id = pid_rna, drug_code = drug_code, resp_code = resp_code)
link_chk <- merge(link_chk, meth_meta[, .(patient_id, drug, eular_response)], by = "patient_id")
link_chk[, drug_match := (drug_code == "A" & drug == "Ada") | (drug_code == "E" & drug == "Etn")]
link_chk[, resp_match := (resp_code == "n" & eular_response == "no") |
                          (resp_code == "m" & eular_response == "moderate") |
                          (resp_code == "g" & eular_response == "good")]
cat("Patient-ID linkage check: drug matches", sum(link_chk$drug_match), "/", nrow(link_chk),
    "| response matches", sum(link_chk$resp_match), "/", nrow(link_chk), "\n")
stopifnot(all(link_chk$drug_match), all(link_chk$resp_match))

## ---------- 3. Methylation (GSE138653) beta values, ALL CpGs ----------
cat("\nReading full EPIC methylation matrix (~735k CpGs x 80 patients) -- this takes a bit...\n")
meth_full <- fread(cmd = paste("gzcat", shQuote(file.path(rawdir, "GSE138653_series_matrix.txt.gz"))),
                    skip = 78, header = TRUE, nrows = 735297)
setnames(meth_full, 1, "cpg_id")
gsm_cols <- setdiff(names(meth_full), "cpg_id")
stopifnot(setequal(gsm_cols, meth_meta$gsm_meth))

meth_mat <- as.matrix(meth_full[, ..gsm_cols])
rownames(meth_mat) <- meth_full$cpg_id
gsm_to_pid <- setNames(meth_meta$patient_id, meth_meta$gsm_meth)
colnames(meth_mat) <- gsm_to_pid[colnames(meth_mat)]
cat("Full methylation matrix:", nrow(meth_mat), "CpGs x", ncol(meth_mat), "patients\n")

## ---------- 4. Restrict to patients with BOTH omics layers ----------
matched_patients <- intersect(colnames(expr_mat), colnames(meth_mat))
cat("\nPatients with BOTH full PBMC expression AND full methylation:",
    length(matched_patients), "/ 80\n")
missing_from_rna <- setdiff(meth_meta$patient_id, colnames(expr_mat))
if (length(missing_from_rna)) cat("  (no RNA-seq sample for patient_id:", paste(missing_from_rna, collapse=","), "-- excluded)\n")

expr_mat <- expr_mat[, matched_patients]
meth_mat <- meth_mat[, matched_patients]
meta <- meth_meta[patient_id %in% matched_patients]
setorder(meta, patient_id)
expr_mat <- expr_mat[, meta$patient_id]
meth_mat <- meth_mat[, meta$patient_id]
stopifnot(identical(colnames(expr_mat), meta$patient_id),
          identical(colnames(meth_mat), meta$patient_id))

meta[, response_binary := fifelse(eular_response == "no", "NonResponder", "Responder")]
cat("\nFinal matched cohort:", nrow(meta), "patients\n")
print(table(meta$sex, meta$eular_response))

## ---------- 5. Save ----------
fwrite(meta, file.path(outdir, "patient_clinical_metadata.csv"))
saveRDS(expr_mat, file.path(outdir, "expression_ALLGENES_PBMC_matrix.rds"))
saveRDS(meth_mat, file.path(outdir, "methylation_ALLCPG_matrix.rds"))

cat("\nSaved:\n")
cat(" ", file.path(outdir, "patient_clinical_metadata.csv"), "--", nrow(meta), "patients x", ncol(meta), "clinical vars\n")
cat(" ", file.path(outdir, "expression_ALLGENES_PBMC_matrix.rds"), "--", nrow(expr_mat), "genes x", ncol(expr_mat), "patients\n")
cat(" ", file.path(outdir, "methylation_ALLCPG_matrix.rds"), "--", nrow(meth_mat), "CpGs x", ncol(meth_mat), "patients\n")
cat("\nDone.\n")
