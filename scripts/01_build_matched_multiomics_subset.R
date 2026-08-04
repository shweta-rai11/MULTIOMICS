#!/usr/bin/env Rscript
suppressMessages({
  library(data.table)
})

scratch <- "/private/tmp/claude-501/-Users-swetarai-THESIS-SWETA-28-MAY-Thesis-chapters-Research-05-multiomics-sexstratified/29a3f6c0-ae3d-4db0-b66a-c62e940dc5c0/scratchpad/geo_raw"
outdir  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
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

## ---------- 1. Methylation (GSE138653) sample metadata ----------
meth_lines <- readLines(file.path(scratch, "GSE138653_header.txt"))

geo_acc  <- get_row(meth_lines, "!Sample_geo_accession")
title    <- get_row(meth_lines, "!Sample_title")
sex      <- get_char_row(meth_lines, "Sex")
age      <- get_char_row(meth_lines, "age")
drug     <- get_char_row(meth_lines, "drug")
response <- get_char_row(meth_lines, "response")

pid <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", title)))

meth_meta <- data.table(
  gsm_meth = geo_acc,
  title_meth = title,
  patient_id = pid,
  sex = toupper(sex),
  age = as.numeric(age),
  drug_meth = drug,
  eular_response = response
)
stopifnot(nrow(meth_meta) == 80, uniqueN(meth_meta$patient_id) == 80)
cat("Methylation metadata: ", nrow(meth_meta), "patients\n")
print(table(meth_meta$sex, meth_meta$eular_response))

## ---------- 2. RNA-seq (GSE138746) sample titles / accessions ----------
rna_lines <- readLines(gzfile(file.path(scratch, "GSE138746_series_matrix.txt.gz")))
rna_title <- get_row(rna_lines, "!Sample_title")
rna_gsm   <- get_row(rna_lines, "!Sample_geo_accession")

rna_meta <- data.table(gsm_rna = rna_gsm, title_rna = rna_title)
rna_meta[, cell_type := sub("_.*", "", title_rna)]
rna_meta[, patient_id := sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", title_rna)))]
rna_meta[, drug_code := sub("^[A-Za-z0-9]+_([A-Za-z])_.*", "\\1", title_rna)]
rna_meta[, resp_code := sub("^[A-Za-z0-9]+_[A-Za-z]_([a-z])_.*", "\\1", title_rna)]
cat("\nRNA-seq samples by cell type:\n")
print(table(rna_meta$cell_type))

## ---------- 3. Load counts matrices (already gene-filtered to candidate ENSG rows via shell, but load full + subset here) ----------
gene_map <- fread(text = "SYMBOL,ENSEMBL
IKZF3,ENSG00000161405
PGAP3,ENSG00000161395
INPP5B,ENSG00000204084
PHF19,ENSG00000119403
MED1,ENSG00000125686
SMARCC2,ENSG00000139613
CDC37,ENSG00000105401
SH2B1,ENSG00000178188
AP4B1,ENSG00000134262
NCOA5,ENSG00000124160
TAB1,ENSG00000100324
")

load_counts <- function(path, cell) {
  dt <- fread(path)
  setnames(dt, 1, "ENSEMBL")
  sub_dt <- dt[ENSEMBL %in% gene_map$ENSEMBL]
  sub_dt <- merge(gene_map, sub_dt, by = "ENSEMBL")
  long <- melt(sub_dt, id.vars = c("SYMBOL", "ENSEMBL"), variable.name = "title_rna", value.name = "count")
  long[, title_rna := as.character(title_rna)]
  long[, cell_type := cell]
  long
}

pbmc_long <- load_counts(file.path(scratch, "PBMC_counts.csv"), "PBMC")
cd14_long <- load_counts(file.path(scratch, "CD14_counts.csv"), "CD14")
cd4_long  <- load_counts(file.path(scratch, "CD4_counts.csv"),  "CD4")
expr_long <- rbindlist(list(pbmc_long, cd14_long, cd4_long))
expr_long <- merge(expr_long, rna_meta[, .(title_rna, gsm_rna, patient_id, drug_code, resp_code)], by = "title_rna")

cat("\nExpression rows (gene x sample x celltype) extracted:", nrow(expr_long), "\n")

## sanity check patient linkage: does drug/response code from RNA match methylation metadata?
check <- unique(expr_long[, .(patient_id, drug_code, resp_code)])
check <- merge(check, meth_meta[, .(patient_id, drug_meth, eular_response)], by = "patient_id")
check[, drug_match := (drug_code == "A" & drug_meth == "Ada") | (drug_code == "E" & drug_meth == "Etn")]
check[, resp_match := (resp_code == "n" & eular_response == "no") |
                        (resp_code == "m" & eular_response == "moderate") |
                        (resp_code == "g" & eular_response == "good")]
cat("\nPatient-ID linkage sanity check (RNA-seq title codes vs methylation clinical metadata):\n")
cat("  drug matches:", sum(check$drug_match), "/", nrow(check), "\n")
cat("  response matches:", sum(check$resp_match), "/", nrow(check), "\n")
if (any(!check$drug_match) || any(!check$resp_match)) {
  cat("MISMATCHES:\n"); print(check[!drug_match | !resp_match])
}

## ---------- 4. Methylation beta values for candidate CpGs ----------
cpg_rows <- fread(file.path(scratch, "cpg_matched_rows.tsv"), header = FALSE)
meth_colnames <- get_row(meth_lines, "!Sample_geo_accession")
setnames(cpg_rows, c("cpg_id", meth_colnames))
cpg_rows[, cpg_id := gsub('"', "", cpg_id)]
meth_long <- melt(cpg_rows, id.vars = "cpg_id", variable.name = "gsm_meth", value.name = "beta")
meth_long <- merge(meth_long, meth_meta[, .(gsm_meth, patient_id)], by = "gsm_meth")
cat("\nMethylation rows (CpG x patient) extracted:", nrow(meth_long), "\n")

## ---------- 5. Save tidy long-format outputs + wide patient-level tables ----------
fwrite(meth_meta, file.path(outdir, "patient_clinical_metadata.csv"))
fwrite(expr_long[, .(patient_id, cell_type, gene = SYMBOL, ensembl = ENSEMBL, count, gsm_rna, title_rna)],
       file.path(outdir, "expression_candidate_genes_long.csv"))
fwrite(meth_long[, .(patient_id, cpg_id, beta, gsm_meth)],
       file.path(outdir, "methylation_candidate_cpgs_long.csv"))

## wide PBMC expression (matches methylation tissue: PBMC)
pbmc_wide <- dcast(expr_long[cell_type == "PBMC"], patient_id ~ SYMBOL, value.var = "count")
meth_wide <- dcast(meth_long, patient_id ~ cpg_id, value.var = "beta")

matched_patients <- intersect(pbmc_wide$patient_id, meth_wide$patient_id)
cat("\nPatients with BOTH PBMC expression AND methylation for candidate features:", length(matched_patients), "/ 80\n")

final <- merge(meth_meta, pbmc_wide, by = "patient_id")
final <- merge(final, meth_wide, by = "patient_id")
fwrite(final, file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline.csv"))

## ---------- 6. Sex-specific outputs restricted to each sex's OWN candidate list ----------
## (not the union) -- matches how the panels were biologically derived per sex.
final[, response_binary := fifelse(eular_response == "no", "NonResponder", "Responder")]
clinical_cols <- c("patient_id", "gsm_meth", "title_meth", "sex", "age", "drug_meth", "eular_response", "response_binary")

female_genes <- c("IKZF3", "PGAP3", "INPP5B", "PHF19", "MED1", "SMARCC2", "CDC37", "SH2B1")
female_cpgs_requested <- c("cg02120739", "cg19157140", "cg25598086", "cg21740204", "cg26793226",
                            "cg00322319", "cg08212230", "cg20639658", "cg10437627", "cg15478005",
                            "cg18924222", "cg12089985", "cg02632792", "cg11054680", "cg14425045",
                            "cg23906291", "cg17633523")

male_genes <- c("IKZF3", "PGAP3", "INPP5B", "MED1", "SMARCC2", "AP4B1", "NCOA5", "PHF19", "TAB1")
male_cpgs_requested <- c("cg06999776", "cg15643574", "cg27301343", "cg10186232", "cg23881902",
                          "cg14004673", "cg17484629", "cg22560837", "cg19657380", "cg27613455",
                          "cg13432737", "cg21996783", "cg17633523")

female_cpgs_avail <- intersect(female_cpgs_requested, colnames(final))
male_cpgs_avail   <- intersect(male_cpgs_requested, colnames(final))

female_out <- final[sex == "F", c(clinical_cols, female_genes, female_cpgs_avail), with = FALSE]
male_out   <- final[sex == "M", c(clinical_cols, male_genes, male_cpgs_avail), with = FALSE]

fwrite(female_out, file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_FEMALE.csv"))
fwrite(male_out,   file.path(outdir, "MULTIOMICS_matched_PBMC_expr_meth_baseline_MALE.csv"))

## availability report: which requested candidate CpGs are missing on this EPIC array
avail_report <- rbindlist(list(
  data.table(sex = "Female", cpg_id = female_cpgs_requested,
             available_on_EPIC = female_cpgs_requested %in% colnames(final)),
  data.table(sex = "Male", cpg_id = male_cpgs_requested,
             available_on_EPIC = male_cpgs_requested %in% colnames(final))
))
fwrite(avail_report, file.path(outdir, "candidate_CpG_availability_report.csv"))

cat("\nFEMALE output:", nrow(female_out), "patients x",
    length(female_genes), "genes +", length(female_cpgs_avail), "CpGs",
    "(", length(female_cpgs_requested) - length(female_cpgs_avail), "requested CpGs unavailable on EPIC )\n")
cat("MALE output:", nrow(male_out), "patients x",
    length(male_genes), "genes +", length(male_cpgs_avail), "CpGs",
    "(", length(male_cpgs_requested) - length(male_cpgs_avail), "requested CpGs unavailable on EPIC )\n")

cat("\n=== FINAL MATCHED MULTI-OMICS TABLE ===\n")
cat("Total patients:", nrow(final), "\n")
print(table(final$sex, final$eular_response))
cat("\nColumns:", ncol(final), "\n")
cat(paste(colnames(final), collapse = ", "), "\n")

cat("\nDone. Outputs written to:", outdir, "\n")
