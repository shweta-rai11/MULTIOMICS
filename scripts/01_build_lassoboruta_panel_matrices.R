#!/usr/bin/env Rscript
## Build patient-level multi-omics matrices restricted to the LASSO+Boruta
## candidate panel (union of LASSO-selected and Boruta-selected features,
## SVM-RFE excluded, both MR-candidate-pool stages for transcriptomics)
## derived independently in the transcriptomics (Q2) and methylomics (Q3)
## chapters, per sex. This is neither the tiny 3-way-consensus panel nor
## the full genome -- a middle ground: broader than consensus, still a
## pre-specified candidate signature (not a feature-search space).

suppressMessages({
  library(data.table)
  library(org.Hs.eg.db)
})

rawdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data/raw"
outdir <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/data"
paneldir <- file.path(outdir, "panels")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------
## Candidate panels (LASSO union Boruta; both MR-pool stages for tx) --
## single source of truth in data/panels/, see data/panels/README.md
## ---------------------------------------------------------------------
read_panel <- function(f) readLines(file.path(paneldir, f))
tx_genes <- list(
  FEMALE = read_panel("tx_panel_female.txt"),
  MALE   = read_panel("tx_panel_male.txt")
)
meth_cpgs <- list(
  FEMALE = read_panel("meth_panel_female.txt"),
  MALE   = read_panel("meth_panel_male.txt")
)
cat("Panel sizes: Female", length(tx_genes$FEMALE), "genes /", length(meth_cpgs$FEMALE), "CpGs |",
    "Male", length(tx_genes$MALE), "genes /", length(meth_cpgs$MALE), "CpGs\n")

get_row <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "\t"), lines, value = TRUE)[1]
  parts <- strsplit(ln, "\t")[[1]][-1]
  gsub('^"|"$', "", parts)
}
get_char_row <- function(lines, key) {
  rows <- grep("^!Sample_characteristics_ch1\t", lines, value = TRUE)
  for (r in rows) {
    parts <- gsub('^"|"$', "", strsplit(r, "\t")[[1]][-1])
    if (any(grepl(paste0("^", key, ":"), parts))) return(trimws(sub(paste0("^", key, ":"), "", parts)))
  }
  stop(paste("key not found:", key))
}

## ---------------------------------------------------------------------
## 1. Clinical metadata (all 80 patients)
## ---------------------------------------------------------------------
meth_lines <- readLines(file.path(rawdir, "GSE138653_header.txt"))
geo_acc  <- get_row(meth_lines, "!Sample_geo_accession")
title    <- get_row(meth_lines, "!Sample_title")
sex      <- get_char_row(meth_lines, "Sex")
age      <- get_char_row(meth_lines, "age")
drug     <- get_char_row(meth_lines, "drug")
response <- get_char_row(meth_lines, "response")
pid <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", title)))
meth_meta <- data.table(gsm_meth = geo_acc, title_meth = title, patient_id = pid,
                         sex = toupper(sex), age = as.numeric(age), drug = drug, eular_response = response)
stopifnot(nrow(meth_meta) == 80, uniqueN(meth_meta$patient_id) == 80)

## ---------------------------------------------------------------------
## 2. Expression: subset PBMC counts to the union of BOTH sex panels
## ---------------------------------------------------------------------
sym2ens <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys = unique(unlist(tx_genes)),
                                                keytype = "SYMBOL", columns = "ENSEMBL"))
sym2ens <- sym2ens[!is.na(ENSEMBL)]
cat("\nSymbol->Ensembl mapping (", nrow(sym2ens), "rows for", uniqueN(unlist(tx_genes)), "unique symbols ):\n")
missing_map <- setdiff(unique(unlist(tx_genes)), sym2ens$SYMBOL)
if (length(missing_map)) cat("  NOT mapped to Ensembl:", paste(missing_map, collapse = ", "), "\n")

pbmc <- fread(file.path(rawdir, "PBMC_counts.csv"))
setnames(pbmc, 1, "ensembl")
titles <- setdiff(names(pbmc), "ensembl")
pid_rna   <- sprintf("%02d", as.integer(sub(".*_(\\d+)$", "\\1", titles)))
drug_code <- sub("^[A-Za-z0-9]+_([A-Za-z])_.*", "\\1", titles)
resp_code <- sub("^[A-Za-z0-9]+_[A-Za-z]_([a-z])_.*", "\\1", titles)

all_ens_needed <- unique(sym2ens$ENSEMBL)
sub_pbmc <- pbmc[ensembl %in% all_ens_needed]
cat("\nExpression: ", nrow(sub_pbmc), "/", length(all_ens_needed), "candidate genes found in PBMC counts matrix\n")
if (nrow(sub_pbmc) < length(all_ens_needed)) {
  cat("  MISSING from counts matrix:", paste(setdiff(all_ens_needed, sub_pbmc$ensembl), collapse = ", "), "\n")
}

expr_mat <- as.matrix(sub_pbmc[, ..titles])
rownames(expr_mat) <- sub_pbmc$ensembl
colnames(expr_mat) <- pid_rna

link_chk <- data.table(patient_id = pid_rna, drug_code = drug_code, resp_code = resp_code)
link_chk <- merge(link_chk, meth_meta[, .(patient_id, drug, eular_response)], by = "patient_id")
link_chk[, drug_match := (drug_code == "A" & drug == "Ada") | (drug_code == "E" & drug == "Etn")]
link_chk[, resp_match := (resp_code == "n" & eular_response == "no") |
                          (resp_code == "m" & eular_response == "moderate") |
                          (resp_code == "g" & eular_response == "good")]
stopifnot(all(link_chk$drug_match), all(link_chk$resp_match))
cat("Patient-ID linkage check: OK (", nrow(link_chk), "/", nrow(link_chk), ")\n")

## ---------------------------------------------------------------------
## 3. Methylation: grep only the needed CpG rows out of the gzipped matrix
##    (avoids loading all ~735k rows for a 70-probe extraction)
## ---------------------------------------------------------------------
all_cpgs_needed <- unique(unlist(meth_cpgs))
pattern_file <- tempfile()
writeLines(paste0('^"', all_cpgs_needed, '"\t'), pattern_file)

meth_gz <- file.path(rawdir, "GSE138653_series_matrix.txt.gz")
header_line <- system(paste("gzcat", shQuote(meth_gz), "| sed -n '79p'"), intern = TRUE)
extracted <- system(paste("gzcat", shQuote(meth_gz), "| grep -E -f", shQuote(pattern_file)), intern = TRUE)
cat("\nMethylation: extracted", length(extracted), "/", length(all_cpgs_needed), "candidate CpG rows\n")

meth_raw <- fread(text = c(header_line, extracted))
setnames(meth_raw, 1, "cpg_id")
meth_raw[, cpg_id := gsub('"', "", cpg_id)]
gsm_cols <- setdiff(names(meth_raw), "cpg_id")
stopifnot(setequal(gsm_cols, meth_meta$gsm_meth))

meth_mat <- as.matrix(meth_raw[, ..gsm_cols])
rownames(meth_mat) <- meth_raw$cpg_id
gsm_to_pid <- setNames(meth_meta$patient_id, meth_meta$gsm_meth)
colnames(meth_mat) <- gsm_to_pid[colnames(meth_mat)]

missing_cpgs <- setdiff(all_cpgs_needed, rownames(meth_mat))
if (length(missing_cpgs)) cat("  MISSING CpGs (not on this EPIC export):", paste(missing_cpgs, collapse = ", "), "\n")

## ---------------------------------------------------------------------
## 4. Restrict to patients with BOTH omics, save per-sex panel matrices
## ---------------------------------------------------------------------
matched_patients <- intersect(colnames(expr_mat), colnames(meth_mat))
cat("\nPatients with BOTH panel expression AND panel methylation:", length(matched_patients), "/ 80\n")

meta <- meth_meta[patient_id %in% matched_patients]
setorder(meta, patient_id)
meta[, response_binary := fifelse(eular_response == "no", "NonResponder", "Responder")]
fwrite(meta, file.path(outdir, "patient_clinical_metadata.csv"))

for (s in c("FEMALE", "MALE")) {
  sex_code <- substr(s, 1, 1)
  pts <- meta[sex == sex_code, patient_id]

  ens_s <- sym2ens[SYMBOL %in% tx_genes[[s]]]
  e <- expr_mat[intersect(ens_s$ENSEMBL, rownames(expr_mat)), pts, drop = FALSE]
  rownames(e) <- ens_s$SYMBOL[match(rownames(e), ens_s$ENSEMBL)]

  cpg_s <- intersect(meth_cpgs[[s]], rownames(meth_mat))
  m <- meth_mat[cpg_s, pts, drop = FALSE]

  saveRDS(e, file.path(outdir, sprintf("expression_panel_%s.rds", s)))
  saveRDS(m, file.path(outdir, sprintf("methylation_panel_%s.rds", s)))
  cat(sprintf("%s: n=%d patients | %d/%d genes | %d/%d CpGs\n",
              s, length(pts), nrow(e), length(tx_genes[[s]]), nrow(m), length(meth_cpgs[[s]])))
}

cat("\n=== Final cohort ===\n")
print(table(meta$sex, meta$eular_response))
cat("\nDone.\n")
