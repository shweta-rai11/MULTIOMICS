#!/usr/bin/env Rscript
## Which transcriptomics LASSO/Boruta genes are common to BOTH male and
## female, and among those shared genes, which ones also have a matching
## CpG probe (LASSO/Boruta-selected, methylomics) annotated to that same
## gene -- in either sex?

suppressMessages({
  library(data.table)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

## --- transcriptomics: LASSO + Boruta, both stages (primary + MHC-free), per sex ---
tx_female <- unique(c(
  "GNL1","C6orf136","IKZF3","MED1","SMARCC2","ESYT1","FCGR2B",                       # Stage A LASSO
  "WDR46","VPS52","GNL1","BRD2","C6orf136","IKZF3","MED1","SMARCC2","CDC37",
  "ESYT1","LAX1","FCGR2B",                                                            # Stage A Boruta
  "IKZF3","PGAP3","MED1","SMARCC2","SH2B1","CDC37",                                   # Stage B LASSO
  "PHF19","IKZF3","NCOA5","PGAP3","MED1","ZNF785","SMARCC2","SH2B1","LPCAT2",
  "CDC37","KLF2"                                                                       # Stage B Boruta
))
tx_male <- unique(c(
  "HLA-DRB1","AIF1","VPS52","HLA-DMA","C6orf136","MED1","INPP5B","SMARCC2","KLF2","ESYT1",      # Stage A LASSO
  "HLA-DRB1","WDR46","VPS52","AP4B1","HLA-DMA","CSNK2B","BRD2","C6orf136","PHF19","IKZF3",
  "NCOA5","DAXX","PGAP3","TAB1","MED1","INPP5B","ZNF785","SMARCC2","CDC37","ESYT1",              # Stage A Boruta
  "AP4B1","PHF19","IKZF3","NCOA5","TAB1","MED1","INPP5B","ZNF785","SMARCC2","KLF2",              # Stage B LASSO
  "AP4B1","PHF19","IKZF3","NCOA5","PGAP3","TAB1","MED1","INPP5B","ZNF785","SMARCC2",
  "LPCAT2","CDC37","KLF2"                                                                          # Stage B Boruta
))

shared_tx_genes <- sort(intersect(tx_female, tx_male))
cat("Female transcriptomics genes (LASSO+Boruta, both stages, union):", length(tx_female), "\n")
cat("Male transcriptomics genes   (LASSO+Boruta, both stages, union):", length(tx_male), "\n")
cat("\n=== Genes common to BOTH male AND female transcriptomics (", length(shared_tx_genes), ") ===\n")
print(shared_tx_genes)

## --- methylomics: LASSO + Boruta CpGs, per sex ---
meth_female_cpgs <- unique(c(
  "cg21740204","cg10437627","cg26793226","cg15478005","cg12089985","cg08212230",      # LASSO
  "cg21740204","cg00322319","cg02120739","cg19157140","cg25598086","cg20639658",
  "cg18924222","cg14521995","cg08134829","cg00515161","cg25379161","cg22373079",
  "cg00462311","cg19769967","cg06081153","cg15585670","cg11029501","cg27134147",
  "cg07111501","cg22603934","cg20372689","cg24098302","cg12103840","cg00040380",
  "cg07871324","cg21254083","cg13531509","cg05567294","cg21756465","cg05264454",
  "cg24225147","cg05013250","cg16328540","cg17484629","cg03039025","cg21284119",
  "cg26775843"                                                                          # Boruta
))
meth_male_cpgs <- unique(c(
  "cg14004673",                                                                        # LASSO
  "cg15643574","cg22560837","cg23881902","cg10186232","cg19657380","cg06999776",
  "cg27301343","cg17484629","cg21682474","cg26976390","cg13756768","cg05966045",
  "cg01812337","cg13084049","cg17577923","cg14199455","cg27310251","cg03967346",
  "cg07794698","cg08725962","cg09942741","cg04017116","cg15607449","cg26760793",
  "cg02397686","cg24702253","cg08847132"                                               # Boruta
))

anno <- as.data.table(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19),
                       keep.rownames = "cpg_id")[, .(cpg_id, UCSC_RefGene_Name)]

cpg_to_genes <- function(cpgs, sex_label) {
  a <- anno[cpg_id %in% cpgs]
  a[, gene_list := strsplit(UCSC_RefGene_Name, ";")]
  long <- a[, .(gene = unlist(gene_list)), by = cpg_id]
  long <- unique(long[gene != ""])
  long[, sex := sex_label]
  long
}
cpg_genes_f <- cpg_to_genes(meth_female_cpgs, "FEMALE")
cpg_genes_m <- cpg_to_genes(meth_male_cpgs, "MALE")
cpg_genes_all <- rbind(cpg_genes_f, cpg_genes_m)

cat("\n=== Of the", length(shared_tx_genes), "male+female-shared transcriptomics genes,",
    "which have a matching LASSO/Boruta CpG (either sex)? ===\n")
hits <- cpg_genes_all[gene %in% shared_tx_genes]
setorder(hits, gene, sex)
if (nrow(hits)) print(hits) else cat("(none)\n")

fwrite(data.table(gene = shared_tx_genes), "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results/shared_MF_transcriptomics_genes.csv")
fwrite(hits, "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_05_multiomics_sexstratified/results/shared_MF_gene_with_matching_CpG.csv")
cat("\nDone.\n")
