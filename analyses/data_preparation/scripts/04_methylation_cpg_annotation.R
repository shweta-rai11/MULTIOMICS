#!/usr/bin/env Rscript
# Script 04 (spec section 8): explicit CpG -> gene -> region -> island
# annotation table for all QC-passing CpGs (script 03 output), using the
# IlluminaHumanMethylationEPICanno.ilm10b4.hg19 manifest (consistent
# annotation source used throughout this chapter). A CpG probe is NOT
# collapsed to a single gene: UCSC_RefGene_Name/Group are semicolon-delimited
# per-transcript annotations and are expanded into one row per distinct
# (CpG, gene, region) combination, preserving multi-gene / multi-region CpGs
# rather than picking one arbitrarily.

suppressMessages({
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(minfi)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
})

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 04: methylation CpG-to-gene annotation (spec section 8) =====\n")

meth_qc <- readRDS("data/processed/methylation_qc.rds")
qc_probes <- rownames(meth_qc$beta)
cat(sprintf("[1/3] %d QC-passing probes (from script 03) to annotate.\n", length(qc_probes)))

anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
probes_not_in_manifest <- setdiff(qc_probes, rownames(anno))
if (length(probes_not_in_manifest) > 0) {
  cat(sprintf("      WARNING: %d/%d QC-passing probes are absent from the ilm10b4.hg19 manifest (deprecated/remapped IDs) and are dropped from the annotation table.\n",
              length(probes_not_in_manifest), length(qc_probes)))
}
qc_probes <- setdiff(qc_probes, probes_not_in_manifest)
anno_df <- as.data.frame(anno[qc_probes, c("chr", "pos", "strand", "Relation_to_Island",
                                             "UCSC_RefGene_Name", "UCSC_RefGene_Group")])
anno_df$CpG <- rownames(anno_df)

cat("[2/3] Expanding semicolon-delimited multi-gene/multi-region annotations (vectorized)...\n")
# UCSC_RefGene_Name/Group are semicolon-delimited, one entry per overlapping
# transcript; the two fields are positionally paired, so both must be split
# and re-zipped together rather than unnested independently. Vectorized over
# all ~850k probes at once (rowwise() would be far too slow at this scale).
has_gene <- !is.na(anno_df$UCSC_RefGene_Name) & anno_df$UCSC_RefGene_Name != ""
gene_split <- str_split(anno_df$UCSC_RefGene_Name, ";")
region_split <- str_split(anno_df$UCSC_RefGene_Group, ";")
gene_split[!has_gene] <- list(NA_character_)
region_split[!has_gene] <- list(NA_character_)
len_mismatch <- lengths(region_split) != lengths(gene_split)
region_split[len_mismatch] <- lapply(lengths(gene_split)[len_mismatch], function(n) rep(NA_character_, n))

n_rep <- lengths(gene_split)
expanded <- data.frame(
  CpG = rep(anno_df$CpG, n_rep),
  Chromosome = rep(anno_df$chr, n_rep),
  Position = rep(anno_df$pos, n_rep),
  strand = rep(anno_df$strand, n_rep),
  Island = rep(anno_df$Relation_to_Island, n_rep),
  Gene = unlist(gene_split),
  Region = unlist(region_split),
  stringsAsFactors = FALSE
) %>%
  distinct(CpG, Gene, Region, .keep_all = TRUE) %>%
  as_tibble()

n_probes_with_gene <- n_distinct(expanded$CpG[!is.na(expanded$Gene)])
n_probes_intergenic <- length(qc_probes) - n_probes_with_gene

cat(sprintf("      %d/%d probes have >=1 gene annotation; %d are intergenic (Gene = NA).\n",
            n_probes_with_gene, length(qc_probes), n_probes_intergenic))
cat(sprintf("      %d total CpG-gene-region rows (probes with multiple gene/region entries expanded).\n", nrow(expanded)))

cat("[3/3] Writing outputs...\n")
saveRDS(expanded, "data/processed/methylation_cpg_annotation.rds")
write_csv(expanded, "results/tables/Table2_cpg_gene_annotation.csv")

island_summary <- expanded %>% distinct(CpG, .keep_all = TRUE) %>% count(Island, name = "n_probes") %>% arrange(desc(n_probes))
print(island_summary)

cat(sprintf("\nOutputs: data/processed/methylation_cpg_annotation.rds, results/tables/Table2_cpg_gene_annotation.csv (%d rows)\n", nrow(expanded)))
cat("=== Script 04 (CpG-gene annotation) complete ===\n")

## =========================================================================
## Publication figures (Frontiers in Immunology grayscale format): same
## FIG_DPI/FIG_WIDTH_CM/theme_frontiers conventions as scripts 02-03's figure
## blocks, applied here to the CpG-to-gene-region annotation table built
## above. This block RELOADS its input from this script's own just-written
## output (data/processed/methylation_cpg_annotation.rds) rather than
## depending on in-memory variables from the pipeline above, so it is
## self-contained and can be re-run on its own. No figures, values, or
## comparisons in this block come from any other script.
## =========================================================================
suppressMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(readr)
})

cat("\n===== Script 04 publication figures (Frontiers in Immunology grayscale format) =====\n")
dir.create("results/script4", showWarnings = FALSE, recursive = TRUE)

anno_fig <- readRDS("data/processed/methylation_cpg_annotation.rds")
n_probes_annotated <- n_distinct(anno_fig$CpG)

## Frontiers in Immunology figure spec (frontiersin.org/journals/immunology/for-authors/author-guidelines):
##   300 dpi minimum at final size, RGB; width 85 mm (1 column) or 180 mm
##   (2 column/full width, hard maximum); smallest text >= 8 pt, lines >= 2 pt;
##   figure must not exceed one page. Same fixed 180 mm width and the same
##   fixed heights as scripts 02-03, so the whole figure set (scripts 01-04)
##   reads as one consistent panel style.
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
FIG_H_STANDARD <- 10
FIG_H_STACKED <- 16
FIG_SQ <- 14
save_frontiers_fig <- function(plot, name, height_cm = FIG_H_STANDARD, width_cm = FIG_WIDTH_CM) {
  ggsave(sprintf("results/script4/%s.jpg", name), plot, width = width_cm, height = height_cm,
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
bar_expand <- scale_y_continuous(expand = expansion(mult = c(0, 0.14)))

## -------------------------------------------------------------------------
## Figure 1: genomic region distribution (UCSC_RefGene_Group category),
## counted as one row per distinct (CpG, Region) pair -- a probe overlapping
## two different genes in the SAME region (e.g. two transcripts both giving
## "Body") is not double-counted, but a probe genuinely spanning two
## different regions (e.g. "TSS200" for one gene and "Body" for another)
## legitimately contributes to both. Shows where, relative to annotated
## transcripts, the QC-passing CpG probes actually fall.
## -------------------------------------------------------------------------
cat("[Figure 1/6] Genomic region distribution (UCSC_RefGene_Group)...\n")
region_df <- anno_fig %>% filter(!is.na(Region)) %>% distinct(CpG, Region) %>%
  count(Region, name = "n_probes") %>% arrange(desc(n_probes)) %>%
  mutate(Region = factor(Region, levels = Region))
n_gene_probes <- n_distinct(anno_fig$CpG[!is.na(anno_fig$Gene)])
p1 <- ggplot(region_df, aes(x = Region, y = n_probes)) +
  geom_col(fill = "grey50", color = "black", linewidth = 0.2, width = 0.7) +
  geom_text(aes(label = format(n_probes, big.mark = ",")), vjust = -0.4, size = 2.6) +
  bar_expand +
  labs(title = wrap_title("Genomic region distribution of annotated CpG probes"),
       subtitle = wrap_sub(sprintf("%s distinct CpG-region pairs across %s gene-annotated probes (categories not mutually exclusive per probe)",
                                    format(sum(region_df$n_probes), big.mark = ","), format(n_gene_probes, big.mark = ","))),
       x = NULL, y = "Number of CpG probes") +
  theme_frontiers
save_frontiers_fig(p1, "Figure1_genomic_region_distribution")

## -------------------------------------------------------------------------
## Figure 2: relation-to-CpG-island distribution. Unlike Gene/Region, Island
## is a single per-probe value in the manifest (not semicolon-delimited), so
## no expansion is needed -- one row per distinct probe.
## -------------------------------------------------------------------------
cat("[Figure 2/6] Relation-to-CpG-island distribution...\n")
island_df <- anno_fig %>% distinct(CpG, Island) %>% count(Island, name = "n_probes") %>%
  arrange(desc(n_probes)) %>% mutate(Island = factor(Island, levels = Island))
p2 <- ggplot(island_df, aes(x = Island, y = n_probes)) +
  geom_col(fill = "grey50", color = "black", linewidth = 0.2, width = 0.7) +
  geom_text(aes(label = format(n_probes, big.mark = ",")), vjust = -0.4, size = 2.6) +
  bar_expand +
  labs(title = wrap_title("Relation-to-CpG-island distribution of annotated probes"),
       subtitle = wrap_sub(sprintf("All %s QC-passing, manifest-matched probes (Island / North or South Shore / North or South Shelf / OpenSea)",
                                    format(n_probes_annotated, big.mark = ","))),
       x = NULL, y = "Number of CpG probes") +
  theme_frontiers
save_frontiers_fig(p2, "Figure2_cpg_island_relation_distribution")

## -------------------------------------------------------------------------
## Figure 3: genomic region x CpG-island relation, cross-tabulated -- checks
## whether region and island-context annotations move together as expected
## (e.g. TSS200/1500 promoter regions concentrated in Islands; gene-body
## regions concentrated in OpenSea), the two annotation axes considered
## jointly rather than only marginally (Figures 1-2).
## -------------------------------------------------------------------------
cat("[Figure 3/6] Genomic region x CpG-island relation cross-tabulation...\n")
cross_df <- anno_fig %>% filter(!is.na(Region)) %>% distinct(CpG, Region, Island) %>%
  count(Region, Island, name = "n") %>%
  mutate(Region = factor(Region, levels = levels(region_df$Region)),
         Island = factor(Island, levels = levels(island_df$Island)))
p3 <- ggplot(cross_df, aes(x = Island, y = Region, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = format(n, big.mark = ",")), size = 2.4, color = "black") +
  scale_fill_gradient(low = "grey95", high = "grey60", name = "CpG-region\npairs",
                      labels = scales::label_comma(), n.breaks = 4) +
  labs(title = wrap_title("Genomic region x CpG-island relation, cross-tabulated"),
       x = "Relation to CpG island", y = NULL) +
  theme_frontiers + theme(panel.grid = element_blank())
save_frontiers_fig(p3, "Figure3_region_by_island_crosstab")

## -------------------------------------------------------------------------
## Figure 4: number of distinct genes annotated per CpG probe, including the
## 0-gene (intergenic) category -- the direct evidence for the "not
## collapsed to a single gene" design decision stated in the header comment:
## a meaningful fraction of probes genuinely overlap >1 gene and would lose
## information under a one-gene-per-probe annotation scheme.
## -------------------------------------------------------------------------
cat("[Figure 4/6] Number of distinct genes annotated per CpG probe...\n")
genes_per_cpg <- anno_fig %>% distinct(CpG, Gene) %>% group_by(CpG) %>%
  summarise(n_genes = sum(!is.na(Gene)), .groups = "drop") %>%
  mutate(n_genes_cat = factor(ifelse(n_genes >= 4, "4+", as.character(n_genes)),
                               levels = c("0", "1", "2", "3", "4+")))
gpc_df <- genes_per_cpg %>% count(n_genes_cat, name = "n_probes") %>%
  mutate(pct = 100 * n_probes / sum(n_probes))
p4 <- ggplot(gpc_df, aes(x = n_genes_cat, y = n_probes)) +
  geom_col(fill = "grey50", color = "black", linewidth = 0.2, width = 0.7) +
  geom_text(aes(label = sprintf("%s\n(%.1f%%)", format(n_probes, big.mark = ","), pct)),
            vjust = -0.15, size = 2.4, lineheight = 0.85) +
  bar_expand +
  labs(title = wrap_title("Number of distinct genes annotated per CpG probe"),
       subtitle = wrap_sub(sprintf("%s of %s probes (%.1f%%) are intergenic (0 genes); multi-gene probes are kept as multiple rows, not collapsed",
                                    format(gpc_df$n_probes[gpc_df$n_genes_cat == "0"], big.mark = ","),
                                    format(n_probes_annotated, big.mark = ","),
                                    gpc_df$pct[gpc_df$n_genes_cat == "0"])),
       x = "Distinct genes per probe", y = "Number of CpG probes") +
  theme_frontiers
save_frontiers_fig(p4, "Figure4_genes_per_probe_distribution")

## -------------------------------------------------------------------------
## Figure 5: chromosome distribution of annotated probes (autosomes 1-22,
## then X, Y in karyotype order) -- a coverage sanity check; EPIC probe
## density is not uniform across chromosomes by design (Pidsley et al.,
## 2016), so this is descriptive, not a QC pass/fail criterion.
## -------------------------------------------------------------------------
cat("[Figure 5/6] Chromosome distribution of annotated probes...\n")
chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY")
chr_df <- anno_fig %>% distinct(CpG, Chromosome) %>% count(Chromosome, name = "n_probes") %>%
  filter(Chromosome %in% chr_levels) %>% mutate(Chromosome = factor(Chromosome, levels = chr_levels))
p5 <- ggplot(chr_df, aes(x = Chromosome, y = n_probes)) +
  geom_col(fill = "grey50", color = "black", linewidth = 0.2, width = 0.7) +
  labs(title = wrap_title("Chromosome distribution of annotated CpG probes"),
       subtitle = wrap_sub(sprintf("All %s QC-passing, manifest-matched probes", format(n_probes_annotated, big.mark = ","))),
       x = NULL, y = "Number of CpG probes") +
  theme_frontiers + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5))
save_frontiers_fig(p5, "Figure5_chromosome_distribution")

## -------------------------------------------------------------------------
## Figure 6: number of CpG probes annotated per gene (log10 y-axis) --
## identifies genes with dense multi-probe coverage (more robust to
## single-probe noise/dropout in downstream per-gene methylation summaries)
## versus the large majority of genes tagged by only 1-2 probes.
## -------------------------------------------------------------------------
cat("[Figure 6/6] Number of CpGs annotated per gene (distribution)...\n")
cpgs_per_gene <- anno_fig %>% filter(!is.na(Gene)) %>% distinct(CpG, Gene) %>% count(Gene, name = "n_cpgs")
p6 <- ggplot(cpgs_per_gene, aes(x = n_cpgs)) +
  geom_histogram(fill = "grey70", color = "black", linewidth = 0.2, bins = 40) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000)) +
  labs(title = wrap_title("Number of CpG probes annotated per gene"),
       subtitle = wrap_sub(sprintf("%s distinct genes with >=1 annotated CpG (log10 x-axis); median %g, max %d CpGs/gene",
                                    format(n_distinct(cpgs_per_gene$Gene), big.mark = ","),
                                    median(cpgs_per_gene$n_cpgs), max(cpgs_per_gene$n_cpgs))),
       x = "CpGs annotated per gene (log10 scale)", y = "Number of genes") +
  theme_frontiers
save_frontiers_fig(p6, "Figure6_cpgs_per_gene_distribution")

cat(sprintf("\nOutputs: results/script4/Figure1-6_*.jpg (%d dpi, RGB, max width %g cm = 180 mm per Frontiers in Immunology 2-column spec)\n", FIG_DPI, FIG_WIDTH_CM))
cat("=== Script 04 publication figures complete ===\n")
