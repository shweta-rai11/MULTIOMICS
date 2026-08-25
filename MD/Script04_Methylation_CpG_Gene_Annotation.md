# Script 04 — Methylation CpG-to-Gene-Region Annotation

**File:** `scripts/04_methylation_cpg_annotation.R` (274 lines)
**Run order:** fourth script in the pipeline; depends on `data/processed/methylation_qc.rds` from Script 03.

---

## 1. Introduction

Script 03 produced a QC-passed, patient-by-CpG beta/M-value matrix for the methylation compartment of this cohort [1], but a bare probe ID (e.g. `cg00000029`) is not directly interpretable — it does not by itself say what gene, if any, a CpG sits near, or where in that gene's regulatory architecture (promoter, gene body, 3′UTR, …) it falls. Every downstream script that needs to talk about methylation in gene-level terms — cross-omic association with RNA-seq (which is measured per gene, not per CpG), pathway enrichment, or reporting a candidate biomarker by gene symbol rather than probe ID — depends on this mapping existing first.

Script 04's job (project spec section 8) is to build that CpG → gene → genomic region → CpG-island-context annotation table for every QC-passing probe from Script 03, using the array manufacturer's own manifest as the single, consistent annotation source used throughout this chapter. It is explicitly **not** a modeling or discovery script: it performs no statistical test, uses no response/treatment/sex label, and looks up the same fixed annotation regardless of which patients or downstream comparisons come later — a response-blind, purely structural step.

---

## 2. Methods, with justification and code line references

### 2.1 Annotation source: the array manifest, not a generic gene-model lookup

**Method:** `getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)` (line 29), the Bioconductor annotation package for the array's UCSC-hg19 build.

**Justification:** DNA methylation array probes are not enumerated in a generic gene model (e.g. a GTF/GFF gene annotation used for RNA-seq) — the manufacturer publishes, per probe, exactly which genomic build, position, and overlapping RefSeq transcripts were used to design that specific probe. Using anything other than the matching manifest (e.g. an independent genome browser lookup by coordinate) risks a build mismatch or a probe design that does not correspond to the annotation being applied. `ilm10b4.hg19` is the same manifest version and genome build (`hg19`) used implicitly by the EPIC-array literature this project already cites for probe design and QC conventions (Pidsley et al., 2016 [2]), so using it here keeps annotation build-consistent with the rest of the chapter rather than introducing a second, independently-versioned source.

**Code:** Line 26 takes `qc_probes` directly from Script 03's saved QC object (`rownames(meth_qc$beta)`) rather than re-deriving a probe list — this guarantees the annotation table covers exactly the probes that actually survived QC and are used in downstream matrices, no more and no fewer.

### 2.2 Explicit manifest-coverage check (fail visibly, not silently)

**Method:** `probes_not_in_manifest <- setdiff(qc_probes, rownames(anno))` (line 30); any such probes are counted, reported, and dropped (lines 31–35) rather than silently subset out.

**Justification:** Illumina periodically deprecates or remaps a small number of probe IDs between manifest versions; if even one QC-passing probe from Script 03 were silently absent from the `ilm10b4.hg19` manifest, a naive `anno[qc_probes, ]` lookup would either error or (worse, with base-R partial matching in some contexts) silently return `NA` rows without any indication that coverage was incomplete. Making this an explicit, counted, printed step means any manifest/QC mismatch is visible in the console output and in this document's results (§4.1), not discovered later as an unexplained row-count discrepancy in a downstream table.

**Code:** Line 35 (`qc_probes <- setdiff(qc_probes, probes_not_in_manifest)`) removes exactly the unmatched IDs before the lookup on line 36, so the subsequent `anno[qc_probes, ...]` indexing is guaranteed to hit only rows that exist.

### 2.3 No forced one-gene-per-probe collapse

**Method:** The manifest's `UCSC_RefGene_Name` and `UCSC_RefGene_Group` fields are semicolon-delimited (one entry per overlapping RefSeq transcript) and are expanded into one row per distinct `(CpG, Gene, Region)` combination (lines 40–65), rather than collapsed to a single "best" gene/region per probe.

**Justification:** A CpG probe can genuinely fall within the transcript footprint of more than one gene (e.g. two genes with overlapping or antisense transcripts at the same locus), and even within a single gene's transcript, the same CpG can be annotated to more than one region if multiple transcript isoforms place it differently relative to the TSS. Silently picking one gene or region — e.g., always taking the first semicolon-delimited entry — would be an arbitrary, undocumented information loss that could not be recovered later; keeping every distinct combination preserves the full information the manifest actually encodes and lets any downstream script decide for itself whether and how to resolve multiplicity (e.g. Script 04's own Figure 4, §2.5, quantifies exactly how often this multiplicity occurs: **7.4%** of gene-annotated probes map to ≥2 distinct genes).

**Code:** Lines 45–51 are the header comment's stated reason this step is written the way it is: `UCSC_RefGene_Name` and `UCSC_RefGene_Group` are **positionally paired** per transcript, so `str_split()` is applied to both fields independently (lines 46–47) and then re-zipped back together by row position — splitting only one field, or splitting-and-recombining them in different orders, would silently mismatch a gene with the wrong region. Lines 50–51 handle the rare case where the two split lists come out different lengths for the same probe (a defensive check against a malformed manifest row) by padding the region list with `NA` rather than crashing or misaligning. Lines 53–65 then build the expanded long-format table via vectorized `rep()`/`unlist()` over the entire ~850,000-probe manifest at once — the comment on line 44 explicitly notes that a row-wise (`rowwise()`) approach was rejected as "far too slow at this scale," i.e. this is a deliberate performance choice, not an incidental implementation detail. `distinct(CpG, Gene, Region, .keep_all = TRUE)` (line 64) removes only exact `(CpG, Gene, Region)` duplicates that can arise when two different transcripts of the same gene give the same region label for the same probe — it does not collapse genuinely distinct genes or regions.

### 2.4 Intergenic probes are kept, not dropped

**Method:** Probes with no `UCSC_RefGene_Name` entry at all (`has_gene` is `FALSE`, line 45) are retained in the output table with `Gene = NA`, `Region = NA` (lines 48–49), rather than being excluded from the annotation table.

**Justification:** "Not annotated to any gene" is itself a meaningful, common biological category for a CpG (this run: **28.8%** of QC-passing probes) — such probes are frequently found in true intergenic regulatory elements (e.g. distal enhancers, CTCF sites) that a gene-centric annotation would simply be blind to, but that does not make the probe uninformative or an artifact to be filtered out. Dropping them silently would make the annotation table's probe count inconsistent with Script 03's QC-passed probe count for no defensible reason; keeping them with an explicit `NA` gene lets any downstream script filter intergenic probes in or out deliberately, by its own criterion, rather than having that decision made invisibly here.

### 2.5 Publication figures (Frontiers in Immunology format)

**Method:** A second block (lines 84–274) builds 6 figures at the same Frontiers in Immunology specification and shared `theme_frontiers`/`save_frontiers_fig()` conventions as Scripts 02 and 03 (see those scripts' documentation, §2.5), applied to the CpG-gene-region annotation table built above. Like Script 03's figure block, this block reloads its input (`data/processed/methylation_cpg_annotation.rds`, line 99) from disk rather than depending on in-memory variables from the pipeline above it, so it is self-contained and independently re-runnable.

**Code, figure by figure:**
- **Figure 1** (lines 142–166): genomic region distribution (`UCSC_RefGene_Group` category — TSS200, TSS1500, 5′UTR, 1stExon, Body, 3′UTR, ExonBnd), counted as one row per distinct `(CpG, Region)` pair so that a probe overlapping two transcripts of the same gene in the *same* region is not double-counted, while a probe genuinely spanning two *different* regions (via different genes) legitimately contributes to both bars.
- **Figure 2** (lines 167–185): relation-to-CpG-island distribution (Island / North or South Shore / North or South Shelf / OpenSea) — unlike Region and Gene, this manifest field is a single per-probe value, so no expansion was needed; one row per distinct probe.
- **Figure 3** (lines 186–207): genomic region × CpG-island relation, cross-tabulated as a heatmap — examines the two annotation axes jointly rather than only marginally, to check whether they move together in the expected direction (promoter-proximal regions concentrated in Islands; gene-body regions concentrated in OpenSea).
- **Figure 4** (lines 208–235): number of distinct genes annotated per CpG probe, including the 0-gene (intergenic) category — the direct empirical evidence for the design decision in §2.3 (not collapsing to one gene per probe): a non-trivial fraction of probes (7.4% of gene-annotated probes) genuinely overlap more than one gene and would lose real information under a forced single-gene scheme.
- **Figure 5** (lines 236–253): chromosome distribution of annotated probes (autosomes 1–22, then X, Y in karyotype order) — a coverage sanity check, not a QC pass/fail criterion, since EPIC probe density is not designed to be uniform across chromosomes (Pidsley et al., 2016 [2]).
- **Figure 6** (lines 254–272): number of CpG probes annotated per gene, plotted on a log10 x-axis (bins = 40) because the underlying distribution spans more than three orders of magnitude (1 to 1,462 CpGs for a single gene) — a linear-scale histogram (or a linear-scale histogram with a fixed bin width of 1, tried first and rejected during figure development) renders as a visually uninformative dense black mass near zero with the log-normal-like shape of the true distribution invisible; the log10 x-axis is the standard fix for a right-skewed count distribution spanning multiple orders of magnitude and is applied here for readability only — it changes no computed value, only the axis on which the same counts are displayed.

---

## 3. Code walkthrough

| Lines | What happens |
|---|---|
| 1–18 | Header comment: states this is the CpG→gene→region→island annotation step (spec section 8), the manifest used, and the explicit "not collapsed to one gene" design decision (§2.3). Load `IlluminaHumanMethylationEPICanno.ilm10b4.hg19`, `minfi`, `dplyr`, `tidyr`, `stringr`, `readr`. |
| 20–27 | Create output directories; load Script 03's QC-passed probe list from `methylation_qc.rds`. |
| 29–38 | Pull the manifest annotation table; identify and report any QC-passing probes absent from the manifest (§2.2); subset the annotation to the covered probes and pull out `chr`, `pos`, `strand`, `Relation_to_Island`, `UCSC_RefGene_Name`, `UCSC_RefGene_Group`. |
| 40–65 | Vectorized expansion of the semicolon-delimited, positionally-paired gene/region fields into one row per distinct `(CpG, Gene, Region)` combination (§2.3); intergenic probes assigned `NA` (§2.4). |
| 67–72 | Compute and print gene-annotation coverage counts (probes with ≥1 gene vs. intergenic) and the total expanded row count. |
| 74–79 | Write the main outputs: `data/processed/methylation_cpg_annotation.rds` (the full expanded table) and `results/tables/Table2_cpg_gene_annotation.csv`. |
| 78–79 | Compute and print the per-Island-category probe count summary (one row per distinct probe). |
| 81–82 | Console summary and completion banner for the main annotation step. |
| 84–140 | Set-up for the publication-figure block (§2.5): load `ggplot2`/`tidyr`/`readr`; reload `methylation_cpg_annotation.rds`; define the Frontiers figure-size constants, `save_frontiers_fig()`, title/subtitle wrapping helpers, `theme_frontiers`, and a shared `bar_expand` y-axis-headroom helper for the bar charts' data-label text. |
| 142–272 | The six figures described individually in §2.5. |
| 273–274 | Final console summary and completion banner for the figure block. |

---

## 4. Results

### 4.1 Manifest coverage and gene-annotation counts (this run)

| Check | Result |
|---|---|
| QC-passing probes from Script 03 | 847,489 |
| Probes absent from `ilm10b4.hg19` manifest (dropped) | 405 |
| Probes successfully annotated | **847,084** |
| Probes with ≥1 gene annotation | 603,255 (71.2%) |
| Probes with no gene annotation (intergenic, `Gene = NA`) | 243,829 (28.8%) |
| Total CpG–gene–region rows (after expansion) | **1,011,156** |

### 4.2 Relation-to-CpG-island distribution (Figure 2)

| Category | Probes |
|---|---|
| OpenSea | 476,259 |
| Island | 159,400 |
| N_Shore | 81,413 |
| S_Shore | 69,471 |
| N_Shelf | 31,393 |
| S_Shelf | 29,148 |

### 4.3 Genomic region distribution (Figure 1)

Counted as one row per distinct `(CpG, Region)` pair across the 603,255 gene-annotated probes (741,666 total pairs; categories are not mutually exclusive per probe):

| Region | CpG–region pairs |
|---|---|
| Body | 352,677 |
| TSS1500 | 123,583 |
| 5′UTR | 108,615 |
| TSS200 | 78,976 |
| 1stExon | 46,729 |
| 3′UTR | 23,970 |
| ExonBnd | 7,116 |

### 4.4 Multi-gene probe frequency (Figure 4)

| Distinct genes per probe | Probes | % |
|---|---|---|
| 0 (intergenic) | 243,829 | 28.8% |
| 1 | 546,963 | 64.6% |
| 2 | 52,538 | 6.2% |
| 3 | 2,640 | 0.3% |
| 4+ | 1,114 | 0.1% |

### 4.5 CpG-per-gene coverage (Figure 6)

27,277 distinct genes carry ≥1 annotated CpG; median 18 CpGs/gene, maximum 1,462 CpGs/gene (a single gene with unusually dense EPIC-array coverage).

### 4.6 Output files generated

| File | Contents |
|---|---|
| `data/processed/methylation_cpg_annotation.rds` | The full expanded CpG–gene–region–island annotation table (1,011,156 rows). |
| `results/tables/Table2_cpg_gene_annotation.csv` | Same table, CSV. |
| `results/script4/Figure1_genomic_region_distribution.jpg` | UCSC_RefGene_Group category counts. |
| `results/script4/Figure2_cpg_island_relation_distribution.jpg` | Relation-to-CpG-island category counts. |
| `results/script4/Figure3_region_by_island_crosstab.jpg` | Region × island-relation cross-tabulation heatmap. |
| `results/script4/Figure4_genes_per_probe_distribution.jpg` | Distinct-genes-per-probe distribution, including intergenic. |
| `results/script4/Figure5_chromosome_distribution.jpg` | Chromosome distribution of annotated probes. |
| `results/script4/Figure6_cpgs_per_gene_distribution.jpg` | CpGs-per-gene distribution (log10 x-axis). |

All Script 04 publication figures: 600 dpi, RGB, JPEG, 18 cm (180 mm) width, per Frontiers in Immunology's 2-column figure specification — identical convention to Scripts 02–03.

---

## 5. References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and Machine Learning Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in Patients With Rheumatoid Arthritis. *Arthritis & Rheumatology*. 2021;73(2):212-222. doi:10.1002/art.41516. PMID: 32909363. (Source of the GSE138653 methylation dataset annotated here.)
2. Pidsley R, Zotenko E, Peters TJ, et al. Critical evaluation of the Illumina MethylationEPIC BeadChip microarray for whole-genome DNA methylation profiling. *Genome Biology*. 2016;17:208. (EPIC array manifest/build conventions; probe-density-across-chromosomes background for Figure 5, §2.5.)
3. Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. *Bioinformatics*. 2014;30(10):1363-1369. (Source package for `getAnnotation()`, §2.1.)
4. Illumina Inc. Infinium MethylationEPIC v1.0 B4 Manifest File (`ilm10b4.hg19`), UCSC RefGene / CpG-island annotation columns. Manufacturer manifest documentation. (Annotation source itself, §2.1; field definitions for `UCSC_RefGene_Name`, `UCSC_RefGene_Group`, `Relation_to_Island` used throughout §2.3–2.5.)
5. Frontiers. How should I format my figures and tables? Frontiers Author Guidelines. https://www.frontiersin.org/guidelines/author-guidelines (Publication figure specification applied in §2.5.)

*(References 1, 2, 3 are consistent with this project's master `REFERENCES.md`.)*
