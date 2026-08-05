# References

## Dataset

Tao W, Concepcion AN, Vianen M, et al. **Multiomics and Machine Learning
Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in
Patients With Rheumatoid Arthritis.** *Arthritis & Rheumatology*.
2021;73(2):212-222. doi:10.1002/art.41516. PMID: 32909363.
(GEO: [GSE138653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138653)
methylation array; [GSE138746](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138746)
RNA-seq — PBMC, CD14+ monocytes, CD4+ T cells, 80 RA patients, baseline,
pre anti-TNF therapy.)

## Methods

**Sparse multi-block discriminant analysis (DIABLO):**
- Singh A, Shannon CP, Gautier B, et al. **DIABLO: an integrative approach
  for identifying key molecular drivers from multi-omic assays.**
  *Bioinformatics*. 2019;35(17):3055-3062. doi:10.1093/bioinformatics/bty1054.
- Rohart F, Gautier B, Singh A, Lê Cao KA. **mixOmics: An R package for 'omics
  feature selection and multiple data integration.** *PLOS Computational
  Biology*. 2017;13(11):e1005752. doi:10.1371/journal.pcbi.1005752.

**RNA-seq normalization / filtering:**
- Robinson MD, McCarthy DJ, Smyth GK. **edgeR: a Bioconductor package for
  differential expression analysis of digital gene expression data.**
  *Bioinformatics*. 2010;26(1):139-140.
- Robinson MD, Oshlack A. **A scaling normalization method for differential
  expression analysis of RNA-seq data (TMM).** *Genome Biology*.
  2010;11:R25.
- Chen Y, Lun ATL, Smyth GK. **From reads to genes to pathways: differential
  expression analysis of RNA-Seq experiments using Rsubread and the edgeR
  quasi-likelihood pipeline** (`filterByExpr` low-count filtering).
  *F1000Research*. 2016;5:1438.

**Methylation array processing:**
- Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. **Minfi: a flexible and
  comprehensive Bioconductor package for the analysis of Infinium DNA
  methylation microarrays.** *Bioinformatics*. 2014;30(10):1363-1369.
- Du P, Zhang X, Huang CC, et al. **Comparison of Beta-value and M-value
  methods for quantifying methylation levels by microarray analysis.**
  *BMC Bioinformatics*. 2010;11:587. (beta -> M-value transform used before
  modeling.)
- Pidsley R, Zotenko E, Peters TJ, et al. **Critical evaluation of the
  Illumina MethylationEPIC BeadChip microarray for whole-genome DNA
  methylation profiling.** *Genome Biology*. 2016;17:208. (EPIC array
  probe annotation; chrX/chrY and SNP-affected probe removal.)

## Notes on this rebuild

The pipeline in `scripts/01`-`05` was rebuilt from raw GEO matrices to run
on the FULL feature space (all ~18k PBMC genes, all ~596k QC-passing
autosomal CpGs after standard response-blind filtering) rather than a
pre-selected candidate panel, per the sex-stratified predictive-response
research question stated at the top of `scripts/03_sparse_diablo_full_feature_response.R`.
Sparsity (which genes/CpGs the model actually uses) is chosen by
cross-validated tuning (`keepX`) rather than manual pre-selection, so the
model itself decides the signature from the entire feature space.

A prior version of this analysis (kept for reference at git commit
`acfd589`, tag/message "Snapshot: targeted Tier1/panel multi-omics pipeline
before full-feature rebuild") tested a small externally-derived candidate
panel (RA-diagnosis biomarkers from independent cohorts, chapters 2-4 of
this thesis) against EULAR response in this cohort — a valid but different,
narrower confirmatory design. See `git log` / `git show acfd589` to recover
it if needed.
