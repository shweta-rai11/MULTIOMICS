# Script 05 — Response-Driven Differential Expression & Differential Methylation Discovery

**File:** `scripts/05_response_driven_discovery.R` (145 lines)
**Run order:** fifth script in the pipeline; depends on `data/processed/patient_matching_master.rds` (Script 01), `data/processed/rnaseq_qc_PBMC.rds` (Script 02), `data/processed/methylation_qc.rds` (Script 03), and `data/processed/methylation_cpg_annotation.rds` (Script 04).

---

## 1. Introduction

Scripts 01–04 built this cohort's QC-passed, matched, gene/CpG-annotated expression and methylation matrices, but every discovery step up to this point in the project's original design reused external candidate gene/CpG panels (`data/panels/tx_panel_{female,male}.txt`, `data/panels/meth_panel_{female,male}.txt`) that were selected for **RA diagnosis/disease status**, not for anti-TNF **treatment response** — a different biological question asked in a different cohort. Script 05 replaces that reused-panel approach (lines 3–8) with a discovery step run directly in this cohort, testing every gene and every QC-passing CpG for association with EULAR response.

Two things are tested per feature, within each sex (lines 10–16):
1. a **response main effect**, adjusting for drug (`~ response + drug`);
2. a **response × drug interaction**, motivated by an empirical observation (noted in the header, lines 12–16) that several genes show opposite-signed response correlations in ADA vs. ETN patients — consistent with Tao et al.'s (2021) [1] own finding that transcriptional response signatures diverge between the two drugs.

The script is explicitly labeled a **descriptive, full-data discovery panel** (lines 18–24): the gene/CpG lists it writes are reported as "the discovered signature" for interpretability, but are *not* used anywhere in the project to claim predictive performance — that requires feature selection done strictly inside nested-CV training folds, which is Script 06's job. Reusing this script's full-data-selected features' own in-sample significance as if it were unbiased performance is the exact leakage mistake the project's documentation notes was already caught and fixed once before (line 24).

---

## 2. Methods, with justification and code line references

### 2.1 Response main effect, drug-adjusted (`~ response + drug`)

**Method:** `model.matrix(~ responder + drug)` fit with `limma::lmFit()`/`eBayes()`, coefficient `responderresp` (expression: lines 55–57; methylation: lines 87–89).

**Justification:** Each cohort here pools two drugs (adalimumab and etanercept). Testing response without adjusting for drug would let any drug-driven expression/methylation difference leak into the response estimate whenever drug and response are not perfectly balanced. Including `drug` as an adjustment covariate in the main-effects design isolates the response association from that confound, at the cost of assuming the response effect is the same in both drugs — which is exactly what §2.2 checks separately rather than assumes.

### 2.2 Response × drug interaction (`~ responder * drug`)

**Method:** A second `model.matrix(~ responder * drug)` fit, with the interaction coefficient(s) pulled dynamically via `grep(":", colnames(design_int))` (expression: lines 59–62; methylation: lines 91–94).

**Justification:** The interaction model asks a different question than §2.1: not "does this feature associate with response overall," but "does the response association *differ by drug*." The header comment (lines 12–16) states this was added after an empirical check showed opposite-signed response correlations across the two drugs for several genes — the interaction term is how that phenomenon is formally tested per feature rather than left as an anecdotal observation. `grep(":", colnames(design_int))` is used instead of a hardcoded coefficient name because `model.matrix()`'s auto-generated interaction column name depends on the factor levels present, which differs between the female and male cohorts.

### 2.3 Sex-stratification: two separate model fits, not sex-as-covariate

**Method:** `discover_expression()`/`discover_methylation()` (lines 47–100) are each called once per sex (`"female"`, `"male"`, lines 103 and 111), on a cohort subset filtered by `sex == substr(sex_label, 1, 1)` (lines 48, 71) — two entirely independent `limma` fits, not one combined model with `sex` added as a covariate or interaction term.

**Justification:** This project's stated aim throughout (consistent with the sex-stratified performance tables discussed elsewhere in this chapter — DIABLO, RF, SNF, MOFA all fit separately per sex) is to characterize response biology *within* each sex, not to test for a sex effect or sex × response interaction on top of a pooled model. A pooled `~ response * sex + drug` design would answer a different question (is the response effect different between sexes) and would also make the female cohort's much larger sample size (n=56) dominate the fit for a male cohort three times smaller (n=23) unless sex-specific error variances were separately modeled — full stratification sidesteps both issues at the cost of not directly testing sex as a factor here (that comparison is made narratively downstream from the two sexes' separate result tables, not statistically in this script).

### 2.4 Two independent single-omics models — not a joint cross-omics test

**Method:** `discover_expression()` and `discover_methylation()` are two separate functions, each fit on one omics matrix alone (`rna_pbmc$logcpm` or `meth_qc$mvalue`), each blind to the other omics layer at fit time.

**Justification/clarification:** This is a point worth stating explicitly because it is easy to conflate with an integrated analysis: running two single-omics models on the *same matched patients* is not the same as a joint multi-omics model. Nothing in this script lets a gene's expression result influence its CpGs' methylation result or vice versa — any comparison between the two (e.g., "does this gene's expression direction match its CpGs' methylation direction") has to be done as a **separate, downstream** step that looks up both single-omics results side by side. This project's genuine joint/integrated cross-omics model fits are DIABLO (`scripts/16, 19, 23`), MOFA+ (`scripts/07`), SNF (`scripts/13, 13b, 17`), and iClusterPlus — none of which this script touches.

### 2.5 Methylation missing-value handling: per-probe mean imputation, within cohort

**Method:** `lines 78–83`: any M-value cell that is `NA` (≈0.4% of cells in this cohort subset, submitter-side missingness per the code comment) is imputed to that probe's own row mean, computed only over the samples present *in that sex's cohort* — not dropped, and not imputed from a pooled or external mean.

**Justification:** Dropping every probe with any missingness would discard 7–12% of probes outright (per the comment on line 76) for a small fraction of missing cells — a poor trade. Imputing from the cohort's own row mean (rather than, say, a global project-wide mean) keeps the imputed value consistent with the specific sex/cohort subset being tested, so it does not import information from patients excluded from this particular fit.

### 2.6 Discovery panel: full results + top-200-by-nominal-p subset

**Method:** `expr_results`/`meth_results` (every tested gene/CpG, both sexes) are written in full (`Table3`, `Table4`); a `slice_min(p_response, n = 200)` per sex (lines 119–120) selects the top 200 features by nominal (uncorrected) response p-value per sex, written separately (`Table3b`, `Table4b`).

**Justification:** As stated in §1, this is a full-data, descriptive discovery step — the top-200 cut is for interpretability (a workable list size to inspect, annotate, and carry into later scripts such as the concordance/annotation work in Script 25), not a statistical significance threshold. Ranking by nominal p (not FDR) for this cut is deliberate: as shown in §4.2 below, essentially nothing clears FDR<0.1 in this cohort, so an FDR-based cut would return an empty or near-empty list; the top-200-by-nominal-p list is explicitly the best-available candidates, not a validated signature.

### 2.7 Overlap check against the old RA-diagnosis candidate panels

**Method:** The response-discovered top-200 gene symbols (mapped from Ensembl IDs via `org.Hs.eg.db`, lines 129–131) are checked for overlap against `data/panels/tx_panel_{female,male}.txt` — the pre-existing RA-diagnosis panels this script's discovery approach replaces (lines 132–138), written to `Table5`.

**Justification:** This is a novelty/sanity check, not a validation step: since the RA-diagnosis panels were selected for a different biological question (disease status vs. this project's treatment response) in a different cohort, a *low* overlap is the expected and desired result — it confirms the response-driven discovery in this script is finding a genuinely different gene set, not just rediscovering the old disease panel under a new label.

### 2.8 Publication figures (Frontiers in Immunology format)

**Method:** A second block (appended below the main discovery step, `results/script5/`) builds 8 figures at the same Frontiers in Immunology specification and shared `theme_frontiers`/`save_frontiers_fig()` conventions as Scripts 02–04 (see those scripts' documentation, §2.5). Like those blocks, it reloads `Table3`, `Table3b`, `Table4`, `Table4b`, and `Table5` from disk rather than depending on in-memory variables from the pipeline above, so it is self-contained and independently re-runnable without repeating the `limma` fits. Figures carry a title only (no in-image subtitle/caption text, and no `plot.subtitle` theme entry) — the descriptive caption for each figure lives in this document instead (below), matching how a Frontiers manuscript separates the figure image from its figure-legend text.

**Code, figure by figure** (bold sentence = the figure's caption):

- **Figure 1**: expression response-p-value histogram, faceted by sex, all 18,146 genes/sex — the standard calibration check for a genome-wide test (p-values should be ~Uniform(0,1) under the null; a dashed line marks the expected per-bin count). Directly explains *why* §4.2's FDR<0.1 count is zero, rather than leaving that as an unexplained number. **Caption: The dashed line marks the expected count under a Uniform(0,1) null distribution. The near-flat histograms indicate no strong genome-wide response signal at the FDR-corrected level.**
- **Figure 2**: same calibration check for methylation, all 847,489 CpGs/sex. **Caption: The dashed line marks the expected count under a Uniform(0,1) null distribution. The near-flat histograms indicate no strong genome-wide response signal at the FDR-corrected level.**
- **Figure 3**: expression volcano plot (`logFC_response` vs. `-log10(p_response)`), faceted by sex, with the top-200-by-nominal-p discovery panel (`Table3b`) highlighted in black against the full result set in grey. No FDR-significance threshold line is drawn, since none would be reachable within the plotted range (§4.2: 0 genes FDR<0.1 in either sex) — adding one would sit off-scale and misleadingly imply a near-miss. **Caption: No gene reached FDR < 0.1 in either sex. Black points denote the top-200 discovery panel selected by nominal p-value, not an FDR-significant gene set.**
- **Figure 4**: methylation counterpart to Figure 3 (`delta_M_response` vs. `-log10(p_response)`), top-200 CpGs (`Table4b`) highlighted. Visually reproduces the §4.3 direction split: the female top-200 cluster almost entirely on the positive (hyper) side, the male top-200 almost entirely on the negative (hypo) side. **Caption: No CpG reached FDR < 0.1 in either sex. Black points denote the top-200 discovery panel selected by nominal p-value, not an FDR-significant CpG set.**
- **Figure 5**: top-200 discovery panel direction composition — grouped bar counts of UP/DOWN (expression) and HYPER/HYPO (methylation), by sex, the visual form of the §4.3 table. **Caption: Counts of genes and CpGs in each sex's top-200 discovery panel, by direction of change in responders relative to non-responders. Panels are selected by nominal p-value, not FDR significance.**

Figure 5's bar chart uses `scale_y_continuous(expand = expansion(mult = c(0, 0.12)))` to add headroom above the tallest bar — without it, the data-value labels (`geom_text`) on the tallest bars are clipped by the panel border, a rendering defect caught and fixed during figure development on this run (the male-HYPO-methylated bar was affected before the fix).

- **Figure 7** (4-panel, requested separately from Figures 1–5): gene-level expression-vs-methylation direction, restricted to the **top-200 discovery panel** (`Table3b`) — the script's actual reported "signature" — not the full genome-wide `Table3`, which an earlier version of this figure used and which crowded ~13,000 genes per panel into an unreadable overplotted scatter. `Table4` (full) is still used to look up each top-200 gene's methylation partner, since `Table4b`'s own top-200 CpG cut is independently ranked by CpG and would not necessarily contain a given top-200 gene's CpGs — restricting to `Table4b` here would silently drop genes for the wrong reason. This is still entirely this script's own output (`Table3b` + `Table4`), deliberately not Script 25's `Table42` or the untracked `Table_crossomic_concordant_*` files (§5). Each gene is paired, per sex, with its single most-significant (min response p) annotated CpG — one point per gene. Genes are classified into the two textbook promoter-regulation directions — `up_hypo` (expression logFC>0 & methylation delta-M<0) and `down_hyper` (logFC<0 & delta-M>0) — and plotted as 4 panels (Female/Male × up_hypo/down_hyper), labeled directly (`ggrepel`) with gene symbol **and its paired CpG probe ID** (e.g. "TBCD (cg10231427)"), so the reader can see exactly which probe backs each y-value rather than just the gene. Each cell is further restricted to its **top 15 genes by expression p-value** (same convention as Figure 8/9) — added after the CpG ID was appended to the label text, since the two larger cells (65, 54 genes at full size) produced overlapping label text with the longer combined label; the strip title still reports the full pre-slice cell size (n=8–65), not the plotted 15. **Caption: Each point represents one gene from the top-200 discovery panel (top 15 per cell, by expression p-value), labeled by gene symbol and its paired CpG probe ID. The x-axis shows the expression log2 fold-change; the y-axis shows the delta M-value of that gene's most significant annotated CpG.**
- **Figure 8** (companion to Figure 7): a ranked "dumbbell" plot of the 15 most response-significant genes in each of Figure 7's 4 cells, ordered by expression p-value — filled circle = expression log2FC, open circle = methylation delta-M of that gene's best CpG, one row per gene, row label showing gene symbol **and its paired CpG probe ID**. Built to directly answer "which genes, specifically" without having to visually locate labels on a scatter. Three things were caught and fixed while building this figure: (1) an initial version repeated "(Female)"/"(Male)" on every gene row, which combined with the long strip-title text clipped the facet headers on the two smaller cells — fixed by moving sex into a shortened, two-line strip label and dropping the per-row repetition; (2) the strip label's `n=` count was initially recomputed with `n()` *after* `slice_min()` had already cut each cell to 15 rows, so every strip incorrectly read "n=15" regardless of the true cell size — fixed by deriving the label from the pre-slice `panel` string (which already carries the correct full-cell count) via text substitution instead of recomputing; (3) row labels initially showed gene symbol only, added the paired CpG probe ID for the same reason as Figure 7. **Caption: Filled circles show the expression log2 fold-change; open circles show the delta M-value of each gene's paired CpG probe (ID shown in parentheses). Genes are ranked by expression response p-value within the top-200 discovery panel.**
- **Figure 9** (alternative gene-selection rule vs. Figure 7, added by user request): same 4-panel expression-vs-methylation-direction scatter layout and symbol+CpG-ID labeling as Figure 7, but genes are selected by a **fixed nominal cutoff** (`p_response <= 0.05`, expression side, per sex) from the full genome-wide `Table3`/`Table4`, instead of Figure 7's top-200-by-rank `Table3b` panel. Because a fixed p<=0.05 cutoff pulls in far more genes than the top-200-by-rank panel (25–222 per direction-concordant cell here, vs. Figure 7's 8–65), each of the 4 cells is further restricted to its **top 5 genes by expression p-value** — tighter than Figure 7/8's top-15 convention, since at top 15 the larger p<=0.05 cells (up to 222 genes) still produced visibly overlapping label text once the CpG ID was appended; top 5 keeps every panel legible. The strip title still reports the full pre-slice cell size, not the plotted 5. File: `results/script5/Figure9_p05cutoff_top5_expression_methylation_direction_4panel.jpg`. Carries the same exploratory-only caveat as Figure 7: p<=0.05 uncorrected is not a validated threshold at 18,146-genes/sex scale (~907 false positives expected by chance alone), so this is a comparison against an alternative, equally non-significance-validated selection rule — not a stronger-evidence panel than Figure 7's. **Caption: Each point represents one of the 5 most response-significant genes (by expression p-value) within its p <= 0.05, direction-concordant cell, labeled by gene symbol and its paired CpG probe ID. Genes were selected by a nominal p <= 0.05 cutoff without FDR correction; this panel is exploratory only, with the same evidentiary status as Figure 7's top-200 panel.**

---

## 3. Code walkthrough

| Lines | What happens |
|---|---|
| 1–24 | Header comment: states the pivot from disease-panel reuse to response-driven discovery (§1), the two models tested per feature (§2.1–2.2), and the explicit descriptive/not-for-performance-claims caveat (§1). Load `org.Hs.eg.db`/`AnnotationDbi` before `dplyr`/`readr` so `dplyr`'s verbs win the search path over the Bioconductor packages' own `select()`/`rename()`. |
| 37–45 | Set seed; create `results/tables/`; load Script 01's patient-matching table, Script 02's RNA-seq QC object, Script 03's methylation QC object, Script 04's CpG annotation table. |
| 47–68 | `discover_expression(sex_label)`: filter cohort to one sex with both RNA and methylation samples present, fit the response-main-effect and response×drug-interaction `limma` models on log-CPM (§2.1–2.2), return one row per Ensembl gene. |
| 70–100 | `discover_methylation(sex_label)`: same two-model structure on M-values, with per-probe mean imputation for missing cells (§2.5) before fitting; joins in `Gene`/`Region`/`Island` from Script 04's annotation table. |
| 102–108 | Run both sexes' expression discovery; print FDR<0.1 counts for main effect and interaction, per sex. |
| 110–116 | Run both sexes' methylation discovery; print the same FDR<0.1 counts. |
| 118–124 | Build and write the top-200-by-nominal-p discovery panels per sex (§2.6): `Table3`/`Table3b` (expression), `Table4`/`Table4b` (methylation). |
| 126–141 | Map top-200 genes' Ensembl IDs to gene symbols; compute overlap against the old RA-diagnosis panels (§2.7); write `Table5`. |
| 143–144 | Console summary of output files and completion banner (main discovery step). |
| 146–end | Publication-figure block (§2.8): reload `Table3`/`Table3b`/`Table4`/`Table4b`/`Table5`; define the shared Frontiers figure-size constants, `save_frontiers_fig()`, the `wrap_title()` title-wrapping helper, and `theme_frontiers`; build the eight figures described individually in §2.8 (titles only, no in-image subtitles — captions are given in §2.8 instead); final console summary and completion banner. |

---

## 4. Results

### 4.1 Cohort sizes (drug-pooled, per sex)

| Sex | n patients (both RNA + methylation present) |
|---|---|
| Female | 56 |
| Male | 23 |

### 4.2 FDR-corrected significance (full results, both omics, both sexes)

| Omics | Sex | Features tested | FDR<0.1, response main effect | FDR<0.1, response × drug interaction |
|---|---|---|---|---|
| Expression | Female | 18,146 genes | 0 | 0 |
| Expression | Male | 18,146 genes | 0 | 0 |
| Methylation | Female | 847,489 CpGs | 0 | 0 |
| Methylation | Male | 847,489 CpGs | 0 | 0 |

No gene or CpG, in either sex, clears FDR<0.1 for a response association or a response×drug interaction in this cohort — a null result at the multiple-testing-corrected level, consistent with the null/near-null predictive performance reported throughout this project's downstream modeling scripts (06, 16, 19, 21). The top-200-by-nominal-p panels below (§2.6) are the best-available discovery candidates under that null, not a validated signature.

### 4.3 Top-200 discovery panel, direction breakdown

| Sex | Expression UP in responders | Expression DOWN in responders | Methylation HYPERmethylated in responders | Methylation HYPOmethylated in responders |
|---|---|---|---|---|
| Female | 103 | 97 | 177 | 23 |
| Male | 109 | 91 | 14 | 186 |

Note the near-mirror-image methylation split between sexes (female top-200 CpGs skew heavily hyper-, male top-200 skew heavily hypo-methylated) — a pattern worth flagging for interpretation but, per §4.2, not one that reaches FDR-corrected significance in either sex.

### 4.4 Overlap with the old RA-diagnosis candidate panel (novelty check)

| Sex | Response-driven top-200 genes | Overlap with old disease panel |
|---|---|---|
| Female | 200 | 0 |
| Male | 200 | 0 |

Zero overlap in both sexes, confirming the response-driven discovery panel and the disease-driven candidate panel it replaces are, as expected, largely disjoint gene sets answering different biological questions (§2.7).

### 4.5 Output files generated

| File | Contents |
|---|---|
| `results/tables/Table3_response_driven_DEG_full.csv` | Full differential-expression results, every gene, both sexes (36,292 data rows). |
| `results/tables/Table3b_response_driven_DEG_top200.csv` | Top 200 genes by nominal response p-value, per sex (400 rows). |
| `results/tables/Table4_response_driven_DMP_full.csv` | Full differential-methylation results, every QC-passing CpG, both sexes (1,694,978 data rows). |
| `results/tables/Table4b_response_driven_DMP_top200.csv` | Top 200 CpGs by nominal response p-value, per sex (400 rows). |
| `results/tables/Table5_overlap_response_vs_disease_panel.csv` | Overlap counts, response-discovered panel vs. old RA-diagnosis panel, per sex. |
| `results/script5/Figure1_expression_pvalue_distribution.jpg` | Expression response-p-value histogram, faceted by sex (calibration check). |
| `results/script5/Figure2_methylation_pvalue_distribution.jpg` | Methylation response-p-value histogram, faceted by sex (calibration check). |
| `results/script5/Figure3_expression_volcano.jpg` | Expression volcano plot, faceted by sex, top-200 panel highlighted. |
| `results/script5/Figure4_methylation_volcano.jpg` | Methylation volcano plot, faceted by sex, top-200 panel highlighted. |
| `results/script5/Figure5_top200_direction_composition.jpg` | Top-200 panel UP/DOWN and HYPER/HYPO counts, by sex. |
| `results/script5/Figure7_top200_expression_methylation_direction_4panel.jpg` | 4-panel, labeled gene-level expression-logFC vs. methylation-delta-M scatter (Female/Male × UP-HYPO/DOWN-HYPER), top-200 discovery panel only. |
| `results/script5/Figure8_top200_ranked_gene_list.jpg` | Ranked dumbbell plot, 15 most response-significant genes per Figure 7 cell. |
| `results/script5/Figure9_p05cutoff_top5_expression_methylation_direction_4panel.jpg` | Same layout as Figure 7, genes selected by p_response<=0.05 (not top-200-by-rank), top 5 by expression p-value per cell. |

### 4.7 Figure 7/8 gene counts (top-200 discovery panel, `Table3b` restricted, this script's own pairing only)

| Sex | UP (expr) / HYPO (meth) | DOWN (expr) / HYPER (meth) |
|---|---|---|
| Female | 8 | 54 |
| Male | 65 | 12 |

(157 female / 167 male top-200 genes resolved to a gene symbol; of those, 128 female / 131 male had ≥1 annotated CpG and could be paired at all — the rest of the top-200 panel had no CpG annotation and are excluded from Figures 7–8, not misclassified.) Note this is a *sign-based* classification on nominal (uncorrected) values, not a significance-filtered set — the same §4.2 null-result caveat applies: these counts describe direction concordance among the top-200 discovery panel, not a validated concordant biomarker list.

All Script 05 publication figures: 600 dpi, RGB, JPEG, 18 cm (180 mm) width, per Frontiers in Immunology's 2-column figure specification — identical convention to Scripts 02–04.

---

## 5. Downstream note: this script is single-omics; the "cross-omics" concordance step is separate and has a provenance gap

`Table3b`/`Table4b` from this script are two **independent single-omics** results (§2.4) — nothing here compares a gene's expression result to its own CpGs' methylation result. That comparison is done downstream by joining these tables' outputs by gene, and in this project exists in two different forms with two different levels of traceability:

- **`Table42_gene_cpg_concordance_male_female_ETN.csv`** (Script 25) — a documented, reproducible concordance check limited to the male/female-Etanercept DIABLO panel genes, with an explicit `biological_pattern` classification (promoter vs. gene-body, hyper vs. hypo, matched against expression direction) fully traceable to `scripts/25_candidate_biomarker_annotation_concordance.R` lines 91–98.
- **`Table_crossomic_concordant_{female,male}_{p05,p01}.csv`** — a genome-wide version of the same idea (per-gene expression direction + best-associated CpG's methylation direction + a `concordant_direction` flag), built from this script's `Table3`/`Table4` full outputs. **No script anywhere in this repository's git history (checked with `git log -S` across all commits, all branches) generates these four files** — they are untracked, and their exact `concordant_direction` logic cannot be independently verified the way Script 25's can. Treat any figure derived from them as descriptive and re-derive it in a proper script before relying on it.

Both concordance layers inherit this script's §4.2 caveat: the underlying single-omics associations they compare are nominal (uncorrected) hits, not FDR-significant in either omics or either sex.

---

## 6. References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and Machine Learning Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in Patients With Rheumatoid Arthritis. *Arthritis & Rheumatology*. 2021;73(2):212-222. doi:10.1002/art.41516. PMID: 32909363. (Divergent ADA/ETN transcriptional response signatures, motivating the response×drug interaction test, §2.2.)
2. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47. (Source package for `lmFit()`/`eBayes()`/`topTable()`, §2.1–2.2.)
3. Carlson M. org.Hs.eg.db: Genome wide annotation for Human. Bioconductor. (Ensembl-to-symbol mapping used in §2.7.)

*(Reference 1 is consistent with this project's master `REFERENCES.md` and with Scripts 01–04's documentation.)*
