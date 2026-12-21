# SYS6010 | Single-cell and TCR analysis in nasopharyngeal carcinoma

[Figure index](#figure-index) · [Run the script](#run-the-script) · [Input files](#input-files) · [Plotting methods](#plotting-methods) · [Output checks](#output-checks)

This repository contains R code for selected single-cell RNA sequencing and T-cell receptor (TCR) figures from **SYS6010-001**, a phase 1 study of the EGFR-targeting antibody–drug conjugate **SYS6010** in recurrent or metastatic nasopharyngeal carcinoma.

The analysis examines how pretreatment cell states vary with subsequent clinical response. It maps EGFR and IGF1R expression in epithelial cells, localizes IGF1 expression across stromal states and relates epithelial antigen-presentation programs to CD8⁺ T-cell states and shared clonotypes.

> **Companion manuscript**
>
> *A Phase 1 study of epidermal growth factor receptor-targeting antibody-drug conjugate SYS6010 in recurrent/metastatic nasopharyngeal carcinoma reveals a tumor–stromal IGF1–IGF1R axis conferring primary resistance*

[**SYS6010.2.SC.analysis.R**](./SYS6010.2.SC.analysis.R) starts from processed, annotated objects. It produces **60 individual PDFs covering 44 panel identifiers**, including four components of Figure 2C. Clinical efficacy curves, experimental assays, upstream sequencing workflows and final page layouts fall outside this script.

## Figure index

The links open the corresponding R code. Filenames use the manuscript panel identifier, with a suffix when a panel has multiple components.

| Panels | What the plots show | PDFs |
|---|---|---:|
| [1G–H, S2A–D](./SYS6010.2.SC.analysis.R#L68-L159) | Integrated cell atlas, EGFR expression, lineage markers, tissue and response composition, group-specific UMAP views | 6 |
| [2A–C, 2E, S2E, S2H](./SYS6010.2.SC.analysis.R#L161-L262) | Epithelial states, marker expression, cell counts, donor and tissue composition, inferred malignancy and EGFR | 9 |
| [4B, 4D, 4F, 4I, S3E, S3H](./SYS6010.2.SC.analysis.R#L264-L353) | Stromal states, response enrichment, IGF1–IGF1R and WNT11–FZD6 expression, stromal marker distributions | 11 |
| [6A–B, S5A–C, S5E](./SYS6010.2.SC.analysis.R#L355-L466) | CD4⁺ and CD8⁺/MAIT embeddings, response enrichment and marker heatmaps | 6 |
| [6C–E, S5D](./SYS6010.2.SC.analysis.R#L468-L550) | Clonotype richness, clone-size distributions and cells sharing expanded CD8ex_CXCL13 clonotypes | 7 |
| [S6A–D, S6F](./SYS6010.2.SC.analysis.R#L552-L613) | TCR V- and J-segment usage, PR–PD differences and MAIT-associated segment frequencies | 9 |
| [S7A–C](./SYS6010.2.SC.analysis.R#L615-L698) | Morisita–Horn overlap and cell-state composition of expanded CD8⁺ clonotypes | 3 |
| [6F–G](./SYS6010.2.SC.analysis.R#L700-L793) | Expression contrasts, paired antigen-presentation scores and patient-level correlations | 3 |
| [6H, S5G](./SYS6010.2.SC.analysis.R#L795-L847) | Epithelial integrin and latent TGF-β complex scores, expression and detection rates | 2 |
| [6I–J, S5H–I](./SYS6010.2.SC.analysis.R#L849-L941) | Shared-clonotype embedding, expression trends, early and late summaries, binned marker heatmap | 4 |

**Figure 2C** has separate `_counts`, `_patient`, `_tissue` and `_malignancy` outputs. The genomic instability distribution is outside this implementation.

## Run the script

The study data are held separately. To reproduce the panels, use the authorized analysis inputs described below. Cloning the repository provides the source code and documentation.

### Environment

The plotting modules were checked on Linux with R 4.4.3. The table records package versions from that environment.

| Purpose | Packages |
|---|---|
| Single-cell objects and embeddings | Seurat 5.4.0, SeuratObject 5.3.0, Matrix 1.7-3, uwot 0.2.4 |
| Repertoire analysis | scRepertoire 2.6.2 |
| Data manipulation | dplyr 1.2.1, tidyr 1.3.2 |
| Plotting and layout | ggplot2 4.0.2, patchwork 1.3.2, ggrepel 0.9.8, pheatmap 1.0.13, SCpubr 3.0.1, RColorBrewer 1.1-3, scales 1.4.0 |

To check an existing R environment, run the following in R.

```r
packages <- c(
  "Seurat", "SeuratObject", "Matrix", "uwot", "scRepertoire", "dplyr",
  "tidyr", "ggplot2", "patchwork", "ggrepel", "pheatmap", "SCpubr",
  "RColorBrewer", "scales"
)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
```

### Execution

From the repository root, pass the processed-data directory first and a fresh output directory second. Replace the example paths with local paths on the analysis server.

```bash
Rscript --vanilla SYS6010.2.SC.analysis.R /path/to/processed /path/to/figures
```

With no arguments, the script reads `data/` and writes `figures/` relative to the working directory. It creates the output directory and prints the name of each panel as it renders. A rerun replaces PDFs with matching names.

## Input files

The script reads **nine RDS objects and three tab-delimited tables**. All paths below are relative to the processed-data directory. Keep the input files and generated PDFs in controlled storage. Several panels display donor labels or donor-specific clonotypes.

| File | Required contents |
|---|---|
| `clinical_response.tsv` | Header fields `Patient` and `Response`. One row per donor with a unique, nonempty identifier. See the response key below. |
| `Alldata.twocluster.rds` | Parent Seurat object with major lineage labels, donor and tissue information, and at least 30 stored Harmony dimensions. |
| `All_celltype_counts_re_metadata_for_distribution.xls` | Tab-delimited text despite the extension. The `cell` and `Patient` columns identify 180,656 unique atlas cells and their donors. |
| `Epi.new1.rds` | Epithelial analysis object with 26,296 cells in 13 states, including 3,922 `Epi_BCL2` and 5,107 `Epi_CCL20` cells. |
| `infercnv/map_metadata_from_infercnv.txt` | Cell IDs in the first column. Binary flags `has_cnv_chr1` through `has_cnv_chr22`, plus `has_cnv_chrX` and `has_cnv_chrY`. |
| `Fib.rds` | 7,120 stromal cells in eight annotated states. |
| `CD4.new.rds` and `CD8.new.rds` | Annotated expression objects containing 27,286 CD4⁺ cells and 42,500 CD8⁺/MAIT cells, respectively. |
| `combined.rds` | Donor-named scRepertoire list. Barcode, chain and clonotype fields include `barcode`, `TCR1`, `TCR2`, `CTgene` and `CTstrict`. |
| `CD4.TCR.rds` and `CD8.TCR.rds` | TCR-linked Seurat objects with 19,364 and 36,276 cells, respectively. Retain the `CTstrict` and `cloneSize1` metadata fields. |
| `DIY_CD8ex_CXCL13_CD8em_ZNF683_shared_TCR_cells_with_TGFB_scores.rds` | Shared-clonotype object with a stored UMAP, 2,401 cells and 183 donor-specific clonotypes represented in both states. |

Seurat objects use the normalized RNA `data` layer. Keep cell names aligned across the expression matrix, metadata, UMAP coordinates and linked TCR records. The script uses `Patient`, `Tissue` and `recluster` where applicable. Cell counts refer to the processed objects used for plotting.

### Response key

The single-cell cohort comprises **14 patients** and **three normal-reference donors**. Response labels describe subsequent clinical assessments. The samples used for these analyses were collected before treatment.

| Label | Meaning | Donors | Plot color |
|---|---|---:|---|
| `Normal` | Normal reference | 3 | Gray `#999999` |
| `PR` | Partial response | 4 | Red `#E15759` |
| `SD` | Stable disease | 7 | Blue `#4E79A7` |
| `PD` | Progressive disease | 3 | Green `#59A14F` |

The script matches donors to the clinical table by identifier. It stops on duplicate IDs, missing assignments or unexpected group totals. The clinical table supplies the response labels throughout the analysis.

## Plotting methods

### Atlas and cell states

- **Embeddings.** The global random seed is 1234. For the atlas, Seurat runs UMAP on stored Harmony dimensions 1–30 with seed 42. Other panels use the supplied embeddings. Each S2D view shows one response group on common axes.
- **Expression maps.** The display ceiling is 3 for EGFR and epithelial markers and 2 for the six stromal markers in 4B. The ceilings affect the color scales. The normalized expression matrix remains unchanged.
- **Composition.** S2B–C divide each tissue or response count by all cells in that lineage. Figure 2C uses the epithelial state as its denominator. For the inferred malignancy panels, the script requires positive CNV flags on more than 15 chromosomes and assigns cells from the `Normal` and `Ptumor` tissue categories to the nonmalignant group.
- **Dot plots.** Symbol size encodes the percentage of cells with detectable expression. Figure 4F uses Seurat dot plots for stromal ligands. The receptor squares use gene-wise standardized means after applying `expm1` to normalized expression. Figure S5G displays mean normalized expression directly. The color scales have different units.

### Response enrichment and marker heatmaps

For a cell state *i* and response group *j*, the expected count under independence is the row total multiplied by the column total and divided by the grand total. The plotted **Ro/e** is the observed count divided by that expectation. A value of 1 denotes the expected representation.

Figure 4D compares PR with pooled SD/PD among 6,899 stromal cells. Figures 6B and S5C retain the three patient response groups separately. Ro/e uses pooled cell counts, so donors contributing more cells carry more weight. Heatmap colors saturate at 2 and the numerical labels retain the observed ratios.

For S5B and S5E, the script averages normalized expression within each state and standardizes each gene across states. The displayed z scores are clipped to −2 and +2. Marker categories determine column gaps, and the script fixes the state order.

### Clonotype richness, expansion and overlap

| Panel | Calculation |
|---|---|
| 6C | `clonalQuant` uses the `gene+nt` definition. Scaled richness is the number of distinct strict clonotypes per 100 records with a detected strict clonotype in each donor. |
| 6D, S5D | Clone-size classes are single (1), small (2–5), medium (6–20), large (21–100) and hyperexpanded (101–500). Cells without a detected TCR remain in the denominator. |
| 6E | In SD and PD, a qualifying donor-specific clone contains at least three `CD8ex_CXCL13` cells, at least five cells overall and at least two states. Bars count its cells in the other states. |
| S6A–D | The script pools records by response, computes V- and J-segment usage percentages, and sorts segments by the absolute PR minus PD difference. Bars retain the sign and use percentage points. |
| S6F | Within each state, the denominator is the set of matched TCR records. Joint detection of TRAV1-2 and TRAJ33 is reported separately from a match on the same α chain. |
| S7A–B | Morisita–Horn similarity compares state-specific cell-count vectors. Each vector is indexed by donor and strict clonotype to keep identical sequences from different donors separate. |
| S7C | The 20 largest clones with at least two cells are selected within each response group. Each row sums to 100% across states. Rows are hierarchically clustered and columns retain their specified order. |

### Epithelial programs and CD8⁺ state ordering

**Figure 6F.** Gene-level bars show the mean normalized expression in `Epi_CCL20` minus that in `Epi_BCL2`. The total antigen-presentation score gives equal weight to MHC I processing, MHC II presentation, the interferon-γ axis and immune contact. The paired plots connect the two state means within each of 14 patients.

**Figure 6G.** Each point represents one patient. The script requires at least 100 epithelial cells and at least one cell in the T-cell lineage being compared. Each of the four comparisons includes 11 patients. Titles report Spearman’s ρ and the unadjusted two-sided *P* value with `exact = FALSE`. Dashed lines show a linear fit for visual orientation.

**Figure 6H.** The per-cell integrin score averages `ITGAV`, `ITGB6` and `ITGB8`. The latent TGF-β complex score averages `LTBP1–4` and `TGFB1–3`. Violin plots show the distributions with overlaid box plots.

**Figures 6I–J and S5H–I.** The script projects cells from shared clonotypes onto the line from the `CD8em_ZNF683` UMAP centroid to the `CD8ex_CXCL13` centroid. The resulting coordinate ranges from 0 to 1. It describes relative position in an embedding. Shared clonotypes and this ordering alone cannot establish a direction of differentiation.

- **6I** uses 50 equal-width bins, min–max scaling of each signal’s binned means and a LOESS curve with span 0.45.
- **6J** compares positions ≤0.2 and ≥0.8. A positive cell has an unscaled expression value or signature mean above zero. The TGFBR2–SMAD score averages `TGFBR2`, `SMAD2`, `SMAD3`, `SMAD4` and `SMAD7`.
- **S5I** standardizes the binned means separately for each marker and limits the heatmap color scale to ±2.2.

## Output checks

Each call to [`save_panel()`](./SYS6010.2.SC.analysis.R#L57-L66) writes one PDF. Width and height are specified in inches at the call site. The PDF device uses WinAnsi encoding with kerning and Dingbats disabled. Keep the native panel dimensions when assembling figures to preserve the relative type sizes and line weights.

After a full run into an empty directory, use this R check to confirm that it contains **60 nonempty PDFs**.

```r
out <- "/path/to/figures"
pdfs <- list.files(out, pattern = "^Fig.*[.]pdf$", full.names = TRUE)
stopifnot(length(pdfs) == 60L, all(file.size(pdfs) > 0))
```

Two numerical checks help distinguish response-group and projection errors. In Figure 6B the MAIT row reads **0.55, 1.08 and 2.50** in PR, SD and PD order. In Figure 6J the early and late TGFBR2-positive fractions are **22.8% and 27.4%**, respectively. The corresponding TGFBR2–SMAD values are **48.9% and 58.6%**.

When citing a rendered panel, record the repository commit, panel ID, input version and R session information. These identify the code and processed cohort used to produce the plot.
