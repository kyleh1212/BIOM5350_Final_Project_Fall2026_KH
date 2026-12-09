# Comparing DESeq2, edgeR and limma-voom for Differential Expression in Hashimoto's Thyroiditis

**Author:** Kyle Hare
**Course:** BIOM/CIS/MTR 5350, Final Project (2026)

## Overview

This repository holds a reproducible R pipeline that compares three widely used differential expression (DE) packages, **DESeq2**, **edgeR** and **limma-voom**, on the same bulk RNA-seq dataset.

**Question:** Given identical input counts and the same significance rule, do the three packages identify the same differentially expressed genes (DEGs) between thyroid tissue from papillary thyroid carcinoma (PTC) patients **with** Hashimoto's thyroiditis (HT) and PTC patients **without** HT? Where they disagree, why?

**Hypothesis:** Strongly changed, well-expressed genes will be called by all three methods. DESeq2 and edgeR will overlap the most, because both model raw counts with a negative binomial distribution, while limma-voom fits a linear model to log-CPM values. Disagreements will involve low-count genes or genes near the significance and fold-change cutoffs.

## Data

| | |
|---|---|
| **Dataset** | GEO accession [GSE286332](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286332) |
| **Samples** | Bulk RNA-seq of thyroid tissue from 18 PTC patients: 9 with HT, 9 without HT |
| **File used** | `GSE286332_all_sample_rawdata.txt` (GEO supplementary file, unmodified). In CoCalc it is read from the course data folder `~/P00_Final_Project_Data/`; a copy is also committed in `data/` |
| **Downloaded** | 2026-11-30 |
| **Source study** | Lim D-W, Jeong H-J, Lee JS, Choi M-S, Fang S, Wang J-H, Kim H, Kim S-M. Dysregulated vitamin D signaling in Hashimoto's thyroiditis: an integrated transcriptomic study in a Korean cohort. *Frontiers in Endocrinology* 16, 1666115 (2025). [doi:10.3389/fendo.2025.1666115](https://doi.org/10.3389/fendo.2025.1666115) |

The supplementary file contains raw read counts, TPM and FPKM for each sample, plus gene annotation. The notebook keeps **only the raw read counts**, because all three packages require raw counts and apply their own normalization. All cleaning is done in code; the data file itself is not edited.

## Repository structure

```
.
├── README.md                        # this file
├── .gitignore                       # keeps macOS / Jupyter / editor files out of the repo
├── HT_DEG_method_comparison.ipynb   # full pipeline: run top to bottom
├── data/
│   └── GSE286332_all_sample_rawdata.txt   # original GEO count file
├── results/
│   └── merged_results.csv         # one row per gene: log2FC, adjusted p, and significance call per method
├── figures/
│   └── display_item_venn_table.png  # display item for the write-up (Venn diagram + borderline-gene table)
└── docs/
    ├── implementation_plan.md     # analysis plan and design decisions, made before and during coding
    └── ai_chat_history.md         # AI prompt and chat history (required by course AI policy)
```

## How to reproduce

**Requirements**
- R. The notebook is meant to be run in **CoCalc (R 4.5.2)**, the course's grading environment. It was developed locally with R 4.6.1; the `sessionInfo()` cell after the display item records the exact package versions of the last run.
- Jupyter with an R kernel (CoCalc's R kernel, [IRkernel](https://irkernel.github.io/), or VS Code with the Jupyter extension)

**Steps**
1. Clone the repository:
   ```bash
   git clone https://github.com/kyleh1212/BIOM5350_Final_Project_Fall2026_KH.git
   cd BIOM5350_Final_Project_Fall2026_KH
   ```
2. Open `HT_DEG_method_comparison.ipynb` with the R kernel (in CoCalc, clone the repo from a CoCalc terminal and open the notebook there). The working directory must be the repository root, so the relative paths to `data/`, `results/` and `figures/` resolve.
3. Check the data location. The setup cell reads `GSE286332_all_sample_rawdata.txt` from `~/P00_Final_Project_Data/` (the course's CoCalc data folder) if that folder exists, and otherwise from the copy committed in `data/`. It stops with an error if the file isn't found, and prints which location it used.
4. Restart the kernel and run all cells from top to bottom. The first cell installs any missing packages automatically (CRAN and Bioconductor) and skips packages that are already installed. Missing packages go into your personal R library (`R_LIBS_USER`, or `~/R/library` if that isn't set), because shared system libraries such as CoCalc's are read-only. The first run on a fresh machine can take 10+ minutes if DESeq2 or edgeR need to be installed.
5. **The display item of merit is saved to `figures/display_item_venn_table.png`** (section 7 of the notebook). It is also shown inline in the notebook. This is the figure in the write-up.

The notebook is committed with its outputs, so the QC plots, printed summaries and gene tables can be viewed on GitHub without rerunning anything. Only the merged results table and the display item are saved as files.

**Packages used:** DESeq2, edgeR, limma (Bioconductor); dplyr, tidyr, ggplot2, ggrepel, ggVennDiagram, patchwork, gridExtra (CRAN).

None of the DE methods involve randomness, so results are deterministic. A seed is still set at the top of the notebook as good practice.

## Pipeline summary

The notebook runs these steps in order:

1. **Setup:** install and load packages, set the seed, and define shared thresholds (`padj_cutoff = 0.05`, `log2fc_cutoff = 1`) and folder paths, including where to read the raw data (`~/P00_Final_Project_Data/` in CoCalc, otherwise `data/`).
2. **Load and clean:** read the GEO file with `read.delim`, keep only the raw count columns (gene IDs as row names), and build the sample sheet from the sample names (`TH_` = HT, `NG_` = non-HT).
3. **Shared filtering:** `edgeR::filterByExpr` is applied **once**, and the same filtered gene set (20,711 genes) goes into all three methods.
4. **Quality control (shown in the notebook):** PCA of VST-transformed counts, plus the voom mean-variance trend plotted in the limma-voom step, to check for outlier or mislabeled samples and confirm that HT and non-HT separate.
5. **Differential expression,** with the same design (`~ condition`, non-HT as reference) for all three:
   - **DESeq2:** median-of-ratios normalization, negative binomial GLM, Wald test. Independent filtering is turned off because genes are already filtered.
   - **edgeR:** TMM normalization, negative binomial GLM, quasi-likelihood F-test (`glmQLFit` / `glmQLFTest`).
   - **limma-voom:** TMM normalization, then `voomLmFit` (voom precision weights and the linear model fit together), then an empirical Bayes moderated t-test (`eBayes`).
6. **Merge:** one table with each method's log2FC, adjusted p and significance call per gene.
7. **Venn diagram and display item:** Venn diagram of significant genes per method, plus a table of "borderline" genes called by only one or two methods, with all three methods' statistics side by side. Saved to `figures/display_item_venn_table.png`.
8. **Session info:** `sessionInfo()` records package versions.
9. **Exploratory printouts (not needed for the display item):** DEGs per method (up and down), genes per Venn region, pairwise Jaccard overlap, top consensus genes, why each method missed genes the others called, and the vitamin D pathway genes (VDR, CYP27B1, CYP24A1) compared with the source study.

**Significance rule (identical for all methods):** Benjamini–Hochberg adjusted p < 0.05 **and** |log2FC| > 1. The fold-change cutoff is applied after testing, and DESeq2 fold changes are not shrunk, so fold changes are comparable across methods.

## Key results

From the CoCalc run (R 4.5.2; DESeq2 1.50.2, edgeR 4.8.2, limma 3.66.0), which is the run reported in the write-up.

| Method | Significant DEGs |
|---|---|
| DESeq2 | 2,717 |
| edgeR | 2,674 |
| limma-voom | 2,681 |
| **All three** | **2,414** |

DESeq2 and edgeR share 214 genes that limma-voom does not call, while limma-voom calls 211 genes that neither other method calls. Pairwise Jaccard overlap is 0.951 for DESeq2–edgeR, 0.832 for DESeq2–limma-voom and 0.833 for edgeR–limma-voom. This supports the hypothesis that the two negative binomial methods agree most closely. See the write-up for interpretation.

**Package versions matter:** run locally with R 4.6.1 (edgeR 5.0.0, limma 4.0.0, DESeq2 1.54.0), the same code gives identical DESeq2 and limma-voom totals but 2,666 edgeR DEGs, because a few genes near the cutoffs change calls between edgeR releases. The numbers above, the committed notebook outputs and the saved figure all come from the CoCalc run.

## AI use

This project was developed with assistance from Claude (Anthropic). As the course AI policy requires, the analysis plan and design decisions are documented in `docs/implementation_plan.md`, and the prompt and chat history are in `docs/ai_chat_history.md`. All design decisions were made by the author, and all code was reviewed and run by the author.

## References

- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15, 550 (2014).
- Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. *Nucleic Acids Research* 53(2), gkaf018 (2025).
- Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15, R29 (2014).
- Lim D-W, Jeong H-J, Lee JS, Choi M-S, Fang S, Wang J-H, Kim H, Kim S-M. Dysregulated vitamin D signaling in Hashimoto's thyroiditis: an integrated transcriptomic study in a Korean cohort. *Frontiers in Endocrinology* 16, 1666115 (2025). [doi:10.3389/fendo.2025.1666115](https://doi.org/10.3389/fendo.2025.1666115)
