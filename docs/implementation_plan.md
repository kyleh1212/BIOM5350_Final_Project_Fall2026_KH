# Implementation Plan: Comparing DESeq2, edgeR and limma-voom on GSE286332

**Author:** Kyle Hare · BIOM 5350 Final Project
**Plan drafted with AI assistance (Claude); all design decisions below were made by the author.**
**Last updated:** 2026-12-08

---

## 1. Question and hypothesis

**Question:** When given the same input counts and the same significance rule, do DESeq2, edgeR and limma-voom call the same genes as differentially expressed between thyroid tissue from PTC patients *with* Hashimoto's thyroiditis (HT) and PTC patients *without* HT? Where they disagree, why?

**Hypothesis:**
- Strongly changed, well-expressed genes will be called by all three methods.
- DESeq2 and edgeR will overlap the most, because both model raw counts with a negative binomial distribution. limma-voom models log-CPM values with a linear model.
- Disagreements will mostly involve genes with low counts, fold changes near the |log2FC| = 1 cutoff, or a single outlier sample.

## 2. Data

- **Dataset:** GEO GSE286332, bulk RNA-seq of thyroid tissue from 18 patients who all had papillary thyroid carcinoma (PTC): 9 with HT, 9 without.
- **Source paper:** the study on vitamin D signaling in HT in a Korean population. It reports increased VDR expression in the HT group. The authors used DESeq2. Lim D-W, Jeong H-J, Lee JS, Choi M-S, Fang S, Wang J-H, Kim H, Kim S-M. Dysregulated vitamin D signaling in Hashimoto's thyroiditis: an integrated transcriptomic study in a Korean cohort. *Frontiers in Endocrinology* 16, 1666115 (2025). doi:10.3389/fendo.2025.1666115
- **Input:** `GSE286332_all_sample_rawdata.txt`, the GEO supplementary file holding raw read counts, TPM, FPKM and gene annotation (46,426 genes). Only the **raw counts** are used, because all three packages expect raw integer counts and do their own normalization.
- **Comparison:** HT vs non-HT, with non-HT as the reference level. A positive log2FC means higher expression in HT.

## 3. Design decisions and rationale

| # | Decision | Choice | Rationale |
|---|---|---|---|
| D1 | Covariates | None. Design is `~ condition` | This is a methods comparison, and all three methods get the same design. Leaving out possible covariates (sex, age, batch) is noted as a limitation. |
| D2 | Gene filtering | One shared filter (`edgeR::filterByExpr`, grouped by condition), applied **once** before any method runs (20,711 genes kept) | Every method sees the same genes, so differences come from the statistical models and not from different inputs. |
| D3 | DESeq2 built-in behavior | **Independent filtering OFF** (`independentFiltering = FALSE`). Cook's-distance outlier replacement left at its default (applies at 7+ samples per group; we have 9) | Genes are already filtered once with `filterByExpr` (D2). Turning off DESeq2's extra filter means all three methods test exactly the same genes. *(Changed 2026-12-04 from the earlier plan to keep defaults.)* Any remaining NA `padj` values count as not significant. |
| D4 | edgeR test | Quasi-likelihood pipeline (`glmQLFit` → `glmQLFTest`) | The edgeR authors' current recommendation. It controls error rates better than the older exact test when there are few samples. |
| D5 | limma-voom setup | TMM normalization → `voomLmFit` → `eBayes` | `voomLmFit` (edgeR) computes the voom precision weights and fits the linear model in one step. Uses the same TMM-normalized `DGEList` as edgeR. |
| D6 | Significance rule | Adjusted p (Benjamini–Hochberg) < 0.05 **and** \|log2FC\| > 1, using the same rule for all three | One rule shared across methods. Uses adjusted p, not raw p, to control the false discovery rate. Thresholds are stored once as `padj_cutoff` and `log2fc_cutoff`. |
| D7 | How the LFC cutoff is applied | **Filter after testing.** Each method tests H0: log2FC = 0; a gene is significant if adjusted p < 0.05 **and** \|log2FC\| > 1 | Simple, matches common practice and likely the source paper, and is applied the same way in all three packages. Keeps enough genes, including borderline ones, to compare. Limitation: FDR applies to "changed at all," not "changed more than 2-fold." Testing against the threshold (`lfcThreshold` / `glmTreat` / `treat`) is stricter but would leave very few genes at n = 9. |
| D8 | DESeq2 LFC shrinkage | **No shrinkage.** Use the unshrunken (MLE) log2FC from `results()` | edgeR and limma do not shrink their fold changes. Using unshrunken DESeq2 values keeps the LFC cutoff comparable across methods, so differences don't come from how we set things up. |
| D9 | Gene family / pathway enrichment | Not included | Outside the methods-comparison question and would cost page space. |
| D10 | Display item | One two-panel figure: **(A)** 3-way Venn diagram of significant genes, with each method's DEG count under its name; **(B)** a table of borderline genes beside it. Only the Venn and table; no bar chart or volcano plots | Follows instructor feedback to focus on the Venn diagram. Panel B shows *why* methods disagree, which is the research question. |
| D11 | Borderline-gene selection | The top 2 genes per partial-agreement category (6 categories, 12 rows), ranked by the smallest adjusted p among the three methods. Rows discussed in the write-up are highlighted | A fixed rule avoids hand-picking genes that fit a story. Highlighting links the figure to the text without extra formatting. |
| D12 | Expression measure in tables | DESeq2 `baseMean` (mean normalized count) as the single expression column | edgeR `logCPM` and limma `AveExpr` are on different (log2) scales. One linear measure reads easily ("about N reads per sample"). |

## 4. Pipeline: notebook sections

One Jupyter notebook (`HT_DEG_method_comparison.ipynb`, R kernel), run from top to bottom.

0. **Setup:** install only missing packages (CRAN and Bioconductor handled separately), load packages, set the seed, define paths and thresholds (`padj_cutoff`, `log2fc_cutoff`).
1. **Load and clean:**
   - Read the original GEO file with `read.delim`, from the CoCalc course data folder (`~/P00_Final_Project_Data/`) if it exists, otherwise from the copy committed in `data/`. The setup cell chooses the location, checks that the file exists, and prints which one it used. `read.table`'s default quote and comment handling silently dropped about 19k rows, because of apostrophes in the annotation columns.
   - Keep only the `_Read_Count` columns, selected by name, as a numeric matrix (`counts_matrix`) with `Gene_ID` as row names.
   - Build the sample sheet from the count matrix's column names (`TH_` = HT, `NG_` = non-HT), so its row order matches the columns by construction. nonHT is set as the factor's reference level.
2. **Filter:** run `filterByExpr` once and subset the count matrix (20,711 genes).
3. **QC (shown in the notebook, not saved):** PCA of VST-transformed counts (`vst(blind = TRUE)`), plus the voom mean-variance trend plotted in step 4c. *Purpose:* catch mislabeled or outlier samples and confirm that HT and non-HT separate.
4. **Differential expression:**
   - **4a DESeq2:** `DESeq()` → `results(contrast = c("condition", "HT", "nonHT"), independentFiltering = FALSE)`
   - **4b edgeR:** `DGEList` → `normLibSizes` (TMM) → `estimateDisp` → `glmQLFit` → `glmQLFTest(coef = 2)` → `topTags(n = Inf, sort.by = "none")`
   - **4c limma-voom:** `voomLmFit(plot = TRUE)` → `eBayes` → `topTable(coef = 2, number = Inf, sort.by = "none")`
   - Each method gives a standardized data frame (`gene_id`, expression, `log2FC`, `pvalue`, `padj`, `method`).
   - edgeR and limma use a design matrix with nonHT set as the factor's reference level, so coefficient 2 = HT vs nonHT, the same direction as the DESeq2 contrast.
5. **Merge:**
   - `inner_join` the three tables by `gene_id`.
   - Add a TRUE/FALSE significance flag per method (D6), where an NA `padj` counts as not significant.
   - Join `Gene_Symbol` from `count_data`. `Gene_ID` is converted to character first, because the IDs from row names are text.
6. **Venn diagram:** label each gene's category (all three, each pair, each single method, none) and draw the Venn diagram, with each method's DEG count under its name.
7. **Display item (D10, D11):** select the borderline genes, format the numbers (LFC to 2 decimals, padj in scientific notation), highlight the rows discussed, combine the Venn and table side by side with `patchwork`, and save to `figures/`.
8. **Session info:** `sessionInfo()` to record package versions.
9. **Exploratory printouts for the discussion (after session info; not needed for the display item):** DEGs per method (up and down), genes per Venn region, pairwise Jaccard overlap (to test the DESeq2–edgeR hypothesis), top consensus genes by DESeq2 log2FC (up and down), why each method missed genes the others called, and VDR / vitamin D pathway genes compared with the paper.

## 5. Outputs

| Output | Where | Reported in write-up? |
|---|---|---|
| QC plots | Notebook output only | Mentioned in one sentence in Methods |
| Per-method results and printed summaries | Notebook output only | Numbers quoted in Results |
| Merged comparison table | `results/merged_results.csv` | Source for all counts and gene lists |
| Venn diagram + borderline-gene table | `figures/display_item_venn_table.png` | **Yes: the display item** |

The notebook is committed **with its outputs**, so graders can see the QC plots and printed tables without rerunning it.

## 6. Reproducibility

- The original GEO count file is committed to `data/` **unmodified**. All cleaning, such as dropping the TPM and FPKM columns, happens in code. The README records the GEO source link and the download date.
- Thresholds are defined once at the top of the notebook.
- `set.seed()` is set at the top. None of the three DE methods uses randomness, so it is good practice rather than a requirement.
- The setup cell installs only missing packages, so a fresh clone runs without manual setup, and installed packages are never upgraded. Missing packages are installed into the user's personal R library (`R_LIBS_USER`, or `~/R/library`), because CoCalc's shared system library is read-only.
- `sessionInfo()` after the display item records exact package versions.
- The notebook must run in CoCalc (R 4.5.2), the course's grading environment, and reproduce the display item there. It was developed locally with R 4.6.1, so it is tested in CoCalc from a fresh clone of the repo before submission.

## 7. Repo structure

```
README.md
.gitignore
HT_DEG_method_comparison.ipynb
data/            # original GEO count file (committed, unmodified)
results/         # merged_results.csv
figures/         # display_item_venn_table.png
docs/
  implementation_plan.md
  ai_chat_history.md
```

## 8. Results summary

| | DESeq2 | edgeR | limma-voom |
|---|---|---|---|
| Significant DEGs | 2,717 | 2,674 | 2,681 |

- Called by all three methods: **2,414**
- DESeq2 + edgeR only: 214 · DESeq2 + limma only: 37 · edgeR + limma only: 19
- DESeq2 only: 52 · edgeR only: 27 · limma only: 211
- Pairwise Jaccard overlap: DESeq2–edgeR 0.951 · DESeq2–limma 0.832 · edgeR–limma 0.833

These are from the CoCalc run (R 4.5.2; DESeq2 1.50.2, edgeR 4.8.2, limma 3.66.0), the grading environment and the run reported in the write-up. Run locally (R 4.6.1; edgeR 5.0.0, limma 4.0.0, DESeq2 1.54.0), edgeR called 2,666 genes and the overlaps shifted slightly (all three: 2,413); DESeq2 and limma-voom totals were identical.

## 9. Limitations to discuss

- n = 9 per group: limited power, so genes near the threshold are especially sensitive to method choice.
- No covariates are modeled (D1).
- All patients have PTC, so the contrast is HT effect in a PTC background, not HT vs healthy thyroid.
- There is no ground truth. Agreement between methods means a result is robust, not that it is correct. Agreement with the source paper is partly expected for DESeq2, because the authors used it.
- Unshrunken fold changes (D8) can be extreme for low-count genes.
- Package versions affect borderline calls: the same code and data gave 2,674 edgeR DEGs with edgeR 4.8.2 (CoCalc) and 2,666 with edgeR 5.0.0 (local).

## 10. Decision log / notes

- 2026-12-03: Instructor feedback: drop the bar chart and volcano panels and focus on the Venn diagram. Discussion will use a small discordant-gene table instead of more plots.
- 2026-12-04: Answered design questions D1, D2, D9. Notebook format chosen.
- 2026-12-04: D7 decided (filter by LFC after testing) and D8 decided (no DESeq2 shrinkage). Setup cell written, with auto-install of missing packages. Variable names in lowercase snake_case.
- 2026-12-04: Chose to commit the GEO file to `data/` instead of downloading it by code. Switched from `read.table` to `read.delim` after rows went missing.
- 2026-12-04: DESeq2 section written by the author. Changed D3: DESeq2 independent filtering turned off, so all methods test the same genes.
- 2026-12-04: edgeR (quasi-likelihood) and limma-voom sections written. Learned that `summary()` doesn't work on edgeR/limma objects; `decideTests()` gives the equivalent up/down counts.
- 2026-12-04: Merge step written with dplyr `inner_join`. Gene symbols joined back from `count_data` (D12 for the expression column).
- 2026-12-04: Venn diagram drawn. Changed to a log-scale fill, because a linear scale washed out the small regions.
- 2026-12-08: Display item finalized (D10, D11): Venn + borderline table side by side. Tried bold, then red text, to mark passing or failing values. Both were too busy, so switched to highlighting only the rows discussed in the text. Bold panel tags, DEG counts under the set names. Limma label kept on one line so it doesn't overlap its circle.
- 2026-12-08: Decided not to save QC plots or per-method tables as files; they stay as notebook output. Only the merged table and the display item are saved.
- 2026-12-08: Pre-submission check. Fixed the filtering cell to use `counts_matrix` (it had relied on an old `counts` object left in memory). Jaccard overlap now refers to the sets by position, because the Venn labels rename them. Restarted and reran the whole notebook. Added `.gitignore`, corrected the README and this plan to match the notebook (QC steps, `voomLmFit`, cell order), and added the source-study citation. Target environment for grading: CoCalc, R 4.5.2.
- 2026-12-08: CoCalc test from a fresh clone ran start to finish and read the data from `~/P00_Final_Project_Data`. edgeR results differed slightly from the local run (2,674 vs 2,666 DEGs) because CoCalc has edgeR 4.8.2 and the local machine edgeR 5.0.0; edgeR 5.0 requires R 4.6, so it can't be installed on CoCalc's R 4.5.2. Decided to report the CoCalc run as the official results (committed notebook outputs, figure and merged table) and to update the README, this plan and the write-up to match.
- 2026-12-08: The setup cell now reads the count file in place from the CoCalc course data folder (`~/P00_Final_Project_Data/`) when it exists, as the submission instructions require, and falls back to the committed `data/` copy elsewhere. Chose reading in place over copying the file, to avoid keeping two copies.
- 2026-12-08: First CoCalc test from a fresh clone failed at package installation: CoCalc's system library (`/usr/local/lib/R/site-library`) is not writable. Changed the install cell to install missing packages into the user's personal R library and add it to `.libPaths()`.
