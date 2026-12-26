# Age-Associated Gene Expression Changes in Human Skeletal Muscle: A Reanalysis of GSE25941

**Main finding:** Muscle aging was mainly associated with lower expression of mitochondrial and energy-related genes, with weaker evidence of higher expression of immune and RNA splicing genes.

An independent reanalysis of a public microarray dataset, using R 4.6.1 and Bioconductor 3.23.

**[Read the full report](report/Report.pdf)**

**Research question:** Which genes and biological pathways differ in expression between young and older adults in human skeletal muscle?

## Dataset

- **Source:** [GSE25941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25941), platform [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) (Affymetrix HG-U133 Plus 2.0)
- **Samples:** 35 of 36 resting vastus lateralis biopsies
- **Young:** 15 adults, about 25 years (8 female, 7 male)
- **Older:** 20 adults, about 78 years (11 female, 9 male)

One sample (GSM637546), annotated as an older male, was excluded because its XIST and Y-chromosome gene expression indicated a female donor. The scripts download the data from GEO, so it is not stored in this repository.

## Methods

1. **Preprocessing:** GEO-provided MAS 5.0 values. Probe sets with a mean signal of at least 500 in either age group were kept (21,611 of 54,675), then log2-transformed. No further normalization. Raue et al. (2012) used the same intensity cut-off but also required a Present or Marginal detection call, which was not applied here.
2. **Quality control:** PCA of the 5,000 most variable probe sets. One sample was excluded (see Dataset). A [boxplot of the filtered data](results/figures/Supp_Boxplot.png) compares the samples.
3. **Differential expression:** `limma` with age group and sex (`trend = TRUE`), Benjamini–Hochberg FDR < 0.05.
4. **Gene mapping:** only probe sets with a single Entrez ID were used. Probe sets for the same gene were averaged for the gene-level analysis (10,615 genes).
5. **Over-representation analysis (ORA):** GO Biological Process and KEGG, separately for each direction, using the gene-level lists, with the 10,615 genes as background. Young-associated GO terms were reduced with `simplify()`. KEGG was queried on December 25, 2026.
6. **GSEA:** GO Biological Process, genes ranked by moderated t-statistic. Positive NES means higher in older adults.

## Key results

### Differential expression

| Level | Significant (FDR < 0.05) | Higher in older | Higher in young |
|---|---:|---:|---:|
| Probe sets | 2,199 | 1,221 | 978 |
| Genes | 1,310 | 694 | 616 |

### ORA

| Gene list | Input genes | GO terms | KEGG pathways |
|---|---:|---|---|
| Higher in young | 616 | 69 (17 after simplification) | 15 |
| Higher in older | 694 | 9 (including kidney development, extracellular matrix organization and lymphocyte mediated immunity) | None |

### GSEA

232 GO terms were significant: 103 higher in older and 129 higher in young adults. Removing redundant terms with `simplify()` left 75 (37 higher in older, 38 higher in young adults).

| GO term | NES | Adjusted P |
|---|---:|---:|
| Energy derivation by oxidation of organic compounds | −2.93 | 2.9 × 10⁻²⁹ |
| Oxidative phosphorylation | −3.22 | 2.1 × 10⁻²¹ |
| Cell activation | 1.66 | 5.9 × 10⁻⁵ |
| Hemopoiesis | 1.71 | 7.1 × 10⁻⁵ |
| mRNA splicing, via spliceosome | 1.72 | 6.8 × 10⁻⁴ |
| Regulation of leukocyte activation | 1.74 | 8.1 × 10⁻⁴ |

The first four terms are the two most significant simplified terms in each direction. The last two were chosen from the full results to compare with Ubaida-Mohien et al. (2019), so they are exploratory. mRNA splicing ranked 13th and leukocyte activation 15th of the 103 older-associated terms.

### Leading-edge genes (exploratory)

| Process | Leading-edge genes | Significant at gene level |
|---|---:|---:|
| Oxidative phosphorylation | 71 | 29 |
| Regulation of leukocyte activation | 90 | 24 |
| mRNA splicing, via spliceosome | 107 | 20 |

The immune and splicing sets shared one gene (*METTL14*).

## Comparison with published work

These patterns agree with a protein study of 58 healthy adults aged 20–87 (Ubaida-Mohien et al., 2019), which found fewer mitochondrial proteins and more immune and splicing proteins with age. It measured proteins in different people, so it supports these results but does not replicate them.

## Figures

![PCA](results/figures/Figure_1_PCA.png)

PC1 (19.8%) mainly separates the sexes. PC2 (12.3%) separates the age groups fairly well in women and less clearly in men.

![GSEA dot plot](results/figures/Figure_6_GSEA_Dotplot.png)

The 20 most significant simplified GSEA terms.

Other figures in `results/figures/`:

- [Volcano plot](results/figures/Figure_2_Volcano.png)
- GO terms: [young](results/figures/Figure_3_GO_Young.png), [older](results/figures/Figure_4_GO_Old.png)
- KEGG pathways: [young](results/figures/Figure_5_KEGG_Young.png) (none were significant for the older list)
- [GSEA enrichment curves](results/figures/Figure_7_GSEA_top_biological_processes.png)
- [Heatmap of the top 30 genes](results/figures/Figure_8_Heatmap.png)

## Result tables

Saved in `results/tables/`:

| Files | Contents |
|---|---|
| `All_Probe_Level_DE_Results.csv`, `Significant_DE_Probe_Level.csv`, `Gene_Level_Limma_Results.csv` | Differential expression |
| `GO_Young_Enrichment.csv`, `GO_Old_Enrichment.csv`, `KEGG_Young_Enrichment.csv`, `KEGG_Old_Enrichment.csv` | Significant ORA results |
| `GO_GSEA_Results.csv`, `GO_GSEA_Simplified.csv` | GSEA results |
| `Immune_Leading_Edge_Symbols.csv`, `Splicing_Leading_Edge_Symbols.csv`, `OXPHOS_Leading_Edge_Symbols.csv` | Leading-edge gene symbols |

## Running the analysis

Scripts are in `R/` (`00_setup.R` to `07_export_results.R`). Install the packages once:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(c("GEOquery", "Biobase", "limma", "AnnotationDbi",
                       "org.Hs.eg.db", "clusterProfiler", "enrichplot"))

install.packages(c("ggplot2", "ggplotify"))
```

Then, from the repository root:

```r
source("run_analysis.R")
```

An internet connection is required. Package versions are listed in `sessionInfo.txt`. KEGG results may change as the database is updated.

## Limitations

- Small, single dataset (35 people analysed), with no independent or laboratory validation.
- Two age groups at one time point, so causality cannot be shown.
- Whole muscle tissue, so changes may reflect differences in cell composition.
- Physical activity and muscle fibre type were not adjusted for, and either could contribute to the differences.
- Enrichment terms share genes. Disease-named KEGG pathways are not evidence of disease.

## Main references

- Raue et al. (2012), source study. *J Appl Physiol*. [doi:10.1152/japplphysiol.00435.2011](https://doi.org/10.1152/japplphysiol.00435.2011)
- Ubaida-Mohien et al. (2019). *eLife*. [doi:10.7554/eLife.49874](https://doi.org/10.7554/eLife.49874)
- Ritchie et al. (2015), limma. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
- Wu et al. (2021), clusterProfiler. [doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)
- Subramanian et al. (2005), GSEA. [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)

## Author and license

**Ahnaf Abrar Shuhan**, Department of Biotechnology and Genetic Engineering, Gopalganj Science and Technology University, Bangladesh.

Original R scripts are under the MIT License (see `LICENSE`). The license does not cover the GEO data or other third-party resources.
