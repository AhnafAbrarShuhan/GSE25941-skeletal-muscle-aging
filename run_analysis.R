# ============================================================
# GSE25941: Complete Analysis Pipeline
# ============================================================

# Run from the project root directory.

source("R/00_setup.R")

source("R/01_download_preprocess.R")

source("R/02_quality_control.R")

source("R/03_differential_expression.R")

source("R/04_gene_annotation.R")

source("R/05_GO_KEGG_enrichment.R")

source("R/06_GSEA_leading_edge.R")

source("R/07_export_results.R")

message("Analysis completed successfully!")