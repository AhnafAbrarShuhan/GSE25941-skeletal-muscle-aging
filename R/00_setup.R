# ============================================================
# PROJECT: Human Skeletal Muscle Aging
# DATASET: GSE25941
# ============================================================

# Project directories
data_dir <- file.path("data", "raw")
figure_dir <- file.path("results", "figures")
table_dir <- file.path("results", "tables")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Reproducibility
set.seed(12345)

# Required packages
required_packages <- c(
  "GEOquery",
  "Biobase",
  "limma",
  "ggplot2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "ggplotify"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    ". Please install them before running the project."
  )
}

# Load packages
library(GEOquery)
library(Biobase)
library(limma)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

message("Project environment successfully initialized.")
