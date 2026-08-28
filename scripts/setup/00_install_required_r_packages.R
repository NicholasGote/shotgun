#!/usr/bin/env Rscript

cran_repo <- "https://cloud.r-project.org"
options(repos = c(CRAN = cran_repo))

cran_packages <- c(
  "data.table",
  "ggplot2",
  "dplyr",
  "tidyr",
  "stringr",
  "forcats",
  "tibble",
  "ggrepel"
)

missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = cran_repo)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = cran_repo)
}

bioc_packages <- c("Maaslin2", "ComplexHeatmap")
missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

cat("R package check complete.\n")
