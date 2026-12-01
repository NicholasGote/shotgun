#!/usr/bin/env Rscript

# Sensitivity analysis for Figure 5 using LOG rather than AST transformation.
# The primary manuscript model remains the AST-transformed analysis.
suppressPackageStartupMessages(library(Maaslin2))

root <- normalizePath(getwd())
abundance_file <- file.path(root, "data/interim/table_reads_confidence_0.5_relab_filtered.csv")
metadata_file <- file.path(root, "results_LRTI136/metadata/analysis_metadata_LRTI136.csv")
output_dir <- file.path(root, "results_LRTI136/species/maaslin2_age_hospitalization_log")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) sub("_1$", "", trimws(as.character(x)))
x <- read.csv(abundance_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(x) <- make.unique(as.character(x[[1]]))
x[[1]] <- NULL
colnames(x) <- clean_id(colnames(x))
x <- x[, !duplicated(colnames(x)), drop = FALSE]
x[] <- lapply(x, function(v) suppressWarnings(as.numeric(v)))
x[is.na(x)] <- 0

metadata <- read.csv(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
metadata[[1]] <- clean_id(metadata[[1]])
metadata <- metadata[!duplicated(metadata[[1]]), , drop = FALSE]
rownames(metadata) <- metadata[[1]]
metadata[[1]] <- NULL
metadata$Hospitalization <- factor(trimws(as.character(metadata$Hospitalization)),
                                    levels = c("Ambulatory", "Hospitalised"))
metadata$Age_days <- as.numeric(metadata$age_at_spec_coll_days)
metadata <- metadata[!is.na(metadata$Hospitalization), , drop = FALSE]

common <- intersect(colnames(x), rownames(metadata))
if (length(common) != 136) stop("Expected 136 matched samples; found ", length(common))
x <- x[, common, drop = FALSE]
model_meta <- metadata[common, c("Hospitalization", "Age_days"), drop = FALSE]
features <- as.data.frame(t(x), check.names = FALSE)
features <- features[, colSums(features) > 0, drop = FALSE]

run_model <- function(name, effects) {
  Maaslin2(
    input_data = features,
    input_metadata = model_meta,
    output = file.path(output_dir, name),
    fixed_effects = effects,
    normalization = "NONE",
    transform = "LOG",
    analysis_method = "LM",
    correction = "BH",
    standardize = FALSE,
    plot_heatmap = FALSE,
    plot_scatter = FALSE,
    max_significance = 0.25
  )
}

run_model("hospitalization_adjusted_for_age", c("Hospitalization", "Age_days"))
run_model("age_adjusted_for_hospitalization", c("Age_days", "Hospitalization"))

writeLines(c(
  paste("abundance_file", normalizePath(abundance_file), sep = "\t"),
  paste("metadata_file", normalizePath(metadata_file), sep = "\t"),
  "n_samples\t136",
  "population\tLRTI only (Ambulatory and Hospitalised)",
  "model\tMaAsLin2 LM; normalization=NONE; transform=LOG; BH correction",
  "hospitalization_reference\tAmbulatory",
  "analysis_role\tSensitivity analysis; primary manuscript model uses AST"
), file.path(output_dir, "run_manifest.tsv"))
