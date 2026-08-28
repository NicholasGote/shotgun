#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Maaslin2)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit)) return(default)
  if (hit == length(args)) stop("Missing value after ", flag)
  args[[hit + 1]]
}

root <- get_arg("--project-root", "/path/to/metagenomics_pipelines")
abundance_file <- get_arg("--abundance", file.path(root, "kraken2_reads_0.5", "table_reads_confidence_0.5_relab_filtered.csv"))
metadata_file <- get_arg("--metadata", file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv"))
output_dir <- get_arg("--output", file.path(root, "results", "maaslin2", "species_age_hospitalization"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("_1$", "", x)
  x
}

read_abundance <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(x) < 2) stop("Abundance file must contain a feature column and sample columns.")
  rownames(x) <- make.unique(as.character(x[[1]]))
  x[[1]] <- NULL
  x <- x[, colnames(x) != "125517_2", drop = FALSE]
  colnames(x) <- clean_id(colnames(x))
  x <- x[, !duplicated(colnames(x)), drop = FALSE]
  x[] <- lapply(x, function(v) suppressWarnings(as.numeric(v)))
  x[is.na(x)] <- 0
  x
}

abundance <- read_abundance(abundance_file)
metadata <- read.csv(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
# The original JCVI metadata has a blank first header; access the barcode
# column by position rather than its import-dependent name.
metadata[[1]] <- clean_id(metadata[[1]])
metadata <- metadata[!duplicated(metadata[[1]]), , drop = FALSE]
rownames(metadata) <- metadata[[1]]
metadata[[1]] <- NULL

aliases <- function(candidates) {
  hit <- candidates[candidates %in% colnames(metadata)]
  if (!length(hit)) stop("Missing metadata column; expected one of: ", paste(candidates, collapse = ", "))
  hit[[1]]
}
hosp_col <- aliases(c("Hospitalization", "hosp"))
age_col <- aliases(c("Age_days", "Age", "age_at_spec_coll_days"))
metadata$Hospitalization <- trimws(as.character(metadata[[hosp_col]]))
metadata$Age_days <- suppressWarnings(as.numeric(metadata[[age_col]]))

# The manuscript decision is to exclude all non-LRTI samples.
metadata <- metadata[metadata$Hospitalization %in% c("Ambulatory", "Hospitalised"), , drop = FALSE]
common <- intersect(colnames(abundance), rownames(metadata))
if (length(common) != 136) {
  stop("Expected exactly 136 LRTI samples after matching, but found ", length(common),
       ". Review sample_matching_audit.tsv before running the manuscript model.")
}

abundance <- abundance[, common, drop = FALSE]
features <- as.data.frame(t(abundance), check.names = FALSE)
features <- features[, colSums(features, na.rm = TRUE) > 0, drop = FALSE]
model_meta <- metadata[common, c("Hospitalization", "Age_days"), drop = FALSE]
model_meta$Hospitalization <- factor(model_meta$Hospitalization, levels = c("Ambulatory", "Hospitalised"))

if (anyNA(model_meta)) stop("Age or hospitalization is missing in the 136-sample model.")
audit <- data.frame(
  sample_id = common,
  hospitalization = model_meta$Hospitalization,
  age_days = model_meta$Age_days,
  included = TRUE
)
write.table(audit, file.path(output_dir, "sample_matching_audit.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

run_model <- function(name, effects) {
  out <- file.path(output_dir, name)
  Maaslin2(
    input_data = features,
    input_metadata = model_meta,
    output = out,
    fixed_effects = effects,
    normalization = "NONE",
    transform = "AST",
    analysis_method = "LM",
    correction = "BH",
    standardize = FALSE,
    plot_heatmap = FALSE,
    plot_scatter = FALSE,
    max_significance = 0.25
  )
}

# Both outputs use the same model; separate folders make the target term explicit.
run_model("hospitalization_adjusted_for_age", c("Hospitalization", "Age_days"))
run_model("age_adjusted_for_hospitalization", c("Age_days", "Hospitalization"))

manifest <- c(
  paste("abundance_file", normalizePath(abundance_file), sep = "\t"),
  paste("metadata_file", normalizePath(metadata_file), sep = "\t"),
  paste("n_samples", nrow(model_meta), sep = "\t"),
  paste("n_features", ncol(features), sep = "\t"),
  "population\tLRTI only (Ambulatory and Hospitalised)",
  "model\tMaAsLin2 LM; normalization=NONE; transform=AST; BH correction",
  "hospitalization_reference\tAmbulatory"
)
writeLines(manifest, file.path(output_dir, "run_manifest.tsv"))
