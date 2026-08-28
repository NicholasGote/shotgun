#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Maaslin2))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("Missing value after ", flag)
  args[[i + 1]]
}

root <- get_arg("--project-root", "/path/to/metagenomics_pipelines")
abundance_file <- get_arg("--abundance", file.path(root, "kraken2_reads_0.5", "table_reads_confidence_0.5_relab_filtered.csv"))
metadata_file <- get_arg("--metadata", file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv"))
output_dir <- get_arg("--output", file.path(root, "results", "maaslin2", "species_risk_factors"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) sub("_1$", "", trimws(as.character(x)))
ab <- read.csv(abundance_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(ab) <- make.unique(as.character(ab[[1]])); ab[[1]] <- NULL
ab <- ab[, colnames(ab) != "125517_2", drop = FALSE]
colnames(ab) <- clean_id(colnames(ab)); ab <- ab[, !duplicated(colnames(ab)), drop = FALSE]
ab[] <- lapply(ab, function(x) suppressWarnings(as.numeric(x))); ab[is.na(ab)] <- 0

meta <- read.csv(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
meta[[1]] <- clean_id(meta[[1]]); meta <- meta[!duplicated(meta[[1]]), , drop = FALSE]; rownames(meta) <- meta[[1]]
pick <- function(candidates, required = TRUE) {
  hit <- candidates[candidates %in% colnames(meta)]
  if (!length(hit) && required) stop("Missing metadata column; expected one of: ", paste(candidates, collapse = ", "))
  if (length(hit)) hit[[1]] else NA_character_
}

columns <- c(
  Hospitalization = pick(c("Hospitalization", "hosp")),
  Age_days = pick(c("Age_days", "Age", "age_at_spec_coll_days")),
  Preterm_birth = pick(c("Preterm_birth", "preterm_birth", "preterm", "preterm_delivery")),
  SES_quartile = pick(c("SES_quartile", "sesquartile")),
  Sex = pick(c("Sex", "sex")),
  HIV_exposure = pick(c("HIV_exposure", "hiv_exposed", "HIV_exposed")),
  Birth_season = pick(c("Birth_season", "birth_season"))
)
model_meta <- as.data.frame(setNames(lapply(columns, function(z) meta[[z]]), names(columns)), stringsAsFactors = FALSE)
rownames(model_meta) <- rownames(meta)
model_meta$Age_days <- suppressWarnings(as.numeric(model_meta$Age_days))
model_meta$Hospitalization <- trimws(as.character(model_meta$Hospitalization))
model_meta <- model_meta[model_meta$Hospitalization %in% c("Ambulatory", "Hospitalised"), , drop = FALSE]

normalize_binary <- function(x, yes_values, no_values, label) {
  raw <- tolower(trimws(as.character(x)))
  out <- ifelse(raw %in% tolower(yes_values), "Yes", ifelse(raw %in% tolower(no_values), "No", NA))
  bad <- unique(raw[!is.na(raw) & nzchar(raw) & is.na(out)])
  if (length(bad)) stop(label, " contains unrecognized values: ", paste(bad, collapse = ", "))
  factor(out, levels = c("No", "Yes"))
}
model_meta$Preterm_birth <- normalize_binary(model_meta$Preterm_birth, c("yes", "y", "1", "preterm", "<37 weeks"), c("no", "n", "0", "term", ">=37 weeks"), "Preterm birth")
model_meta$Hospitalization <- factor(model_meta$Hospitalization, levels = c("Ambulatory", "Hospitalised"))

for (v in c("SES_quartile", "Sex", "HIV_exposure", "Birth_season")) {
  x <- trimws(as.character(model_meta[[v]]))
  x[tolower(x) %in% c("unknown", "unk", "missing", "na", "n/a", "")] <- NA
  model_meta[[v]] <- factor(x)
}
if ("lowest SES" %in% levels(model_meta$SES_quartile)) model_meta$SES_quartile <- relevel(model_meta$SES_quartile, "lowest SES")

common <- intersect(colnames(ab), rownames(model_meta))
if (length(common) != 136) stop("Expected 136 matched LRTI samples; found ", length(common), ".")
model_meta <- model_meta[common, , drop = FALSE]
features <- as.data.frame(t(ab[, common, drop = FALSE]), check.names = FALSE)
features <- features[, colSums(features, na.rm = TRUE) > 0, drop = FALSE]

targets <- c("Preterm_birth", "SES_quartile", "Sex", "HIV_exposure", "Birth_season")
all_results <- list()
for (target in targets) {
  effects <- c(target, "Age_days", "Hospitalization")
  keep <- complete.cases(model_meta[, effects, drop = FALSE])
  md <- droplevels(model_meta[keep, effects, drop = FALSE])
  ft <- features[rownames(md), , drop = FALSE]
  if (nrow(md) < 20 || length(unique(md[[target]])) < 2) {
    warning("Skipping ", target, ": insufficient complete samples or variation.")
    next
  }
  out <- file.path(output_dir, target)
  Maaslin2(ft, md, output = out, fixed_effects = effects, normalization = "NONE",
           transform = "AST", analysis_method = "LM", correction = "BH",
           standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE,
           max_significance = 0.25)
  res <- read.delim(file.path(out, "all_results.tsv"), check.names = FALSE)
  res$target_model <- target; res$n_model <- nrow(md)
  all_results[[target]] <- res
}
if (!length(all_results)) stop("No risk-factor model could be fitted.")
write.table(do.call(rbind, all_results), file.path(output_dir, "all_models_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(variable=names(model_meta), missing=vapply(model_meta, function(x) sum(is.na(x)), integer(1))), file.path(output_dir, "metadata_missingness.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
