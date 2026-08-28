#!/usr/bin/env Rscript

# MaAsLin2 pathway associations: Hospitalised versus Ambulatory, adjusted for age.
suppressPackageStartupMessages(library(Maaslin2))
raw_args <- commandArgs(trailingOnly = TRUE)
root_i <- match("--project-root", raw_args)
root <- if (is.na(root_i)) "/path/to/metagenomics_pipelines" else raw_args[[root_i + 1]]
source(file.path(root, "scripts/pipeline/common/ltri136_helpers.R"))
args <- parse_ltri_args()
pathway_file <- if (is.null(args$input)) file.path(root, "results_LRTI136", "functional", "all_samples_pathabundance_cpm_LRTI136.tsv") else args$input
metadata_file <- if (is.null(args$metadata)) file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv") else args$metadata
outdir <- if (is.null(args$output)) file.path(root, "results_LRTI136", "functional", "maaslin2") else args$output
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pathways <- read_ltri_feature_table(pathway_file, sep = "\t")
pathways <- pathways[!rownames(pathways) %in% c("UNMAPPED", "UNINTEGRATED"), , drop = FALSE]
matched <- match_ltri_features(pathways, read_ltri_metadata(metadata_file))
features <- as.data.frame(t(matched$features), check.names = FALSE)
features <- features[, colSums(features) > 0, drop = FALSE]
meta <- matched$metadata[, c("Hospitalization", "Age_days"), drop = FALSE]
if (anyNA(meta)) stop("Hospitalization and Age_days must be complete for LRTI136 pathway MaAsLin2.")
write_ltri_audit(meta, file.path(outdir, "sample_matching_audit.tsv"), "pathway_maaslin2")

run_model <- function(name, effects) {
  Maaslin2(features, meta, output = file.path(outdir, name), fixed_effects = effects,
           normalization = "NONE", transform = "LOG", analysis_method = "LM", correction = "BH",
           standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE, max_significance = .25)
}
run_model("hospitalization_adjusted_for_age", c("Hospitalization", "Age_days"))
run_model("age_adjusted_for_hospitalization", c("Age_days", "Hospitalization"))
writeLines(c("population\t136 LRTI samples", "hospitalization_reference\tAmbulatory",
             "model\tMaAsLin2 LM; normalization=NONE; transform=LOG; BH correction"),
           file.path(outdir, "run_manifest.tsv"))
