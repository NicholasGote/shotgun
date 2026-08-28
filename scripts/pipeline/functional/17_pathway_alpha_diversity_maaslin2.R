#!/usr/bin/env Rscript

# Pathway alpha diversity and age/hospitalisation MaAsLin2 for LRTI136.
suppressPackageStartupMessages({ library(Maaslin2); library(vegan) })
raw_args <- commandArgs(trailingOnly = TRUE)
root_i <- match("--project-root", raw_args)
root <- if (is.na(root_i)) "/path/to/metagenomics_pipelines" else raw_args[[root_i + 1]]
source(file.path(root, "scripts/pipeline/common/ltri136_helpers.R"))
args <- parse_ltri_args()
pathway_file <- if (is.null(args$input)) file.path(root, "results_LRTI136", "functional", "all_samples_pathabundance_cpm_LRTI136.tsv") else args$input
metadata_file <- if (is.null(args$metadata)) file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv") else args$metadata
outdir <- if (is.null(args$output)) file.path(root, "results_LRTI136", "functional", "alpha_diversity") else args$output
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pathways <- read_ltri_feature_table(pathway_file, sep = "\t")
pathways <- pathways[!rownames(pathways) %in% c("UNMAPPED", "UNINTEGRATED"), , drop = FALSE]
matched <- match_ltri_features(pathways, read_ltri_metadata(metadata_file))
features <- t(matched$features); features <- features[rowSums(features) > 0, , drop = FALSE]
meta <- matched$metadata[rownames(features), c("Hospitalization", "Age_days"), drop = FALSE]
alpha <- data.frame(Shannon = diversity(features, "shannon"), Simpson = diversity(features, "simpson"), row.names = rownames(features))
write.table(cbind(sample_id = rownames(alpha), alpha, meta), file.path(outdir, "pathway_alpha_diversity_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write_ltri_audit(meta, file.path(outdir, "sample_matching_audit.tsv"), "pathway_alpha_diversity")
Maaslin2(alpha, meta, output = file.path(outdir, "hospitalization_adjusted_for_age"), fixed_effects = c("Hospitalization", "Age_days"), normalization = "NONE", transform = "NONE", analysis_method = "LM", correction = "BH", standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE)
Maaslin2(alpha, meta, output = file.path(outdir, "age_adjusted_for_hospitalization"), fixed_effects = c("Age_days", "Hospitalization"), normalization = "NONE", transform = "NONE", analysis_method = "LM", correction = "BH", standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE)
