#!/usr/bin/env Rscript

# Restrict an existing HUMAnN pathway CPM table to the manuscript's LRTI136 set.
raw_args <- commandArgs(trailingOnly = TRUE)
root_i <- match("--project-root", raw_args)
root <- if (is.na(root_i)) "/path/to/metagenomics_pipelines" else raw_args[[root_i + 1]]
source(file.path(root, "scripts/pipeline/common/ltri136_helpers.R"))
args <- parse_ltri_args()

input <- if (is.null(args$input)) file.path(root, "HUMANN3", "summary", "all_samples_pathabundance_cpm.tsv") else args$input
metadata_file <- if (is.null(args$metadata)) file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv") else args$metadata
outdir <- if (is.null(args$output)) file.path(root, "results_LRTI136", "functional") else args$output
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pathways <- read_ltri_feature_table(input, sep = "\t")
pathways <- pathways[!rownames(pathways) %in% c("UNMAPPED", "UNINTEGRATED"), , drop = FALSE]
meta <- read_ltri_metadata(metadata_file)
matched <- match_ltri_features(pathways, meta)

output <- file.path(outdir, "all_samples_pathabundance_cpm_LRTI136.tsv")
out <- data.frame(pathway = rownames(matched$features), matched$features, check.names = FALSE)
write.table(out, output, sep = "\t", row.names = FALSE, quote = FALSE)
write_ltri_audit(matched$metadata, file.path(outdir, "pathway_sample_matching_audit.tsv"), "functional_pathway_input")
writeLines(c(paste("input", normalizePath(input), sep = "\t"),
             paste("output", normalizePath(output), sep = "\t"),
             "population\t136 LRTI samples",
             paste("n_pathways", nrow(matched$features), sep = "\t")),
           file.path(outdir, "pathway_table_manifest.tsv"))
message("LRTI136 pathway table written: ", output)
