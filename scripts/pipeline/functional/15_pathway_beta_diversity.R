#!/usr/bin/env Rscript

# Bray-Curtis pathway beta diversity for the final LRTI136 set.
suppressPackageStartupMessages({ library(vegan); library(ggplot2) })
raw_args <- commandArgs(trailingOnly = TRUE)
root_i <- match("--project-root", raw_args)
root <- if (is.na(root_i)) "/path/to/metagenomics_pipelines" else raw_args[[root_i + 1]]
source(file.path(root, "scripts/pipeline/common/ltri136_helpers.R"))
source(file.path(root, "scripts/pipeline/common/nature_plot_style.R"))
args <- parse_ltri_args()

pathway_file <- if (is.null(args$input)) file.path(root, "results_LRTI136", "functional", "all_samples_pathabundance_cpm_LRTI136.tsv") else args$input
metadata_file <- if (is.null(args$metadata)) file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv") else args$metadata
outdir <- if (is.null(args$output)) file.path(root, "results_LRTI136", "functional", "beta_diversity") else args$output
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pathways <- read_ltri_feature_table(pathway_file, sep = "\t")
meta <- read_ltri_metadata(metadata_file)
matched <- match_ltri_features(pathways, meta)
features <- t(matched$features); features <- features[, colSums(features) > 0, drop = FALSE]
features <- features[rowSums(features) > 0, , drop = FALSE]; meta <- matched$metadata[rownames(features), , drop = FALSE]
meta$Age_group <- cut(meta$Age_days, breaks = c(-Inf, 182, 365, Inf), labels = c("0-6 months", "7-12 months", ">12 months"))
write_ltri_audit(meta, file.path(outdir, "sample_matching_audit.tsv"), "pathway_beta_diversity")

bray <- vegdist(features, method = "bray")
ordination <- cmdscale(bray, k = 2, eig = TRUE)
variance <- round(100 * ordination$eig / sum(ordination$eig[ordination$eig > 0]), 1)
pcoa <- data.frame(sample_id = rownames(ordination$points), PCoA1 = ordination$points[, 1], PCoA2 = ordination$points[, 2], meta)
write.table(pcoa, file.path(outdir, "pathway_bray_pcoa_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

perm_hosp <- adonis2(bray ~ Hospitalization + Age_days, data = meta, permutations = 999)
perm_age <- adonis2(bray ~ Age_group + Hospitalization, data = meta, permutations = 999)
write.table(as.data.frame(perm_hosp), file.path(outdir, "permanova_hospitalization_adjusted_for_age.tsv"), sep = "\t", quote = FALSE)
write.table(as.data.frame(perm_age), file.path(outdir, "permanova_age_group_adjusted_for_hospitalization.tsv"), sep = "\t", quote = FALSE)

plot_pcoa <- function(group, file, subtitle) {
  p <- ggplot(pcoa, aes(PCoA1, PCoA2, colour = .data[[group]])) + geom_point(size = 2.35, alpha = .9) +
    stat_ellipse(level = .95, linetype = "dashed", linewidth = .45) + scale_colour_manual(values = if (group == "Hospitalization") clinical_colors else age_colors, drop = FALSE) + theme_nature_wmgs() +
    labs(x = paste0("PCoA1 (", variance[1], "%)"), y = paste0("PCoA2 (", variance[2], "%)"), colour = NULL, subtitle = subtitle)
  save_nature_wmgs(p, file.path(outdir, file), width = 7, height = 5.5)
}
plot_pcoa("Hospitalization", "pathway_pcoa_hospitalization_LRTI136", "Bray-Curtis; PERMANOVA adjusted for age")
plot_pcoa("Age_group", "pathway_pcoa_age_group_LRTI136", "Bray-Curtis; PERMANOVA adjusted for hospitalization")
