#!/usr/bin/env Rscript

# LRTI136-only alpha/beta diversity analysis for Kraken2 species profiles.
suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(Maaslin2)
})

raw_args <- commandArgs(trailingOnly = TRUE)
root_i <- match("--project-root", raw_args)
root <- if (is.na(root_i)) "/group/sbms004/yxia/metagenomics/metagenomics_pipelines" else raw_args[[root_i + 1]]
source(file.path(root, "scripts/pipeline/common/ltri136_helpers.R"))
source(file.path(root, "scripts/pipeline/common/nature_plot_style.R"))
args <- parse_ltri_args()

species_file <- if (is.null(args$input)) file.path(root, "kraken2_reads_0.5", "table_reads_confidence_0.5_relab_filtered.csv") else args$input
metadata_file <- if (is.null(args$metadata)) file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv") else args$metadata
outdir <- if (is.null(args$output)) file.path(root, "results_LRTI136", "species", "diversity") else args$output
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

features <- read_ltri_feature_table(species_file, sep = ",")
metadata <- read_ltri_metadata(metadata_file)
matched <- match_ltri_features(features, metadata)
features <- t(matched$features)
metadata <- matched$metadata
features <- features[, colSums(features) > 0, drop = FALSE]
features <- features[rowSums(features) > 0, , drop = FALSE]
metadata <- metadata[rownames(features), , drop = FALSE]
write_ltri_audit(metadata, file.path(outdir, "sample_matching_audit.tsv"), "species_alpha_beta_diversity")

metadata$Age_group <- cut(metadata$Age_days, breaks = c(-Inf, 182, 365, Inf),
                          labels = c("0-6 months", "7-12 months", ">12 months"), right = TRUE)

diversity_table <- data.frame(
  sample_id = rownames(features),
  Shannon = vegan::diversity(features, index = "shannon"),
  Simpson = vegan::diversity(features, index = "simpson"),
  metadata,
  check.names = FALSE
)
write.table(diversity_table, file.path(outdir, "species_alpha_diversity_LRTI136.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

run_maaslin <- function(data, meta, name, effects) {
  Maaslin2(data, meta, output = file.path(outdir, name), fixed_effects = effects,
           normalization = "NONE", transform = "NONE", analysis_method = "LM",
           correction = "BH", standardize = FALSE, plot_heatmap = FALSE, plot_scatter = FALSE)
}
alpha <- diversity_table[, c("Shannon", "Simpson")]
rownames(alpha) <- diversity_table$sample_id
run_maaslin(alpha, metadata[, c("Hospitalization", "Age_days")],
            "alpha_maaslin2_hospitalization_adjusted_for_age", c("Hospitalization", "Age_days"))
run_maaslin(alpha, metadata[, c("Age_days", "Hospitalization")],
            "alpha_maaslin2_age_adjusted_for_hospitalization", c("Age_days", "Hospitalization"))

bray <- vegan::vegdist(features, method = "bray")
ordination <- cmdscale(bray, k = 2, eig = TRUE)
variance <- round(100 * ordination$eig / sum(ordination$eig[ordination$eig > 0]), 1)
pcoa <- data.frame(sample_id = rownames(ordination$points), PCoA1 = ordination$points[, 1], PCoA2 = ordination$points[, 2], metadata)
write.table(pcoa, file.path(outdir, "species_bray_pcoa_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

set.seed(136)
perm_hosp <- vegan::adonis2(bray ~ Hospitalization + Age_days, data = metadata, permutations = 999, by = "margin")
set.seed(136)
perm_age <- vegan::adonis2(bray ~ Age_group + Hospitalization, data = metadata, permutations = 999, by = "margin")
write.table(as.data.frame(perm_hosp), file.path(outdir, "permanova_hospitalization_adjusted_for_age.tsv"), sep = "\t", quote = FALSE)
write.table(as.data.frame(perm_age), file.path(outdir, "permanova_age_group_adjusted_for_hospitalization.tsv"), sep = "\t", quote = FALSE)

plot_pcoa <- function(group, filename, subtitle) {
  p <- ggplot(pcoa, aes(x = PCoA1, y = PCoA2, colour = .data[[group]])) +
    geom_point(size = 2.35, alpha = 0.9) + stat_ellipse(level = 0.95, linetype = "dashed", linewidth = .45) +
    scale_colour_manual(values = if (group == "Hospitalization") clinical_colors else age_colors, drop = FALSE) + theme_nature_wmgs() +
    labs(x = paste0("PCoA1 (", variance[1], "%)"), y = paste0("PCoA2 (", variance[2], "%)"),
         colour = NULL, subtitle = subtitle)
  save_nature_wmgs(p, file.path(outdir, filename), width = 7, height = 5.5)
}
plot_pcoa("Hospitalization", "species_pcoa_hospitalization_LRTI136", "Bray-Curtis; PERMANOVA adjusted for age")
plot_pcoa("Age_group", "species_pcoa_age_group_LRTI136", "Bray-Curtis; PERMANOVA adjusted for hospitalization")

writeLines(c("population\t136 LRTI samples", "hospitalization_reference\tAmbulatory",
             "models\tMaAsLin2 LM; BH correction; 999 PERMANOVA permutations"),
           file.path(outdir, "run_manifest.tsv"))
