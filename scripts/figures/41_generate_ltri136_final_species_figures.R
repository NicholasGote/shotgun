#!/usr/bin/env Rscript

# Final manuscript Figure 1, 3, 5 and 6 panels for the LRTI136 analysis set.
# These plots intentionally use only the final relative-abundance table and
# final analysis metadata, so no raw Kraken2 count table is required.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
})

root <- normalizePath(getwd())
source(file.path(root, "scripts/pipeline/common/nature_plot_style.R"))

outdir <- file.path(root, "results_LRTI136/final_manuscript_figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

species_path <- file.path(root, "data/interim/table_reads_confidence_0.5_relab_filtered.csv")
metadata_path <- file.path(root, "results_LRTI136/metadata/analysis_metadata_LRTI136.csv")
palette_path <- file.path(root, "results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv")
maaslin_path <- file.path(root, "results_LRTI136/species/maaslin2_age_hospitalization/hospitalization_adjusted_for_age/all_results.tsv")
cross_path <- file.path(root, "results_LRTI136/species/cross_taxon_age_adjusted/cross_taxon_q_lt_0.25.tsv")

read_species <- function(path) {
  # read.csv keeps numeric barcode headers intact; fread renames them V2, V3, ...
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(x) <- x[[1]]
  x <- x[, -1, drop = FALSE]
  x[] <- lapply(x, as.numeric)
  as.matrix(x)
}

short_species <- function(x) {
  part <- strsplit(gsub("\\.", " ", x), " ")
  vapply(part, function(z) {
    if (length(z) < 2) return(z[1])
    paste0(substr(z[1], 1, 1), ". ", paste(z[-1], collapse = " "))
  }, character(1))
}

relab <- read_species(species_path)
meta <- fread(metadata_path, data.table = FALSE, check.names = FALSE)
sample_col <- names(meta)[1]
meta$sample <- as.character(meta[[sample_col]])
common <- intersect(colnames(relab), meta$sample)
if (length(common) != 136) stop("Expected 136 matched LRTI samples; found ", length(common))
relab <- relab[, common, drop = FALSE]
meta <- meta[match(common, meta$sample), , drop = FALSE]

meta$Age_group <- cut(
  as.numeric(meta$age_at_spec_coll_days), breaks = c(0, 180, 365, Inf),
  labels = c("0-6M", "7-12M", ">12M"), right = FALSE
)
meta$Age_group <- factor(meta$Age_group, levels = c("0-6M", "7-12M", ">12M"))
meta$Hospitalization <- factor(meta$Hospitalization, levels = c("Ambulatory", "Hospitalised"))

palette <- fread(palette_path, data.table = FALSE)
species_colors <- setNames(palette$species_color, palette$species)
genus_colors <- setNames(palette$genus_color[!duplicated(palette$genus)], palette$genus[!duplicated(palette$genus)])

# Figure 1: restore the original paired horizontal bar-plot layout. Both panels
# are recalculated from the final 136-LRTI data and use the shared species shades.
fig1_data <- data.frame(
  species = rownames(relab),
  genus = sub(" .*", "", rownames(relab)),
  mean_relative_abundance = rowMeans(relab),
  prevalence = rowSums(relab > 0.001) / ncol(relab),
  detected_samples = rowSums(relab > 0.001),
  stringsAsFactors = FALSE
) |>
  mutate(
    mean_percent = 100 * mean_relative_abundance,
    prevalence_percent = 100 * prevalence,
    species_short = short_species(species)
  )
write.csv(fig1_data, file.path(outdir, "Figure_1_LRTI136_prevalence_abundance_data.csv"), row.names = FALSE)

plot_fig1_bar <- function(d, value_col, x_label, title, stem) {
  d <- d |>
    mutate(species_short = factor(species_short, levels = rev(species_short)))
  p <- ggplot(d, aes(x = .data[[value_col]], y = species_short, fill = species)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = species_colors, guide = "none") +
    labs(x = x_label, y = NULL, title = title) +
    theme_nature_wmgs(10) +
    theme(
      axis.text.y = element_text(face = "italic", colour = "black", size = 8.5),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )
  save_nature_wmgs(p, file.path(outdir, stem), 8.8, 8.6)
}

fig1_abundant <- fig1_data |>
  arrange(desc(mean_relative_abundance), desc(prevalence)) |>
  slice_head(n = 30)
fig1_prevalent <- fig1_data |>
  arrange(desc(prevalence), desc(mean_relative_abundance)) |>
  slice_head(n = 30)
write.csv(fig1_abundant, file.path(outdir, "Figure_1a_LRTI136_top_abundant_species_data.csv"), row.names = FALSE)
write.csv(fig1_prevalent, file.path(outdir, "Figure_1b_LRTI136_top_prevalent_species_data.csv"), row.names = FALSE)
plot_fig1_bar(fig1_abundant, "mean_percent", "Mean relative abundance (%)", "A  Top 30 most abundant species", "Figure_1a_LRTI136_top_abundant_species")
plot_fig1_bar(fig1_prevalent, "prevalence_percent", "Prevalence across samples (%)", "B  Top 30 most prevalent species", "Figure_1b_LRTI136_top_prevalent_species")

# Figure 3: mean composition. Species retain the exact shades used in Figure 1.
long <- as.data.frame(relab) |>
  tibble::rownames_to_column("species") |>
  pivot_longer(-species, names_to = "sample", values_to = "abundance") |>
  left_join(meta |> select(sample, Age_group, Hospitalization), by = "sample")
top_species <- long |>
  group_by(species) |> summarise(mean_abundance = mean(abundance), .groups = "drop") |>
  arrange(desc(mean_abundance)) |> slice_head(n = 20) |> pull(species)
plot_composition <- function(group, levels, stem, xlabel) {
  d <- long |>
    filter(!is.na(.data[[group]]), .data[[group]] %in% levels) |>
    mutate(species_plot = if_else(species %in% top_species, species, "Others")) |>
    group_by(group_value = .data[[group]], species_plot) |>
    summarise(mean_abundance = mean(abundance), .groups = "drop") |>
    group_by(group_value) |>
    mutate(mean_percent = 100 * mean_abundance / sum(mean_abundance)) |>
    ungroup() |>
    mutate(group_value = factor(group_value, levels = levels),
           species_plot = factor(species_plot, levels = c(rev(top_species), "Others")))
  fill <- c(species_colors[top_species], Others = "grey75")
  p <- ggplot(d, aes(group_value, mean_percent, fill = species_plot)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.18) +
    scale_fill_manual(values = fill, breaks = c(top_species, "Others")) +
    labs(x = xlabel, y = "Mean relative abundance (%)", fill = "Species") +
    theme_nature_wmgs(10) +
    theme(legend.position = "right", legend.text = element_text(size = 7), legend.key.height = grid::unit(0.32, "cm"))
  save_nature_wmgs(p, file.path(outdir, stem), 8.3, 5.8)
  fwrite(d, file.path(outdir, paste0(stem, "_data.tsv")), sep = "\t")
}
plot_composition("Age_group", c("0-6M", "7-12M", ">12M"), "Figure_3a_LRTI136_species_composition_by_age", "Age group")
plot_composition("Hospitalization", c("Ambulatory", "Hospitalised"), "Figure_3b_LRTI136_species_composition_by_hospitalization", "Hospitalization status")

# Figure 5: strictly the hospitalization term from the age-adjusted model.
maaslin <- fread(maaslin_path, data.table = FALSE) |>
  filter(metadata == "Hospitalization", value == "Hospitalised", qval <= 0.25) |>
  mutate(species = gsub("\\.", " ", feature), label = short_species(species), q_label = sprintf("q = %.3f", qval)) |>
  arrange(coef) |>
  mutate(label = factor(label, levels = label), q_x = if_else(coef < 0, 0, coef), q_hjust = if_else(coef < 0, 1.15, -0.12))
fwrite(maaslin, file.path(outdir, "Figure_5_LRTI136_hospitalization_MaAsLin2_data.tsv"), sep = "\t")
fig5 <- ggplot(maaslin, aes(coef, label)) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey35") +
  geom_col(aes(fill = value), width = 0.62, colour = "black", linewidth = 0.2) +
  geom_text(aes(x = q_x, label = q_label, hjust = q_hjust), size = 3) +
  scale_fill_manual(values = c(Hospitalised = clinical_colors[["Hospitalised"]])) +
  coord_cartesian(clip = "off") +
  labs(x = "MaAsLin2 coefficient (Hospitalised vs Ambulatory; adjusted for age)", y = NULL) +
  theme_nature_wmgs(10) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "none", plot.margin = margin(5.5, 36, 5.5, 5.5))
save_nature_wmgs(fig5, file.path(outdir, "Figure_5_LRTI136_hospitalization_MaAsLin2"), 8.4, 3.8)

# Figure 6: only cross-taxon FTD associations from MaAsLin2 adjusted for age.
cross <- fread(cross_path, data.table = FALSE) |>
  mutate(species = gsub("\\.", " ", feature), species_short = short_species(species),
         target = gsub("_", " ", FTD_target), direction = if_else(coef >= 0, "Positive", "Negative")) |>
  arrange(FTD_target, qval, desc(abs(coef))) |>
  mutate(species_short = factor(species_short, levels = rev(unique(species_short))),
         target = factor(target, levels = unique(target)))
fwrite(cross, file.path(outdir, "Figure_6_LRTI136_cross_taxon_age_adjusted_data.tsv"), sep = "\t")
fig6 <- ggplot(cross, aes(target, species_short)) +
  geom_point(aes(size = -log10(qval), fill = species), shape = 21, colour = "black", stroke = 0.25) +
  scale_fill_manual(values = species_colors, guide = "none") +
  scale_size_continuous(name = expression(-log[10](q))) +
  labs(x = "FTD target", y = "Metagenomic species", caption = "All models adjusted for age at sample collection") +
  theme_nature_wmgs(10) +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25), plot.caption = element_text(hjust = 0))
save_nature_wmgs(fig6, file.path(outdir, "Figure_6_LRTI136_cross_taxon_age_adjusted"), 9.4, 7.0)

message("Final LRTI136 manuscript figures written to: ", outdir)
