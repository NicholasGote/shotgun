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
  library(patchwork)
  library(cowplot)
})

root <- normalizePath(getwd())
source(file.path(root, "scripts/pipeline/common/nature_plot_style.R"))
source(file.path(root, "scripts/pipeline/common/feature_colors.R"))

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

# Figure 1: combine abundance, prevalence and their relationship in one figure.
# Figure 1 uses one colour per genus; species within a genus are not shown with
# darker/lighter shades.
fig1_data <- data.frame(
  species = rownames(relab),
  genus = sub(" .*", "", rownames(relab)),
  mean_relative_abundance = rowMeans(relab),
  prevalence = rowSums(relab >= 0.001) / ncol(relab),
  detected_samples = rowSums(relab >= 0.001),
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
  p <- ggplot(d, aes(x = .data[[value_col]], y = species_short, fill = genus)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = fig1_genus_colors, guide = "none") +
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
# Use the shared genus colour map for Figure 1 as well. This is important:
# Figure 1, Figure 3 and Figure 7 must use exactly the same colour for a genus.
fig1_genera <- sort(unique(c(fig1_abundant$genus, fig1_prevalent$genus)))
fig1_genus_colors <- setNames(
  genus_colors[fig1_genera],
  fig1_genera
)
missing_fig1_colors <- is.na(fig1_genus_colors)
if (any(missing_fig1_colors)) {
  fig1_genus_colors[missing_fig1_colors] <- grDevices::hcl(
    h = seq(12, 372, length.out = sum(missing_fig1_colors) + 1)[-sum(missing_fig1_colors) - 1],
    c = 72,
    l = 62
  )
}
write.csv(fig1_abundant, file.path(outdir, "Figure_1a_LRTI136_top_abundant_species_data.csv"), row.names = FALSE)
write.csv(fig1_prevalent, file.path(outdir, "Figure_1b_LRTI136_top_prevalent_species_data.csv"), row.names = FALSE)
plot_fig1_bar(fig1_abundant, "mean_percent", "Mean relative abundance (%)", "Fig. 1a", "Figure_1a_LRTI136_top_abundant_species")
plot_fig1_bar(fig1_prevalent, "prevalence_percent", "Prevalence across samples (%)", "Fig. 1b", "Figure_1b_LRTI136_top_prevalent_species")

# Panel C shows the abundance-prevalence relationship for the union of the two
# top-30 lists. Only the top ten from each ranking are labelled.
label_species <- union(
  head(fig1_abundant$species, 10),
  head(fig1_prevalent$species, 10)
)
fig1_bubbles <- bind_rows(fig1_abundant, fig1_prevalent) |>
  distinct(species, .keep_all = TRUE) |>
  mutate(label = if_else(species %in% label_species, species_short, NA_character_))
fig1_bubble <- ggplot(fig1_bubbles, aes(prevalence_percent, mean_percent)) +
  geom_point(aes(size = detected_samples, colour = genus), alpha = 0.88, stroke = 0.35) +
  ggrepel::geom_text_repel(
    aes(label = label), na.rm = TRUE, family = "sans", fontface = "italic",
    size = 3.1, colour = "black", box.padding = 0.35, point.padding = 0.25,
    min.segment.length = 0, seed = 136, max.overlaps = Inf
  ) +
  scale_colour_manual(
    values = fig1_genus_colors[sort(unique(fig1_bubbles$genus))],
    name = "Genus"
  ) +
  scale_size_continuous(name = "Detected samples", range = c(2.5, 8)) +
  labs(
    x = "Prevalence across samples (%)",
    y = "Mean relative abundance (%)",
    title = "Fig. 1c"
  ) +
  theme_nature_wmgs(10) +
  theme(
    axis.title.y = element_text(margin = margin(r = 4), vjust = 0.5),
    plot.margin = margin(5.5, 18, 5.5, 4)
  )

# Export Figure 1c as a standalone plot as well as part of the combined Figure 1.
save_nature_wmgs(
  fig1_bubble,
  file.path(outdir, "Figure_1c_LRTI136_abundance_prevalence_bubbles"),
  9.5,
  7.2
)

# Build the top row explicitly so the combined object is independent of the
# current ggplot2 plotting state.
fig1_a <- ggplot(fig1_abundant |> mutate(species_short = factor(species_short, levels = rev(species_short))),
                 aes(mean_percent, species_short, fill = genus)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = fig1_genus_colors, guide = "none") +
                 labs(x = "Mean relative abundance (%)", y = NULL, title = "Fig. 1a") +
  theme_nature_wmgs(10) +
  theme(axis.text.y = element_text(face = "italic", colour = "black", size = 8.5),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
fig1_b <- ggplot(fig1_prevalent |> mutate(species_short = factor(species_short, levels = rev(species_short))),
                 aes(prevalence_percent, species_short, fill = genus)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = fig1_genus_colors, guide = "none") +
                 labs(x = "Prevalence across samples (%)", y = NULL, title = "Fig. 1b") +
  theme_nature_wmgs(10) +
  theme(axis.text.y = element_text(face = "italic", colour = "black", size = 8.5),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
fig1_combined <- (fig1_a | fig1_b) / fig1_bubble +
  plot_annotation(title = "Fig. 1") &
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 7),
    legend.key.size = grid::unit(0.28, "cm"),
    legend.spacing.x = grid::unit(0.08, "cm"),
    legend.box.margin = margin(0, 0, 0, 0)
  )
fig1_combined <- fig1_combined + plot_layout(guides = "collect")
save_nature_wmgs(fig1_combined, file.path(outdir, "Figure_1_LRTI136_prevalence_abundance"), 14, 13)
fwrite(fig1_bubbles, file.path(outdir, "Figure_1c_LRTI136_abundance_prevalence_bubbles_data.tsv"), sep = "\t")

# Figure 3: separate composition plots. Each age group and each clinical group
# contributes its own top ten species. Fill colours identify genus; hatch lines
# and bar borders provide a second visual cue for species within a genus.
long <- as.data.frame(relab) |>
  tibble::rownames_to_column("species") |>
  pivot_longer(-species, names_to = "sample", values_to = "abundance") |>
  left_join(meta |> select(sample, Age_group, Hospitalization), by = "sample")
top_by_group <- function(group, levels) {
  long |>
    filter(!is.na(.data[[group]]), .data[[group]] %in% levels) |>
    group_by(group_value = .data[[group]], species) |>
    summarise(mean_abundance = mean(abundance), .groups = "drop") |>
    group_by(group_value) |>
    arrange(desc(mean_abundance), .by_group = TRUE) |>
    slice_head(n = 10) |>
    ungroup()
}

pattern_values <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
make_composition_data <- function(group, levels) {
  top <- top_by_group(group, levels)
  d <- long |>
    filter(!is.na(.data[[group]]), .data[[group]] %in% levels) |>
    mutate(species_plot = if_else(
      paste(.data[[group]], species) %in% paste(top$group_value, top$species),
      species, "Others"
    )) |>
    group_by(group_value = .data[[group]], sample, species_plot) |>
    summarise(abundance = sum(abundance), .groups = "drop") |>
    group_by(group_value, species_plot) |>
    summarise(mean_abundance = mean(abundance), .groups = "drop") |>
    group_by(group_value) |>
    arrange(desc(mean_abundance), species_plot, .by_group = TRUE) |>
    mutate(mean_percent = 100 * mean_abundance / sum(mean_abundance),
           ymin = lag(cumsum(mean_percent), default = 0),
           ymax = cumsum(mean_percent)) |>
    ungroup() |>
    mutate(group_value = factor(group_value, levels = levels),
           group_index = as.numeric(group_value),
           group_x = as.numeric(group_value),
           genus = if_else(species_plot == "Others", "Others", sub(" .*", "", species_plot)),
           species_plot = as.character(species_plot))

  pattern_lookup <- d |>
    filter(species_plot != "Others") |>
    distinct(genus, species_plot) |>
    group_by(genus) |>
    arrange(species_plot, .by_group = TRUE) |>
    mutate(species_pattern = pattern_values[(row_number() - 1) %% length(pattern_values) + 1]) |>
    ungroup()
  d |>
    left_join(pattern_lookup, by = c("genus", "species_plot")) |>
    mutate(species_pattern = replace_na(species_pattern, "solid"))
}

plot_composition <- function(d, title, x_label, stem, width, height) {
  shown_genera <- unique(d$genus[d$genus != "Others"])
  fill_values <- c(genus_colors[shown_genera], Others = "grey78")
  labels <- d |>
    filter(species_plot != "Others", mean_percent >= 4) |>
    mutate(label = short_species(species_plot), label_y = (ymin + ymax) / 2)
  p <- ggplot(d, aes(group_x, mean_percent, fill = genus, linetype = species_pattern)) +
    geom_rect(aes(xmin = as.numeric(group_value) - 0.36,
                  xmax = as.numeric(group_value) + 0.36,
                  ymin = ymin, ymax = ymax),
              colour = "white", linewidth = 0.7) +
    geom_text(data = labels, aes(x = group_x, y = label_y, label = label),
              inherit.aes = FALSE, colour = "black",
              fontface = "italic", size = 2.5, lineheight = 0.9) +
    scale_fill_manual(values = fill_values, name = "Genus") +
    scale_x_continuous(breaks = seq_along(levels(d$group_value)),
                       labels = levels(d$group_value)) +
    scale_linetype_manual(values = pattern_values, name = "Species boundary", drop = FALSE,
                          labels = c("Solid", "Dashed", "Dotted", "Dot-dash", "Long-dash", "Two-dash")) +
    labs(x = x_label, y = "Mean relative abundance (%)", title = title) +
    theme_nature_wmgs(10) +
    theme(axis.text.x = element_text(face = "bold"),
          legend.position = "bottom", legend.box = "vertical",
          legend.text = element_text(size = 7), legend.key.width = grid::unit(0.5, "cm"),
          legend.key.height = grid::unit(0.28, "cm"),
          plot.title = element_text(face = "bold"),
          plot.margin = margin(5.5, 8, 5.5, 5.5)) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE),
           linetype = guide_legend(nrow = 1, byrow = TRUE))
  save_nature_wmgs(p, file.path(outdir, stem), width, height)
  p
}

composition_age <- make_composition_data("Age_group", c("0-6M", "7-12M", ">12M"))
composition_hosp <- make_composition_data("Hospitalization", c("Ambulatory", "Hospitalised"))
fwrite(composition_age, file.path(outdir, "Figure_3a_LRTI136_species_composition_by_age_data.tsv"), sep = "\t")
fwrite(composition_hosp, file.path(outdir, "Figure_3b_LRTI136_species_composition_by_hospitalization_data.tsv"), sep = "\t")
# The line-boundary and shape-marker versions remain above as reproducibility
# alternatives, but the manuscript uses the colour-only versions below.

# Figure 3 version B: use the same groupwise top-ten data, but mark species
# with point shapes rather than boundary line styles. The two versions differ
# only in visual encoding, not in sample selection or abundance aggregation.
shape_values <- c(16, 17, 15, 18, 3, 4)
add_species_shapes <- function(d) {
  lookup <- d |>
    filter(species_plot != "Others") |>
    distinct(genus, species_plot) |>
    group_by(genus) |>
    arrange(species_plot, .by_group = TRUE) |>
    mutate(species_shape = shape_values[(row_number() - 1) %% length(shape_values) + 1]) |>
    ungroup()
  left_join(d, lookup, by = c("genus", "species_plot")) |>
    mutate(species_shape = replace_na(species_shape, 16))
}
plot_composition_shapes <- function(d, title, x_label, stem, width, height) {
  d <- add_species_shapes(d)
  shown_genera <- unique(d$genus[d$genus != "Others"])
  fill_values <- c(genus_colors[shown_genera], Others = "grey78")
  labels <- d |>
    filter(species_plot != "Others", mean_percent >= 4) |>
    mutate(label = short_species(species_plot), label_y = (ymin + ymax) / 2)
  markers <- d |>
    filter(species_plot != "Others", mean_percent < 4)
  p <- ggplot(d, aes(group_x, mean_percent, fill = genus)) +
    geom_rect(aes(xmin = as.numeric(group_value) - 0.36,
                  xmax = as.numeric(group_value) + 0.36,
                  ymin = ymin, ymax = ymax),
              colour = "white", linewidth = 0.7) +
    geom_point(data = markers, aes(x = group_x, y = (ymin + ymax) / 2,
                                   shape = factor(species_shape)),
               inherit.aes = FALSE, size = 2.5, colour = "black", fill = "white",
               stroke = 0.45) +
    geom_text(data = labels, aes(x = group_x, y = label_y, label = label),
              inherit.aes = FALSE, colour = "black", fontface = "italic",
              size = 2.5, lineheight = 0.9) +
    scale_fill_manual(values = fill_values, name = "Genus") +
    scale_x_continuous(breaks = seq_along(levels(d$group_value)),
                       labels = levels(d$group_value)) +
    scale_shape_manual(values = shape_values, name = "Species shape",
                       labels = paste("Shape", seq_along(shape_values)), drop = FALSE) +
    labs(x = x_label, y = "Mean relative abundance (%)", title = title) +
    theme_nature_wmgs(10) +
    theme(axis.text.x = element_text(face = "bold"), legend.position = "bottom",
          legend.box = "vertical", legend.text = element_text(size = 7),
          legend.key.width = grid::unit(0.5, "cm"), legend.key.height = grid::unit(0.28, "cm"),
          plot.title = element_text(face = "bold"), plot.margin = margin(5.5, 8, 5.5, 5.5)) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE),
           shape = guide_legend(nrow = 1, byrow = TRUE))
  save_nature_wmgs(p, file.path(outdir, stem), width, height)
  p
}
plot_composition_shapes(composition_age, "Fig. 3a", "Age group",
                        "Figure_3a_LRTI136_species_composition_by_age_shapes", 8.3, 5.8)
plot_composition_shapes(composition_hosp, "Fig. 3b", "Clinical group",
                        "Figure_3b_LRTI136_species_composition_by_hospitalization_shapes", 8.3, 5.8)

# Figure 3 final version: species-specific shades within each genus, with a
# species-name legend and no in-bar labels.
mix_with_white <- function(hex, amount) {
  rgb <- grDevices::col2rgb(hex) / 255
  rgb <- rgb + (1 - rgb) * amount
  grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 1)
}
shade_lookup <- bind_rows(composition_age, composition_hosp) |>
  filter(species_plot != "Others") |>
  distinct(genus, species_plot) |>
  group_by(genus) |>
  arrange(species_plot, .by_group = TRUE) |>
  mutate(amount = if (n() == 1) 0 else if (first(genus) == "Moraxella") {
           # Keep M. catarrhalis in the fixed dark-blue base colour; the
           # remaining Moraxella species use progressively lighter shades.
           seq(0, 0.42, length.out = n())
         } else {
           seq(0.42, 0, length.out = n())
         },
         species_color = mapply(mix_with_white, genus_colors[genus], amount)) |>
  ungroup() |>
  select(species_plot, species_color)
plot_composition_shades <- function(d, title, x_label, stem, width, height) {
  d <- d |>
    left_join(shade_lookup, by = "species_plot") |>
    mutate(species_color = replace_na(species_color, "grey78"))
  fill_values <- setNames(d$species_color, d$species_plot)
  fill_values <- fill_values[!duplicated(names(fill_values))]
  species_labels <- setNames(names(fill_values), names(fill_values))
  p <- ggplot(d, aes(group_x, mean_percent, fill = species_plot)) +
    geom_rect(aes(xmin = as.numeric(group_value) - 0.36,
                  xmax = as.numeric(group_value) + 0.36,
                  ymin = ymin, ymax = ymax),
              colour = NA) +
    scale_fill_manual(values = fill_values, name = "Species",
                      labels = species_labels) +
    scale_x_continuous(breaks = seq_along(levels(d$group_value)),
                       labels = levels(d$group_value)) +
    labs(x = x_label, y = "Mean relative abundance (%)", title = title,
         subtitle = "Fixed genus colours; shades distinguish species") +
    theme_nature_wmgs(10) +
    theme(axis.text.x = element_text(face = "bold"), legend.position = "bottom",
          legend.box = "vertical", legend.text = element_text(size = 6.2),
          legend.title = element_text(face = "bold", size = 8),
          legend.key.width = grid::unit(0.38, "cm"), legend.key.height = grid::unit(0.24, "cm"),
          plot.title = element_text(face = "bold"), plot.margin = margin(5.5, 8, 5.5, 5.5)) +
    guides(fill = guide_legend(ncol = 4, byrow = TRUE))
  save_nature_wmgs(p, file.path(outdir, stem), width, height)
  p
}
plot_composition_shades(composition_age, "Fig. 3a", "Age group",
                        "Figure_3a_LRTI136_species_composition_by_age", 8.3, 8.0)
plot_composition_shades(composition_hosp, "Fig. 3b", "Clinical group",
                        "Figure_3b_LRTI136_species_composition_by_hospitalization", 8.3, 8.0)

# Figure 5 is generated by scripts/figures/45_generate_ltri136_figure5_age_hospitalization.R
# so that both fixed effects from the same model are displayed together.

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
  labs(x = "FTD target", y = "Metagenomic species", title = "Fig. 6",
       caption = "All models adjusted for age at sample collection") +
  theme_nature_wmgs(10) +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25), plot.caption = element_text(hjust = 0))
save_nature_wmgs(fig6, file.path(outdir, "Figure_6_LRTI136_cross_taxon_age_adjusted"), 9.4, 7.0)

message("Final LRTI136 manuscript figures written to: ", outdir)
