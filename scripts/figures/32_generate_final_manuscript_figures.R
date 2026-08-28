#!/usr/bin/env Rscript

# Generate publication-oriented manuscript final analysis pipeline figures from intermediate tables.
#
# Outputs are written to results/figures by default. This script is intentionally
# table-driven so figures can be regenerated for journal code review without raw
# FASTQs.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(tibble)
  library(ggrepel)
})

defaults <- list(
  input_dir = "data/interim",
  outdir = "results/figures",
  q_cutoff = "0.25",
  prevalence_cutoff = "0.00001",
  top_species = "30",
  top_bar_species = "10",
  top_pathways = "30",
  maaslin_results = "",
  color_map_file = ""
)

parse_args <- function(defaults) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  if (length(args) == 0) return(out)
  i <- 1
  while (i <= length(args)) {
    if (!startsWith(args[i], "--") || i == length(args)) {
      stop("Arguments must be supplied as --name value")
    }
    key <- gsub("-", "_", sub("^--", "", args[i]))
    if (!key %in% names(out)) stop("Unknown argument: --", key)
    out[[key]] <- args[i + 1]
    i <- i + 2
  }
  out
}

args <- parse_args(defaults)
input_dir <- args$input_dir
outdir <- args$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

q_cutoff <- as.numeric(args$q_cutoff)
prevalence_cutoff <- as.numeric(args$prevalence_cutoff)
top_species <- as.integer(args$top_species)
top_bar_species <- as.integer(args$top_bar_species)
top_pathways <- as.integer(args$top_pathways)

theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "bold", hjust = 0),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey95", colour = "grey65")
    )
}

save_plot <- function(plot, filename, width, height) {
  pdf_path <- file.path(outdir, paste0(filename, ".pdf"))
  png_path <- file.path(outdir, paste0(filename, ".png"))
  grDevices::pdf(pdf_path, width = width, height = height, useDingbats = FALSE, family = "sans")
  print(plot)
  grDevices::dev.off()
  ggsave(png_path, plot, width = width, height = height, dpi = 300, device = "png", bg = "white")
}

clean_sample_ids <- function(x) {
  x %>%
    str_replace("_Abundance$", "") %>%
    str_replace("^X(?=\\d)", "") %>%
    str_replace("_1$", "")
}

clean_species <- function(x) {
  x %>%
    str_replace("_[A-Z]$", "") %>%
    str_replace("^Moraxella_C lincolnii$", "Lwoffella lincolnii") %>%
    str_replace("^Moraxella lincolnii$", "Lwoffella lincolnii")
}

short_species_label <- function(x) {
  vapply(strsplit(as.character(x), "\\s+"), function(parts) {
    parts <- parts[parts != ""]
    if (length(parts) >= 2) {
      paste0(substr(parts[1], 1, 1), ". ", paste(parts[-1], collapse = " "))
    } else if (length(parts) == 1) {
      parts[1]
    } else {
      ""
    }
  }, character(1))
}

genus_of <- function(x) vapply(strsplit(as.character(x), "\\s+"), function(z) z[[1]], character(1))

genus_palette_values <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#8C564B", "#6A3D9A", "#4D4D4D", "#A6761D",
  "#1B9E77", "#E7298A", "#7570B3", "#66A61E", "#B15928"
)

make_genus_species_colors <- function(species) {
  species <- unique(as.character(species))
  genera <- sort(unique(genus_of(species)))
  genus_colors <- setNames(rep(genus_palette_values, length.out = length(genera)), genera)
  rows <- lapply(genera, function(genus) {
    sp <- species[genus_of(species) == genus]
    base <- genus_colors[[genus]]
    shades <- if (length(sp) == 1) base else grDevices::colorRampPalette(c(grDevices::adjustcolor(base, alpha.f = 0.55), base))(length(sp))
    data.frame(genus = genus, species = sp, genus_color = base, species_color = shades, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

read_feature_matrix <- function(path, sep = ",", clean_samples = FALSE) {
  if (sep == ",") {
    df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  }
  feature_col <- df[[1]]
  rownames(df) <- make.unique(as.character(feature_col))
  df <- df[, -1, drop = FALSE]
  if (clean_samples) colnames(df) <- clean_sample_ids(colnames(df))
  colnames(df) <- as.character(colnames(df))
  if (anyDuplicated(colnames(df))) {
    message(
      "Duplicate sample IDs after cleaning in ", path,
      "; making duplicate column names unique for safe indexing."
    )
    colnames(df) <- make.unique(colnames(df))
  }
  df[] <- lapply(df, function(x) as.numeric(as.character(x)))
  df[is.na(df)] <- 0
  df
}

read_metadata <- function(path) {
  meta <- fread(path, data.table = FALSE, check.names = FALSE)
  rownames(meta) <- clean_sample_ids(as.character(meta[[1]]))
  meta[[1]] <- NULL
  meta$sample <- rownames(meta)
  meta$age_at_spec_coll_days <- as.numeric(as.character(meta$age_at_spec_coll_days))
  meta$Age_group <- cut(
    meta$age_at_spec_coll_days,
    breaks = c(0, 180, 365, Inf),
    labels = c("0-6M", "7-12M", ">12M"),
    right = FALSE
  )
  meta$Age_group <- factor(meta$Age_group, levels = c("0-6M", "7-12M", ">12M"))
  meta$hosp <- factor(meta$hosp, levels = c("Ambulatory", "Hospitalised", "No LRTI"))
  meta
}

species_file <- file.path(input_dir, "table_reads_confidence_0.5_relab_filtered.csv")
counts_file <- file.path(input_dir, "table_reads_confidence_0.5.csv")
metadata_file <- file.path(input_dir, "JCVI_Metadata_CapeTown_shipment2_FTD_results.csv")
pathway_file <- file.path(input_dir, "all_samples_pathabundance_cpm.tsv")
bin_file <- file.path(input_dir, "bin_sum_tax.csv")
arg_file <- file.path(input_dir, "bin_ARG_species_summary.filtered.csv")

relab <- read_feature_matrix(species_file, clean_samples = TRUE)
counts <- read_feature_matrix(counts_file, clean_samples = TRUE)
meta <- read_metadata(metadata_file)

common_species_samples <- intersect(colnames(relab), rownames(meta))
message("Species table samples: ", ncol(relab))
message("Metadata samples: ", nrow(meta))
message("Matched species/metadata samples: ", length(common_species_samples))
if (length(common_species_samples) == 0) {
  stop(
    "No matched samples between species table and metadata after ID cleaning. ",
    "Example species columns: ", paste(utils::head(colnames(relab), 8), collapse = ", "),
    "; example metadata IDs: ", paste(utils::head(rownames(meta), 8), collapse = ", ")
  )
}
relab <- relab[, common_species_samples, drop = FALSE]
meta_species <- meta[common_species_samples, , drop = FALSE]

# -----------------------------
# Figure 1: prevalence-abundance bubble plot
# -----------------------------
species_summary <- data.frame(
  species = rownames(relab),
  species_short = short_species_label(rownames(relab)),
  genus = vapply(strsplit(rownames(relab), " "), `[`, character(1), 1),
  mean_relative_abundance = rowMeans(relab),
  prevalence = rowSums(relab > prevalence_cutoff) / ncol(relab),
  detected_samples = rowSums(relab > prevalence_cutoff),
  total_samples = ncol(relab),
  check.names = FALSE
) %>%
  mutate(
    mean_relative_abundance_percent = if_else(mean_relative_abundance <= 1, mean_relative_abundance * 100, mean_relative_abundance),
    prevalence_percent = prevalence * 100
  ) %>%
  arrange(desc(mean_relative_abundance)) %>%
  slice_head(n = top_species)

figure_color_map <- if (nzchar(args$color_map_file) && file.exists(args$color_map_file)) {
  shared <- read.csv(args$color_map_file, check.names = FALSE, stringsAsFactors = FALSE)
  shared[shared$species %in% rownames(relab), c("genus", "species", "genus_color", "species_color"), drop = FALSE]
} else {
  make_genus_species_colors(rownames(relab))
}
if (!nrow(figure_color_map)) stop("No species in the supplied shared colour map match the abundance table.")
fwrite(figure_color_map, file.path(outdir, "genus_species_color_map_fig1_fig3_fig7.csv"))
genus_colors <- setNames(figure_color_map$genus_color, figure_color_map$genus)
genus_colors <- genus_colors[!duplicated(names(genus_colors))]

fwrite(species_summary, file.path(outdir, "fig1_prevalence_abundance_table.csv"))

fig1_label_species <- union(
  species_summary %>%
    arrange(desc(mean_relative_abundance)) %>%
    slice_head(n = 10) %>%
    pull(species),
  species_summary %>%
    arrange(desc(prevalence), desc(mean_relative_abundance)) %>%
    slice_head(n = 10) %>%
    pull(species)
)

fig1_labels <- species_summary %>%
  filter(species %in% fig1_label_species)

fig1 <- ggplot(
  species_summary,
  aes(
    x = prevalence_percent,
    y = mean_relative_abundance_percent,
    size = mean_relative_abundance_percent,
    colour = genus
  )
) +
  geom_point(alpha = 0.78) +
  ggrepel::geom_text_repel(
    data = fig1_labels,
    aes(label = species_short),
    size = 2.5,
    fontface = "italic",
    colour = "black",
    min.segment.length = 0,
    segment.size = 0.25,
    segment.colour = "grey45",
    box.padding = 0.35,
    point.padding = 0.25,
    max.overlaps = Inf,
    seed = 1,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = genus_colors, drop = FALSE) +
  scale_size_continuous(range = c(2, 12), guide = "none") +
  coord_cartesian(xlim = c(0, 108), clip = "off") +
  labs(
    title = "Prevalence and mean abundance of the 30 most abundant species",
    x = "Prevalence across samples (%)",
    y = "Mean relative abundance (%)",
    colour = "Genus"
  ) +
  theme_pub(10) +
  guides(colour = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2.6))) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8, face = "bold"),
    legend.key.size = grid::unit(0.35, "cm"),
    legend.spacing.x = grid::unit(0.18, "cm"),
    plot.margin = margin(5.5, 28, 12, 5.5)
  )
save_plot(fig1, "fig1_prevalence_abundance_bubble", 9.4, 7.2)

# -----------------------------
# Figure 3: stacked species barplots by age and hospitalization
# -----------------------------
top_age <- relab %>%
  as.data.frame() %>%
  tibble::rownames_to_column("species") %>%
  pivot_longer(-species, names_to = "sample", values_to = "abundance") %>%
  left_join(meta_species %>% select(sample, Age_group), by = "sample") %>%
  filter(!is.na(Age_group)) %>%
  group_by(species, Age_group) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  group_by(species) %>%
  summarise(overall = mean(mean_abundance), .groups = "drop") %>%
  arrange(desc(overall)) %>%
  slice_head(n = top_bar_species) %>%
  pull(species)

top_hosp <- relab %>%
  as.data.frame() %>%
  tibble::rownames_to_column("species") %>%
  pivot_longer(-species, names_to = "sample", values_to = "abundance") %>%
  left_join(meta_species %>% select(sample, hosp), by = "sample") %>%
  filter(hosp %in% c("Ambulatory", "Hospitalised")) %>%
  group_by(species, hosp) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  group_by(species) %>%
  summarise(overall = mean(mean_abundance), .groups = "drop") %>%
  arrange(desc(overall)) %>%
  slice_head(n = top_bar_species) %>%
  pull(species)

bar_species <- rownames(relab)[rownames(relab) %in% union(top_age, top_hosp)]
bar_species <- bar_species[order(rowMeans(relab[bar_species, , drop = FALSE]), decreasing = TRUE)]
species_colors <- setNames(figure_color_map$species_color, figure_color_map$species)[bar_species]
fwrite(
  data.frame(genus = genus_of(names(species_colors)), species = names(species_colors), color = unname(species_colors)),
  file.path(outdir, "shared_species_color_map.csv")
)

plot_stacked <- function(group_col, group_levels, filename, x_label) {
  long <- relab %>%
    as.data.frame() %>%
    tibble::rownames_to_column("species") %>%
    mutate(species_plot = if_else(species %in% bar_species, species, "Others")) %>%
    select(-species) %>%
    group_by(species_plot) %>%
    summarise(across(everything(), sum), .groups = "drop") %>%
    pivot_longer(-species_plot, names_to = "sample", values_to = "abundance") %>%
    left_join(meta_species %>% select(sample, all_of(group_col)), by = "sample") %>%
    rename(group = all_of(group_col)) %>%
    filter(!is.na(group), group %in% group_levels) %>%
    mutate(group = factor(group, levels = group_levels)) %>%
    group_by(group, species_plot) %>%
    summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
    group_by(group) %>%
    mutate(mean_abundance = mean_abundance / sum(mean_abundance)) %>%
    ungroup() %>%
    mutate(
      mean_percent = mean_abundance * 100,
      species_plot = factor(species_plot, levels = c(rev(bar_species), "Others"))
    )

  color_map <- c(species_colors, Others = "grey70")
  p <- ggplot(long, aes(x = group, y = mean_percent, fill = species_plot)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = color_map, breaks = c(bar_species, "Others")) +
    labs(x = x_label, y = "Mean relative abundance (%)", fill = "Species") +
    theme_pub(10) +
    theme(legend.position = "right")
  save_plot(p, filename, 7.2, 5.2)
}

plot_stacked("Age_group", c("0-6M", "7-12M", ">12M"), "fig3a_species_barplot_age", "Age group")
plot_stacked("hosp", c("Ambulatory", "Hospitalised"), "fig3b_species_barplot_hospitalization", "Hospitalization status")

# -----------------------------
# Optional Figure 5: plot MaAsLin2 species results if supplied
# -----------------------------
plot_maaslin_results <- function(results_path) {
  if (is.null(results_path) || results_path == "" || !file.exists(results_path)) {
    message("Skipping MaAsLin2 plot: provide --maaslin-results path/to/all_results.tsv or significant_results.tsv")
    return(invisible(NULL))
  }
  res <- fread(results_path, data.table = FALSE)
  names(res) <- tolower(names(res))
  if (!"coef" %in% names(res) && "value" %in% names(res)) res$coef <- res$value
  if (!"qval" %in% names(res) || !"feature" %in% names(res) || !"metadata" %in% names(res)) {
    warning("MaAsLin2 results are missing feature/metadata/qval columns; skipping.")
    return(invisible(NULL))
  }
  show <- res %>%
    mutate(qval = as.numeric(qval), coef = as.numeric(coef)) %>%
    filter(!is.na(qval), qval <= q_cutoff) %>%
    arrange(qval) %>%
    slice_head(n = 40) %>%
    mutate(feature = fct_reorder(feature, coef))
  if (nrow(show) == 0) {
    message("No MaAsLin2 rows pass q <= ", q_cutoff)
    return(invisible(NULL))
  }
  p <- ggplot(show, aes(x = coef, y = feature, fill = metadata)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_col(width = 0.7, colour = "black", linewidth = 0.15) +
    geom_text(
      aes(label = paste0("q=", signif(qval, 2))),
      colour = "black",
      size = 2.5,
      hjust = if_else(show$coef >= 0, -0.08, 1.08)
    ) +
    labs(x = "MaAsLin2 coefficient", y = NULL, fill = "Covariate") +
    theme_pub(10) +
    theme(axis.text.y = element_text(face = "italic")) +
    coord_cartesian(clip = "off")
  save_plot(p, "fig5_species_maaslin2_associations", 8.4, max(4.8, 0.18 * nrow(show) + 2))
}

plot_maaslin_results(args$maaslin_results)

# -----------------------------
# ARG figures: prevalence barplot and landscape presence/absence heatmap
# -----------------------------
bins <- fread(bin_file, data.table = FALSE)
args_arg <- fread(arg_file, data.table = FALSE)
bins <- bins %>%
  mutate(
    bin_name = as.character(bin_name),
    completeness = as.numeric(completeness),
    contamination = as.numeric(contamination),
    species_clean = clean_species(species_name),
    rounded_hq = round(completeness) >= 90 & contamination < 5
  )
rounded_bins <- bins %>% filter(rounded_hq)
rounded_ids <- rounded_bins$bin_name

args_arg <- args_arg %>%
  mutate(
    Bin = as.character(Bin),
    Species_clean = clean_species(Species),
    ARG = str_trim(ARG),
    ARG_type = str_to_sentence(str_trim(ARG_type))
  ) %>%
  filter(Bin %in% rounded_ids)

arg_prevalence <- args_arg %>%
  distinct(Bin, ARG, ARG_type) %>%
  count(ARG, ARG_type, name = "mag_count") %>%
  mutate(prevalence_percent = 100 * mag_count / length(rounded_ids)) %>%
  arrange(desc(mag_count), ARG)
fwrite(arg_prevalence, file.path(outdir, "arg_prevalence_rounded_hq_mags.csv"))

arg_show <- arg_prevalence %>%
  filter(mag_count >= 4) %>%
  arrange(prevalence_percent) %>%
  mutate(ARG = factor(ARG, levels = ARG))

fig_arg_prev <- ggplot(arg_show, aes(x = prevalence_percent, y = ARG, fill = ARG_type)) +
  geom_col(colour = "black", linewidth = 0.15) +
  labs(
    x = "Prevalence in rounded high-quality MAGs (%)",
    y = "Antimicrobial resistance gene",
    fill = "Antibiotic class"
  ) +
  theme_pub(10)
save_plot(fig_arg_prev, "fig_arg_prevalence_at_least_4_mags", 7.5, max(5, 0.18 * nrow(arg_show) + 1.5))

species_order <- rounded_bins %>%
  count(species_clean, sort = TRUE, name = "n_mags") %>%
  filter(n_mags > 1) %>%
  pull(species_clean)

bin_order <- rounded_bins %>%
  filter(species_clean %in% species_order) %>%
  mutate(species_clean = factor(species_clean, levels = species_order)) %>%
  arrange(species_clean, bin_name) %>%
  pull(bin_name)

arg_order <- arg_prevalence %>%
  filter(mag_count >= 4) %>%
  arrange(desc(mag_count), ARG) %>%
  pull(ARG)

arg_matrix_long <- expand_grid(ARG = arg_order, Bin = bin_order) %>%
  left_join(
    args_arg %>% distinct(ARG, Bin) %>% mutate(present = 1),
    by = c("ARG", "Bin")
  ) %>%
  mutate(
    present = if_else(is.na(present), 0, present),
    ARG = factor(ARG, levels = rev(arg_order)),
    Bin = factor(Bin, levels = bin_order)
  ) %>%
  left_join(rounded_bins %>% select(bin_name, species_clean), by = c("Bin" = "bin_name"))

fwrite(arg_matrix_long, file.path(outdir, "arg_presence_absence_heatmap_long.csv"))

fig_arg_heatmap <- ggplot(arg_matrix_long, aes(x = Bin, y = ARG, fill = factor(present))) +
  geom_tile(colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c(`0` = "#f7f7cf", `1` = "#7f0000"), labels = c("Absent", "Present")) +
  facet_grid(. ~ species_clean, scales = "free_x", space = "free_x") +
  labs(x = "MAGs grouped by species", y = "ARG", fill = "ARG") +
  theme_pub(8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text.x = element_text(angle = 90, hjust = 0, size = 7),
    panel.spacing.x = grid::unit(0.04, "lines")
  )
save_plot(fig_arg_heatmap, "fig_arg_presence_absence_landscape", 13, max(5, 0.18 * length(arg_order) + 2))

# -----------------------------
# Pathway heatmap with read depth/richness annotation
# -----------------------------
pathways <- read_feature_matrix(pathway_file, sep = "\t", clean_samples = TRUE)
pathways <- pathways[!rownames(pathways) %in% c("UNMAPPED", "UNINTEGRATED"), , drop = FALSE]
pathways <- pathways[, !duplicated(colnames(pathways)), drop = FALSE]

count_depth <- colSums(counts)
names(count_depth) <- clean_sample_ids(names(count_depth))
common_pathway_samples <- Reduce(intersect, list(colnames(pathways), names(count_depth), rownames(meta)))
pathways <- pathways[, common_pathway_samples, drop = FALSE]
meta_path <- meta[common_pathway_samples, , drop = FALSE]
read_depth <- count_depth[common_pathway_samples]
richness <- colSums(pathways > 0)

top_path <- names(sort(rowMeans(pathways), decreasing = TRUE))[seq_len(min(top_pathways, nrow(pathways)))]
plot_path <- log10(pathways[top_path, , drop = FALSE] + 1)

sample_order <- names(sort(richness, decreasing = TRUE))
path_order <- names(sort(rowMeans(plot_path), decreasing = TRUE))

path_long <- as.data.frame(plot_path[path_order, sample_order, drop = FALSE]) %>%
  tibble::rownames_to_column("pathway") %>%
  pivot_longer(-pathway, names_to = "sample", values_to = "log_cpm") %>%
  mutate(
    pathway = factor(pathway, levels = rev(path_order)),
    sample = factor(sample, levels = sample_order)
  )

path_annot <- data.frame(
  sample = sample_order,
  read_depth = as.numeric(read_depth[sample_order]),
  pathway_richness = as.numeric(richness[sample_order]),
  hosp = meta_path[sample_order, "hosp", drop = TRUE],
  Age_group = meta_path[sample_order, "Age_group", drop = TRUE]
)
fwrite(path_annot, file.path(outdir, "pathway_heatmap_sample_annotations.csv"))

fig_path_heatmap <- ggplot(path_long, aes(x = sample, y = pathway, fill = log_cpm)) +
  geom_tile() +
  scale_fill_viridis_c(option = "viridis", name = "log10(CPM+1)") +
  labs(
    x = "Samples ordered by pathway richness",
    y = "Top MetaCyc pathways"
  ) +
  theme_pub(8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 6)
  )
save_plot(fig_path_heatmap, "fig_pathway_top30_heatmap_ordered_by_richness", 10.5, 7.8)

depth_richness <- ggplot(path_annot, aes(x = read_depth, y = pathway_richness, colour = hosp)) +
  geom_point(size = 2.2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.5, colour = "black") +
  labs(x = "Kraken species-level read depth", y = "Detected pathway count", colour = "Hospitalization") +
  theme_pub(10)
save_plot(depth_richness, "fig_pathway_read_depth_vs_richness", 6.2, 4.8)

message("Done. Figures and tables written to: ", outdir)
