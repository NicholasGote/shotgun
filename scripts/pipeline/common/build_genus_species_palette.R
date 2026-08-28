#!/usr/bin/env Rscript

# One deterministic colour source for all taxon-based manuscript figures.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- match(flag, args); if (is.na(i)) return(default); if (i == length(args)) stop("Missing value after ", flag); args[[i + 1]] }
root <- get_arg("--project-root", ".")
species_file <- get_arg("--species", file.path(root, "data/interim/table_reads_confidence_0.5_relab_filtered.csv"))
mag_file <- get_arg("--mags", file.path(root, "results_LRTI136/mag/tables/bin_sum_tax_LRTI136.csv"))
out <- get_arg("--output", file.path(root, "results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

genus_of <- function(x) {
  x <- trimws(as.character(x)); x <- sub("^([A-Za-z0-9]+)_[A-Z]( |;|$)", "\\1\\2", x)
  sub("[ _;].*$", "", x)
}
sp <- read.csv(species_file, check.names = FALSE, stringsAsFactors = FALSE)[[1]]
mag <- read.csv(mag_file, check.names = FALSE, stringsAsFactors = FALSE)$species_name
all_species <- sort(unique(c(as.character(sp), as.character(mag))))
all_species <- all_species[!is.na(all_species) & nzchar(all_species)]
genus <- genus_of(all_species)
genera <- sort(unique(genus))
strip_alpha <- function(x) substr(x, 1, 7)
base <- setNames(strip_alpha(grDevices::hcl.colors(length(genera), palette = "Dynamic", alpha = 1)), genera)
shade_one <- function(base_col, n) strip_alpha(grDevices::colorRampPalette(c("#FFFFFF", base_col))(n + 2)[-c(1, n + 2)])
species_colors <- unlist(lapply(genera, function(g) {
  ids <- which(genus == g); setNames(shade_one(base[[g]], length(ids)), all_species[ids])
}))
out_df <- data.frame(genus = genus, species = all_species, genus_color = unname(base[genus]), species_color = unname(species_colors[all_species]), stringsAsFactors = FALSE)
write.csv(out_df, out, row.names = FALSE)
message("Wrote shared palette for ", length(genera), " genera and ", nrow(out_df), " species: ", normalizePath(out))
