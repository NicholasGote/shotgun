#!/usr/bin/env Rscript

# Regenerate all tabular MAG/ARG summaries and publication-ready plots from
# the final 95-MAG LRTI136 catalogue. No reassembly, binning or reannotation
# is performed here.
suppressPackageStartupMessages({ library(ggplot2) })
source("scripts/pipeline/common/nature_plot_style.R")

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("Missing value after ", flag)
  args[[i + 1]]
}
root <- get_arg("--project-root", ".")
bins_file <- get_arg("--bins", file.path(root, "results_LRTI136/mag/tables/bin_sum_tax_LRTI136.csv"))
args_file <- get_arg("--args", file.path(root, "results_LRTI136/mag/tables/bin_ARG_species_summary_LRTI136.csv"))
outdir <- get_arg("--output", file.path(root, "results_LRTI136/mag/figures"))
palette_file <- get_arg("--color-map", file.path(root, "results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

short_species <- function(x) {
  parts <- strsplit(as.character(x), " ")
  vapply(parts, function(z) if (length(z) >= 2) paste0(substr(z[[1]], 1, 1), ". ", z[[2]]) else z[[1]], "")
}
arg_display_names <- c(
  "MACA"="MacA (macrolide efflux pump adaptor)", "ROSA"="RosA (fosmidomycin resistance protein)", "MDTG"="MdtG (multidrug efflux transporter)", "OLEB"="OleB (MLS resistance protein)",
  "PBP-1B"="PBP1b (penicillin-binding protein)", "MTRA"="MtrA (multidrug efflux pump adaptor)", "RBPA"="RbpA (rifampicin resistance-associated protein)", "UGD"="Ugd (peptide resistance-associated enzyme)",
  "ABES"="AbeS (multidrug efflux pump)", "RPOB2"="RpoB2 (multidrug resistance-associated protein)", "ACRB"="AcrB (multidrug efflux transporter)", "ADEJ"="AdeJ (RND multidrug efflux transporter)",
  "ICR-MC"="Icr-Mc (peptide resistance-associated protein)", "DFRA3"="DfrA3 (trimethoprim-resistant dihydrofolate reductase)", "HMRM"="HmrM (multidrug efflux pump)", "PENA"="PenA (beta-lactamase)",
  "MULTIDRUG_ABC_TRANSPORTER"="Multidrug ABC transporter", "TET34"="Tet(34) (tetracycline resistance protein)", "TET35"="Tet(35) (tetracycline resistance protein)", "EMRB"="EmrB (multidrug efflux transporter)",
  "MSBA"="MsbA (nitroimidazole resistance-associated transporter)", "MACB"="MacB (macrolide efflux ABC transporter)", "PBP-1A"="PBP1a (penicillin-binding protein)", "KASUGAMYCIN_RESISTANCE_PROTEIN_KSGA"="KsgA (kasugamycin resistance-associated methyltransferase)",
  "MORAXELLA_CATARRHALIS_M35"="M35 outer-membrane porin (beta-lactam-associated)", "MDTK"="MdtK (multidrug efflux transporter)", "MEXT"="MexT (multidrug efflux regulator)", "BACA"="BacA (bacitracin resistance protein)",
  "TRUNCATED_PUTATIVE_RESPONSE_REGULATOR_ARLR"="ArlR-family response regulator (truncated candidate)", "DNA-BINDING_PROTEIN_H-NS"="H-NS DNA-binding protein (candidate)", "CAMP-REGULATORY_PROTEIN"="CRP/cAMP receptor protein (candidate)",
  "TRANSCRIPTIONAL_REGULATORY_PROTEIN_CPXR_CPXR"="CpxR response regulator (candidate)", "COB(I)ALAMIN_ADENOLSYLTRANSFERASE"="CobA cobalamin adenosyltransferase (candidate)", "DNA-BINDING_TRANSCRIPTIONAL_REGULATOR_GADX"="GadX transcriptional regulator (candidate)", "SDIA"="SdiA transcriptional regulator (candidate)"
)
display_arg <- function(x) unname(ifelse(x %in% names(arg_display_names), arg_display_names[x], x))
annotation_group <- function(x) {
  ifelse(x == "beta-lactam", "Beta-lactam", ifelse(x == "multidrug", "Multidrug efflux", ifelse(x == "MLS", "Macrolide-lincosamide-streptogramin (MLS)", ifelse(x == "tetracycline", "Tetracycline", ifelse(x %in% c("aminoglycoside", "aminoglycoside:aminocoumarin"), "Aminoglycoside", ifelse(x == "unclassified", "Resistance-associated regulatory/housekeeping candidate", "Other specified class"))))))
}
save_both <- function(plot, name, width, height) {
  save_nature_wmgs(plot, file.path(outdir, name), width = width, height = height)
}

bins <- read.csv(bins_file, check.names = FALSE, stringsAsFactors = FALSE)
args_df <- read.csv(args_file, check.names = FALSE, stringsAsFactors = FALSE)
names(bins)[names(bins) == "bin_name"] <- "Bin"
needed <- c("Bin", "species_name", "completeness", "contamination")
if (!all(needed %in% names(bins))) stop("MAG taxonomy table lacks: ", paste(setdiff(needed, names(bins)), collapse = ", "))
if (!all(c("Bin", "Species", "ARG", "ARG_type") %in% names(args_df))) stop("ARG table has required columns missing.")

bins$Species <- trimws(bins$species_name)
genus_of <- function(x) sub("[ _;].*$", "", sub("^([A-Za-z0-9]+)_[A-Z]( |;|$)", "\\1\\2", trimws(as.character(x))))
shared_palette <- if (file.exists(palette_file)) read.csv(palette_file, check.names = FALSE, stringsAsFactors = FALSE) else data.frame()
if (!nrow(shared_palette)) stop("Shared genus/species colour map is required: ", palette_file)
genus_colors <- setNames(shared_palette$genus_color, shared_palette$genus)
genus_colors <- genus_colors[!duplicated(names(genus_colors))]
args_df <- args_df[args_df$Bin %in% bins$Bin, , drop = FALSE]
args_df$ARG <- trimws(args_df$ARG)
args_df$ARG_type <- trimws(args_df$ARG_type)
args_unique <- unique(args_df[, c("Bin", "Species", "ARG", "ARG_type")])
args_unique$ARG_display <- display_arg(args_unique$ARG)
args_unique$annotation_status <- ifelse(args_unique$ARG_type == "unclassified", "Resistance-associated candidate", "Classified ARG")
args_unique$plot_group <- annotation_group(args_unique$ARG_type)
arg_dictionary <- unique(args_unique[, c("ARG", "ARG_display", "ARG_type", "annotation_status", "plot_group")])
arg_dictionary <- arg_dictionary[order(arg_dictionary$annotation_status, arg_dictionary$ARG), ]
write.table(arg_dictionary, file.path(outdir, "arg_label_dictionary_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
candidate_args <- args_unique[args_unique$annotation_status == "Resistance-associated candidate", ]
candidate_summary <- aggregate(Bin ~ ARG + ARG_display + ARG_type + annotation_status, candidate_args, function(x) length(unique(x)))
names(candidate_summary)[5] <- "n_MAGs"
candidate_summary$prevalence_percent <- 100 * candidate_summary$n_MAGs / nrow(bins)
candidate_summary <- candidate_summary[order(-candidate_summary$n_MAGs, candidate_summary$ARG), ]
write.table(candidate_summary, file.path(outdir, "resistance_associated_candidates_excluded_from_primary_ARG_figures_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
classified_args <- args_unique[args_unique$annotation_status == "Classified ARG", ]

per_mag <- merge(bins[, c("Bin", "Species", "completeness", "contamination")],
                 aggregate(ARG ~ Bin, classified_args, function(x) length(unique(x))), by = "Bin", all.x = TRUE)
names(per_mag)[names(per_mag) == "ARG"] <- "unique_ARG_count"
per_mag$unique_ARG_count[is.na(per_mag$unique_ARG_count)] <- 0
per_mag <- per_mag[order(per_mag$Species, per_mag$Bin), ]
write.table(per_mag, file.path(outdir, "mag_arg_per_mag_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

species_summary <- aggregate(Bin ~ Species, per_mag, length)
names(species_summary)[2] <- "n_MAGs"
tmp <- aggregate(unique_ARG_count ~ Species, per_mag, function(x) c(sum = sum(x), median = median(x), max = max(x)))
species_summary$unique_ARG_calls <- tmp$unique_ARG_count[, "sum"]
species_summary$median_unique_ARGs_per_MAG <- tmp$unique_ARG_count[, "median"]
species_summary$max_unique_ARGs_per_MAG <- tmp$unique_ARG_count[, "max"]
species_summary <- species_summary[order(-species_summary$n_MAGs, species_summary$Species), ]
write.table(species_summary, file.path(outdir, "mag_arg_per_species_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

summary <- data.frame(metric = c("Retained HQ MAGs", "Species represented", "MAGs with >=1 classified ARG", "Classified ARG labels", "Resistance-associated candidates excluded from primary figures", "All ARG annotation labels", "Classified ARG annotation rows"),
                      value = c(nrow(bins), length(unique(bins$Species)), sum(per_mag$unique_ARG_count > 0), length(unique(classified_args$ARG)), length(unique(candidate_args$ARG)), length(unique(args_unique$ARG)), nrow(classified_args)))
write.table(summary, file.path(outdir, "mag_arg_summary_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

arg_prev <- aggregate(Bin ~ ARG + ARG_display + ARG_type + plot_group, classified_args, function(x) length(unique(x)))
names(arg_prev)[5] <- "n_MAGs"
arg_prev$prevalence_percent <- 100 * arg_prev$n_MAGs / nrow(bins)
arg_prev <- arg_prev[arg_prev$n_MAGs >= 4, ]
arg_prev <- arg_prev[order(arg_prev$prevalence_percent, arg_prev$ARG_display), ]
write.table(arg_prev, file.path(outdir, "arg_prevalence_at_least_4_MAGs_LRTI136.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

class_cols <- c("Beta-lactam"="#0072B2", "Multidrug efflux"="#D55E00", "Macrolide-lincosamide-streptogramin (MLS)"="#CC79A7", "Tetracycline"="#009E73", "Aminoglycoside"="#E69F00", "Other specified class"="#666666")
arg_prev$ARG_display <- factor(arg_prev$ARG_display, levels = arg_prev$ARG_display)
p_prev <- ggplot(arg_prev, aes(ARG_display, prevalence_percent, fill = plot_group)) + geom_col(width = .75) + coord_flip() +
  scale_fill_manual(values = class_cols, name = "Resistance annotation class") + scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, .04))) +
  labs(x = "Classified antimicrobial-resistance determinant", y = "Prevalence among 95 high-quality LRTI MAGs (%)") + theme_nature_wmgs(11) +
  guides(fill = guide_legend(ncol = 1)) +
  theme(legend.position = "right", legend.text = element_text(size = 8.5), axis.text.y = element_text(size = 9.5), plot.margin = margin(5.5, 5.5, 5.5, 68))
save_both(p_prev, "fig_MAG_ARG_prevalence_LRTI136", 10.5, max(8, .40 * nrow(arg_prev) + 2.5))

# Presence/absence landscape: include ARGs present in at least four MAGs and
# species represented by at least two MAGs, as in the previous landscape plot.
species_keep <- names(which(table(per_mag$Species) >= 2))
land <- merge(classified_args[classified_args$ARG %in% as.character(arg_prev$ARG) & classified_args$Species %in% species_keep, c("Bin", "Species", "ARG", "ARG_display")],
              per_mag[, c("Bin", "Species")], by = c("Bin", "Species"))
bin_order <- per_mag[per_mag$Species %in% species_keep, c("Bin", "Species")]
bin_order <- bin_order[order(bin_order$Species, bin_order$Bin), ]
land$Bin <- factor(land$Bin, levels = bin_order$Bin)
land$ARG_display <- factor(land$ARG_display, levels = rev(as.character(arg_prev$ARG_display)))
land$Species_label <- short_species(land$Species)
p_land <- ggplot(land, aes(Bin, ARG_display)) + geom_tile(fill = "#8C1D40", colour = "white", linewidth = .18) +
  facet_grid(. ~ Species_label, scales = "free_x", space = "free_x", switch = "x") +
  labs(x = "MAGs grouped by species", y = "Classified ARG present (detected in >=4 MAGs)") + theme_nature_wmgs(12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 10.5), strip.background = element_rect(fill = "#F2F4F7"), strip.placement = "outside", strip.text.x = element_text(face = "bold", size = 7.5, angle = 90, hjust = 0, vjust = .5), panel.spacing.x = grid::unit(.08, "lines"), panel.grid = element_blank(), plot.margin = margin(5.5, 5.5, 20, 100))
save_both(p_land, "fig_MAG_ARG_landscape_LRTI136", 12.4, max(8.5, .38 * nrow(arg_prev) + 2.5))

species_order <- species_summary$Species
per_mag$Species_label <- factor(short_species(per_mag$Species), levels = rev(short_species(species_order)))
per_mag$Genus <- genus_of(per_mag$Species)
p_count <- ggplot(per_mag, aes(unique_ARG_count, Species_label)) + geom_boxplot(outlier.shape = NA, fill = "white", colour = "black", width = .55) +
  geom_jitter(aes(colour = Genus), height = .13, width = 0, size = 1.7, alpha = .9) +
  scale_colour_manual(values = genus_colors, drop = FALSE, name = "Genus") + labs(x = "Unique ARGs per MAG", y = "Species") + theme_nature_wmgs() + theme(legend.position = "bottom")
save_both(p_count, "fig_MAG_unique_ARGs_per_species_LRTI136", 7.8, max(4.5, .33 * length(species_order) + 1.8))

p_quality <- ggplot(per_mag, aes(completeness, contamination, colour = unique_ARG_count)) + geom_point(size = 2.5, alpha = .85) +
  scale_colour_gradient(low = "#DBEAFE", high = "#1D4ED8", name = "Unique ARGs") + labs(x = "Completeness (%)", y = "Contamination (%)") + theme_nature_wmgs()
save_both(p_quality, "fig_MAG_quality_LRTI136", 6.4, 4.8)
message("Wrote 95-MAG LRTI136 tables and figures to: ", normalizePath(outdir))
