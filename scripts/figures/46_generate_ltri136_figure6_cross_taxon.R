#!/usr/bin/env Rscript

# Regenerate Figure 6B from age-adjusted, cross-taxon-only MaAsLin2 results.
suppressPackageStartupMessages({library(data.table); library(dplyr); library(ggplot2)})
root <- normalizePath(getwd())
source(file.path(root, "metagenomics_pipelines_publication/scripts/pipeline/common/nature_plot_style.R"))
result_file <- file.path(root, "metagenomics_pipelines_publication/results_LRTI136/species/cross_taxon_age_adjusted/cross_taxon_q_lt_0.25.tsv")
palette_file <- file.path(root, "metagenomics_pipelines_publication/results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv")
outdir <- file.path(root, "metagenomics_pipelines_publication/results_LRTI136/final_manuscript_figures")

cross <- fread(result_file, data.table=FALSE)
same_species <- c(
  M_catarrhalis="Moraxella catarrhalis", H_influenzae_spp="Haemophilus influenzae",
  S_pneumoniae="Streptococcus pneumoniae", S_aureus="Staphylococcus aureus",
  k_pneumoniae="Klebsiella pneumoniae", Pneumocystis_jirovecii="Pneumocystis jirovecii",
  Cytomegalovirus="Cytomegalovirus humanbeta5"
)
normalise_taxon <- function(x) tolower(gsub("[._]", " ", trimws(x)))
for (target in names(same_species)) {
  leaked <- cross$FTD_target == target & normalise_taxon(cross$feature) == normalise_taxon(same_species[[target]])
  if (any(leaked)) stop("Same-species association remains for FTD target: ", target)
}

cross <- cross |>
  mutate(species = gsub("\\.", " ", feature),
         species_short = vapply(species, function(x) {
           parts <- strsplit(x, " ")[[1]]
           if (length(parts) < 2) return(parts[1])
           paste0(substr(parts[1],1,1), ". ", paste(parts[-1],collapse=" "))
         }, character(1)),
         target = gsub("_", " ", FTD_target),
         direction = if_else(coef >= 0, "Positive", "Negative")) |>
  arrange(FTD_target, qval, desc(abs(coef))) |>
  mutate(species_short = factor(species_short, levels=rev(unique(species_short))),
         target = factor(target, levels=unique(target)))

palette <- fread(palette_file, data.table=FALSE)
species_colors <- setNames(palette$species_color, gsub("\\.", " ", palette$species))
unknown <- setdiff(unique(cross$species), names(species_colors))
if (length(unknown)) stop("Species missing from shared palette: ", paste(unknown, collapse=", "))
fwrite(cross, file.path(outdir, "Figure_6_LRTI136_cross_taxon_age_adjusted_data.tsv"), sep="\t")
p <- ggplot(cross, aes(target, species_short)) +
  geom_point(aes(size=-log10(qval), fill=species), shape=21, colour="black", stroke=.25) +
  scale_fill_manual(values=species_colors, guide="none") +
  scale_size_continuous(name=expression(-log[10](q))) +
  labs(x="FTD target", y="Metagenomic species",
       caption="Age-adjusted MaAsLin2 models; only cross-taxon associations shown (n = 90 per model; q < 0.25).") +
  theme_nature_wmgs(10) +
  theme(axis.text.y=element_text(face="italic"), axis.text.x=element_text(angle=35,hjust=1),
        panel.grid.major=element_line(colour="grey92",linewidth=.25), plot.caption=element_text(hjust=0))
save_nature_wmgs(p, file.path(outdir,"Figure_6_LRTI136_cross_taxon_age_adjusted"), 9.4, 7.0)
message("Figure 6B regenerated from ", nrow(cross), " cross-taxon associations.")
