#!/usr/bin/env Rscript

# Lightweight local rendering of the final 95-MAG phylogeny for the manuscript
# figure bundle. The full iTOL annotation package remains the final export route.
suppressPackageStartupMessages({ library(ape); library(data.table) })
root <- normalizePath(getwd())
tree <- read.tree(file.path(root, "results_LRTI136/mag/phylogeny/Figure_7_tree_LRTI136.treefile"))
args <- fread(file.path(root, "results_LRTI136/mag/tables/bin_ARG_species_summary_LRTI136.csv"), data.table = FALSE)
args <- args[trimws(args$ARG_type) != "unclassified", , drop = FALSE]
pal <- fread(file.path(root, "results_LRTI136/figures/genus_species_color_map_fig1_fig3_fig7.csv"), data.table = FALSE)
out <- file.path(root, "results_LRTI136/final_manuscript_figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

arg_n <- table(unique(args[c("Bin", "ARG")])$Bin)
species <- setNames(args$Species[match(tree$tip.label, args$Bin)], tree$tip.label)
genus <- sub(" .*", "", species)
genus_palette <- setNames(pal$genus_color[!duplicated(pal$genus)], pal$genus[!duplicated(pal$genus)])
genus_palette <- genus_palette[sort(intersect(names(genus_palette), unique(genus)))]
tip_col <- unname(genus_palette[genus]); tip_col[is.na(tip_col)] <- "grey70"
tip_arg <- as.numeric(arg_n[tree$tip.label]); tip_arg[is.na(tip_arg)] <- 0

draw_tree <- function() {
  par(mar = c(0.5, 0.5, 0.5, 0.5), family = "sans", xpd = NA)
  plot(tree, type = "fan", show.tip.label = FALSE, no.margin = TRUE,
       edge.color = "grey45", edge.width = 0.35, cex = 0.3)
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  x <- lp$xx[seq_along(tree$tip.label)]; y <- lp$yy[seq_along(tree$tip.label)]
  radius <- sqrt(x^2 + y^2); scale <- ifelse(radius == 0, 1, 1.045 / radius)
  points(x * scale, y * scale, pch = 21, bg = tip_col, col = "white", cex = 1.05)
  arg_scale <- ifelse(tip_arg == 0, 0.25, 0.45 + 0.12 * sqrt(tip_arg))
  points(x * scale * 1.045, y * scale * 1.045, pch = 16, col = "#1F78B4", cex = arg_scale)
  legend("topleft", legend = names(genus_palette), pch = 21, pt.bg = unname(genus_palette),
         col = "grey30", pt.cex = 1, cex = 0.56, bty = "n", title = "Genus", ncol = 2)
  legend("bottomleft", legend = c("MAG tip", "Unique ARG count"), pch = c(21, 16),
         pt.bg = c("grey70", "#1F78B4"), col = c("grey30", "#1F78B4"), cex = 0.65, bty = "n")
}
pdf(file.path(out, "Figure_7_LRTI136_MAG_phylogeny.pdf"), width = 8.5, height = 8.5); draw_tree(); dev.off()
png(file.path(out, "Figure_7_LRTI136_MAG_phylogeny.png"), width = 5100, height = 5100, res = 600); draw_tree(); dev.off()
tiff(file.path(out, "Figure_7_LRTI136_MAG_phylogeny.tiff"), width = 8.5, height = 8.5, units = "in", res = 600); draw_tree(); dev.off()
message("Rendered 95-tip Figure 7 tree")
