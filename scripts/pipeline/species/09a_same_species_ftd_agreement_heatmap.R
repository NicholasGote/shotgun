#!/usr/bin/env Rscript

# R implementation to avoid a Python-only dependency for local reproduction.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("scripts/pipeline/common/nature_plot_style.R")
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) stop("Missing required argument: ", flag); args[[i + 1]] }
abundance_file <- get_arg("--abundance"); metadata_file <- get_arg("--metadata"); outdir <- get_arg("--output-dir")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
clean_id <- function(x) sub("_1$", "", trimws(as.character(x)))
resolve_column <- function(x, requested) { hit <- names(x)[tolower(names(x)) == tolower(requested)]; if (!length(hit)) stop("FTD column missing: ", requested); hit[[1]] }

# Base read.csv preserves the barcode header row when the leading feature
# header is blank; fread otherwise renames sample columns to V2, V3, ... .
ab <- read.csv(abundance_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(ab) <- as.character(ab[[1]]); ab[[1]] <- NULL; colnames(ab) <- clean_id(colnames(ab)); ab <- ab[, !duplicated(colnames(ab)), drop = FALSE]
ab[] <- lapply(ab, function(z) suppressWarnings(as.numeric(z))); ab[is.na(ab)] <- 0; abundance <- as.data.frame(t(ab), check.names = FALSE)
meta <- fread(metadata_file, data.table = FALSE, check.names = FALSE); rownames(meta) <- clean_id(meta[[1]]); meta[[1]] <- NULL; meta <- meta[!duplicated(rownames(meta)), , drop = FALSE]
hosp <- if ("Hospitalization" %in% names(meta)) "Hospitalization" else "hosp"
meta <- meta[meta[[hosp]] %in% c("Ambulatory", "Hospitalised"), , drop = FALSE]
common <- intersect(rownames(abundance), rownames(meta)); if (length(common) != 136) stop("Expected 136 matched LRTI samples; found ", length(common))
abundance <- abundance[common, , drop = FALSE]; meta <- meta[common, , drop = FALSE]

pairs <- c("Moraxella catarrhalis"="M_catarrhalis", "Haemophilus influenzae"="H_influenzae_spp", "Streptococcus pneumoniae"="S_pneumoniae", "Staphylococcus aureus"="S_aureus", "Klebsiella pneumoniae"="k_pneumoniae")
thresholds <- c(0, 1e-4, 1e-3, 1e-2, 1e-1); threshold_labels <- c("Any detected reads", ">0.01%", ">0.1%", ">1%", ">10%")
rows <- list(); i <- 1
for (species in names(pairs)) {
  ftd <- resolve_column(meta, pairs[[species]])
  ftd_values <- trimws(as.character(meta[[ftd]])); keep <- ftd_values %in% c("Positive", "Negative")
  species_col <- names(abundance)[tolower(names(abundance)) == tolower(species)]
  if (!length(species_col)) stop("Species not found in abundance table: ", species)
  shotgun <- rowSums(abundance[keep, species_col, drop = FALSE]); ftd_binary <- as.integer(ftd_values[keep] == "Positive")
  for (j in seq_along(thresholds)) {
    rows[[i]] <- data.frame(species=species, ftd_target=pairs[[species]], threshold=thresholds[[j]], threshold_label=threshold_labels[[j]], agreement=mean((shotgun > thresholds[[j]]) == ftd_binary), n=length(ftd_binary), n_ftd_positive=sum(ftd_binary), stringsAsFactors=FALSE); i <- i + 1
  }
}
result <- do.call(rbind, rows); fwrite(result, file.path(outdir, "same_species_agreement_by_threshold.tsv"), sep="\t")
result$threshold_label <- factor(result$threshold_label, levels = threshold_labels); result$species <- factor(result$species, levels = rev(names(pairs)))
p <- ggplot(result, aes(threshold_label, species, fill=agreement)) + geom_tile(colour="white", linewidth=.55) + geom_text(aes(label=sprintf("%.2f", agreement)), size=3.1) + scale_fill_gradient(low="#F1F5F9", high="#1D4ED8", limits=c(0,1), name="Agreement") + labs(x="Shotgun relative-abundance threshold used to call a species present", y="Species measured by both shotgun sequencing and FTD qPCR") + theme_nature_wmgs() + theme(axis.text.x=element_text(angle=20, hjust=1), panel.grid=element_blank(), legend.position="right")
save_nature_wmgs(p, file.path(outdir, "same_species_agreement_heatmap"), width=8.2, height=4.8)
