#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Maaslin2))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- match(flag, args); if (is.na(i)) return(default); args[[i + 1]] }
root <- get_arg("--project-root", "/path/to/metagenomics_pipelines")
abundance_file <- get_arg("--abundance", file.path(root, "kraken2_reads_0.5", "table_reads_confidence_0.5_relab_filtered.csv"))
metadata_file <- get_arg("--metadata", file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv"))
output_dir <- get_arg("--output", file.path(root, "results", "maaslin2", "cross_taxon_age_adjusted"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

factors <- c("Rhinovirus", "RSV_A_B", "Cytomegalovirus", "Pneumocystis_jirovecii",
             "M_catarrhalis", "H_influenzae_spp", "S_pneumoniae", "S_aureus", "k_pneumoniae")
same_species <- c(M_catarrhalis="Moraxella catarrhalis", H_influenzae_spp="Haemophilus influenzae",
                  S_pneumoniae="Streptococcus pneumoniae", S_aureus="Staphylococcus aureus",
                  k_pneumoniae="Klebsiella pneumoniae", Pneumocystis_jirovecii="Pneumocystis jirovecii")
clean_id <- function(x) sub("_1$", "", trimws(as.character(x)))
ab <- read.csv(abundance_file, check.names=FALSE, stringsAsFactors=FALSE)
rownames(ab) <- make.unique(as.character(ab[[1]])); ab[[1]] <- NULL
ab <- ab[,colnames(ab)!="125517_2",drop=FALSE]; colnames(ab)<-clean_id(colnames(ab)); ab<-ab[,!duplicated(colnames(ab)),drop=FALSE]
ab[] <- lapply(ab,function(x)suppressWarnings(as.numeric(x))); ab[is.na(ab)]<-0
meta <- read.csv(metadata_file,check.names=FALSE,stringsAsFactors=FALSE); meta[[1]]<-clean_id(meta[[1]]); meta<-meta[!duplicated(meta[[1]]),]; rownames(meta)<-meta[[1]]
hosp <- if("Hospitalization" %in% names(meta)) "Hospitalization" else "hosp"
age <- if("Age_days" %in% names(meta)) "Age_days" else "age_at_spec_coll_days"
meta <- meta[meta[[hosp]] %in% c("Ambulatory","Hospitalised"),,drop=FALSE]
common <- intersect(colnames(ab),rownames(meta)); if(length(common)!=136) stop("Expected 136 matched LRTI samples; found ",length(common))
features <- as.data.frame(t(ab[,common,drop=FALSE]),check.names=FALSE); meta<-meta[common,,drop=FALSE]
resolve_column <- function(requested) {
  hit <- names(meta)[tolower(names(meta)) == tolower(requested)]
  if (length(hit)) hit[[1]] else NA_character_
}
all <- list()
for(fac in factors){
  source_column <- resolve_column(fac)
  if(is.na(source_column)){ warning("Skipping missing FTD factor: ",fac); next }
  md <- data.frame(FTD=meta[[source_column]], Age_days=suppressWarnings(as.numeric(meta[[age]])), row.names=common)
  md$FTD <- factor(md$FTD,levels=c("Negative","Positive")); keep<-complete.cases(md); md<-droplevels(md[keep,,drop=FALSE]); ft<-features[rownames(md),,drop=FALSE]
  out<-file.path(output_dir,fac); Maaslin2(ft,md,output=out,fixed_effects=c("FTD","Age_days"),normalization="NONE",transform="AST",analysis_method="LM",correction="BH",standardize=FALSE,plot_heatmap=FALSE,plot_scatter=FALSE,max_significance=.25)
  res<-read.delim(file.path(out,"all_results.tsv"),check.names=FALSE); res<-res[res$metadata=="FTD",,drop=FALSE]
  # Remove the matched organism: this figure reports cross-taxon associations only.
  if(fac %in% names(same_species)) res<-res[tolower(gsub("[._]"," ",res$feature))!=tolower(same_species[[fac]]),,drop=FALSE]
  res$FTD_target<-fac; res$n_model<-nrow(md); all[[fac]]<-res
}
if(!length(all)) stop("No cross-taxon model ran.")
result<-do.call(rbind,all); write.table(result,file.path(output_dir,"cross_taxon_all_results.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(result[result$qval<.25,,drop=FALSE],file.path(output_dir,"cross_taxon_q_lt_0.25.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
