#!/usr/bin/env Rscript

# Figure 5: both fixed effects from the same age-adjusted MaAsLin2 model.
suppressPackageStartupMessages({library(data.table); library(dplyr); library(ggplot2)})
root <- normalizePath(getwd())
source(file.path(root, "scripts/pipeline/common/nature_plot_style.R"))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("Missing value after ", flag)
  args[[i + 1]]
}
base <- get_arg("--results-dir", file.path(root, "results_LRTI136/species/maaslin2_age_hospitalization"))
suffix <- get_arg("--suffix", "")
outdir <- file.path(root, "results_LRTI136/final_manuscript_figures")

age <- fread(file.path(base, "age_adjusted_for_hospitalization/all_results.tsv"), data.table=FALSE) |>
  filter(metadata == "Age_days", qval <= 0.25) |>
  mutate(effect = "Age / Age", species = gsub("\\.", " ", feature))
hosp <- fread(file.path(base, "hospitalization_adjusted_for_age/all_results.tsv"), data.table=FALSE) |>
  filter(metadata == "Hospitalization", value == "Hospitalised", qval <= 0.25) |>
  mutate(effect = "Hospitalization / Hospitalised", species = gsub("\\.", " ", feature))
d <- bind_rows(age, hosp) |>
  mutate(direction = if_else(coef >= 0, "Positive", "Negative"),
         q_label = sprintf("q = %.3f", qval),
         effect = factor(effect, levels=c("Age / Age", "Hospitalization / Hospitalised"))) |>
  group_by(effect) |>
  mutate(label_pad = max(abs(coef), na.rm=TRUE) * 0.25,
         q_x = coef + if_else(coef >= 0, label_pad, -label_pad)) |>
  ungroup() |>
  group_by(effect) |>
  arrange(coef, .by_group=TRUE) |>
  mutate(species = factor(species, levels=unique(species))) |>
  ungroup()

fwrite(d, file.path(outdir, paste0("Figure_5_LRTI136_age_hospitalization_MaAsLin2", suffix, "_data.tsv")), sep="\t")
p <- ggplot(d, aes(coef, species, fill=direction)) +
  geom_vline(xintercept=0, linewidth=.35, colour="grey35") +
  geom_col(width=.68, colour="black", linewidth=.2) +
  geom_text(aes(x=q_x, label=q_label, hjust=if_else(coef >= 0, 0, 1)),
            size=2.8, colour="black") +
  facet_wrap(~effect, ncol=1, scales="free", strip.position="top") +
  scale_fill_manual(values=c(Positive="#E9968B", Negative="#8398C4")) +
  scale_x_continuous(expand=expansion(mult=c(.55,.4))) +
  coord_cartesian(clip="off") +
  labs(title="Fig. 5",
       subtitle="Age and hospitalization included as fixed effects; n = 136",
       x="MaAsLin2 coefficient", y=NULL) +
  theme_nature_wmgs(9) +
  theme(axis.text.y=element_text(face="italic", size=8),
        legend.position="none", strip.text=element_text(face="bold"),
        plot.margin=margin(5.5, 24, 5.5, 5.5))

stem <- file.path(outdir, paste0("Figure_5_LRTI136_age_hospitalization_MaAsLin2", suffix))
save_nature_wmgs(p, stem, 8.4, 6.8)
message("Wrote Figure 5 with ", nrow(age), " age associations and ", nrow(hosp), " hospitalization associations.")
