#!/usr/bin/env Rscript

# Audit differences between the legacy Figure 5 MaAsLin2 output and the LRTI136 rerun.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args); if (is.na(i)) return(default)
  if (i == length(args)) stop("Missing value after ", flag)
  args[[i + 1]]
}
root <- get_arg("--project-root", "/path/to/metagenomics_pipelines")
old_file <- get_arg("--old", file.path(root, "maaslin2", "all_results.tsv"))
new_file <- get_arg("--new", file.path(root, "results_LRTI136", "species", "maaslin2_age_hospitalization", "hospitalization_adjusted_for_age", "all_results.tsv"))
outdir <- get_arg("--output", file.path(root, "results_LRTI136", "species", "maaslin2_version_comparison"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_results <- function(path, label) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("feature", "metadata", "coef", "qval")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(label, " result lacks columns: ", paste(missing, collapse = ", "))
  x$feature <- as.character(x$feature)
  x$metadata <- as.character(x$metadata)
  x$coef <- suppressWarnings(as.numeric(x$coef))
  x$qval <- suppressWarnings(as.numeric(x$qval))
  x
}

old <- read_results(old_file, "Legacy")
new <- read_results(new_file, "LRTI136")
old_hosp <- old[grepl("Hospital|hosp", old$metadata, ignore.case = TRUE), , drop = FALSE]
new_hosp <- new[grepl("^Hospitalization", new$metadata), , drop = FALSE]
summary <- data.frame(
  result_set = c("legacy", "LRTI136"),
  source_file = c(normalizePath(old_file), normalizePath(new_file)),
  n_rows = c(nrow(old_hosp), nrow(new_hosp)),
  n_features = c(length(unique(old_hosp$feature)), length(unique(new_hosp$feature))),
  n_q_lt_0.25 = c(sum(old_hosp$qval < .25, na.rm = TRUE), sum(new_hosp$qval < .25, na.rm = TRUE)),
  n_q_lt_0.05 = c(sum(old_hosp$qval < .05, na.rm = TRUE), sum(new_hosp$qval < .05, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
write.table(summary, file.path(outdir, "maaslin2_version_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

old_effect <- old_hosp[, c("feature", "metadata", "coef", "qval")]
new_effect <- new_hosp[, c("feature", "metadata", "coef", "qval")]
names(old_effect)[3:4] <- c("legacy_coef", "legacy_qval")
names(new_effect)[3:4] <- c("LRTI136_coef", "LRTI136_qval")
comparison <- merge(old_effect, new_effect, by = "feature", all = TRUE, suffixes = c("_legacy", "_LRTI136"))
comparison$coefficient_direction_agrees <- sign(comparison$legacy_coef) == sign(comparison$LRTI136_coef)
write.table(comparison, file.path(outdir, "hospitalization_effect_comparison.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

writeLines(c(
  "Interpret this audit before describing differences in Figure 5.",
  "The LRTI136 rerun uses only Ambulatory and Hospitalised children (n=136),",
  "Ambulatory as reference, age adjustment, AST transformation, and BH correction.",
  "The legacy result may differ in population, reference level, transformation, metadata version, and feature filtering;",
  "these fields must be checked against its original run log before drawing a biological conclusion."
), file.path(outdir, "interpretation_notes.txt"))
