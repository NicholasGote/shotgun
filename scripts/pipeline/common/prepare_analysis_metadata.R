#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args); if (is.na(i)) return(default)
  if (i == length(args)) stop("Missing value after ", flag)
  args[[i + 1]]
}
root <- get_arg("--project-root", "/path/to/metagenomics_pipelines")
input <- get_arg("--input", file.path(root, "inputs_adv_ana", "JCVI_Metadata_CapeTown_shipment2_FTD_results.csv"))
output <- get_arg("--output", file.path(root, "inputs_adv_ana", "analysis_metadata_corrected.csv"))
audit_file <- get_arg("--audit", file.path(root, "results", "qc", "analysis_metadata_audit.tsv"))

x <- read.csv(input, check.names = FALSE, stringsAsFactors = FALSE)
# Some source CSVs have a blank first-column header; always treat column 1 as
# the barcode field rather than indexing it by name.
x[[1]] <- trimws(as.character(x[[1]]))
pick <- function(candidates, required = TRUE) {
  hit <- candidates[candidates %in% colnames(x)]
  if (!length(hit) && required) stop("Missing column; expected one of: ", paste(candidates, collapse = ", "))
  if (length(hit)) hit[[1]] else NA_character_
}

hosp <- pick(c("Hospitalization", "hosp"))
ses <- pick(c("SES_quartile", "sesquartile"))
bw <- pick(c("Birth_weight_grams", "birth_weight", "birth_weight(grams)", "weight_birth"))
waz <- pick(c("WAZ_birth", "zbirth_weight", "waz_birth"))
preterm <- pick(c("Preterm_birth", "preterm_birth", "preterm", "preterm_delivery"), required = FALSE)
gest_days <- pick(c("gestation_delivery_days", "gestational_age_days"), required = FALSE)

# Corrections supplied by Lesley/analysis on 25 June 2026.
corrections <- data.frame(
  sample_id = c("136363", "519825"),
  birth_weight = c(4000, 3060),
  waz_birth = c(1.26, -0.60),
  ses_quartile = c("low-mod SES", "lowest SES"),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(corrections))) {
  hit <- x[[1]] == corrections$sample_id[i]
  if (!any(hit)) stop("Correction barcode absent from metadata: ", corrections$sample_id[i])
  x[hit, bw] <- corrections$birth_weight[i]
  x[hit, waz] <- corrections$waz_birth[i]
  x[hit, ses] <- corrections$ses_quartile[i]
}

if (is.na(preterm)) {
  if (is.na(gest_days)) stop("Preterm birth is absent and cannot be derived without gestational age in days.")
  # Preterm birth: delivery before 37 completed weeks (< 259 days).
  x$Preterm_birth <- ifelse(as.numeric(x[[gest_days]]) < 259, "Yes", "No")
  preterm <- "Preterm_birth"
}

# Add canonical names while preserving every original metadata field and FTD result.
x$Hospitalization <- x[[hosp]]
x$Preterm_birth <- x[[preterm]]
x$SES_quartile <- x[[ses]]
x$Birth_weight_grams <- x[[bw]]
x$WAZ_birth <- x[[waz]]

is_unknown <- function(v) is.na(v) | tolower(trimws(as.character(v))) %in% c("", "unknown", "unk", "na", "n/a", "missing")
lrt <- x$Hospitalization %in% c("Ambulatory", "Hospitalised")
required <- c("Preterm_birth", "SES_quartile", "Birth_weight_grams", "WAZ_birth")
audit <- do.call(rbind, lapply(required, function(v) data.frame(
  variable = v,
  n_unknown_all = sum(is_unknown(x[[v]])),
  n_unknown_LRTI = sum(is_unknown(x[[v]]) & lrt),
  stringsAsFactors = FALSE
)))
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(audit_file), recursive = TRUE, showWarnings = FALSE)
write.csv(x, output, row.names = FALSE, quote = TRUE)
write.table(audit, audit_file, sep = "\t", row.names = FALSE, quote = FALSE)
if (any(audit$n_unknown_LRTI > 0)) stop("Corrected metadata written, but unknown LRTI values remain. See: ", audit_file)
message("Corrected metadata written: ", output)
