# Shared readers and checks for the manuscript's final LRTI136 analysis set.

parse_ltri_args <- function(default_root = "/path/to/metagenomics_pipelines") {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NULL) {
    i <- match(flag, args)
    if (is.na(i)) return(default)
    if (i == length(args)) stop("Missing value after ", flag)
    args[[i + 1]]
  }
  list(
    root = get_arg("--project-root", default_root),
    input = get_arg("--input"),
    metadata = get_arg("--metadata"),
    output = get_arg("--output")
  )
}

clean_ltri_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("_Abundance$", "", x)
  x <- sub("^X(?=\\d)", "", x, perl = TRUE)
  x
}

read_ltri_metadata <- function(path) {
  meta <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  meta[[1]] <- clean_ltri_id(meta[[1]])
  meta <- meta[!duplicated(meta[[1]]), , drop = FALSE]
  rownames(meta) <- meta[[1]]
  # Barcode is retained as the row name; remove the source column because the
  # original JCVI file has a blank header and model.frame cannot use it.
  meta[[1]] <- NULL
  hosp_col <- c("Hospitalization", "hosp")
  hosp_col <- hosp_col[hosp_col %in% colnames(meta)]
  age_col <- c("Age_days", "Age", "age_at_spec_coll_days")
  age_col <- age_col[age_col %in% colnames(meta)]
  if (!length(hosp_col) || !length(age_col)) stop("Metadata requires hospitalization and age columns.")
  meta$Hospitalization <- factor(trimws(as.character(meta[[hosp_col[[1]]]])),
                                 levels = c("Ambulatory", "Hospitalised"))
  meta$Age_days <- suppressWarnings(as.numeric(meta[[age_col[[1]]]]))
  meta <- meta[!is.na(meta$Hospitalization), , drop = FALSE]
  if (nrow(meta) != 136) stop("Expected 136 LRTI metadata rows; found ", nrow(meta), ".")
  meta
}

read_ltri_feature_table <- function(path, sep = "\t") {
  x <- if (identical(sep, ",")) read.csv(path, check.names = FALSE, stringsAsFactors = FALSE) else
    read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(x) < 2) stop("Feature table must have one feature column and sample columns.")
  rownames(x) <- make.unique(as.character(x[[1]]))
  x[[1]] <- NULL
  raw_ids <- clean_ltri_id(colnames(x))
  # The duplicate 125517 libraries are deliberately excluded; do not collapse them.
  keep <- !grepl("^125517(_[12])?$", raw_ids) & !duplicated(raw_ids)
  x <- x[, keep, drop = FALSE]
  colnames(x) <- raw_ids[keep]
  x[] <- lapply(x, function(z) suppressWarnings(as.numeric(z)))
  x[is.na(x)] <- 0
  x
}

match_ltri_features <- function(features, metadata) {
  common <- intersect(colnames(features), rownames(metadata))
  if (length(common) != 136) {
    stop("Expected exactly 136 matched LRTI samples, found ", length(common), ".")
  }
  list(features = features[, common, drop = FALSE], metadata = metadata[common, , drop = FALSE])
}

write_ltri_audit <- function(metadata, output_file, analysis_name) {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  audit <- data.frame(
    sample_id = rownames(metadata),
    hospitalization = as.character(metadata$Hospitalization),
    age_days = metadata$Age_days,
    analysis = analysis_name,
    stringsAsFactors = FALSE
  )
  write.table(audit, output_file, sep = "\t", row.names = FALSE, quote = FALSE)
}
