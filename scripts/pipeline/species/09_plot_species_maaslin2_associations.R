#!/usr/bin/env Rscript

# Plot MaAsLin2 significant_results.tsv coefficients as horizontal effect bars.
# If your MaAsLin2 transform is AST, coefficients are model effects on the
# arcsine-square-root-transformed abundance scale, not fold changes.
# Requires: ggplot2

defaults <- list(
  input = "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered_maaslin_hosp_Hosp_vs_Amb/significant_results.tsv",
  pdf = "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered_maaslin_hosp_Hosp_vs_Amb/sig_plot.pdf",
  png = "/path/to/metagenomics_pipelines/kraken2_reads_0.5/table_reads_confidence_0.5_relab_filtered_maaslin_hosp_Hosp_vs_Amb/sig_plot.png",
  title = "MaAsLin2 significant associations",
  left_label = "Amb",
  right_label = "Hosp",
  label_metadata = "hosp",
  q_threshold = NA,
  max_features = 40,
  x_min = NA,
  x_max = NA,
  width = 8.5,
  dpi = 300
)

parse_args <- function(defaults) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  if (length(args) == 0) {
    return(out)
  }
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || i == length(args)) {
      stop("Arguments must be supplied as --name value")
    }
    value <- args[i + 1]
    key <- gsub("-", "_", key)
    if (!key %in% names(out)) {
      stop(sprintf("Unknown argument: --%s", key))
    }
    out[[key]] <- value
    i <- i + 2
  }
  out$q_threshold <- suppressWarnings(as.numeric(out$q_threshold))
  out$max_features <- as.integer(out$max_features)
  out$x_min <- suppressWarnings(as.numeric(out$x_min))
  out$x_max <- suppressWarnings(as.numeric(out$x_max))
  out$width <- as.numeric(out$width)
  out$dpi <- as.integer(out$dpi)
  out
}

find_col <- function(df, candidates, required = TRUE) {
  names_lower <- tolower(names(df))
  for (candidate in candidates) {
    idx <- which(names_lower == tolower(candidate))
    if (length(idx) > 0) {
      return(names(df)[idx[1]])
    }
  }
  if (required) {
    stop("Missing required column. Tried: ", paste(candidates, collapse = ", "))
  }
  NULL
}

clean_feature <- function(x) {
  x <- as.character(x)
  x <- gsub("s__", "", x, fixed = TRUE)
  x <- gsub("g__", "", x, fixed = TRUE)
  x <- gsub("|", "; ", x, fixed = TRUE)
  x
}

format_q <- function(x) {
  q <- suppressWarnings(as.numeric(x))
  if (is.na(q)) {
    return("q=NA")
  }
  if (q < 0.001) {
    return(sprintf("q=%.1e", q))
  }
  sub("\\.?0+$", "", sprintf("q=%.3f", q))
}

args <- parse_args(defaults)

if (!file.exists(args$input)) {
  stop("Input file not found: ", args$input)
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("The R package 'ggplot2' is required. Install it with: install.packages('ggplot2')")
}

df <- read.delim(args$input, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
if (nrow(df) == 0) {
  stop("No rows found in input file: ", args$input)
}

feature_col <- find_col(df, c("feature"))
coef_col <- find_col(df, c("coef", "coefficient"))
q_col <- find_col(df, c("qval", "q_value", "q-value", "q"))
n_col <- find_col(df, c("N", "n"), required = FALSE)
n_not_zero_col <- find_col(
  df,
  c("N.not.0", "N.not.zero", "N_not_zero", "n_not_zero", "N.not.zero.all"),
  required = FALSE
)
metadata_col <- find_col(df, c("metadata"), required = FALSE)
value_col <- find_col(df, c("value"), required = FALSE)

df$coef_plot <- suppressWarnings(as.numeric(df[[coef_col]]))
df$q_plot <- suppressWarnings(as.numeric(df[[q_col]]))
df <- df[!is.na(df$coef_plot) & !is.na(df$q_plot), , drop = FALSE]

if (!is.na(args$q_threshold)) {
  df <- df[df$q_plot <= args$q_threshold, , drop = FALSE]
}
if (nrow(df) == 0) {
  stop("No rows remain after filtering.")
}

if (!is.null(metadata_col) && !is.null(value_col)) {
  df$panel <- paste(df[[metadata_col]], df[[value_col]], sep = " / ")
} else if (!is.null(metadata_col)) {
  df$panel <- df[[metadata_col]]
} else {
  df$panel <- args$title
}

df$feature_label <- clean_feature(df[[feature_col]])
n_label_col <- if (!is.null(n_not_zero_col)) n_not_zero_col else n_col
if (!is.null(n_label_col)) {
  n_values <- suppressWarnings(as.integer(round(as.numeric(df[[n_label_col]]))))
  df$n_label <- ifelse(is.na(n_values), "", paste0(", n=", n_values))
} else {
  df$n_label <- ""
}
df$q_label <- paste0(vapply(df$q_plot, format_q, character(1)), df$n_label)
df$direction <- ifelse(df$coef_plot >= 0, "Positive", "Negative")
df$metadata_plot <- if (!is.null(metadata_col)) as.character(df[[metadata_col]]) else ""

pieces <- split(df, df$panel)
pieces <- lapply(pieces, function(x) {
  x <- x[order(x$q_plot, -abs(x$coef_plot)), , drop = FALSE]
  if (!is.na(args$max_features) && args$max_features > 0 && nrow(x) > args$max_features) {
    x <- x[seq_len(args$max_features), , drop = FALSE]
  }
  x <- x[order(x$coef_plot), , drop = FALSE]
  x$y <- seq_len(nrow(x))
  x
})
plot_df <- do.call(rbind, pieces)
plot_df$panel <- factor(plot_df$panel, levels = names(pieces))

axis_df <- do.call(rbind, lapply(split(plot_df, plot_df$panel), function(x) {
  coef_min <- min(0, min(x$coef_plot, na.rm = TRUE))
  coef_max <- max(0, max(x$coef_plot, na.rm = TRUE))
  coef_range <- coef_max - coef_min
  if (coef_range == 0) {
    coef_range <- max(abs(coef_max), 0.01)
  }
  axis_pad <- coef_range * 0.45
  x_min <- ifelse(is.na(args$x_min), coef_min - axis_pad, args$x_min)
  x_max <- ifelse(is.na(args$x_max), coef_max + axis_pad, args$x_max)
  if (x_min >= 0) {
    x_min <- -axis_pad
  }
  if (x_max <= 0) {
    x_max <- axis_pad
  }
  data.frame(
    panel = x$panel[1],
    x_min = x_min,
    x_max = x_max,
    label_pad = (x_max - x_min) * 0.02,
    q_pad = (x_max - x_min) * 0.03,
    stringsAsFactors = FALSE
  )
}))
axis_df$panel <- factor(axis_df$panel, levels = levels(plot_df$panel))
plot_df <- merge(plot_df, axis_df, by = "panel", all.x = TRUE, sort = FALSE)
plot_df$panel <- factor(plot_df$panel, levels = levels(axis_df$panel))

plot_df$xmin <- pmin(0, plot_df$coef_plot)
plot_df$xmax <- pmax(0, plot_df$coef_plot)
plot_df$ymin <- plot_df$y - 0.29
plot_df$ymax <- plot_df$y + 0.29
plot_df$feature_y <- plot_df$y + 0.16
plot_df$q_y <- plot_df$y - 0.22
plot_df$feature_x <- ifelse(
  plot_df$coef_plot >= 0,
  plot_df$coef_plot + plot_df$label_pad,
  plot_df$coef_plot - plot_df$label_pad
)
plot_df$feature_hjust <- ifelse(plot_df$coef_plot >= 0, 0, 1)
plot_df$q_x <- ifelse(
  plot_df$coef_plot >= 0,
  plot_df$x_max - plot_df$q_pad,
  plot_df$x_min + plot_df$q_pad
)
plot_df$q_hjust <- ifelse(plot_df$coef_plot >= 0, 0, 1)

top_df <- aggregate(y ~ panel, plot_df, max)
top_df$y <- top_df$y + 0.75
top_df <- merge(top_df, axis_df, by = "panel", all.x = TRUE, sort = FALSE)
top_df$panel <- factor(top_df$panel, levels = levels(axis_df$panel))
top_df$show_direction_labels <- TRUE
if (!is.na(args$label_metadata) && nzchar(args$label_metadata) && !is.null(metadata_col)) {
  panel_metadata <- aggregate(metadata_plot ~ panel, plot_df, function(x) x[1])
  top_df <- merge(top_df, panel_metadata, by = "panel", all.x = TRUE, sort = FALSE)
  top_df$panel <- factor(top_df$panel, levels = levels(axis_df$panel))
  top_df$show_direction_labels <- tolower(top_df$metadata_plot) == tolower(args$label_metadata)
}
direction_df <- top_df[top_df$show_direction_labels, , drop = FALSE]
blank_df <- rbind(
  data.frame(panel = axis_df$panel, x = axis_df$x_min, y = 0),
  data.frame(panel = axis_df$panel, x = axis_df$x_max, y = 0)
)

height <- max(3.2, sum(tapply(plot_df$y, plot_df$panel, max) * 0.48 + 1.3))

p <- ggplot2::ggplot(plot_df) +
  ggplot2::geom_blank(
    data = blank_df,
    ggplot2::aes(x = x, y = y),
    inherit.aes = FALSE
  ) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, color = "#333333") +
  ggplot2::geom_rect(
    ggplot2::aes(
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
      fill = direction, color = direction
    ),
    linewidth = 0.35
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = feature_x, y = feature_y, label = feature_label, hjust = feature_hjust),
    size = 2.9,
    fontface = "italic"
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = q_x, y = q_y, label = q_label, hjust = q_hjust, color = direction),
    size = 2.35,
    alpha = 0.68
  ) +
  ggplot2::geom_segment(
    data = direction_df,
    ggplot2::aes(x = x_min, xend = 0, y = y, yend = y),
    inherit.aes = FALSE,
    color = "#6c8ebf",
    linewidth = 0.45
  ) +
  ggplot2::geom_segment(
    data = direction_df,
    ggplot2::aes(x = 0, xend = x_max, y = y, yend = y),
    inherit.aes = FALSE,
    color = "#d87469",
    linewidth = 0.45
  ) +
  ggplot2::geom_text(
    data = direction_df,
    ggplot2::aes(x = x_min / 2, y = y + 0.26, label = args$left_label),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  ggplot2::geom_text(
    data = direction_df,
    ggplot2::aes(x = x_max / 2, y = y + 0.26, label = args$right_label),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  ggplot2::facet_wrap(~ panel, ncol = 1, scales = "free") +
  ggplot2::scale_fill_manual(values = c(Negative = "#8ea0c7", Positive = "#ee9b8f")) +
  ggplot2::scale_color_manual(values = c(Negative = "#63779d", Positive = "#c96f64")) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.08))) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = c(0.45, 1.05))) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(title = args$title, x = "MaAsLin2 coefficient", y = NULL) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(hjust = 0.5, size = 12),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 10),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    axis.line.y = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_line(color = "#e6e6e6", linewidth = 0.25),
    legend.position = "none",
    plot.margin = ggplot2::margin(t = 8, r = 28, b = 8, l = 28)
  )

dir.create(dirname(args$pdf), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(args$png), showWarnings = FALSE, recursive = TRUE)

ggplot2::ggsave(args$pdf, p, width = args$width, height = height, limitsize = FALSE)
ggplot2::ggsave(args$png, p, width = args$width, height = height, dpi = args$dpi, limitsize = FALSE)

message("Wrote PDF: ", args$pdf)
message("Wrote PNG: ", args$png)
