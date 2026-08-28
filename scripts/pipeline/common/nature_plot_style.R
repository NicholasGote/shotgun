# Shared publication plotting rules for the final WMGS manuscript figures.
clinical_colors <- c(Ambulatory = "#D55E00", Hospitalised = "#0072B2")
age_colors <- c("0-6 months" = "#666666", "7-12 months" = "#009E73", ">12 months" = "#CC79A7",
                "0-6M" = "#666666", "7-12M" = "#009E73", ">12M" = "#CC79A7")
theme_nature_wmgs <- function(base_size = 10) {
  ggplot2::theme_classic(base_size = base_size, base_family = "sans") +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = .35, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = .35, colour = "black"),
      axis.text = ggplot2::element_text(colour = "black"),
      axis.title = ggplot2::element_text(colour = "black"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "grey25")
    )
}
save_nature_wmgs <- function(plot, stem, width, height) {
  # Base pdf is vector and works on macOS R installations without XQuartz/cairo.
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height, device = grDevices::pdf)
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = 600, bg = "white")
  grDevices::tiff(paste0(stem, ".tiff"), width = width, height = height, units = "in", res = 600)
  print(plot); grDevices::dev.off()
}
