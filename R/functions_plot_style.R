# =============================================================================
# R/functions_plot_style.R  —  shared ggplot theme for Dashboard + Analysis
#   plots, driven by config/plot_style.yaml (font size, bold titles/axes).
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(yaml)
})

load_plot_style <- function(path = "config/plot_style.yaml") {
  yaml::read_yaml(path)
}

# Shared PNG export settings for ggplot, base graphics and grid graphics.
# Dimensions are inches: increasing DPI increases actual pixel dimensions
# while retaining the physical layout and readable text sizes.
plot_export_settings <- function(style = NULL) {
  if (is.null(style)) style <- load_plot_style()
  cfg <- style$export
  dpi <- if (is.null(cfg$dpi)) 600 else cfg$dpi
  if (!is.numeric(dpi) || length(dpi) != 1L ||
      !is.finite(dpi) || dpi <= 0)
    stop("plot_style export.dpi must be one positive number.", call. = FALSE)
  background <- if (is.null(cfg$background)) "white" else cfg$background
  list(dpi = dpi, background = background)
}

.check_png_export <- function(filename, width, height) {
  if (!grepl("\\.png$", filename, ignore.case = TRUE))
    stop("Plot exports must use a .png filename.", call. = FALSE)
  if (length(width) != 1L || length(height) != 1L ||
      !is.finite(width) || !is.finite(height) || width <= 0 || height <= 0)
    stop("Plot width and height must be positive inches.", call. = FALSE)
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
}

save_plot_png <- function(filename, plot, width, height, ..., style = NULL) {
  settings <- plot_export_settings(style)
  .check_png_export(filename, width, height)
  device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggplot2::ggsave(filename, plot, width = width, height = height,
                  units = "in", dpi = settings$dpi, bg = settings$background,
                  device = device, ...)
  invisible(filename)
}

# Evaluate the drawing callback on a fresh PNG device. Close only our device,
# including on errors, so a failed plot never closes the user's other plots.
save_base_plot_png <- function(filename, draw, width, height, style = NULL) {
  settings <- plot_export_settings(style)
  .check_png_export(filename, width, height)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename, width = width, height = height, units = "in",
                   res = settings$dpi, background = settings$background)
  } else {
    args <- list(filename = filename, width = width, height = height,
                  units = "in", res = settings$dpi, bg = settings$background)
    # "cairo" retains PNG resolution metadata; "cairo-png" omits it on
    # some R builds even though it renders the requested pixel dimensions.
    if (isTRUE(capabilities("cairo"))) args$type <- "cairo"
    do.call(grDevices::png, args)
  }
  device <- grDevices::dev.cur()
  on.exit({
    if (device %in% grDevices::dev.list()) grDevices::dev.off(device)
  }, add = TRUE)
  draw()
  invisible(filename)
}

# Global time (Waktu) colour palette, keyed off the FULL possible timepoint
# range (TIMEPOINTS_ALL = T0..T4, from functions_counts.R) rather than
# whichever levels happen to be present in one specific plot's subset --
# so T0/T1/etc. always map to the SAME colour everywhere in the pipeline
# (Dashboard PCoA, dendrograms, Goal B/D beta plots, any time-coloured
# alpha plot), instead of each plot independently re-deriving a viridis
# scale over just its own observed levels.
waktu_palette <- function() {
  stats::setNames(viridisLite::viridis(length(TIMEPOINTS_ALL)), TIMEPOINTS_ALL)
}

gold_plot_theme <- function(style = load_plot_style()) {
  bs <- style$base_size %||% 14
  face_title <- if (isTRUE(style$bold_titles)) "bold" else "plain"
  face_axis  <- if (isTRUE(style$bold_axis_text)) "bold" else "plain"

  ggplot2::theme_bw(base_size = bs) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = face_title),
      plot.subtitle = ggplot2::element_text(face = face_title, colour = "grey35"),
      axis.title    = ggplot2::element_text(face = face_axis),
      axis.text     = ggplot2::element_text(face = face_axis),
      strip.text    = ggplot2::element_text(face = face_axis),
      legend.title  = ggplot2::element_text(face = face_axis),
      legend.text   = ggplot2::element_text(face = face_axis))
}
