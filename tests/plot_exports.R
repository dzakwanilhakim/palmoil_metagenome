# Run from the project root with the project's R library available:
# Rscript tests/plot_exports.R
# Uses synthetic data and a temporary directory; never runs targets::tar_make().
source("R/functions_plot_style.R")
source("R/functions_counts.R")
source("R/functions_microbes.R")
source("R/functions_relabund.R")
source("R/functions_gold_beta.R")
source("R/functions_network.R")

test_plot_exports <- function() {
  out <- tempfile("palmoil-plot-exports-")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  cfg <- load_plot_style()
  stopifnot(plot_export_settings(cfg)$dpi == cfg$export$dpi)
  stopifnot(plot_export_settings(list())$dpi == 600)
  for (bad in list(0, -1, NA_real_, Inf, "600", c(300, 600))) {
    err <- try(plot_export_settings(list(export = list(dpi = bad))), silent = TRUE)
    stopifnot(inherits(err, "try-error"))
  }

  check_png <- function(path, width, height, dpi) {
    img <- png::readPNG(path, info = TRUE)
    # Devices may round a fractional-inch canvas down by one pixel.
    stopifnot(all(abs(as.numeric(dim(img)[2:1]) - round(c(width, height))) <= 1))
    actual_dpi <- attr(img, "info")$dpi
    stopifnot(length(actual_dpi) == 2L, all(abs(actual_dpi - dpi) < 0.1))
    # Detect blank exports, including silent grid objects never drawn.
    stopifnot(diff(range(img[, , 1:3])) > 0.1)
  }

  dpi <- cfg$export$dpi
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
  path <- file.path(out, "ggplot.png")
  save_plot_png(path, p, width = 3, height = 2)
  check_png(path, 3 * dpi, 2 * dpi, dpi)

  # Exercise the base-R/Cairo fallback used if optional ragg is unavailable.
  fallback <- save_base_plot_png
  fallback_env <- new.env(parent = environment(fallback))
  fallback_env$requireNamespace <- function(...) FALSE
  environment(fallback) <- fallback_env
  path <- file.path(out, "base_fallback.png")
  fallback(path, width = 3, height = 2,
           draw = function() graphics::plot(1:4, 4:1))
  check_png(path, 3 * dpi, 2 * dpi, dpi)

  # Increasing DPI must increase pixels, not just change metadata.
  custom <- cfg
  custom$export$dpi <- 300
  path <- file.path(out, "custom.png")
  save_plot_png(path, p, width = 3, height = 2, style = custom)
  check_png(path, 900, 600, 300)

  path <- file.path(out, "base.png")
  save_base_plot_png(path, width = 3, height = 2,
                     draw = function() graphics::plot(1:4, 4:1))
  check_png(path, 3 * dpi, 2 * dpi, dpi)
  path <- file.path(out, "grid.png")
  save_base_plot_png(path, width = 3, height = 2, draw = function() {
    grid::grid.newpage()
    grid::grid.draw(grid::textGrob("Synthetic grid plot"))
  })
  check_png(path, 3 * dpi, 2 * dpi, dpi)

  # Preserve the caller's graphics device if drawing fails.
  path <- file.path(out, "parent.png")
  grDevices::png(path, width = 100, height = 100)
  parent <- grDevices::dev.cur()
  err <- try(save_base_plot_png(file.path(out, "failed.png"),
    width = 3, height = 2, draw = function() stop("synthetic drawing failure")),
    silent = TRUE)
  stopifnot(inherits(err, "try-error"), grDevices::dev.cur() == parent)
  grDevices::dev.off(parent)

  # Verify actual chart and table consumers inherit the configured resolution.
  bars <- expand.grid(fertilizer = c("PH1", "PH2"), timepoint = c("T0", "T1"),
                       taxon = c("Genus A", "Genus B"))
  bars$mean_rel <- 0.5
  path <- file.path(out, "stackbar.png")
  plot_stacked_bar(bars, "genus", "Synthetic composition", path)
  check_png(path, 7 * dpi, 6 * dpi, dpi)
  path <- file.path(out, "counts.png")
  render_count_png(data.frame(fertilizer = c("PH1", "PH2"),
                              T0 = c(2, 3), T1 = c(3, 2), T2 = c(2, 2),
                              T3 = c(3, 3), T4 = c(0, 0)),
                   "Synthetic counts", "Test", path, style = custom)
  check_png(path, 4.5 * 300, 2.3 * 300, 300)

  mat <- matrix(c(20, 5, 1, 2, 10, 9, 5, 2, 15), nrow = 3,
                 dimnames = list(c("sample1", "sample2", "sample3"), LETTERS[1:3]))
  meta <- data.frame(`Sample alias` = rownames(mat), `Nama Sampel` = rownames(mat),
                      stage = "TM", waktu = c("T0", "T1", "T2"), check.names = FALSE)
  path <- plot_beta_dendrogram(mat, meta, "16S", "TM", cfg, out_dir = out)
  check_png(path, 1400 / 150 * dpi, 1000 / 150 * dpi, dpi)
  graph <- igraph::make_ring(4)
  igraph::V(graph)$name <- letters[1:4]
  igraph::E(graph)$r <- c(0.7, -0.6, 0.8, -0.9)
  path <- file.path(out, "network_heatmap.png")
  stopifnot(!is.na(plot_corr_heatmap(graph, "Synthetic correlations", path)))
  check_png(path, 800 / 130 * dpi, 700 / 130 * dpi, dpi)

  stopifnot(length(list.files(out, pattern = "[.](pdf|jpg|jpeg)$")) == 0L)
  message("PNG export tests passed: pixel sizes, DPI, drawing, and device cleanup.")
}

test_plot_exports()
