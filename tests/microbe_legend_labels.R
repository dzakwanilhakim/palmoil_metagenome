# Synthetic checks only; no pipeline or data analysis is executed.
source("R/functions_microbes.R")
source("R/functions_relabund.R")

microbes <- load_microbes_mapping()
check_labels <- function(taxa, rank, expected) {
  labels <- stackbar_microbe_labels(taxa, rank, microbes)
  stopifnot(identical(names(labels), taxa), identical(unname(labels), expected))
}

check_labels(c("Azotobacter", "Bacillus", "Aspergillus", "Paenibacillus", "Other", "Unknown"),
  "genus", c("Azotobacter (PH1, PH3, PH5)", "Bacillus (PH1, PH4, PH5)",
              "Aspergillus (PH2, PH3)", "Paenibacillus (PH2)", "Other", "Unknown"))
check_labels(c("Aspergillus niger", "Aspergillus flavus", "Azotobacter vinelandii",
                "Azotobacter chroococcum", "Bacillus subtilis", "Bacillus cereus",
                "Paenibacillus polymyxa", "Paenibacillus larvae", "Unknown"),
  "species", c("Aspergillus niger (PH2, PH3)", "Aspergillus flavus",
                "Azotobacter vinelandii (PH1, PH3, PH5)",
                "Azotobacter chroococcum (PH1, PH3, PH5)",
                "Bacillus subtilis (PH1, PH4, PH5)", "Bacillus cereus (PH1, PH5)",
                "Paenibacillus polymyxa (PH2)", "Paenibacillus larvae", "Unknown"))
check_labels(c("s__Aspergillus_niger", "  azotobacter   vinelandii  ", "Azotobacteria test"),
  "species", c("s__Aspergillus_niger (PH2, PH3)",
                "  azotobacter   vinelandii   (PH1, PH3, PH5)", "Azotobacteria test"))
check_labels(c("Bacillus", "Other"), "phylum", c("Bacillus", "Other"))
check_labels("Azotobacter sp.", "species", "Azotobacter sp. (PH1, PH3, PH5)")
stopifnot(length(stackbar_microbe_labels(character(), "genus", microbes)) == 0L)

# PH codes are normalized and sorted numerically, with duplicates removed.
path <- tempfile(fileext = ".yaml")
writeLines(c("Genus:", "  Bacillus: [PH10, PH02, PH2]",
             "Species:", "  Bacillus sp: [PH10, PH02, PH2]"), path)
custom <- load_microbes_mapping(path)
stopifnot(identical(unname(stackbar_microbe_labels("Bacillus cereus", "species", custom)),
                    "Bacillus cereus (PH2, PH10)"))
writeLines(c("Genus:", "  Bacillus: [PH1, invalid]",
             "Species:", "  Bacillus sp.: [PH1]"), path)
stopifnot(inherits(try(load_microbes_mapping(path), silent = TRUE), "try-error"))
unlink(path)

# Inspect the actual plotted labels without rendering production images.
capture <- new.env(parent = environment(plot_stacked_bar))
capture$save_plot_png <- function(filename, plot, ...) {
  capture$plot <- plot
  capture$export <- list(...)
}
plotter <- plot_stacked_bar
environment(plotter) <- capture
bars <- data.frame(fertilizer = "PH1", timepoint = "T0",
                    taxon = c("Azotobacter vinelandii", "Aspergillus niger",
                              "Aspergillus flavus", "Other"),
                    mean_rel = c(0.5, 0.3, 0.1, 0.1))
invisible(plotter(bars, "species", "Synthetic membership", "unused.png", microbes = microbes))
stopifnot(identical(as.character(capture$plot$data$taxon), bars$taxon),
          identical(capture$plot$data$mean_rel, bars$mean_rel),
          capture$export$width > 7)
scale <- ggplot2::ggplot_build(capture$plot)$plot$scales$get_scales("fill")
labels <- scale$get_labels()
stopifnot(identical(labels[[1]], call("bold", "Azotobacter vinelandii (PH1, PH3, PH5)")),
          identical(labels[[2]], call("bold", "Aspergillus niger (PH2, PH3)")),
          identical(labels[[3]], "Aspergillus flavus"),
          identical(labels[[4]], "Other"),
          capture$plot$theme$legend.text$face == "plain")
# Draw real legend grobs on a temporary PNG device to check font rendering.
# Explicitly open PNG so grid cannot create an implicit Rplots.pdf.
path <- tempfile(fileext = ".png")
grDevices::png(path, width = 1400, height = 1000)
tryCatch({
  grob <- ggplot2::ggplotGrob(capture$plot)
  stopifnot(inherits(grob, "gtable"))
  grid::grid.newpage()
  grid::grid.draw(grob)
}, finally = {
  grDevices::dev.off()
  unlink(path)
})
message("Microbe legend tests passed: exact, wildcard, union, and display-only matching.")
