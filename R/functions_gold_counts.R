# =============================================================================
# R/functions_gold_counts.R  —  Synchronized: data_counts (gold-tier)
#   Replicate-count tables per field and pooled cohort (post gold-tier QC), from
#   gold_universe_lookup_{16s,its} (Kode Pupuk x Waktu grid) instead of the
#   established pipeline's master_samples. Reuses render_count_png() and the
#   TIMEPOINTS_ALL/fert_rows_for_stage() scaffolding from functions_counts.R
#   unchanged -- only the grid-building step needs a gold-native source.
# =============================================================================

suppressPackageStartupMessages({ library(tidyverse) })

gold_field_count_grid <- function(universe_lookup, stage, field) {
  obs <- universe_lookup |>
    dplyr::filter(stage == !!stage, field == !!field) |>
    dplyr::count(fertilizer, waktu, name = "n")
  ferts <- fert_rows_for_stage(stage, obs$fertilizer)

  grid <- tidyr::expand_grid(fertilizer = ferts, waktu = TIMEPOINTS_ALL) |>
    dplyr::left_join(obs, by = c("fertilizer", "waktu")) |>
    dplyr::mutate(n = tidyr::replace_na(n, 0L)) |>
    tidyr::pivot_wider(names_from = waktu, values_from = n)

  for (tp in TIMEPOINTS_ALL) if (!tp %in% names(grid)) grid[[tp]] <- 0L
  grid <- grid[, c("fertilizer", TIMEPOINTS_ALL)]
  grid <- grid[match(ferts, grid$fertilizer), , drop = FALSE]
  grid$fertilizer <- ferts
  grid[is.na(grid)] <- 0L
  grid
}

build_gold_count_tables <- function(gold_universe_lookup_16s, gold_universe_lookup_its,
                                    combined_kebun = NULL, root = "Results",
                                    style = load_plot_style()) {
  lookups <- list("16S" = gold_universe_lookup_16s, "ITS" = gold_universe_lookup_its)
  written <- character(0)

  for (marker in names(lookups)) {
    lookup <- lookups[[marker]]
    stages <- sort(unique(lookup$stage))
    for (st in stages) {
      ucode <- paste0(marker, "_", st)
      outdir <- file.path(root, "data_counts", ucode)
      definitions <- analysis_field_definitions(
        lookup, marker, st, combined_kebun)
      definitions <- analysis_definitions_with_pooled(definitions)
      if (nrow(definitions) == 0) next
      message("=== GOLD COUNTS ", ucode, " (", nrow(definitions),
              " original/combined/pooled groups) ===")

      for (i in seq_len(nrow(definitions))) {
        definition <- definitions[i, , drop = FALSE]
        fld <- definition$field[[1]]
        field_lookup <- analysis_field_subset(
          dplyr::filter(lookup, stage == st), definition)
        grid <- gold_field_count_grid(field_lookup, st, fld)
        if (fld == "Pooled") {
          csv <- file.path(outdir, "Pooled_counts.csv")
          readr::write_csv(grid, csv)
          written <- c(written, csv)
        }
        out  <- file.path(outdir, paste0(fld, "_counts.png"))
        w <- tryCatch(
          render_count_png(grid,
            title = paste0(ucode, " — ", fld, " — replicate counts (gold, HIGH PASS)"),
            subtitle = "Clean biological replicates per Kode Pupuk x Waktu",
            out_path = out, style = style),
          error = function(e) { message("count table failed for ", fld, ": ",
                                        conditionMessage(e)); NA_character_ })
        if (!is.na(w)) written <- c(written, w)
      }
    }
  }
  message("Gold count tables complete: ", length(written), " files.")
  written
}
