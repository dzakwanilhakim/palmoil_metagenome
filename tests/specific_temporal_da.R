# Synthetic input/audit/routing checks only. No ANCOM-BC2 model is fitted and
# targets::tar_make() is never called.
source("R/functions_microbes.R")
source("R/functions_plot_style.R")
source("R/functions_cohort_selection.R")
source("R/functions_gold_da_temporal.R")
source("R/functions_gold_da_specific.R")
# Load the production lineage constant without loading ingestion functions.
for (expr in parse("R/functions_matrix_prep.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("LINEAGE_COLS"))) eval(expr)
}

test_specific_da <- function() {
  root <- tempfile("palmoil-specific-da-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  microbes <- load_microbes_mapping()
  ids <- paste0("sample", 1:8)
  lookup <- tibble::tibble(`Sample alias` = ids, stage = "TM",
    field = rep(c("A", "B"), each = 4), fertilizer = "PH1",
    waktu = rep(c("T0", "T0", "T1", "T1"), 2))
  counts <- matrix(seq_len(4 * 8), nrow = 4, dimnames = list(NULL, ids))
  counts[1:3, 4] <- 0 # Unmatched taxon has reads; matching taxa do not.
  genus <- data.frame(genus = c("Azotobacter", "Bacillus", "Aspergillus", "Unrelated"),
                       kingdom = "Bacteria", counts, check.names = FALSE)
  species <- data.frame(species = c("Azotobacter vinelandii", "Bacillus subtilis",
                                    "Aspergillus niger", "Aspergillus flavus"),
                         genus = c("Azotobacter", "Bacillus", "Aspergillus", "Aspergillus"),
                         counts, check.names = FALSE)
  fg <- filter_microbes_matrix(genus, "genus", microbes)
  fs <- filter_microbes_matrix(species, "species", microbes)
  stopifnot(identical(fg, genus[1:3, , drop = FALSE]),
            identical(fs, species[1:3, , drop = FALSE]),
            identical(fg[, ids], genus[1:3, ids]))
  audit <- .specific_da_audit(fs, lookup, "16S", "species", microbes)
  stopifnot(nrow(audit$taxa) == 3,
            !audit$samples$has_matching_reads[audit$samples$`Sample alias` == "sample4"],
            audit$taxa$product_codes[audit$taxa$taxon == "Bacillus subtilis"] == "PH1, PH4, PH5")
  stopifnot(nrow(.specific_da_audit(fs[0, ], lookup, "ITS", "species", microbes)$taxa) == 0)
  stopifnot(nrow(.specific_da_audit(fs, lookup[0, ], "ITS", "species", microbes)$samples) == 0)

  # No fit is possible in these edge cases: verify explicit skips before ANCOMBC.
  run <- function(mat, meta = lookup) .run_temporal_field_rank(
    mat, meta, "16S", "TM", "A", "A", "species",
    consecutive_time_pairs(meta$waktu), 0.05, 2L, FALSE, 1L,
    drop_zero_samples = TRUE)
  empty <- run(fs[0, ])
  stopifnot(all(empty$result$status == "skipped_no_matching_taxa"))
  single <- fs[1, ]; single[, ids] <- 1
  stopifnot(all(run(single)$result$status == "skipped_insufficient_taxa"))
  scarce <- run(fs)
  stopifnot(all(scarce$result$status == "skipped_insufficient_replication"),
            scarce$result$n_earlier == 2, scarce$result$n_later == 1)
  stopifnot(is.null(.temporal_phyloseq(fs[0, ], lookup, c("T0", "T1"))),
            is.null(.temporal_phyloseq(single, lookup, c("T0", "T1"))))

  # Intercept the model driver to prove the wrapper filters *before* fitting.
  spy <- new.env(parent = environment(build_gold_temporal_da_specific))
  spy$build_gold_temporal_da <- function(gold_processed_matrix_16s_genus,
    gold_processed_matrix_16s_species, gold_universe_lookup_16s,
    gold_processed_matrix_its_genus, gold_processed_matrix_its_species,
    gold_universe_lookup_its, analysis_thresholds, style, root, combined_kebun,
    analysis_subdir, summary_prefix, drop_zero_samples, microbes) {
    stopifnot(identical(gold_processed_matrix_16s_genus, fg),
              identical(gold_processed_matrix_16s_species, fs),
              identical(gold_processed_matrix_its_genus, fg),
              identical(gold_processed_matrix_its_species, fs),
              analysis_subdir == "Differential_Abundance_Temporal_Specific",
              summary_prefix == "da_specific", isTRUE(drop_zero_samples),
              identical(microbes, load_microbes_mapping()))
    spy$called <- TRUE
    list(files = character())
  }
  driver <- build_gold_temporal_da_specific
  environment(driver) <- spy
  out <- driver(genus, species, lookup, genus, species, lookup,
                 analysis_thresholds = list(), style = list(), root = root,
                 microbes = microbes)
  stopifnot(isTRUE(spy$called), all(file.exists(out$files)),
            nrow(readr::read_csv(out$taxa_audit_csv, show_col_types = FALSE)) == 12,
            nrow(readr::read_csv(out$sample_audit_csv, show_col_types = FALSE)) == 32)

  # Exercise directory routing and pooled traversal with a model stub.
  route <- new.env(parent = environment(build_gold_temporal_da))
  route$groups <- character()
  route$.run_temporal_field_rank <- function(processed_mat, lookup, marker, stage,
    field, field_members, rank, pairs, cutoff, min_samples, pseudo_sensitivity,
    n_cl, initial_vs_final, global_test, max_taxa_trajectory, drop_zero_samples) {
    stopifnot(isTRUE(drop_zero_samples), !"Unrelated" %in% processed_mat[[1]],
              !"Aspergillus flavus" %in% processed_mat[[1]])
    route$groups <- c(route$groups, field)
    if (field == "Pooled") stopifnot(setequal(field_members, c("A", "B")))
    result <- .temporal_status_result(paste0(marker, "_", stage), marker,
      stage, field, rank, "T0", "T1", 2, 2, "synthetic_skip", "Model deliberately stubbed")
    result$comparison <- "consecutive"
    list(result = result, trajectory = NULL)
  }
  route$plot_temporal_da_dumbbell <- function(result, cutoff, max_taxa, style, out_path,
                                               microbes = NULL) {
    stopifnot(grepl("Specific", out_path), "analysis_scope" %in% names(result),
              identical(microbes, load_microbes_mapping()))
    invisible(out_path) # No production images are rendered by this test.
  }
  route$.write_temporal_pair <- .write_temporal_pair
  environment(route$.write_temporal_pair) <- route
  shared_driver <- build_gold_temporal_da
  environment(shared_driver) <- route
  combined <- tibble::tibble(name = "Combined", cohort = "16S_TM", members = list(c("A", "B")))
  result <- shared_driver(fg, fs, lookup, fg, fs, lookup,
    analysis_thresholds = list(da = list()), style = list(), root = root,
    combined_kebun = combined, analysis_subdir = "Differential_Abundance_Temporal_Specific",
    summary_prefix = "da_specific", drop_zero_samples = TRUE)
  stopifnot(all(c("A", "B", "Combined", "Pooled") %in% route$groups),
            basename(result$summary_csv) == "da_specific_temporal_summary.csv",
            basename(result$trajectory_csv) == "da_specific_trajectory_summary.csv",
            !file.exists(file.path(root, "analysis", "da_temporal_summary.csv")),
            !dir.exists(file.path(root, "16S_TM", "Differential_Abundance_Temporal")),
            all(grepl("Differential_Abundance_Temporal_Specific", result$summary$all_taxa_csv)))
  trajectories <- readr::read_csv(result$trajectory_csv, show_col_types = FALSE)
  stopifnot(nrow(trajectories) == 0, "trajectory_plot" %in% names(trajectories))

  # Fabricated coefficient output exercises trajectory exports without fitting.
  synthetic_fit <- list(res = tibble::tibble(
    taxon = c("Bacillus", "Azotobacter"), lfc_waktuT1 = c(0.5, -0.2),
    se_waktuT1 = c(0.1, 0.2), q_waktuT1 = c(0.01, 0.5), diff_waktuT1 = c(TRUE, FALSE)))
  trajectory <- .extract_temporal_trajectory(synthetic_fit, "16S_TM", "16S", "TM",
    "Pooled", "genus", c("T0", "T1"), c(T0 = 4, T1 = 3), FALSE, 20L)
  route$plot_temporal_da_trajectory <- function(trajectory, cutoff, max_taxa, style, out_path,
                                                 microbes = NULL) {
    stopifnot(grepl("Differential_Abundance_Temporal_Specific/Pooled", out_path),
              "analysis_scope" %in% names(trajectory),
              identical(microbes, load_microbes_mapping()))
    invisible(out_path)
  }
  writer <- .write_temporal_trajectory
  environment(writer) <- route
  exported <- writer(trajectory, 0.05, 20L, list(), root,
                       analysis_subdir = "Differential_Abundance_Temporal_Specific")
  stopifnot(all(file.exists(exported$files[1:2])),
            all(grepl("Specific/Pooled/Trajectory_T0_to_T1/genus", exported$files)),
            nrow(readr::read_csv(exported$files[[1]], show_col_types = FALSE)) == 4)

  # Inspect actual plot objects: suffixes affect taxon text, never identifiers,
  # coefficients, grouping, or CSV contents. No plot files or models are created.
  capture <- new.env(parent = environment(plot_temporal_da_dumbbell))
  capture$save_plot_png <- function(filename, plot, ...) {
    capture$plot <- plot
    capture$export <- list(...)
  }
  capture$waktu_palette <- function() c(T0 = "#4477AA", T1 = "#EE6677")
  capture$plot_trajectory_panel <- plot_trajectory_panel
  environment(capture$plot_trajectory_panel) <- capture
  plot_pair <- plot_temporal_da_dumbbell
  environment(plot_pair) <- capture
  pair <- dplyr::bind_rows(lapply(c("Bacillus", "Azotobacter"), function(taxon) {
    result <- .temporal_status_result("16S_TM", "16S", "TM", "Pooled", "genus",
                                      "T0", "T1", 4, 3, "ok", NA_character_)
    result$taxon <- taxon
    result$lfc <- if (taxon == "Bacillus") 0.5 else -0.2
    result$significant <- TRUE
    result
  }))
  plot_pair(pair, 0.05, 20L, list(), "unused.png", microbes = microbes)
  y_scale <- ggplot2::ggplot_build(capture$plot)$layout$panel_scales_y[[1]]
  stopifnot(setequal(as.character(y_scale$get_labels()),
    c("Bacillus (PH1, PH4, PH5)", "Azotobacter (PH1, PH3, PH5)")),
    setequal(as.character(capture$plot$data$taxon), pair$taxon),
    capture$export$width > 10)
  plot_pair(pair, 0.05, 20L, list(), "unused.png")
  y_scale <- ggplot2::ggplot_build(capture$plot)$layout$panel_scales_y[[1]]
  stopifnot(setequal(as.character(y_scale$get_labels()), pair$taxon))

  plot_traj <- plot_temporal_da_trajectory
  environment(plot_traj) <- capture
  plot_traj(trajectory, 0.05, 20L, list(), "unused.png", microbes = microbes)
  end_labels <- Filter(function(layer) inherits(layer$geom, "GeomTextRepel"),
                        capture$plot$layers)[[1]]$data
  stopifnot(setequal(end_labels$display_label,
    c("Bacillus (PH1, PH4, PH5)", "Azotobacter (PH1, PH3, PH5)")),
    setequal(as.character(capture$plot$data$label), trajectory$taxon),
    identical(capture$plot$data$value, trajectory$lfc), capture$export$width > 12)
  plot_traj(trajectory, 0.05, 20L, list(), "unused.png")
  end_labels <- Filter(function(layer) inherits(layer$geom, "GeomTextRepel"),
                        capture$plot$layers)[[1]]$data
  stopifnot(setequal(end_labels$display_label, trajectory$taxon),
    setequal(readr::read_csv(exported$files[[1]], show_col_types = FALSE)$taxon,
             trajectory$taxon))
  message("Specific DA tests passed: pre-fit filtering, raw counts, audits, skip guards, and isolated pooled outputs; no models fitted.")
}

test_specific_da()
