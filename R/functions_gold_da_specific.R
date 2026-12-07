# ANCOM-BC2 refits on raw processed counts restricted to config/microbes.yaml.
# This filters model inputs, rather than filtering results from the full model.
.specific_da_audit <- function(mat, lookup, marker, rank, microbes) {
  taxa <- as.character(mat[[1]])
  products <- microbe_product_codes(taxa, rank, microbes)
  ids <- intersect(.processed_matrix_sample_columns(mat), lookup$`Sample alias`)
  meta <- lookup[match(ids, lookup$`Sample alias`), , drop = FALSE]
  depth <- if (nrow(mat) && length(ids))
    colSums(as.matrix(mat[, ids, drop = FALSE]), na.rm = TRUE) else rep(0, length(ids))
  sample_audit <- tibble::tibble(
    cohort = paste0(marker, "_", meta$stage),
    marker = rep(marker, length(ids)), rank = rep(rank, length(ids)),
    `Sample alias` = ids, stage = meta$stage, field = meta$field, waktu = meta$waktu,
    matching_reads = unname(depth), has_matching_reads = depth > 0)

  taxa_audit <- tibble::tibble(
    cohort = character(), marker = character(), rank = character(),
    taxon = character(), product_codes = character(),
    cohort_total_counts = double(), present_in_cohort = logical())
  for (st in sort(unique(stats::na.omit(lookup$stage)))) {
    stage_ids <- intersect(ids, lookup$`Sample alias`[lookup$stage == st])
    totals <- if (length(stage_ids))
      rowSums(as.matrix(mat[, stage_ids, drop = FALSE]), na.rm = TRUE) else
      rep(0, length(taxa))
    taxa_audit <- dplyr::bind_rows(taxa_audit, tibble::tibble(
      cohort = paste0(marker, "_", st), marker = marker, rank = rank,
      taxon = taxa,
      product_codes = vapply(products, paste, collapse = ", ", FUN.VALUE = character(1)),
      cohort_total_counts = unname(totals), present_in_cohort = totals > 0))
  }
  list(taxa = taxa_audit, samples = sample_audit)
}

build_gold_temporal_da_specific <- function(gold_processed_matrix_16s_genus,
                                            gold_processed_matrix_16s_species,
                                            gold_universe_lookup_16s,
                                            gold_processed_matrix_its_genus,
                                            gold_processed_matrix_its_species,
                                            gold_universe_lookup_its,
                                            analysis_thresholds,
                                            style = load_plot_style(), root = "Results",
                                            combined_kebun = NULL,
                                            microbes = load_microbes_mapping()) {
  specs <- list(
    list(marker = "16S", rank = "genus", matrix = gold_processed_matrix_16s_genus,
         lookup = gold_universe_lookup_16s),
    list(marker = "16S", rank = "species", matrix = gold_processed_matrix_16s_species,
         lookup = gold_universe_lookup_16s),
    list(marker = "ITS", rank = "genus", matrix = gold_processed_matrix_its_genus,
         lookup = gold_universe_lookup_its),
    list(marker = "ITS", rank = "species", matrix = gold_processed_matrix_its_species,
         lookup = gold_universe_lookup_its))
  taxa_audits <- sample_audits <- vector("list", length(specs))
  for (i in seq_along(specs)) {
    spec <- specs[[i]]
    filtered <- filter_microbes_matrix(spec$matrix, spec$rank, microbes)
    message("Specific ANCOM-BC2 [", spec$marker, "/", spec$rank, "]: ",
            nrow(filtered), "/", nrow(spec$matrix), " configured taxa retained before fitting")
    audit <- .specific_da_audit(filtered, spec$lookup, spec$marker, spec$rank, microbes)
    taxa_audits[[i]] <- audit$taxa
    sample_audits[[i]] <- audit$samples
    specs[[i]]$matrix <- filtered
  }
  audit_dir <- file.path(root, "analysis")
  dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
  taxa_path <- file.path(audit_dir, "da_specific_taxa.csv")
  samples_path <- file.path(audit_dir, "da_specific_samples.csv")
  readr::write_csv(dplyr::bind_rows(taxa_audits), taxa_path)
  readr::write_csv(dplyr::bind_rows(sample_audits), samples_path)

  out <- build_gold_temporal_da(
    specs[[1]]$matrix, specs[[2]]$matrix, gold_universe_lookup_16s,
    specs[[3]]$matrix, specs[[4]]$matrix, gold_universe_lookup_its,
    analysis_thresholds, style, root, combined_kebun,
    analysis_subdir = "Differential_Abundance_Temporal_Specific",
    summary_prefix = "da_specific", drop_zero_samples = TRUE, microbes = microbes)
  out$files <- unique(c(out$files, taxa_path, samples_path))
  out$taxa_audit_csv <- taxa_path
  out$sample_audit_csv <- samples_path
  out
}
