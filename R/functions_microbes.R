# Shared product membership matching for legends and specific ANCOM-BC2 inputs.
.microbe_taxon_key <- function(x) {
  x <- sub("^[gs]__", "", trimws(as.character(x)), ignore.case = TRUE)
  tolower(gsub("[[:space:]]+", " ", gsub("_", " ", x, fixed = TRUE)))
}

load_microbes_mapping <- function(path = "config/microbes.yaml") {
  cfg <- yaml::read_yaml(path)
  for (rank in c("Genus", "Species")) {
    entries <- cfg[[rank]]
    if (is.null(entries) || !is.list(entries) || is.null(names(entries)) ||
        anyNA(names(entries)) || any(!nzchar(trimws(names(entries)))))
      stop(path, ": ", rank, " must map taxon names to PH code lists.", call. = FALSE)
    keys <- .microbe_taxon_key(names(entries))
    if (anyDuplicated(keys))
      stop(path, ": duplicate normalized taxon names in ", rank, ".", call. = FALSE)
    entries <- lapply(entries, function(codes) {
      codes <- toupper(trimws(as.character(unlist(codes, use.names = FALSE))))
      if (!length(codes) || anyNA(codes) || any(!grepl("^PH[0-9]+$", codes)))
        stop(path, ": product codes must be nonempty PH<number> lists.", call. = FALSE)
      numbers <- as.integer(sub("^PH", "", codes))
      if (anyNA(numbers) || any(numbers < 1))
        stop(path, ": product numbers must be positive integers.", call. = FALSE)
      paste0("PH", sort(unique(numbers)))
    })
    cfg[[rank]] <- stats::setNames(entries, keys)
  }
  cfg[c("Genus", "Species")]
}

microbe_product_codes <- function(taxa, rank,
                                   microbes = load_microbes_mapping()) {
  taxa <- as.character(taxa)
  products <- stats::setNames(rep(list(character()), length(taxa)), taxa)
  rank <- tolower(rank)
  if (!rank %in% c("genus", "species") || !length(taxa)) return(products)
  entries <- microbes[[if (rank == "genus") "Genus" else "Species"]]
  keys <- .microbe_taxon_key(taxa)
  wildcard <- if (rank == "species")
    grepl(" sp[.]?$", names(entries)) else rep(FALSE, length(entries))
  wildcard_genera <- sub(" sp[.]?$", "", names(entries)[wildcard])

  for (i in seq_along(taxa)) {
    if (is.na(keys[i]) || keys[i] %in% c("other", "unknown", "unclassified")) next
    codes <- entries[[keys[i]]]
    if (any(wildcard)) {
      # Include a separating space so Bacillus never matches Paenibacillus
      # or Bacillus-like labels. No taxonomic synonym guessing is performed.
      matched <- startsWith(keys[i], paste0(wildcard_genera, " "))
      codes <- c(codes, unlist(entries[wildcard][matched], use.names = FALSE))
    }
    if (length(codes)) {
      codes <- paste0("PH", sort(unique(as.integer(sub("^PH", "", codes)))))
      products[[i]] <- codes
    }
  }
  products
}

stackbar_microbe_labels <- function(taxa, rank,
                                     microbes = load_microbes_mapping()) {
  taxa <- as.character(taxa)
  products <- microbe_product_codes(taxa, rank, microbes)
  labels <- vapply(seq_along(taxa), function(i) {
    if (length(products[[i]]))
      paste0(taxa[i], " (", paste(products[[i]], collapse = ", "), ")") else taxa[i]
  }, character(1))
  stats::setNames(labels, taxa)
}

# Preserve raw counts and sample/lineage columns; subset taxon rows only.
filter_microbes_matrix <- function(processed_mat, rank,
                                    microbes = load_microbes_mapping()) {
  if (!rank %in% c("genus", "species"))
    stop("Specific ANCOM-BC2 supports genus and species only.", call. = FALSE)
  products <- microbe_product_codes(processed_mat[[1]], rank, microbes)
  processed_mat[lengths(products) > 0, , drop = FALSE]
}
