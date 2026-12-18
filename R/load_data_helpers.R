# Data preparation helpers for load_simulation_data()
#
# expand_to_generation()      — splits a farm x month matrix into one row per
#                               production generation per farm
# duplicate_farm_to_generation() — reindexes any farm x month matrix to match
#                               the generation-expanded row structure
# expand_dist_matrix()        — expands a farm x farm distance/contact matrix
#                               to match the generation-expanded row structure

# Splits a farm x month abundance matrix so that each continuous
# production run (generation) at a farm becomes its own row.
# Rows are named "<FarmID>_gen<N>".
# Columns before X201201 are dropped; farms with all-zero rows are dropped.
expand_to_generation <- function(abundance_matrix) {
  find_generations <- function(row_values) {
    rle_result <- rle(row_values > 0)
    lengths <- rle_result$lengths
    values <- rle_result$values
    positions <- cumsum(lengths)
    generations <- list()
    for (i in seq_along(lengths)) {
      if (values[i]) {
        end_pos <- positions[i]
        start_pos <- end_pos - lengths[i] + 1L
        generations[[length(generations) + 1L]] <- list(
          values = row_values[start_pos:end_pos],
          positions = start_pos:end_pos
        )
      }
    }
    generations
  }

  process_farm_row <- function(farm_name, row_values) {
    generations <- find_generations(row_values)
    gen_rows <- list()
    for (gen_idx in seq_along(generations)) {
      gen <- generations[[gen_idx]]
      new_row <- rep(0, length(row_values))
      new_row[gen$positions] <- gen$values
      gen_rows[[paste0(farm_name, "_gen", gen_idx)]] <- new_row
    }
    gen_rows
  }

  # Drop columns before Jan 2012 and all-zero rows
  first_col <- which(colnames(abundance_matrix) == "X201201")
  abundance_matrix <- abundance_matrix[, first_col:ncol(abundance_matrix)]
  abundance_matrix <- abundance_matrix[
    rowSums(abundance_matrix, na.rm = TRUE) != 0,
    ,
    drop = FALSE
  ]

  all_gen_rows <- list()
  for (farm_name in rownames(abundance_matrix)) {
    gen_rows <- process_farm_row(farm_name, abundance_matrix[farm_name, ])
    all_gen_rows <- c(all_gen_rows, gen_rows)
  }

  gen_matrix <- do.call(rbind, all_gen_rows)
  colnames(gen_matrix) <- colnames(abundance_matrix)
  gen_matrix
}


# Reindexes `other_matrix` to match the generation-expanded row structure of
# `gen_matrix`. Each generation row inherits the farm-level data from
# `other_matrix`, then is masked by `aktiv` (1 = active month, 0 = inactive).
#
# `gen_matrix` and `aktiv` must have the same dimensions and row names
# (output of expand_to_generation / aktiv derived from it).
duplicate_farm_to_generation <- function(gen_matrix, other_matrix, aktiv) {
  gen_row_names <- rownames(gen_matrix)
  gen_col_names <- colnames(gen_matrix)

  other_matrix <- other_matrix[, gen_col_names, drop = FALSE]

  farm_names <- sub("_gen[0-9]+$", "", gen_row_names)

  result_list <- lapply(seq_along(gen_row_names), function(i) {
    other_matrix[farm_names[i], ]
  })

  gen_matrix_out <- do.call(rbind, result_list)
  rownames(gen_matrix_out) <- gen_row_names

  if (!identical(dim(gen_matrix_out), dim(aktiv))) {
    stop(
      "duplicate_farm_to_generation(): output dimensions do not match aktiv (",
      paste(dim(gen_matrix_out), collapse = "x"),
      " vs ",
      paste(dim(aktiv), collapse = "x"),
      ")"
    )
  }

  gen_matrix_out * aktiv
}


# Expands a farm x farm distance (or contact) matrix so its rows and columns
# correspond to the generation-expanded farm IDs in `gen_matrix`.
# `farms_included` is the character vector of 5-char farm IDs that were present
# in the fish-count data (used to filter the dist matrix before expansion).
expand_dist_matrix <- function(gen_matrix, dist_matrix, farms_included) {
  # Restrict dist_matrix to farms present in the fish-count data
  keep <- rownames(dist_matrix) %in% farms_included
  dist_matrix <- dist_matrix[keep, keep, drop = FALSE]

  # Build a lookup: generation row name -> 5-char farm ID
  farmx <- data.frame(
    gen = rownames(gen_matrix),
    farm = substring(rownames(gen_matrix), 1, 5),
    stringsAsFactors = FALSE
  )
  farmx <- farmx[farmx$farm %in% rownames(dist_matrix), , drop = FALSE]

  # For each generation (column), look up distances from all other generations
  create_dist_col <- function(x) {
    target_farm <- farmx$farm[x]
    dist_col <- dist_matrix[, target_farm]
    # Match each generation row to its farm distance
    dist_col[match(farmx$farm, rownames(dist_matrix))]
  }

  cols <- lapply(seq_len(nrow(farmx)), create_dist_col)
  result <- do.call(cbind, cols)
  rownames(result) <- farmx$gen
  colnames(result) <- farmx$gen
  result
}
