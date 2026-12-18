#' Load and process all simulation input data
#'
#' Reads raw data files, applies generation expansion and spatial alignment,
#' and returns a named list ready to pass directly to \code{PDModel$new()}.
#' @importFrom utils read.table
#'
#' @param data_path          Optional base directory. When supplied, all
#'   \code{*_file} arguments default to standard filenames within this
#'   directory.
#' @param distance_file      Path to sea-distance matrix (km * 1000, dec = ",").
#' @param company_file       Path to farm-company ownership matrix.
#' @param zone_file          Path to farm zone membership table
#'   (columns \code{LokNr}, \code{sone}, \code{EastUTM_33N_WGS84},
#'   \code{NorthUTM_33N_WGS84}, \code{Longitude_WGS84}, \code{Latitude_WGS84}).
#' @param aLaks_file         Path to imputed fish-count matrix.
#' @param vLaks_file         Path to imputed fish-weight matrix.
#' @param fLaks_file         Path to biomass (fry) matrix.
#' @param stocked_file       Path to stocking-events matrix.
#' @param deceased_file      Path to deceased-fish matrix.
#' @param escaped_file       Path to escaped-fish matrix.
#' @param unspecified_file   Path to unspecified-loss matrix.
#' @param discarded_file     Path to discarded-fish matrix.
#' @param hydrodynamics_file Path to monthly hydrodynamic contact file
#'   (12 * n_loc rows, n_loc columns, space-separated with header).
#' @param reference_hydrodynamics_file Path to the yearly temperature-dependent
#'   hydrodynamic reference contact matrix.
#' @param locId_file Path to locality IDs corresponding to the rows and columns
#'   of the reference hydrodynamic contact matrix.
#' @param tminusentilen_data Path to the tminusentilen data.
#' @param company_last_month Character. Last column in the company matrix
#'   with real data; later columns are forward-filled from this one.
#'   Default: \code{"X202405"}.
#' @param tmin_start Character. First month of the linear
#'   \code{tminusentilen} ramp (value \code{-1}).
#'   Defaults to the first column in the loaded data.
#' @param tmin_end Character. Last month of the ramp (value \code{1}).
#'   Defaults to the last column in the loaded data.
#' @param meanLogAntall Numeric. Mean log fish count used to centre the
#'   log-count matrix. Defaults to the value in
#'   \code{.pd_params_withoutHC}.
#' @param meanLogVekt Numeric. Mean log fish weight. Defaults to the value
#'   in \code{.pd_params_withoutHC}.
#'
#' @return A named list with elements \code{distAlle}, \code{contact_list},
#'   \code{CompanyAlle}, \code{aLaksOgOrretAlle}, \code{vLaksOgOrretAlle},
#'   \code{logvektetaLaksOgOrretAlle}, \code{logvektetvLaksOgOrretAlle},
#'   \code{fLaksOgOrretAlle}, \code{loss_LaksOgOrretAlle},
#'   \code{stocked_LaksOgOrretAlle}, \code{aktiv}, \code{zone_data},
#'   and \code{tminusentilen_alle}.
#'
#' @export
load_simulation_data <- function(
  data_path = NULL,
  distance_file = if (!is.null(data_path)) {
    file.path(data_path, "distanceSjoLaksogOrret.txt")
  } else {
    stop("distance_file required")
  },
  company_file = if (!is.null(data_path)) {
    file.path(data_path, "EierMatriseLiten.txt")
  } else {
    stop("company_file required")
  },
  zone_file = if (!is.null(data_path)) {
    file.path(data_path, "sonetilhorighet.txt")
  } else {
    stop("zone_file required")
  },
  aLaks_file = if (!is.null(data_path)) {
    file.path(data_path, "aLaksOgOrret.txt")
  } else {
    stop("aLaks_file required")
  },
  vLaks_file = if (!is.null(data_path)) {
    file.path(data_path, "vLaksOgOrret.txt")
  } else {
    stop("vLaks_file required")
  },
  fLaks_file = if (!is.null(data_path)) {
    file.path(data_path, "fLaksOgOrret.txt")
  } else {
    stop("fLaks_file required")
  },
  stocked_file = if (!is.null(data_path)) {
    file.path(data_path, "UtsattLaksOgOrret.txt")
  } else {
    stop("stocked_file required")
  },
  deceased_file = if (!is.null(data_path)) {
    file.path(data_path, "DodLaksOgOrret.txt")
  } else {
    stop("deceased_file required")
  },
  escaped_file = if (!is.null(data_path)) {
    file.path(data_path, "RomtLaksOgOrret.txt")
  } else {
    stop("escaped_file required")
  },
  unspecified_file = if (!is.null(data_path)) {
    file.path(data_path, "UforklarligLaksOgOrret.txt")
  } else {
    stop("unspecified_file required")
  },
  discarded_file = if (!is.null(data_path)) {
    file.path(data_path, "DiscardLaksOgOrret.txt")
  } else {
    stop("discarded_file required")
  },
  hydrodynamics_file = if (!is.null(data_path)) {
    file.path(data_path, "hydrodynamics_contact_monthly.txt")
  } else {
    stop("hydrodynamics_file required")
  },
  reference_hydrodynamics_file = if (!is.null(data_path)) {
    file.path(
      data_path,
      "const_reference_temperature_based_halflife_modcutoff_504_hours_12_months.txt"
    )
  } else {
    stop("reference_hydrodynamics_file required")
  },
  locId_file = if (!is.null(data_path)) {
    file.path(data_path, "locId.txt")
  } else {
    stop("locId_file required")
  },
  tminusentilen_data = if (!is.null(data_path)) {
    file.path(data_path, "tminusentilen.rds")
  } else {
    stop("tminusentilen_data required")
  },
  company_last_month = "X202405",
  tmin_start = NULL,
  tmin_end = NULL,
  meanLogAntall = .pd_params_withoutHC$meanLogAntall, ## Must match the latest model fit
  meanLogVekt = .pd_params_withoutHC$meanLogVekt
) {
  # ---- Read raw data ---------------------------------------------------
  distAlle <- as.matrix(
    read.table(distance_file, header = TRUE, dec = ",") / 1000
  )
  colnames(distAlle) <- rownames(distAlle)

  raw_hydro <- as.matrix(read.table(
    hydrodynamics_file,
    header = TRUE,
    sep = " "
  ))
  n_loc <- ncol(raw_hydro)
  loc_names <- substring(colnames(raw_hydro), 2, 6)
  contact_array <- array(
    0L,
    dim = c(n_loc, n_loc, 12L),
    dimnames = list(loc_names, loc_names, 1:12)
  )
  rr <- seq_len(n_loc)
  for (m in seq_len(12L)) {
    contact_array[,, m] <- raw_hydro[rr, ]
    rr <- rr + n_loc
  }

  contact_array[contact_array == -9999] <- NA
  ## Replacing the previous average monthly matrix with the yearly temeperature dependent half life matrix I got from Ragnar
  yearly_matrix <- as.matrix(read.table(
    reference_hydrodynamics_file,
    header = TRUE,
    sep = " "
  ))

  yearly_matrix[yearly_matrix == -9999] <- NA

  if (!file.exists(locId_file)) {
    stop("locId file not found: ", locId_file, call. = FALSE)
  }

  locId <- unlist(
    read.table(locId_file, header = FALSE),
    use.names = FALSE
  )

  locId <- as.character(locId)

  if (
    length(locId) != nrow(yearly_matrix) ||
      length(locId) != ncol(yearly_matrix)
  ) {
    stop(
      "Number of locality IDs in locId.txt (",
      length(locId),
      ") does not match yearly matrix dimensions (",
      nrow(yearly_matrix),
      " x ",
      ncol(yearly_matrix),
      ").",
      call. = FALSE
    )
  }

  rownames(yearly_matrix) <- as.character(substring(locId, 2, 6))
  colnames(yearly_matrix) <- as.character(substring(locId, 2, 6))

  ## Removed the below code to allow for different dimnames in yearly matrix, and add it later to the list
  # contact_array <- abind::abind(
  #   contact_array,
  #   yearly_matrix,
  #   along = 3
  # )

  zone_data <- dplyr::select(
    read.table(zone_file, header = TRUE, dec = ","),
    LokNr,
    sone,
    EastUTM_33N_WGS84,
    NorthUTM_33N_WGS84,
    Longitude_WGS84,
    Latitude_WGS84
  )
  aLaksOgOrret <- as.matrix(read.table(aLaks_file, header = TRUE, dec = ","))
  vLaksOgOrret <- as.matrix(read.table(vLaks_file, header = TRUE, dec = ","))
  fLaksOgOrret <- as.matrix(read.table(fLaks_file, header = TRUE, dec = ","))
  fLaksOgOrret[is.na(fLaksOgOrret)] <- 0
  stocked <- as.matrix(read.table(stocked_file, header = TRUE, dec = ","))
  deceased <- as.matrix(read.table(deceased_file, header = TRUE, dec = ","))
  escaped <- as.matrix(read.table(escaped_file, header = TRUE, dec = ","))
  unspecified <- as.matrix(read.table(
    unspecified_file,
    header = TRUE,
    dec = ","
  ))
  discarded <- as.matrix(read.table(discarded_file, header = TRUE, dec = ","))
  tminusentilen_basic <- readRDS(tminusentilen_data)

  CompanyAlle <- read.table(company_file, header = TRUE)
  last_idx <- which(colnames(CompanyAlle) == company_last_month)
  if (length(last_idx) == 1L && last_idx < ncol(CompanyAlle)) {
    CompanyAlle[, (last_idx + 1L):ncol(CompanyAlle)] <- CompanyAlle[, last_idx]
  }
  for (i in seq_len(nrow(CompanyAlle))) {
    CompanyAlle[i, is.na(CompanyAlle[i, ])] <- i
  }

  # ---- Restrict to common farms and months -----------------------------
  common_locations <- Reduce(
    intersect,
    list(
      rownames(aLaksOgOrret),
      rownames(vLaksOgOrret),
      rownames(CompanyAlle),
      rownames(fLaksOgOrret),
      rownames(deceased),
      rownames(escaped),
      rownames(unspecified),
      rownames(discarded),
      rownames(stocked),
      rownames(distAlle)
    )
  )
  aLaksOgOrret <- aLaksOgOrret[common_locations, ]
  vLaksOgOrret <- vLaksOgOrret[common_locations, ]
  CompanyAlle <- CompanyAlle[common_locations, ]
  fLaksOgOrret <- fLaksOgOrret[common_locations, ]
  stocked <- stocked[common_locations, ]
  deceased <- deceased[common_locations, ]
  escaped <- escaped[common_locations, ]
  unspecified <- unspecified[common_locations, ]
  discarded <- discarded[common_locations, ]
  distAlle <- distAlle[common_locations, common_locations]

  logvektetaLaksOgOrret <- log(aLaksOgOrret / 1e6) - meanLogAntall
  logvektetvLaksOgOrret <- log(vLaksOgOrret / 1000) - meanLogVekt
  logvektetaLaksOgOrret[is.nan(logvektetaLaksOgOrret)] <- 0
  logvektetvLaksOgOrret[is.nan(logvektetvLaksOgOrret)] <- 0

  common_months <- Reduce(
    intersect,
    list(
      colnames(aLaksOgOrret),
      colnames(vLaksOgOrret),
      colnames(CompanyAlle),
      colnames(fLaksOgOrret),
      colnames(stocked),
      colnames(deceased),
      colnames(escaped),
      colnames(unspecified),
      colnames(discarded),
      colnames(logvektetaLaksOgOrret),
      colnames(logvektetvLaksOgOrret)
    )
  )
  aLaksOgOrret <- aLaksOgOrret[, common_months]
  vLaksOgOrret <- vLaksOgOrret[, common_months]
  CompanyAlle <- CompanyAlle[, common_months]
  fLaksOgOrret <- fLaksOgOrret[, common_months]
  stocked <- stocked[, common_months]
  deceased <- deceased[, common_months]
  escaped <- escaped[, common_months]
  unspecified <- unspecified[, common_months]
  discarded <- discarded[, common_months]
  logvektetaLaksOgOrret <- logvektetaLaksOgOrret[, common_months]
  logvektetvLaksOgOrret <- logvektetvLaksOgOrret[, common_months]
  loss_LaksOgOrret <- deceased + escaped + unspecified + discarded

  # ---- Generation expansion --------------------------------------------
  # Save original 5-char farm IDs before expansion (needed by expand_dist_matrix)
  farms_included <- rownames(aLaksOgOrret)

  aLaksOgOrret <- expand_to_generation(aLaksOgOrret)
  aktiv <- as.matrix(aLaksOgOrret / aLaksOgOrret)
  aktiv[is.nan(aktiv)] <- 0

  vLaksOgOrret <- duplicate_farm_to_generation(
    aLaksOgOrret,
    vLaksOgOrret,
    aktiv
  )
  fLaksOgOrret <- duplicate_farm_to_generation(
    aLaksOgOrret,
    fLaksOgOrret,
    aktiv
  )
  loss_LaksOgOrret <- duplicate_farm_to_generation(
    aLaksOgOrret,
    loss_LaksOgOrret,
    aktiv
  )
  stocked <- duplicate_farm_to_generation(aLaksOgOrret, stocked, aktiv)
  logvektetaLaksOgOrret <- duplicate_farm_to_generation(
    aLaksOgOrret,
    logvektetaLaksOgOrret,
    aktiv
  )
  logvektetvLaksOgOrret <- duplicate_farm_to_generation(
    aLaksOgOrret,
    logvektetvLaksOgOrret,
    aktiv
  )
  CompanyAlle <- duplicate_farm_to_generation(aLaksOgOrret, CompanyAlle, aktiv)

  distAlle <- expand_dist_matrix(aLaksOgOrret, distAlle, farms_included)
  contact_list <- lapply(seq_len(12L), function(x) {
    expand_dist_matrix(
      aLaksOgOrret,
      as.matrix(contact_array[,, x]),
      farms_included
    )
  })
  ## Add the yearly matrix with different dimnames to the list
  contact_list[[13]] <- expand_dist_matrix(
    aLaksOgOrret,
    yearly_matrix,
    farms_included
  )

  distAlle <- distAlle[order(rownames(distAlle)), order(colnames(distAlle))]
  ## Updated to include sorting of the yearly matrix also
  for (i in seq_along(contact_list)) {
    contact_list[[i]] <- contact_list[[i]][
      order(rownames(contact_list[[i]])),
      order(colnames(contact_list[[i]]))
    ]
  }

  aLaksOgOrret[aLaksOgOrret == 0] <- NA
  vLaksOgOrret[vLaksOgOrret == 0] <- NA

  # ---- Build tminusentilen_alle ----------------------------------------
  ## This function builds a nuisance paramter for the model, that copes for a trend in the data that is not explainted by biology. The model was fitted on data from January 2013, to December 2024. The trend is paramtereized as a linear sequence from -1 to 1, hence the name (Norwegian). All values before this timeframe is being set to -1, and to 1 after.
  ## First some failcheck - probably redundant
  reg_months <- colnames(logvektetaLaksOgOrret)
  if (is.null(tmin_start)) {
    tmin_start <- reg_months[1L]
  }
  if (is.null(tmin_end)) {
    tmin_end <- reg_months[length(reg_months)]
  }
  start_idx <- which(reg_months == tmin_start)
  end_idx <- which(reg_months == tmin_end)
  clip_string <- "X202502"
  if (!(clip_string %in% reg_months)) {
    tminusentilen_alle <- tminusentilen_basic
  } else {
    clip_idx <- which(reg_months == clip_string)
    new_rows <- data.frame(
      Months = reg_months[clip_idx:end_idx],
      tminusentilen = 1
    )
    tminusentilen_alle <- rbind(tminusentilen_basic, new_rows)
  }

  # ---- Return ----------------------------------------------------------
  message(
    "Data loaded: ",
    nrow(aLaksOgOrret),
    " farm-generations, ",
    length(common_months),
    " months."
  )

  list(
    distAlle = distAlle,
    contact_list = contact_list,
    CompanyAlle = CompanyAlle,
    aLaksOgOrretAlle = aLaksOgOrret,
    vLaksOgOrretAlle = vLaksOgOrret,
    logvektetaLaksOgOrretAlle = logvektetaLaksOgOrret,
    logvektetvLaksOgOrretAlle = logvektetvLaksOgOrret,
    fLaksOgOrretAlle = fLaksOgOrret,
    loss_LaksOgOrretAlle = loss_LaksOgOrret,
    stocked_LaksOgOrretAlle = stocked,
    aktiv = aktiv,
    zone_data = zone_data,
    tminusentilen_alle = tminusentilen_alle
  )
}

#' Load pre-processed simulation data from a qdata file
#'
#' Fast path for production use. Reads a \code{.qdata} file produced by
#' \code{\link{save_simulation_data}()} and returns the processed list
#' directly, skipping all parsing and alignment steps.
#'
#' @param path Path to a \code{.qdata} file.
#' @return Named list as returned by \code{\link{load_simulation_data}()},
#'   ready to pass to \code{\link{new_model}()}.
#' @seealso \code{\link{save_simulation_data}()},
#'   \code{\link{load_simulation_data}()}
#' @export
load_simulation_data_qs2 <- function(path) {
  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop(
      "Package 'qs2' required. Install with: install.packages('qs2')",
      call. = FALSE
    )
  }
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }
  sim_data <- qs2::qd_read(path)
  required <- c(
    "distAlle",
    "contact_list",
    "CompanyAlle",
    "aLaksOgOrretAlle",
    "vLaksOgOrretAlle",
    "logvektetaLaksOgOrretAlle",
    "logvektetvLaksOgOrretAlle",
    "aktiv",
    "zone_data",
    "tminusentilen_alle"
  )
  missing <- setdiff(required, names(sim_data))
  if (length(missing) > 0L) {
    stop(
      "qs2 file is missing required fields: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  sim_data
}

#' Save processed simulation data to a qs2 file
#'
#' Serialises the list returned by \code{\link{load_simulation_data}()} to a
#' \code{.qdata} file for fast reloading via
#' \code{\link{load_simulation_data_qs2}()}.
#'
#' @param sim_data Named list as returned by \code{\link{load_simulation_data}()}.
#' @param path Output file path (should end in \code{.qdata}).
#' @return \code{path}, invisibly.
#' @seealso \code{\link{load_simulation_data_qs2}()}
#' @export
save_simulation_data <- function(sim_data, path) {
  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop(
      "Package 'qs2' required. Install with: install.packages('qs2')",
      call. = FALSE
    )
  }
  qs2::qd_save(sim_data, path)
  invisible(path)
}
