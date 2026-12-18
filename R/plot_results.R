# ── Farm ID helpers ────────────────────────────────────────────────────────────

# Strip the "_genN" suffix from a farm/generation ID, e.g. "12345_gen1" -> "12345".
strip_gen <- function(x) sub("_gen\\d+$", "", x)

# Which farm IDs are the simulation's starting farm. Matches the full
# generation ID, so other generations of the same site are not marked.
# `lokStart` is NULL for results saved before it was recorded.
is_start_farm <- function(farm_id, lokStart) {
  if (is.null(lokStart)) {
    return(rep(FALSE, length(farm_id)))
  }
  farm_id == lokStart
}

# Highlight colour for the starting farm in plots.
start_col <- "#2c3e50"

# ── Summaries ──────────────────────────────────────────────────────────────────

#' Summarise per-farm infection probabilities from a simulation run
#'
#' Extracts and ranks the per-farm infection probability at a given time
#' horizon from a completed simulation.
#'
#' @param simulations The `simulations` list set on a [PDModel] instance after
#'   `run_simulation()` completes (i.e. `model$simulations`).
#' @param horizon One of `"inf_3_months"`, `"inf_6_months"`,
#'   `"inf_12_months"`, `"inf_24_months"`. Defaults to `"inf_3_months"`.
#' @return A data frame with columns `farm_id`, `lok_nr`, and `value`
#'   (infection probability, percent), sorted by `value` descending.
#' @examples
#' \dontrun{
#' model$run_simulation(lokStart = "12345_gen1", mndStart = "X201203",
#'                       predMnder = 3L, innenKm = 30,
#'                       antallTestes = 5L, tidTilUtslaktet = 2L, sims = 1000L)
#' summarise_infection_probabilities(model$simulations, "inf_3_months")
#' }
#' @export
summarise_infection_probabilities <- function(
  simulations,
  horizon = "inf_3_months"
) {
  if (is.null(simulations) || is.null(simulations$output_matrix_farms)) {
    stop(
      "simulations$output_matrix_farms not found. ",
      "Call model$run_simulation() first.",
      call. = FALSE
    )
  }

  mat <- simulations$output_matrix_farms
  if (!horizon %in% colnames(mat)) {
    stop(
      "horizon must be one of: ",
      paste(colnames(mat), collapse = ", "),
      call. = FALSE
    )
  }

  farm_id <- rownames(mat)
  df <- data.frame(
    farm_id = farm_id,
    lok_nr = strip_gen(farm_id),
    value = as.numeric(mat[, horizon]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  df[order(df$value, decreasing = TRUE), ]
}

# ── Plotting ───────────────────────────────────────────────────────────────────

#' Plot simulation results
#'
#' Terminal-friendly plot of a completed [PDModel] simulation.
#'
#' @param model A [PDModel] instance with `run_simulation()` already called.
#' @param which Which plot to draw: `"farms"` (default) draws a ranked bar
#'   chart of the highest-risk farms at the chosen horizon, with the
#'   starting farm (`lokStart`) in a different colour; `"distribution"`
#'   draws a histogram of infected-farm counts across simulation iterations;
#'   `"map"` draws farm locations coloured by infection probability on a
#'   coastline outline, using `model$LD$zone_data`'s
#'   `Longitude_WGS84`/`Latitude_WGS84` columns, with the starting farm
#'   ringed. Requires the Suggests
#'   package `maps` (bundled vector data, no network connection needed).
#' @param horizon One of `"inf_3_months"`, `"inf_6_months"`,
#'   `"inf_12_months"`, `"inf_24_months"`. Defaults to `"inf_3_months"`.
#' @param top_n For `which = "farms"`, the number of highest-risk farms to
#'   show. Defaults to `20`.
#' @param ... Passed through to the underlying `graphics::barplot()` /
#'   `graphics::hist()` / `maps::map()` call.
#' @return `model`, invisibly.
#' @examples
#' \dontrun{
#' model$run_simulation(lokStart = "12345_gen1", mndStart = "X201203",
#'                       predMnder = 3L, innenKm = 30,
#'                       antallTestes = 5L, tidTilUtslaktet = 2L, sims = 1000L)
#' plot_simulation_results(model)
#' plot_simulation_results(model, which = "distribution", horizon = "inf_12_months")
#' plot_simulation_results(model, which = "map")
#' }
#' @export
plot_simulation_results <- function(
  model,
  which = c("farms", "distribution", "map"),
  horizon = "inf_3_months",
  top_n = 20L,
  ...
) {
  which <- match.arg(which)
  x <- model
  if (is.null(x$simulations)) {
    stop(
      "No simulation results yet. Call model$run_simulation() first.",
      call. = FALSE
    )
  }

  if (which == "farms") {
    df <- summarise_infection_probabilities(x$simulations, horizon = horizon)
    df <- utils::head(df, top_n)
    df <- df[order(df$value), ] # ascending so barplot(horiz=TRUE) shows highest at top
    is_start <- is_start_farm(df$farm_id, x$simulations$lokStart)

    graphics::barplot(
      df$value,
      names.arg = df$lok_nr,
      horiz = TRUE,
      las = 1,
      col = ifelse(is_start, start_col, "#c0392b"),
      xlab = paste0("Infection probability (%) — ", horizon),
      main = paste0("Top ", nrow(df), " farms by infection risk"),
      ...
    )
    if (any(is_start)) {
      graphics::legend(
        "bottomright",
        legend = "Starting farm",
        fill = start_col,
        bty = "n"
      )
    }
  } else if (which == "distribution") {
    mat <- x$simulations$output_matrix_total
    if (!horizon %in% colnames(mat)) {
      stop(
        "horizon must be one of: ",
        paste(colnames(mat), collapse = ", "),
        call. = FALSE
      )
    }

    graphics::hist(
      mat[, horizon],
      col = "#c0392b",
      xlab = paste0("Farms infected — ", horizon),
      main = "Distribution across simulation iterations",
      ...
    )
  } else {
    zone_data <- x$LD$zone_data
    if (
      is.null(zone_data) ||
        !all(c("Longitude_WGS84", "Latitude_WGS84") %in% names(zone_data))
    ) {
      stop(
        "No coordinate data available (model$LD$zone_data lacks ",
        "Longitude_WGS84/Latitude_WGS84).",
        call. = FALSE
      )
    }

    df <- summarise_infection_probabilities(x$simulations, horizon = horizon)
    coords <- data.frame(
      lok_nr = as.character(zone_data$LokNr),
      lon = zone_data$Longitude_WGS84,
      lat = zone_data$Latitude_WGS84,
      stringsAsFactors = FALSE
    )
    df <- merge(df, coords, by = "lok_nr", all.x = TRUE)
    df <- df[!is.na(df$lon) & !is.na(df$lat), ]
    if (nrow(df) == 0L) {
      stop("No farms with coordinate data to plot.", call. = FALSE)
    }

    if (!requireNamespace("maps", quietly = TRUE)) {
      stop(
        "Package 'maps' is required for which = \"map\". ",
        "Install with: install.packages('maps')",
        call. = FALSE
      )
    }

    pal <- grDevices::colorRampPalette(c("#fee08b", "#d73027"))(100)
    col_idx <- pmax(1L, pmin(100L, ceiling(df$value / 100 * 100)))

    pad_lon <- max(diff(range(df$lon)) * 0.3, 0.1)
    pad_lat <- max(diff(range(df$lat)) * 0.3, 0.1)
    xlim <- range(df$lon) + c(-pad_lon, pad_lon)
    ylim <- range(df$lat) + c(-pad_lat, pad_lat)

    maps::map(
      "world",
      regions = "Norway",
      xlim = xlim,
      ylim = ylim,
      fill = TRUE,
      col = "#e5e5e5",
      border = "#999999",
      ...
    )
    graphics::box()
    graphics::axis(1)
    graphics::axis(2)
    graphics::title(
      main = paste0("Farm locations — infection probability (", horizon, ")"),
      xlab = "Longitude",
      ylab = "Latitude"
    )
    graphics::points(
      df$lon,
      df$lat,
      pch = 21,
      bg = pal[col_idx],
      col = "#555555",
      cex = 2
    )
    is_start <- is_start_farm(df$farm_id, x$simulations$lokStart)
    if (any(is_start)) {
      graphics::points(
        df$lon[is_start],
        df$lat[is_start],
        pch = 21,
        col = start_col,
        lwd = 3,
        cex = 2.8
      )
    }
    graphics::text(df$lon, df$lat, labels = df$lok_nr, pos = 3, cex = 0.7)
  }

  invisible(x)
}
