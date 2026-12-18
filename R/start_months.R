#' Valid start months for a simulation
#'
#' Lists the months a simulation can start from for a given farm generation
#' and horizon: months where the farm is active (has fish), and where the
#' whole window `mndStart` .. `mndStart + predMnder` lies within the loaded
#' months (and within `tminusentilen_alle`, when present).
#'
#' `run_simulation()` uses this to validate `mndStart`. Call it before a run
#' (e.g. to fill a month picker) to offer only months that will work.
#'
#' @param sim_data Named list as returned by [load_simulation_data()]. Needs
#'   `aktiv`; `tminusentilen_alle` is used when present.
#' @param lokStart Farm generation ID, e.g. `"12345_gen1"`.
#' @param predMnder Additional months to simulate (total = `predMnder + 1`).
#'   Defaults to `0`, i.e. only the start month itself must be valid.
#' @return Character vector of month codes (e.g. `"X201203"`), in data
#'   order. Empty if `lokStart` is unknown or no month fits.
#' @examples
#' \dontrun{
#' available_start_months(sim_data, "12345_gen1", predMnder = 5L)
#' }
#' @export
available_start_months <- function(sim_data, lokStart, predMnder = 0L) {
  aktiv <- sim_data$aktiv
  if (is.null(aktiv)) {
    stop("sim_data$aktiv not found.", call. = FALSE)
  }
  if (!lokStart %in% rownames(aktiv)) {
    return(character(0))
  }

  months <- colnames(aktiv)
  n <- length(months)
  predMnder <- as.integer(predMnder)
  if (is.na(predMnder) || predMnder < 0L || predMnder >= n) {
    return(character(0))
  }

  starts <- seq_len(n - predMnder)
  active <- aktiv[lokStart, starts]
  starts <- starts[!is.na(active) & active == 1]

  tmin <- sim_data$tminusentilen_alle
  if (!is.null(tmin)) {
    covered <- months %in% tmin$Months
    starts <- starts[vapply(
      starts,
      function(i) all(covered[i:(i + predMnder)]),
      logical(1)
    )]
  }

  months[starts]
}
