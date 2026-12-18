#' Draft a Quarto report for a completed simulation
#'
#' Writes a `.qmd` file pre-filled with a summary table and the three
#' [plot_simulation_results()] charts (farms, distribution, and a
#' coordinate-based map), plus empty "Interpretation" / "Recommendation"
#' sections for the modeler to fill in by hand. A small sidecar `.rds` file
#' (containing only `lokStart`/`mndStart`,
#' `output_matrix_farms`/`output_matrix_total` and
#' `LD$zone_data`, never the large `Infected_all` array) is written alongside
#' it so the report is self-contained and re-renderable.
#'
#' @param model A [PDModel] instance with `run_simulation()` already called.
#' @param path Output path for the `.qmd` file. Defaults to
#'   `"simulation-report.qmd"` in the current working directory.
#' @param title Report title, used in the Quarto YAML header.
#' @param open Whether to open the written `.qmd` file for editing via
#'   [utils::file.edit()]. Defaults to `interactive()`.
#' @param render Whether to render the report immediately via
#'   `quarto::quarto_render()`. Requires the `quarto` package (or the Quarto
#'   CLI) to be installed. Defaults to `FALSE`.
#' @param overwrite Whether to overwrite `path` if it already exists.
#'   Defaults to `FALSE`.
#' @return `path`, invisibly.
#' @examples
#' \dontrun{
#' model$run_simulation(lokStart = "12345_gen1", mndStart = "X201203",
#'                       predMnder = 3L, innenKm = 30,
#'                       antallTestes = 5L, tidTilUtslaktet = 2L, sims = 1000L)
#' draft_simulation_report(model)
#' }
#' @export
draft_simulation_report <- function(
  model,
  path = "simulation-report.qmd",
  title = "Simulation report",
  open = interactive(),
  render = FALSE,
  overwrite = FALSE
) {
  if (is.null(model$simulations)) {
    stop(
      "No simulation results yet. Call model$run_simulation() first.",
      call. = FALSE
    )
  }
  if (!grepl("\\.qmd$", path)) {
    stop("path must end in '.qmd', got: ", path, call. = FALSE)
  }

  data_path <- sub("\\.qmd$", "_data.rds", path)
  existing <- c(path, data_path)[file.exists(c(path, data_path))]
  if (length(existing) > 0L && !isTRUE(overwrite)) {
    stop(
      "File(s) already exist: ",
      paste(existing, collapse = ", "),
      ". Pass overwrite = TRUE to replace them.",
      call. = FALSE
    )
  }

  saveRDS(
    list(
      simulations = model$simulations[c(
        "lokStart",
        "mndStart",
        "output_matrix_farms",
        "output_matrix_total"
      )],
      zone_data = model$LD$zone_data
    ),
    data_path
  )

  template_path <- system.file(
    "templates",
    "simulation-report-template.qmd",
    package = "optilok"
  )
  template <- paste(readLines(template_path, warn = FALSE), collapse = "\n")

  rendered <- glue::glue(
    template,
    title = title,
    date = as.character(Sys.Date()),
    data_rds = basename(data_path),
    disease = model$Disease,
    contact_mode = model$contact_mode,
    lok_start = model$simulations$lokStart,
    mnd_start = model$simulations$mndStart,
    .open = "{{",
    .close = "}}"
  )
  writeLines(rendered, path)

  if (isTRUE(open)) {
    utils::file.edit(path)
  }
  if (isTRUE(render)) {
    if (!requireNamespace("quarto", quietly = TRUE)) {
      stop(
        "Package 'quarto' (or the Quarto CLI) is required to render. ",
        "Install with: install.packages('quarto')",
        call. = FALSE
      )
    }
    quarto::quarto_render(path)
  }

  invisible(path)
}
