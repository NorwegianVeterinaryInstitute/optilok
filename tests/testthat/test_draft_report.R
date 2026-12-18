# Tests for draft_simulation_report().

options(optilok.sequential = TRUE)

test_that("draft_simulation_report() errors before run_simulation()", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)

  tmp <- tempfile("draft_report_test")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  path <- file.path(tmp, "report.qmd")

  expect_error(
    draft_simulation_report(m, path = path, open = FALSE),
    regexp = "run_simulation"
  )
})

test_that("draft_simulation_report() writes a .qmd and a sidecar .rds", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 2L,
    innenKm = 50,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 2L
  )

  tmp <- tempfile("draft_report_test")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  path <- file.path(tmp, "report.qmd")

  result <- draft_simulation_report(m, path = path, open = FALSE)

  expect_equal(result, path)
  expect_true(file.exists(path))
  expect_true(file.exists(file.path(tmp, "report_data.rds")))

  qmd_text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_match(qmd_text, "Simulation report", fixed = TRUE)
  expect_match(qmd_text, "## Interpretation", fixed = TRUE)
  expect_match(qmd_text, "## Recommendation", fixed = TRUE)
  expect_no_match(qmd_text, "\\{\\{") # all placeholders substituted

  sidecar <- readRDS(file.path(tmp, "report_data.rds"))
  expect_named(sidecar, c("simulations", "zone_data"))
  expect_named(
    sidecar$simulations,
    c("lokStart", "mndStart", "output_matrix_farms", "output_matrix_total")
  )
  expect_match(qmd_text, "Starting farm: **12345_gen1**", fixed = TRUE)
  expect_true(all(
    c("Longitude_WGS84", "Latitude_WGS84") %in% names(sidecar$zone_data)
  ))
})

test_that("draft_simulation_report() requires a .qmd path", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 2L,
    innenKm = 50,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 2L
  )

  tmp <- tempfile("draft_report_test")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  expect_error(
    draft_simulation_report(m, path = file.path(tmp, "report"), open = FALSE),
    regexp = "must end in '\\.qmd'"
  )
})

test_that("draft_simulation_report() refuses to overwrite an existing sidecar .rds", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 2L,
    innenKm = 50,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 2L
  )

  tmp <- tempfile("draft_report_test")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  path <- file.path(tmp, "report.qmd")

  # Sidecar .rds exists from an unrelated prior run, but the .qmd doesn't yet.
  saveRDS(list(unrelated = TRUE), file.path(tmp, "report_data.rds"))

  expect_error(
    draft_simulation_report(m, path = path, open = FALSE),
    regexp = "already exist"
  )
})

test_that("draft_simulation_report() refuses to overwrite by default", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 2L,
    innenKm = 50,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 2L
  )

  tmp <- tempfile("draft_report_test")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  path <- file.path(tmp, "report.qmd")

  draft_simulation_report(m, path = path, open = FALSE)

  expect_error(
    draft_simulation_report(m, path = path, open = FALSE),
    regexp = "already exist"
  )
  expect_no_error(
    draft_simulation_report(m, path = path, open = FALSE, overwrite = TRUE)
  )
})
