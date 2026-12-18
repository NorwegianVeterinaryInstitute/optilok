# Tests for summarise_infection_probabilities() and plot_simulation_results().

options(optilok.sequential = TRUE)

# ── summarise_infection_probabilities() ────────────────────────────────────────

test_that("summarise_infection_probabilities() errors before run_simulation()", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)

  expect_error(
    summarise_infection_probabilities(m$simulations),
    regexp = "run_simulation"
  )
})

test_that("summarise_infection_probabilities() returns a ranked data frame", {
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

  df <- summarise_infection_probabilities(m$simulations, "inf_3_months")

  expect_s3_class(df, "data.frame")
  expect_named(df, c("farm_id", "lok_nr", "value"))
  expect_true(nrow(df) >= 1L)
  expect_true(all(diff(df$value) <= 0)) # sorted descending
  expect_equal(df$lok_nr, sub("_gen\\d+$", "", df$farm_id))
})

test_that("summarise_infection_probabilities() errors on an unknown horizon", {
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

  expect_error(
    summarise_infection_probabilities(m$simulations, "inf_99_months"),
    regexp = "horizon must be one of"
  )
})

# ── plot_simulation_results() ────────────────────────────────────────────────────

test_that("plot_simulation_results() errors cleanly before run_simulation()", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  m <- model_fixture(sd)

  expect_error(plot_simulation_results(m), regexp = "run_simulation")
})

test_that("plot_simulation_results() 'farms' mode runs without error", {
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

  grDevices::pdf(nullfile())
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(plot_simulation_results(m, which = "farms"))
  expect_no_error(plot_simulation_results(m, which = "farms", top_n = 2L))
})

test_that("plot_simulation_results() 'distribution' mode runs without error", {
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

  grDevices::pdf(nullfile())
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(plot_simulation_results(m, which = "distribution"))
  expect_no_error(plot_simulation_results(
    m,
    which = "distribution",
    horizon = "inf_12_months"
  ))
})

test_that("plot_simulation_results() errors on an unknown horizon in 'distribution' mode", {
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

  grDevices::pdf(nullfile())
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_error(
    plot_simulation_results(
      m,
      which = "distribution",
      horizon = "inf_99_months"
    ),
    regexp = "horizon must be one of"
  )
})

test_that("plot_simulation_results() 'map' mode runs without error", {
  skip_if_not_installed("maps")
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

  grDevices::pdf(nullfile())
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(plot_simulation_results(m, which = "map"))
})

test_that("plot_simulation_results() 'map' mode errors without coordinate data", {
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
  m$LD$zone_data <- m$LD$zone_data[, c("LokNr", "sone")]

  expect_error(
    plot_simulation_results(m, which = "map"),
    regexp = "No coordinate data available"
  )
})

# ── starting farm highlight ──────────────────────────────────────────────────

test_that("run_simulation() records the starting farm and month", {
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

  expect_equal(m$simulations$lokStart, "12345_gen1")
  expect_equal(m$simulations$mndStart, "X201203")
  expect_true(
    any(is_start_farm(
      rownames(m$simulations$output_matrix_farms),
      "12345_gen1"
    ))
  )
})

test_that("is_start_farm() marks only the starting generation", {
  ids <- c("12345_gen1", "12345_gen2", "23456_gen1")
  expect_equal(is_start_farm(ids, "12345_gen1"), c(TRUE, FALSE, FALSE))
  # Results saved before lokStart was recorded: nothing marked
  expect_equal(is_start_farm(ids, NULL), c(FALSE, FALSE, FALSE))
})

test_that("plot_simulation_results() 'farms' mode works without lokStart", {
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
  m$simulations$lokStart <- NULL

  grDevices::pdf(nullfile())
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(plot_simulation_results(m, which = "farms"))
})
