# Tests for available_start_months() and the mndStart validation in
# run_simulation() that uses it.

options(optilok.sequential = TRUE)

# ── available_start_months() ─────────────────────────────────────────────────

# Small aktiv matrix: farm A active months 1-3, farm B active months 5-8.
toy_sim_data <- function(tmin_months = NULL) {
  months <- sprintf("X2012%02d", 1:8)
  aktiv <- rbind(
    A_gen1 = c(1, 1, 1, 0, 0, 0, 0, 0),
    B_gen1 = c(0, 0, 0, 0, 1, 1, 1, NA)
  )
  colnames(aktiv) <- months
  sd <- list(aktiv = aktiv)
  if (!is.null(tmin_months)) {
    sd$tminusentilen_alle <- data.frame(
      Months = tmin_months,
      tminusentilen = 0
    )
  }
  sd
}

test_that("available_start_months() returns months where the farm is active", {
  sd <- toy_sim_data()
  expect_equal(
    available_start_months(sd, "A_gen1"),
    c("X201201", "X201202", "X201203")
  )
  # NA in aktiv counts as inactive
  expect_equal(
    available_start_months(sd, "B_gen1"),
    c("X201205", "X201206", "X201207")
  )
})

test_that("available_start_months() drops starts whose window runs past the data", {
  sd <- toy_sim_data()
  expect_equal(
    available_start_months(sd, "A_gen1", predMnder = 6L),
    c("X201201", "X201202")
  )
  expect_equal(
    available_start_months(sd, "B_gen1", predMnder = 2L),
    c("X201205", "X201206")
  )
  expect_equal(
    available_start_months(sd, "A_gen1", predMnder = 8L),
    character(0)
  )
})

test_that("available_start_months() requires the window to be in tminusentilen_alle", {
  sd <- toy_sim_data(tmin_months = sprintf("X2012%02d", 2:8))
  expect_equal(
    available_start_months(sd, "A_gen1", predMnder = 1L),
    c("X201202", "X201203")
  )
})

test_that("available_start_months() returns nothing for an unknown farm", {
  expect_equal(
    available_start_months(toy_sim_data(), "BOGUS_gen1"),
    character(0)
  )
})

test_that("available_start_months() works on loaded testdata", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  # Farm 12345: gen1 active X201201-X201203, gen2 active X201205-X201208.
  expect_equal(
    available_start_months(sd, "12345_gen1", predMnder = 5L),
    c("X201201", "X201202", "X201203")
  )
  expect_equal(
    available_start_months(sd, "12345_gen2", predMnder = 2L),
    c("X201205", "X201206")
  )
})

# ── run_simulation() validation ──────────────────────────────────────────────

test_that("run_simulation() errors when the farm is inactive at mndStart", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  expect_error(
    m$run_simulation(
      lokStart = "12345_gen1",
      mndStart = "X201205",
      predMnder = 2L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "Valid start months: X201201, X201202, X201203"
  )
})

test_that("run_simulation() errors when the window runs past the data", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  expect_error(
    m$run_simulation(
      lokStart = "12345_gen2",
      mndStart = "X201207",
      predMnder = 5L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "not a valid start"
  )
})
