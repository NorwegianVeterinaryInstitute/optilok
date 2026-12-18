# Tests for run_simulation() output and the C++ simulation core.

# Use sequential mode throughout so tests don't spin up mirai workers.
options(optilok.sequential = TRUE)

# ── error handling ────────────────────────────────────────────────────────────

test_that("run_simulation() errors when tminusentilen_alle is not set", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  model <- PDModel$new(
    Disease = "PD",
    contact_mode = "Distance_only",
    distAlle_ref = sd$distAlle,
    contact_list_ref = sd$contact_list,
    CompanyAlle_ref = sd$CompanyAlle,
    aLaksOgOrretAlle_ref = sd$aLaksOgOrretAlle,
    vLaksOgOrretAlle_ref = sd$vLaksOgOrretAlle,
    logvektetaLaksOgOrretAlle_ref = sd$logvektetaLaksOgOrretAlle,
    logvektetvLaksOgOrretAlle_ref = sd$logvektetvLaksOgOrretAlle,
    aktiv_ref = sd$aktiv,
    zone_data_ref = sd$zone_data
  )
  # tminusentilen_alle deliberately NOT set

  expect_error(
    model$run_simulation(
      lokStart = "12345_gen1",
      mndStart = "X201203",
      predMnder = 2L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "tminusentilen_alle"
  )
})

test_that("run_simulation() errors clearly when lokStart is unknown", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  expect_error(
    m$run_simulation(
      lokStart = "BOGUS_gen1",
      mndStart = "X201203",
      predMnder = 2L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "lokStart.*BOGUS_gen1|BOGUS_gen1.*not found"
  )
})

test_that("run_simulation() suggests generation IDs when a bare farm ID is passed", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  # "12345" exists as 12345_gen1 and 12345_gen2 — error should hint at them
  expect_error(
    m$run_simulation(
      lokStart = "12345",
      mndStart = "X201203",
      predMnder = 2L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "12345_gen1"
  )
})

test_that("run_simulation() handles a simulation window that spans a generation gap", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  # Farm 12345 in testdata: active X201201-X201203, gap at X201204, active X201205-X201208.
  # Starting from gen1 at X201201 with predMnder=5 spans the gap (X201201-X201206).
  expect_no_error(
    m$run_simulation(
      lokStart = "12345_gen1",
      mndStart = "X201201",
      predMnder = 5L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 5L
    )
  )
  omf <- m$simulations$output_matrix_farms
  expect_true(all(grepl("_gen[0-9]+$", rownames(omf))))
  expect_true(all(omf >= 0 & omf <= 100, na.rm = TRUE))
  # Both generations of farm 12345 should appear in results
  expect_true(any(grepl("^12345_gen", rownames(omf))))
})

test_that("run_simulation() errors clearly when mndStart is unknown", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  expect_error(
    m$run_simulation(
      lokStart = "12345_gen1",
      mndStart = "X999901",
      predMnder = 2L,
      innenKm = 50,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 2L
    ),
    regexp = "mndStart.*X999901|X999901.*not found"
  )
})

# ── output structure ──────────────────────────────────────────────────────────

# Run once and reuse across structure tests.
.run_sim_once <- local({
  cache <- new.env()
  function() {
    if (!is.null(cache$result)) {
      return(cache$result)
    }
    sd <- sim_fixture()
    if (is.null(sd)) {
      return(NULL)
    }
    m <- model_fixture(sd)
    m$run_simulation(
      lokStart = "12345_gen1",
      mndStart = "X201203",
      predMnder = 5L,
      innenKm = 50L,
      antallTestes = 5L,
      tidTilUtslaktet = 2L,
      sims = 10L
    )
    cache$result <- m$simulations
    cache$result
  }
})

test_that("run_simulation() sets self$simulations with its named elements", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  sims <- .run_sim_once()

  expect_named(
    sims,
    c(
      "lokStart",
      "mndStart",
      "Infected_all",
      "output_matrix_farms",
      "output_matrix_total",
      "active_LaksOgOrret_sim_all"
    )
  )
})

test_that("output_matrix_farms has correct shape and value range", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  sims <- .run_sim_once()
  omf <- sims$output_matrix_farms

  # 4 columns, one per horizon
  expect_equal(ncol(omf), 4L)
  expect_equal(
    colnames(omf),
    c("inf_3_months", "inf_6_months", "inf_12_months", "inf_24_months")
  )

  # Percentages must be in [0, 100]
  expect_true(all(omf >= 0 & omf <= 100, na.rm = TRUE))

  # Row names are generation IDs
  expect_true(all(grepl("_gen[0-9]+$", rownames(omf))))
})

test_that("output_matrix_total has correct shape and value range", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  sims <- .run_sim_once()
  omt <- sims$output_matrix_total

  # One row per simulation
  expect_equal(nrow(omt), 10L)
  expect_equal(rownames(omt), paste0("Sim_", 1:10))
  expect_equal(
    colnames(omt),
    c("inf_3_months", "inf_6_months", "inf_12_months", "inf_24_months")
  )

  # Counts are non-negative integers; cannot exceed the number of farms
  n_farms <- nrow(sims$output_matrix_farms)
  expect_true(all(omt >= 0))
  expect_true(all(omt <= n_farms))
})

test_that("Infected_all has correct dimensions and dimnames", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  sims <- .run_sim_once()
  inf_all <- sims$Infected_all

  expect_equal(length(dim(inf_all)), 3L) # 3-D array

  n_farms <- nrow(sims$output_matrix_farms)
  n_mnd <- 6L # predMnder = 5 → 6 months
  n_sims <- 10L

  expect_equal(dim(inf_all), c(n_farms, n_mnd, n_sims))

  # Dimnames: farms, months, simulation labels
  expect_true(all(grepl("_gen[0-9]+$", dimnames(inf_all)[[1]])))
  expect_true(all(grepl("^X[0-9]{6}$", dimnames(inf_all)[[2]])))
  expect_equal(dimnames(inf_all)[[3]], paste0("simulation_", 1:10))
})

test_that("active_LaksOgOrret_sim_all has same dimensions as Infected_all", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  sims <- .run_sim_once()

  expect_equal(dim(sims$active_LaksOgOrret_sim_all), dim(sims$Infected_all))
  expect_equal(
    dimnames(sims$active_LaksOgOrret_sim_all),
    dimnames(sims$Infected_all)
  )
})

test_that("6-month horizon is always >= 3-month horizon for every farm", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  omf <- .run_sim_once()$output_matrix_farms

  expect_true(all(omf[, "inf_6_months"] >= omf[, "inf_3_months"]))
})

# ── C++ core: run_one_sim_cpp ─────────────────────────────────────────────────

test_that("run_one_sim_cpp() returns a list with the four expected matrices", {
  n_lok <- 2L
  n_mnd <- 3L
  I0 <- 0.01

  aLaks <- matrix(1e6, nrow = n_lok, ncol = n_mnd)
  Inf0 <- matrix(0, nrow = n_lok, ncol = n_mnd)
  Suc0 <- matrix(1, nrow = n_lok, ncol = n_mnd)
  Rec0 <- matrix(0, nrow = n_lok, ncol = n_mnd)
  Inf0[1, 1] <- I0
  Suc0[1, 1] <- 1 - I0

  ones_mat <- matrix(1, nrow = n_lok, ncol = n_mnd)
  dist_mat <- matrix(c(0, 10, 10, 0), nrow = n_lok)
  cube <- array(NA_real_, dim = c(n_lok, n_lok, n_mnd))
  comp_mat <- matrix(0L, nrow = n_lok, ncol = n_mnd)
  storage.mode(comp_mat) <- "integer"
  eta_vec <- rep(1, 12)
  cal_months <- as.integer(c(0, 1, 2))
  lbt_vec <- rep(0.01, n_mnd)

  result <- run_one_sim_cpp(
    aLaks,
    Inf0,
    Suc0,
    Rec0,
    ones_mat,
    ones_mat,
    ones_mat,
    dist_mat,
    cube,
    comp_mat,
    eta_vec,
    cal_months,
    lbt_vec,
    phi = 0.94,
    phiC = 0,
    phiF = 0.94,
    alpha_p = 0.24,
    gamma_p = 0,
    theta0 = -10,
    zeta = 1,
    ny = 0.5,
    kappa0 = -1,
    I0 = I0,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    lokStart_idx = 0L
  )

  expect_named(
    result,
    c("Infected", "Suscept", "Recovered", "aLaksOgOrret_sim")
  )
})

test_that("run_one_sim_cpp() output matrices have the same dimensions as input", {
  n_lok <- 3L
  n_mnd <- 4L
  I0 <- 0.01

  aLaks <- matrix(1e6, nrow = n_lok, ncol = n_mnd)
  Inf0 <- matrix(0, nrow = n_lok, ncol = n_mnd)
  Inf0[1, 1] <- I0
  Suc0 <- matrix(1, nrow = n_lok, ncol = n_mnd)
  Suc0[1, 1] <- 1 - I0
  Rec0 <- matrix(0, nrow = n_lok, ncol = n_mnd)
  ones <- matrix(1, nrow = n_lok, ncol = n_mnd)
  dist <- matrix(10, nrow = n_lok, ncol = n_lok)
  diag(dist) <- 0
  cube <- array(NA_real_, dim = c(n_lok, n_lok, n_mnd))
  comp <- matrix(0L, nrow = n_lok, ncol = n_mnd)
  storage.mode(comp) <- "integer"

  result <- run_one_sim_cpp(
    aLaks,
    Inf0,
    Suc0,
    Rec0,
    ones,
    ones,
    ones,
    dist,
    cube,
    comp,
    rep(1, 12),
    as.integer(0:3),
    rep(0.01, n_mnd),
    phi = 0.94,
    phiC = 0,
    phiF = 0.94,
    alpha_p = 0.24,
    gamma_p = 0,
    theta0 = -10,
    zeta = 1,
    ny = 0.5,
    kappa0 = -1,
    I0 = I0,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    lokStart_idx = 0L
  )

  expect_equal(dim(result$Infected), c(n_lok, n_mnd))
  expect_equal(dim(result$Suscept), c(n_lok, n_mnd))
  expect_equal(dim(result$Recovered), c(n_lok, n_mnd))
})

test_that("run_one_sim_cpp() initialises the starting farm as infected", {
  n_lok <- 2L
  n_mnd <- 2L
  I0 <- 0.05
  aLaks <- matrix(1e6, n_lok, n_mnd)
  Inf0 <- matrix(0, n_lok, n_mnd)
  Inf0[1, 1] <- I0
  Suc0 <- matrix(1, n_lok, n_mnd)
  Suc0[1, 1] <- 1 - I0
  Rec0 <- matrix(0, n_lok, n_mnd)
  ones <- matrix(1, n_lok, n_mnd)
  dist <- matrix(c(0, 50, 50, 0), n_lok, n_lok)
  cube <- array(NA_real_, dim = c(n_lok, n_lok, n_mnd))
  comp <- matrix(0L, n_lok, n_mnd)
  storage.mode(comp) <- "integer"

  result <- run_one_sim_cpp(
    aLaks,
    Inf0,
    Suc0,
    Rec0,
    ones,
    ones,
    ones,
    dist,
    cube,
    comp,
    rep(1, 12),
    as.integer(c(0L, 1L)),
    rep(0.01, n_mnd),
    phi = 0.94,
    phiC = 0,
    phiF = 0.94,
    alpha_p = 0.24,
    gamma_p = 0,
    theta0 = -10,
    zeta = 1,
    ny = 0.5,
    kappa0 = -1,
    I0 = I0,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    lokStart_idx = 0L
  )

  # Starting farm (row 1, col 1) should have the seed infection
  expect_equal(result$Infected[1, 1], I0)
  expect_equal(result$Suscept[1, 1], 1 - I0)
})

# ── integration: PO-based neighbourhood ──────────────────────────────────────

test_that("run_simulation() with PO filter produces valid output", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- model_fixture(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 5L,
    PO = 1L,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 5L
  )

  sims <- m$simulations
  expect_named(
    sims,
    c(
      "lokStart",
      "mndStart",
      "Infected_all",
      "output_matrix_farms",
      "output_matrix_total",
      "active_LaksOgOrret_sim_all"
    )
  )

  # Only farms from zone 1 (12345, 23456, 45678) should appear
  farm_names <- rownames(sims$output_matrix_farms)
  expect_true(all(grepl("^12345|^23456|^45678", farm_names)))
  expect_false(any(grepl("^34567|^56789|^67890", farm_names)))
})

test_that("horizon_idx covers start month plus the horizon (#75)", {
  # Long window: every horizon is start + N months
  expect_equal(horizon_idx(30L, 3L), 1:4)
  expect_equal(horizon_idx(30L, 6L), 1:7)
  expect_equal(horizon_idx(30L, 12L), 1:13)
  expect_equal(horizon_idx(30L, 24L), 1:25)

  # predMnder = 24 (n_mnd = 25): 24-month horizon uses all columns
  expect_equal(horizon_idx(25L, 24L), 1:25)

  # Short window: capped at n_mnd
  expect_equal(horizon_idx(6L, 12L), 1:6)
  expect_equal(horizon_idx(6L, 24L), 1:6)
})
