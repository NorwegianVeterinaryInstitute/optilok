# Tests for PDModel construction, model_methods, and find_neighbors.

# Use sequential mode so tests don't depend on the installed package version
# being loaded on mirai workers.
options(optilok.sequential = TRUE)

# ── construction ──────────────────────────────────────────────────────────────

test_that("PDModel$new() succeeds for all supported Disease/contact_mode combinations", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  combos <- list(
    c("PD", "Distance_only"),
    c("PD", "Distance_only_2020"),
    c("PD", "hydro_Yearly"),
    c("ISA", "Distance_only"),
    c("ISA", "hydro_Yearly"),
    c("ISA", "hydro_Monthly")
  )

  for (combo in combos) {
    model <- model_fixture(sd, disease = combo[1], contact_mode = combo[2])
    expect_s3_class(model, "PDModel")
    expect_equal(model$Disease, combo[1])
    expect_equal(model$contact_mode, combo[2])
  }
})

test_that("PDModel$new() loads the correct parameter set", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  expect_type(model$params, "list")
  # PD Distance_only params include these keys
  expect_true(all(
    c(
      "phiS",
      "phiF",
      "alphaS",
      "tauN",
      "tauW",
      "psi0",
      "psi1",
      "zeta",
      "kappa0",
      "I0"
    ) %in%
      names(model$params)
  ))
})

test_that("PDModel$new() errors on unsupported Disease/contact_mode combination", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  expect_error(
    model_fixture(sd, disease = "UNKNOWN", contact_mode = "Distance_only"),
    regexp = "Unsupported"
  )
  expect_error(
    model_fixture(sd, disease = "PD", contact_mode = "hydro_Monthly"),
    regexp = "Unsupported"
  )
})

test_that("PDModel$new() stores all LD data references", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  expect_named(
    model$LD,
    c(
      "distAlle",
      "contact_list",
      "CompanyAlle",
      "aLaksOgOrretAlle",
      "vLaksOgOrretAlle",
      "logvektetaLaksOgOrretAlle",
      "logvektetvLaksOgOrretAlle",
      "aktiv",
      "zone_data"
    )
  )
  # References, not copies — same object identity
  expect_identical(model$LD$aLaksOgOrretAlle, sd$aLaksOgOrretAlle)
  expect_identical(model$LD$distAlle, sd$distAlle)
})

test_that("PDModel$new() binds all expected model_methods", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  expected <- c(
    "find_neighbors",
    "seqMonth",
    "lambdait",
    "lambdaijDistance",
    "lambdaijContact",
    "lambdajz",
    "lambdaix",
    "lambdaiOther",
    "lambdabt",
    "lambdaiprev",
    "deltaiSusc",
    "Ij",
    "kappait",
    "eta",
    "align_A_to_B"
  )
  expect_true(
    all(expected %in% names(model$model_methods)),
    label = "model_methods contains all expected function names"
  )
  expect_true(all(sapply(model$model_methods, is.function)))
})

# ── seqMonth ──────────────────────────────────────────────────────────────────

test_that("seqMonth() generates the correct month sequence", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  result <- model$model_methods$seqMonth("X201203", 5L)

  expect_length(result, 6L) # predMnder + 1
  expect_equal(result[1], "X201203")
  expect_equal(result[6], "X201208")
  expect_true(all(grepl("^X[0-9]{6}$", result)))
})

test_that("seqMonth() handles year boundary correctly", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  result <- model$model_methods$seqMonth("X201211", 2L)
  expect_equal(result, c("X201211", "X201212", "X201301"))
})

# ── find_neighbors ────────────────────────────────────────────────────────────

test_that("find_neighbors() returns farms within radius (innenKm)", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  # All testdata farms are within 50 km (as confirmed in demo.r)
  neighbors <- model$model_methods$find_neighbors("12345_gen1", innenKm = 50)
  expect_type(neighbors, "character")
  expect_true("12345_gen1" %in% neighbors) # starting farm is included
  expect_true(length(neighbors) >= 1L)
})

test_that("find_neighbors() returns farms in production zone (PO)", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  # Zone 1: 12345, 23456, 45678; zone 2: 34567; zone 3: 56789, 67890
  zone1 <- model$model_methods$find_neighbors("12345_gen1", PO = 1)
  expect_true(all(grepl("^12345|^23456|^45678", zone1)))
  expect_false(any(grepl("^34567|^56789|^67890", zone1)))

  zone2 <- model$model_methods$find_neighbors("34567_gen1", PO = 2)
  expect_true(all(grepl("^34567", zone2)))
})

test_that("find_neighbors() errors when both innenKm and PO are supplied", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  expect_error(
    model$model_methods$find_neighbors("12345_gen1", innenKm = 50, PO = 1),
    regexp = "both"
  )
})

test_that("find_neighbors() errors when neither innenKm nor PO is supplied", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  expect_error(
    model$model_methods$find_neighbors("12345_gen1"),
    regexp = "no defined PO or radius"
  )
})

test_that("find_neighbors() errors when lokStart is not in the neighbour set", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")
  model <- model_fixture(sd)

  # Zone 2 has only farm 34567; lokStart is 12345_gen1 which is not in zone 2
  expect_error(
    model$model_methods$find_neighbors("12345_gen1", PO = 2),
    regexp = "index farm is not in PO"
  )
})

# ── new_model() factory ───────────────────────────────────────────────────────

test_that("new_model() produces a ready-to-use PDModel with tminusentilen_alle set", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  expect_s3_class(m, "PDModel")
  expect_equal(m$Disease, "PD")
  expect_equal(m$contact_mode, "Distance_only")
  expect_false(is.null(m$tminusentilen_alle))
  expect_identical(m$tminusentilen_alle, sd$tminusentilen_alle)
  expect_identical(m$LD$aLaksOgOrretAlle, sd$aLaksOgOrretAlle)
})

test_that("new_model() respects disease and contact_mode arguments", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd, disease = "ISA", contact_mode = "hydro_Yearly")
  expect_equal(m$Disease, "ISA")
  expect_equal(m$contact_mode, "hydro_Yearly")
})

test_that("new_model() errors when a required field is missing from sim_data", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  bad_sd <- sd[setdiff(names(sd), "tminusentilen_alle")]
  expect_error(new_model(bad_sd), regexp = "tminusentilen_alle")
})

# ── PDModel$new() with tminusentilen_alle parameter ───────────────────────────

test_that("PDModel$new() stores tminusentilen_alle when passed directly", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- PDModel$new(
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
    zone_data_ref = sd$zone_data,
    tminusentilen_alle = sd$tminusentilen_alle
  )
  expect_false(is.null(m$tminusentilen_alle))
  expect_identical(m$tminusentilen_alle, sd$tminusentilen_alle)
})

# ── print() method ────────────────────────────────────────────────────────────

test_that("print() output includes Disease, contact_mode, and 'not yet run'", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  output <- paste(capture.output(print(m)), collapse = "\n")

  expect_match(output, "PDModel", fixed = TRUE)
  expect_match(output, "PD", fixed = TRUE)
  expect_match(output, "Distance_only", fixed = TRUE)
  expect_match(output, "not yet run", fixed = TRUE)
})

test_that("print() reports 'run' after run_simulation() completes", {
  sd <- sim_fixture()
  skip_if(is.null(sd), "testdata not installed")

  m <- new_model(sd)
  m$run_simulation(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 2L,
    innenKm = 50,
    antallTestes = 5L,
    tidTilUtslaktet = 2L,
    sims = 2L
  )
  output <- paste(capture.output(print(m)), collapse = "\n")
  expect_match(output, "\\brun\\b")
  expect_no_match(output, "not yet run")
})
