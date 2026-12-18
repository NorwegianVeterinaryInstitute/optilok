test_that("inspect_altrep_cpp: plain matrix reports non-ALTREP", {
  m <- matrix(1:9 * 1.0, nrow = 3)
  info <- inspect_altrep_cpp(m)
  expect_false(info$is_altrep)
  expect_false(info$zero_copy)
})

test_that("inspect_altrep_cpp: ALTREP is zero-copy on Linux", {
  skip_if_not_installed("mori")
  skip_on_os("windows") # mori materialises to plain REALSXP on Windows

  m <- matrix(runif(1000), nrow = 100)
  s <- mori::share(m)
  info <- inspect_altrep_cpp(s)
  expect_true(
    info$is_altrep,
    label = "mori::share() should produce an ALTREP vector on Linux"
  )
  expect_true(
    info$zero_copy,
    label = "ALTREP data pointer should be immediately available (zero-copy)"
  )
})

test_that("mirai+mori path gives identical results to sequential (same seed)", {
  skip_if_not_installed("mori")
  skip_if_not_installed("mirai")

  td <- system.file("testdata", package = "optilok")
  sim_data <- load_simulation_data(
    data_path = td,
    company_last_month = "X201208",
    tmin_start = "X201203",
    tmin_end = "X201206"
  )

  run_args <- list(
    lokStart = "12345_gen1",
    mndStart = "X201203",
    predMnder = 5,
    innenKm = 50,
    antallTestes = 5,
    tidTilUtslaktet = 2,
    sims = 20,
    seed = 99
  )

  old_opt <- getOption("optilok.sequential")
  on.exit(
    {
      options(optilok.sequential = old_opt)
      if (mirai::status()$connections > 0L) mirai::daemons(0)
    },
    add = TRUE
  )

  # Sequential baseline
  model_seq <- new_model(
    disease = "PD",
    contact_mode = "Distance_only",
    sim_data = sim_data
  )
  options(optilok.sequential = TRUE)
  do.call(model_seq$run_simulation, run_args)

  # mirai + mori path: pre-start one daemon so run_simulation uses mirai
  options(optilok.sequential = NULL)
  mirai::daemons(1L)
  mirai::everywhere(library(optilok))

  model_par <- new_model(
    disease = "PD",
    contact_mode = "Distance_only",
    sim_data = sim_data
  )
  do.call(model_par$run_simulation, run_args)

  expect_identical(
    model_seq$simulations$output_matrix_farms,
    model_par$simulations$output_matrix_farms,
    label = "mirai+mori path must give identical results to sequential with same seed"
  )
})
