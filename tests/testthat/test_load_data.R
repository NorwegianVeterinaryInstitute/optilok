test_that("load_simulation_data() returns expected structure with dummy data", {
  td <- system.file("testdata", package = "optilok")
  skip_if(nchar(td) == 0, "testdata not installed")

  result <- load_simulation_data(
    data_path = td,
    hydrodynamics_file = file.path(td, "hydrodynamics_contact_monthly.txt"),
    company_last_month = "X201208",
    tmin_start = "X201203",
    tmin_end = "X201206"
  )

  # Return value is a named list
  expect_type(result, "list")
  expect_named(
    result,
    c(
      "distAlle",
      "contact_list",
      "CompanyAlle",
      "aLaksOgOrretAlle",
      "vLaksOgOrretAlle",
      "logvektetaLaksOgOrretAlle",
      "logvektetvLaksOgOrretAlle",
      "fLaksOgOrretAlle",
      "loss_LaksOgOrretAlle",
      "stocked_LaksOgOrretAlle",
      "aktiv",
      "zone_data",
      "tminusentilen_alle"
    )
  )

  # 6 input farms → 7 farm-generations (farm 12345 has 2 generations)
  expect_equal(nrow(result$aLaksOgOrretAlle), 7L)

  # 8 months (expand_to_generation keeps cols from X201201 onward)
  expect_equal(ncol(result$aLaksOgOrretAlle), 8L)

  # Generation row names have expected pattern
  gen_names <- rownames(result$aLaksOgOrretAlle)
  expect_true(all(grepl("_gen[0-9]+$", gen_names)))
  expect_true("12345_gen1" %in% gen_names)
  expect_true("12345_gen2" %in% gen_names) # inactive month creates 2nd gen

  # distAlle is square with generation row/col names
  expect_equal(nrow(result$distAlle), ncol(result$distAlle))
  expect_equal(rownames(result$distAlle), colnames(result$distAlle))

  # contact_list has 13 elements (12 monthly + 1 yearly average)
  expect_length(result$contact_list, 13L)
  expect_true(all(sapply(result$contact_list[1:12], is.matrix)))

  # tminusentilen_alle is loaded from the bundled RDS (157 rows, full production range)
  expect_equal(nrow(result$tminusentilen_alle), 157L)
  expect_false(anyNA(result$tminusentilen_alle$tminusentilen))

  # testdata months (X201201-X201208) fall before the fitted ramp window → all -1
  tmq <- setNames(
    result$tminusentilen_alle$tminusentilen,
    result$tminusentilen_alle$Months
  )
  expect_equal(tmq["X201203"], c(X201203 = -1))
  expect_equal(tmq["X201206"], c(X201206 = -1))
  expect_equal(tmq["X201201"], c(X201201 = -1))
  expect_equal(tmq["X201208"], c(X201208 = -1))

  # zone_data carries the real production zone-file schema, including coordinates
  expect_named(
    result$zone_data,
    c(
      "LokNr",
      "sone",
      "EastUTM_33N_WGS84",
      "NorthUTM_33N_WGS84",
      "Longitude_WGS84",
      "Latitude_WGS84"
    )
  )
  expect_equal(
    result$zone_data$LokNr,
    c(12345L, 23456L, 34567L, 45678L, 56789L, 67890L)
  )
  expect_false(anyNA(result$zone_data$Longitude_WGS84))
  expect_false(anyNA(result$zone_data$Latitude_WGS84))
  farm_12345 <- result$zone_data[result$zone_data$LokNr == 12345L, ]
  expect_equal(farm_12345$Longitude_WGS84, 5.19)
  expect_equal(farm_12345$Latitude_WGS84, 60.47)
})
