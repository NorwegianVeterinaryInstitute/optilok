# Shared test fixtures — loaded automatically by testthat before all test files.

# Load testdata and return a sim_data list, or NULL if testdata is absent.
sim_fixture <- function() {
  td <- system.file("testdata", package = "optilok")
  if (nchar(td) == 0L) {
    return(NULL)
  }
  load_simulation_data(
    data_path = td,
    company_last_month = "X201208",
    tmin_start = "X201203",
    tmin_end = "X201206"
  )
}

# Build a PDModel from sim_data via the new_model() factory.
model_fixture <- function(
  sim_data,
  disease = "PD",
  contact_mode = "Distance_only"
) {
  new_model(sim_data, disease = disease, contact_mode = contact_mode)
}
