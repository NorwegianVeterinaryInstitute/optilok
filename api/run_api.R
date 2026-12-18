# used to run api interactively for testing

library(plumber2)
api("_server.yml") |>
  api_run()
