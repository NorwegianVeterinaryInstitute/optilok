library(httr2)

base_url <- Sys.getenv("PDSIM_API_URL", "http://localhost:8000")

# ── Helpers ────────────────────────────────────────────────────────────────────

perform <- function(req) {
  req |>
    req_error(is_error = \(r) FALSE) |>
    req_perform()
}

json <- function(resp) resp_body_json(resp, simplifyVector = TRUE)

# ── Health ────────────────────────────────────────────────────────────────────

health <- request(base_url) |>
  req_url_path_append("health") |>
  perform()

str(json(health))

# ── Metadata (summary) ────────────────────────────────────────────────────────

meta <- request(base_url) |>
  req_url_path_append("metadata") |>
  perform()

str(json(meta))

# ── Simulate ──────────────────────────────────────────────────────────────────

sim_body <- list(
  lokStart = "15118_gen4",
  mndStart = "X201605",
  predMnder = 6L,
  innenKm = 100,
  antallTestes = 3L,
  tidTilUtslaktet = 2L,
  sims = 10L,
  seed = 42L,
  disease = "PD",
  contact_mode = "Distance_only"
)

sim_request <- function() {
  request(base_url) |>
    req_url_path_append("simulate") |>
    req_method("POST") |>
    req_body_json(sim_body) |>
    perform()
}

result <- json(sim_request())
if (!is.null(result$error)) {
  cat("Error:", result$error, "\n")
  stop("Simulation failed")
}
cat("Farms in result:", length(result), "\n")

# ── Seed reproducibility check ────────────────────────────────────────────────
# Same seed → identical result across calls.

result2 <- json(sim_request())
cat(
  "Seed reproducibility (call 1 == call 2):",
  isTRUE(all.equal(result, result2)),
  "\n"
)

# ── Result summary ────────────────────────────────────────────────────────────

api_res <- do.call(rbind, lapply(result, data.frame))
cat("\nTop farms by 24-month infection probability:\n")
print(head(api_res[order(-api_res$inf_24_months), ], 10))
