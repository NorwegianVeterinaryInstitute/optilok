library(optilok)
library(plumber2)
library(swagger)

# ── Load data once at server start-up ─────────────────────────────────────────
# Production:  set PDSIM_PIN_NAME to the Posit Connect pin (e.g. "user/sim_data").
#              Board credentials come from CONNECT_SERVER + CONNECT_API_KEY env vars.
# Development: leave PDSIM_PIN_NAME unset; data loaded from PDSIM_DATA_PATH directory
#              or falls back to the package testdata.
pin_name <- Sys.getenv("PDSIM_PIN_NAME")
sim_data <- if (nzchar(pin_name)) {
  board <- pins::board_connect()
  pins::pin_read(board, pin_name)
} else {
  data_path <- Sys.getenv(
    "PDSIM_DATA_PATH",
    unset = system.file("testdata", package = "optilok")
  )
  optilok::load_simulation_data(
    data_path = data_path,
    company_last_month = Sys.getenv("PDSIM_COMPANY_LAST_MONTH", "X202405"),
    tmin_start = if (nzchar(Sys.getenv("PDSIM_TMIN_START"))) {
      Sys.getenv("PDSIM_TMIN_START")
    } else {
      NULL
    },
    tmin_end = if (nzchar(Sys.getenv("PDSIM_TMIN_END"))) {
      Sys.getenv("PDSIM_TMIN_END")
    } else {
      NULL
    }
  )
}

# ── Serialisation helpers ─────────────────────────────────────────────────────
# Matrix with rownames → named list of column-value records
# Shape: row_name → { col_name: value, ... }
matrix_to_list <- function(mat) {
  lapply(setNames(seq_len(nrow(mat)), rownames(mat)), function(i) {
    as.list(mat[i, ])
  })
}

# ── API definition ─────────────────────────────────────────────────────────────

#* @plumber
function(api) {
  api_doc_setting(api, "swagger")
}

#* optilok API
#*
#* Stochastic fish-farm PD/ISA epidemic spread simulation
#* based on Aldrin et al. (2015).
#*
#* @version 0.6.0
#* @tag simulation Epidemic spread simulation
#* @tag metadata    Data discovery
#* @tag system      API health
"_API"

#* Health check
#* @get /health
#* @response 200:object Service status `{ status: "ok" }`
#* @tag system
function() {
  list(status = "ok")
}

#* Farm, month, and production-zone catalogue.
#*
#* Returns counts and ranges by default.
#* Pass `full=true` to get the complete farm ID and month-code lists.
#* Use these values to construct valid `/simulate` requests.
#*
#* @get /metadata
#* @query full:boolean Return full farm IDs and month codes instead of summary (default: false)
#* @response 200:object Metadata summary (or full lists when `full=true`)
#* @tag metadata
function(query) {
  farms <- rownames(sim_data$aLaksOgOrretAlle)
  months <- colnames(sim_data$aLaksOgOrretAlle)
  zones <- sort(unique(sim_data$zone_data$sone))
  if (isTRUE(as.logical(query$full))) {
    locations <- data.frame(
      lok_nr = as.character(sim_data$zone_data$LokNr),
      lat = sim_data$zone_data$Latitude_WGS84,
      lon = sim_data$zone_data$Longitude_WGS84,
      stringsAsFactors = FALSE
    )
    list(farms = farms, months = months, zones = zones, locations = locations)
  } else {
    list(
      farm_count = length(farms),
      month_range = list(first = months[1L], last = months[length(months)]),
      zones = zones
    )
  }
}

#* Valid start months for a farm generation.
#*
#* Months where `lokStart` is active and the whole window
#* `mndStart .. mndStart + predMnder` lies within the loaded data.
#* Any of these is a valid `mndStart` for `/simulate`.
#*
#* @get /months
#* @query lokStart:string    Farm generation ID, e.g. "12345_gen1" (required)
#* @query predMnder:integer  Additional months to simulate (default: 0)
#* @response 200:object `{ months: [...] }`
#* @tag metadata
function(query) {
  if (is.null(query$lokStart)) {
    return(list(error = "lokStart is required."))
  }
  list(
    months = optilok::available_start_months(
      sim_data,
      query$lokStart,
      as.integer(query$predMnder %||% 0L)
    )
  )
}

#* Run a stochastic epidemic simulation.
#*
#* Provide exactly one of `innenKm` (radius in km) or `PO`
#* (production-zone number) to define the set of neighbouring farms.
#*
#* Example curl request (radius-based, 100 iterations):
#* ```
#* curl -X POST http://localhost:8000/simulate \
#*   -H "Content-Type: application/json" \
#*   -d '{
#*     "lokStart":          "12345",
#*     "mndStart":          "X201201",
#*     "predMnder":         12,
#*     "innenKm":           30,
#*     "antallTestes":      3,
#*     "tidTilUtslaktet":   2,
#*     "sims":              100
#*   }'
#* ```
#*
#* @post /simulate
#* @body lokStart:string          Farm generation ID, e.g. "12345_gen1" (required)
#* @body mndStart:string          Start month code, e.g. "X201203" (required)
#* @body predMnder:integer        Additional months to simulate (total = predMnder + 1) (required)
#* @body innenKm:number           Neighbour radius in km (mutually exclusive with PO)
#* @body PO:integer               Production-zone number (mutually exclusive with innenKm)
#* @body antallTestes:integer     Number of tests applied at stamp-out (required)
#* @body tidTilUtslaktet:integer  Months from detection to farm depopulation (required)
#* @body sims:integer             Number of Monte Carlo iterations (default: 1000)
#* @body seed:integer             RNG seed for reproducibility (optional)
#* @body disease:enum|PD, ISA|          Disease model (default: "PD")
#* @body contact_mode:enum|Distance_only, Distance_only_2020, hydro_Monthly, hydro_Yearly| Contact mode (default: "Distance_only")
#* @response 200:object Per-farm infection probabilities across time horizons (3/6/12/24 months)
#* @tag simulation
function(body) {
  tryCatch(
    {
      innenKm_val <- if (!is.null(body$innenKm)) {
        as.numeric(body$innenKm)
      } else {
        NA
      }
      PO_val <- if (!is.null(body$PO)) as.numeric(body$PO) else NA
      disease <- body$disease %||% "PD"
      contact_mode <- body$contact_mode %||% "Distance_only"

      model <- optilok::new_model(
        sim_data,
        disease = disease,
        contact_mode = contact_mode
      )

      model$run_simulation(
        lokStart = body$lokStart,
        mndStart = body$mndStart,
        predMnder = as.integer(body$predMnder),
        innenKm = innenKm_val,
        PO = PO_val,
        antallTestes = as.integer(body$antallTestes),
        tidTilUtslaktet = as.integer(body$tidTilUtslaktet),
        sims = as.integer(body$sims %||% 1000L),
        seed = if (!is.null(body$seed)) as.integer(body$seed) else NULL
      )

      matrix_to_list(model$simulations$output_matrix_farms)
    },
    error = function(e) {
      list(error = conditionMessage(e))
    }
  )
}
