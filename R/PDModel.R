#' Fish Farm PD/ISA Epidemic Simulation Model
#'
#' R6 class implementing the stochastic discrete-time SIR model of PD and ISA
#' viral spread between salmon farms, based on Aldrin et al. (2015).
#'
#' @export
PDModel <- R6::R6Class(
  "PDModel",
  public = list(
    # Model parameters -------------------------------------------------------
    #' @field params Named list of model parameters loaded from the relevant
    #'   parameter file under \code{inst/parameters/}.
    params = NULL,

    #' @field contact_mode Character. One of \code{"hydro_Monthly"},
    #'   \code{"hydro_Yearly"}, \code{"Distance_only"}, or
    #'   \code{"Distance_only_2020"} (refitted April 2020 parameters).
    contact_mode = NA,

    #' @field Disease Character. \code{"PD"} or \code{"ISA"}.
    Disease = NA,

    #' @field tminusentilen_alle Data frame with columns \code{Months} and
    #'   \code{tminusentilen}, used by \code{lambdabt()} to look up the
    #'   time-since-start percentile for each calendar month.
    tminusentilen_alle = NULL,

    # Model function placeholders --------------------------------------------
    #' @field model_methods List of model sub-functions (lambdait, kappait,
    #'   eta, etc.), environment-rebound to this instance in \code{initialize()}.
    model_methods = NULL,

    #' @field run_simulation The main simulation function, injected from
    #'   \code{create_sim_function()} in \code{initialize()}.
    #'
    #'   Signature: \code{run_simulation(lokStart, mndStart, predMnder,
    #'   innenKm = NA, PO = NA, antallTestes, tidTilUtslaktet,
    #'   sims = 10000L, seed = NULL,
    #'   backend = getOption("optilok.backend", "cpp"))}
    #'
    #'   \strong{Parallelism options} (set via \code{options()}):
    #'   \describe{
    #'     \item{\code{optilok.sequential}}{Set to \code{TRUE} to force
    #'       single-threaded execution even when \pkg{mirai} is installed.}
    #'     \item{\code{optilok.max_workers}}{Maximum number of \pkg{mirai}
    #'       daemon processes started automatically. Defaults to \code{8}.
    #'       Has no effect when daemons are pre-started by the caller.}
    #'     \item{\code{optilok.backend}}{Simulation backend: \code{"cpp"}
    #'       (default) or \code{"r"}.}
    #'   }
    #'
    #'   For repeated calls or large \code{sims} on a many-core machine,
    #'   pre-start daemons once to avoid per-call startup overhead:
    #'   \preformatted{
    #'   mirai::daemons(32L)
    #'   mirai::everywhere(library(optilok))
    #'   model$run_simulation(...)  # no startup cost
    #'   mirai::daemons(0)
    #'   }
    run_simulation = NULL,

    # Data fields ------------------------------------------------------------
    #' @field LD List holding all loaded input data matrices.
    LD = NULL,

    # State variables --------------------------------------------------------
    #' @field SV State variables list.
    SV = NULL,
    #' @field aLaksOgOrret Subset of the salmon/trout count matrix.
    aLaksOgOrret = NULL,
    #' @field logvektetaLaksOgOrret Log-weighted salmon/trout number matrix.
    logvektetaLaksOgOrret = NULL,
    #' @field logvektetvLaksOgOrret Log-weighted salmon/trout weight matrix.
    logvektetvLaksOgOrret = NULL,
    #' @field company Company assignment matrix for active neighbour farms.
    company = NULL,
    #' @field dist Distance matrix for active neighbour farms.
    dist = NULL,
    #' @field contact List of hydrodynamic contact matrices aligned to dist.
    contact = NULL,

    # Simulation output ------------------------------------------------------
    #' @field simulations List of simulation output matrices set after
    #'   \code{run_simulation()} completes.
    simulations = NULL,

    # initialize -------------------------------------------------------------
    #' @description
    #' Create a new PDModel instance. Loads parameters, binds model functions,
    #' and stores references to the pre-loaded data objects.
    #'
    #' @param contact_mode Character. \code{"hydro_Yearly"} (default) or
    #'   \code{"Distance_only"} for PD; additionally \code{"hydro_Monthly"}
    #'   for ISA.
    #' @param Disease Character. \code{"PD"} (default) or \code{"ISA"}.
    #' @param distAlle_ref Distance matrix (all farms).
    #' @param contact_list_ref List of hydrodynamic contact matrices.
    #' @param CompanyAlle_ref Company assignment matrix (all farms).
    #' @param aLaksOgOrretAlle_ref Salmon/trout count matrix (all farms).
    #' @param vLaksOgOrretAlle_ref Salmon/trout weight matrix (all farms).
    #' @param logvektetaLaksOgOrretAlle_ref Log-weighted number matrix.
    #' @param logvektetvLaksOgOrretAlle_ref Log-weighted weight matrix.
    #' @param aktiv_ref Active-farm indicator matrix.
    #' @param zone_data_ref Data frame of production zones.
    #' @param tminusentilen_alle Optional data frame with columns \code{Months}
    #'   and \code{tminusentilen}. When supplied, stored immediately so no
    #'   post-construction assignment is needed. If \code{NULL} (default), the
    #'   field must be set manually before calling \code{run_simulation()}.
    initialize = function(
      contact_mode = "hydro_Yearly",
      Disease = "PD",
      distAlle_ref,
      contact_list_ref,
      CompanyAlle_ref,
      aLaksOgOrretAlle_ref,
      vLaksOgOrretAlle_ref,
      logvektetaLaksOgOrretAlle_ref,
      logvektetvLaksOgOrretAlle_ref,
      aktiv_ref,
      zone_data_ref,
      tminusentilen_alle = NULL
    ) {
      self$contact_mode <- contact_mode
      self$Disease <- Disease
      if (!is.null(tminusentilen_alle)) {
        self$tminusentilen_alle <- tminusentilen_alle
      }

      # ---- Load parameters -------------------------------------------------
      # Parameter sets are defined as named lists in R/parameters.R.
      self$params <- switch(
        paste(Disease, contact_mode, sep = "."),
        "PD.hydro_Yearly" = .pd_params_constHC,
        "PD.Distance_only" = .pd_params_withoutHC,
        "PD.Distance_only_2020" = .pd_params_withoutHC_2020,
        "ISA.hydro_Monthly" = .isa_params_monthlyHC,
        "ISA.hydro_Yearly" = .isa_params_constHC,
        "ISA.Distance_only" = .isa_params_withoutHC,
        stop(
          "Unsupported Disease/contact_mode combination: ",
          Disease,
          " / ",
          contact_mode
        )
      )

      # ---- Store data references -------------------------------------------
      self$LD <- list(
        distAlle = distAlle_ref,
        contact_list = contact_list_ref,
        CompanyAlle = CompanyAlle_ref,
        aLaksOgOrretAlle = aLaksOgOrretAlle_ref,
        vLaksOgOrretAlle = vLaksOgOrretAlle_ref,
        logvektetaLaksOgOrretAlle = logvektetaLaksOgOrretAlle_ref,
        logvektetvLaksOgOrretAlle = logvektetvLaksOgOrretAlle_ref,
        aktiv = aktiv_ref,
        zone_data = zone_data_ref
      )

      # ---- Bind model functions to this instance ---------------------------
      # model_functions is a package-level list defined in R/model_functions.R.
      # We copy it so we can rebind each function's enclosing environment to
      # this R6 instance — making `self` accessible inside them.
      local_methods <- model_functions

      for (fn_name in names(local_methods)) {
        environment(local_methods[[fn_name]]) <- environment(self$initialize)
      }
      self$model_methods <- local_methods

      # ---- Inject simulation function --------------------------------------
      # create_sim_function is a package-level function defined in R/sim_function.R.
      sim_fn_list <- create_sim_function(self)
      for (func_name in names(sim_fn_list)) {
        if (func_name %in% names(self)) {
          self[[func_name]] <- sim_fn_list[[func_name]]
        } else {
          warning(
            "Function '",
            func_name,
            "' returned by create_sim_function() ",
            "is not declared as a public field in PDModel. Skipping."
          )
        }
      }
    },

    # print ------------------------------------------------------------------
    #' @description
    #' Print a concise summary of the model's current state.
    #' @param ... Ignored; present for compatibility with the generic
    #'   \code{print()} function.
    print = function(...) {
      n_farms <- if (!is.null(self$LD$aktiv)) {
        nrow(self$LD$aktiv)
      } else {
        NA_integer_
      }
      n_months <- if (!is.null(self$LD$aktiv)) {
        ncol(self$LD$aktiv)
      } else {
        NA_integer_
      }
      cat(
        "<PDModel>\n",
        "  Disease     : ",
        self$Disease,
        "\n",
        "  contact_mode: ",
        self$contact_mode,
        "\n",
        "  Farms       : ",
        n_farms,
        "\n",
        "  Months      : ",
        n_months,
        "\n",
        "  Simulations : ",
        if (!is.null(self$simulations)) "run" else "not yet run",
        "\n",
        sep = ""
      )
      invisible(self)
    }
  )
)

# ── Factory function ──────────────────────────────────────────────────────────

#' Construct a PDModel from a sim_data list
#'
#' Convenience wrapper for the common case where all input data comes from
#' \code{\link{load_simulation_data}()}. Unpacks the named list and calls
#' \code{\link{PDModel}}\code{$new()} in one step, including
#' \code{tminusentilen_alle}.
#'
#' @param sim_data Named list as returned by \code{load_simulation_data()}.
#'   Must contain \code{distAlle}, \code{contact_list}, \code{CompanyAlle},
#'   \code{aLaksOgOrretAlle}, \code{vLaksOgOrretAlle},
#'   \code{logvektetaLaksOgOrretAlle}, \code{logvektetvLaksOgOrretAlle},
#'   \code{aktiv}, \code{zone_data}, and \code{tminusentilen_alle}.
#' @param disease Character. \code{"PD"} (default) or \code{"ISA"}.
#' @param contact_mode Character. One of \code{"Distance_only"} (default),
#'   \code{"Distance_only_2020"}, \code{"hydro_Yearly"}, or
#'   \code{"hydro_Monthly"}.
#' @return A fully initialised \code{PDModel} instance ready for
#'   \code{run_simulation()}.
#'
#' @examples
#' \dontrun{
#' sim_data <- load_simulation_data(data_path = "/path/to/data",
#'                                  company_last_month = "X202405",
#'                                  tmin_start = "X201301",
#'                                  tmin_end   = "X202412")
#' model <- new_model(sim_data)
#' model$run_simulation(lokStart = "12345_gen1", mndStart = "X202201",
#'                      predMnder = 5L, innenKm = 30,
#'                      antallTestes = 5L, tidTilUtslaktet = 2L, sims = 100L)
#' }
#'
#' @export
new_model <- function(
  sim_data,
  disease = "PD",
  contact_mode = "Distance_only"
) {
  required <- c(
    "distAlle",
    "contact_list",
    "CompanyAlle",
    "aLaksOgOrretAlle",
    "vLaksOgOrretAlle",
    "logvektetaLaksOgOrretAlle",
    "logvektetvLaksOgOrretAlle",
    "aktiv",
    "zone_data",
    "tminusentilen_alle"
  )
  missing_fields <- setdiff(required, names(sim_data))
  if (length(missing_fields) > 0L) {
    stop(
      "sim_data is missing required fields: ",
      paste(missing_fields, collapse = ", "),
      ".\nDid you pass the list returned by load_simulation_data()?"
    )
  }

  PDModel$new(
    Disease = disease,
    contact_mode = contact_mode,
    distAlle_ref = sim_data$distAlle,
    contact_list_ref = sim_data$contact_list,
    CompanyAlle_ref = sim_data$CompanyAlle,
    aLaksOgOrretAlle_ref = sim_data$aLaksOgOrretAlle,
    vLaksOgOrretAlle_ref = sim_data$vLaksOgOrretAlle,
    logvektetaLaksOgOrretAlle_ref = sim_data$logvektetaLaksOgOrretAlle,
    logvektetvLaksOgOrretAlle_ref = sim_data$logvektetvLaksOgOrretAlle,
    aktiv_ref = sim_data$aktiv,
    zone_data_ref = sim_data$zone_data,
    tminusentilen_alle = sim_data$tminusentilen_alle
  )
}
