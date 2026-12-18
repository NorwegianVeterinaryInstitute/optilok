#' run_one_sim_r
#'
#' R implementation of the simulation core. Matches the behaviour of
#' \code{run_one_sim_cpp()} but runs in pure R. Used for testing and as a
#' fallback when the compiled backend is unavailable.
#'
#' @importFrom stats rbinom rexp
#' @param aLaksOgOrret_sim Numeric matrix (farms x months). Fish-count template;
#'   rows are set to \code{NA} for farms detected and slaughtered.
#' @param Infected Numeric matrix (farms x months). SIR infected-fraction state.
#' @param Suscept Numeric matrix (farms x months). SIR susceptible-fraction state.
#' @param Recovered Numeric matrix (farms x months). SIR recovered-fraction state.
#' @param lambdajz_mat Numeric matrix (farms x months). Source-farm log-weight.
#' @param lambdaix_mat Numeric matrix (farms x months). Destination-farm log-weight.
#' @param deltaiSusc_mat Numeric matrix (farms x months). Static susceptibility mask.
#' @param dist_mat Numeric matrix (farms x farms). Sea-distance matrix (km).
#' @param contact_cube Numeric array (farms x farms x months). Hydrodynamic contact.
#' @param company_int Integer matrix (farms x months). Company-ID per farm-month.
#' @param eta_vec Numeric vector (12). Monthly eta transmission coefficients.
#' @param cal_months Integer vector (months). 0-based calendar-month index per step.
#' @param lambdabt_vec Numeric vector (months). Month-specific transmission baseline.
#' @param phi Numeric. Distance-decay exponent.
#' @param phiC Numeric. Distance-component weight.
#' @param phiF Numeric. Fry-contact weight.
#' @param alpha_p Numeric. Distance-decay shape parameter.
#' @param gamma_p Numeric. Company-contact weight.
#' @param theta0 Numeric. Baseline transmission constant.
#' @param zeta Numeric. Previous-infection risk modifier.
#' @param ny Numeric. Monthly recovery rate.
#' @param kappa0 Numeric. Log-scale detection rate constant.
#' @param I0 Numeric. Initial infected fraction at the source farm.
#' @param antallTestes Integer. Number of diagnostic tests applied at detection.
#' @param tidTilUtslaktet Integer. Months from detection to slaughter.
#' @param lokStart_0idx Integer. 0-based row index of the source farm.
#' @param seed Integer RNG seed, or \code{NA_integer_} for no seeding.
#'
#' @export
run_one_sim_r <- function(
  aLaksOgOrret_sim,
  Infected,
  Suscept,
  Recovered,
  lambdajz_mat,
  lambdaix_mat,
  deltaiSusc_mat,
  dist_mat,
  contact_cube,
  company_int,
  eta_vec,
  cal_months,
  lambdabt_vec,
  phi,
  phiC,
  phiF,
  alpha_p,
  gamma_p,
  theta0,
  zeta,
  ny,
  kappa0,
  I0,
  antallTestes,
  tidTilUtslaktet,
  lokStart_0idx,
  seed = NA_integer_
) {
  if (!is.na(seed)) {
    set.seed(seed)
  }

  n_lok <- nrow(Infected)
  n_mnd <- ncol(Infected)
  kappa_const <- exp(kappa0)
  BIG <- 1e15

  for (i in seq_len(n_mnd)) {
    I_col <- Infected[, i]
    inf_v <- which(is.finite(I_col) & I_col > 0)
    sus_v <- which(is.finite(I_col) & I_col == 0)

    cal <- cal_months[i] + 1L # 0-based to 1-based for eta_vec
    eta_t <- eta_vec[cal]
    lbt_i <- lambdabt_vec[i]

    lengdeImnd <- 0.0
    while (lengdeImnd < 1.0 && length(inf_v) > 0L) {
      n_inf <- length(inf_v)
      n_sus <- length(sus_v)
      tidTilOppdaget <- rep(BIG, n_inf)
      tidTilSmitte <- matrix(BIG, nrow = n_sus, ncol = n_inf)

      for (jj in seq_len(n_inf)) {
        j <- inf_v[jj]
        I_j <- Infected[j, i]
        S_j <- Suscept[j, i]
        Ij <- I_j + min(eta_t * I_j, 1.0) * S_j - ny * I_j
        ljz_Ij <- lambdajz_mat[j, i] * Ij

        if (n_sus > 0L) {
          d_vec <- dist_mat[sus_v, j]
          dist_term <- exp(-phi * d_vec^alpha_p / alpha_p)
          hij_vec <- contact_cube[sus_v, j, i]
          dist_comp <- ifelse(
            is.finite(hij_vec),
            (phiC * dist_term + hij_vec) * ljz_Ij,
            phiF * dist_term * ljz_Ij
          )

          comp_j <- company_int[j, i]
          comp_i_v <- company_int[sus_v, i]
          cont_comp <- ifelse(
            comp_i_v > 0L & comp_j > 0L & comp_i_v == comp_j,
            gamma_p * ljz_Ij,
            0.0
          )

          t_start <- max(1L, i - 6L)
          prev_comp <- vapply(
            sus_v,
            function(farm) {
              vals <- Infected[farm, t_start:i]
              if (any(is.finite(vals) & vals > 0)) zeta else 0.0
            },
            numeric(1)
          )

          delta_i <- deltaiSusc_mat[sus_v, i]
          lix_i <- lambdaix_mat[sus_v, i]
          lambda_vals <- delta_i *
            lix_i *
            lbt_i *
            (dist_comp + cont_comp + prev_comp + theta0)
          lambda_vals <- pmax(lambda_vals, .Machine$double.eps)

          tidTilSmitte[, jj] <- lengdeImnd + rexp(n_sus) / lambda_vals
        }

        kappa_val <- kappa_const * I_j
        # Guard probably unnecessary: exp(kappa0)*I_j is always positive finite
        # for any realistic kappa0 (would need kappa0 > ~709 to overflow).
        if (is.finite(kappa_val) && kappa_val > 0.0) {
          tidTilOppdaget[jj] <- lengdeImnd + rexp(1L) / kappa_val
        }
      }

      min_detect <- min(tidTilOppdaget, na.rm = TRUE)
      min_infect <- if (n_sus > 0L && n_inf > 0L) {
        min(tidTilSmitte, na.rm = TRUE)
      } else {
        BIG
      }
      minimumTid <- min(min_detect, min_infect, 10.0, na.rm = TRUE)

      if (minimumTid >= 1.0) {
        lengdeImnd <- 1.0
      } else {
        lengdeImnd <- minimumTid
        is_detection <- any(abs(tidTilOppdaget - minimumTid) < 1e-14)
        if (!is_detection && n_sus > 0L) {
          row_mins <- apply(tidTilSmitte, 1L, min)
          new_idx <- which(abs(row_mins - minimumTid) < 1e-14)
          new_farms <- sus_v[new_idx]
          Infected[new_farms, i] <- I0
          Suscept[new_farms, i] <- 1.0 - I0
          inf_v <- sort(c(inf_v, new_farms))
          sus_v <- sus_v[-new_idx]
        }
      }
    } # end while

    I_col <- Infected[, i]
    inf_v <- which(is.finite(I_col) & I_col > 0)
    if (length(inf_v) == 0L || i == n_mnd) {
      next
    }

    tt <- i + tidTilUtslaktet # 1-based future month index

    for (j in inf_v) {
      if (tt <= n_mnd) {
        preval <- Infected[j, i]
        if (is.finite(preval) && rbinom(1L, antallTestes, preval) > 0L) {
          aLaksOgOrret_sim[j, tt:n_mnd] <- NA_real_
          Infected[j, tt:n_mnd] <- NA_real_
          Suscept[j, tt:n_mnd] <- NA_real_
        }
      }

      next_fish <- aLaksOgOrret_sim[j, i + 1L]
      if (!is.finite(next_fish)) {
        next
      }
      I_curr <- Infected[j, i]
      S_curr <- Suscept[j, i]
      if (!is.finite(I_curr) || !is.finite(S_curr)) {
        next
      }

      active <- if (next_fish > 0.0) 1.0 else 0.0
      eta_tIjt <- min(eta_t * I_curr, 1.0)
      I_next <- active * ((1.0 - ny) * I_curr + eta_tIjt * S_curr)
      S_next <- active * (1.0 - eta_tIjt) * S_curr
      R_next <- active * (1.0 - I_next - S_next)

      Infected[j, i + 1L] <- I_next
      Suscept[j, i + 1L] <- S_next
      Recovered[j, i + 1L] <- R_next
    }
  } # end month loop

  list(
    Infected = Infected,
    Suscept = Suscept,
    Recovered = Recovered,
    aLaksOgOrret_sim = aLaksOgOrret_sim
  )
}

# Column indices of the simulation window covered by an `months`-month
# horizon: the start month (column 1) plus `months` more, capped at `n_mnd`.
# The reference code had a bug here: its 24-month horizon used 24 columns
# (start + 23), one fewer than the other horizons (#75).
horizon_idx <- function(n_mnd, months) {
  seq_len(min(n_mnd, months + 1L))
}

#' @importFrom utils head
create_sim_function <- function(self) {
  list(
    run_simulation = function(
      lokStart,
      mndStart,
      predMnder,
      innenKm = NA,
      PO = NA,
      antallTestes,
      tidTilUtslaktet,
      sims = 10000L,
      seed = NULL,
      backend = getOption("optilok.backend", "cpp")
    ) {
      # The following code simulates PD-outbreaks based on the paper
      # Aldrin et al. 2015, DOI: 10.1016/j.prevetmed.2015.06.005

      ## -----------------------------------------------------------
      ## 1) Prepare data / pre-calculate indexes
      ## -----------------------------------------------------------

      ## 1a) Validate lokStart and mndStart before any indexing
      valid_loks <- rownames(self$LD$aktiv)
      valid_mnder <- colnames(self$LD$aktiv)

      if (!lokStart %in% valid_loks) {
        hint <- ""
        if (!grepl("_gen[0-9]+$", lokStart)) {
          gens <- grep(
            paste0("^", lokStart, "_gen[0-9]+$"),
            valid_loks,
            value = TRUE
          )
          if (length(gens) > 0L) {
            hint <- paste0(
              "\nDid you mean: ",
              paste(sort(gens), collapse = ", "),
              "?"
            )
          }
        }
        stop(
          "lokStart '",
          lokStart,
          "' not found in loaded farm data.",
          hint,
          "\n",
          "First 10 available IDs: ",
          paste(head(valid_loks, 10L), collapse = ", "),
          if (length(valid_loks) > 10L) {
            paste0(" ... [", length(valid_loks), " total]")
          },
          call. = FALSE
        )
      }

      if (!mndStart %in% valid_mnder) {
        stop(
          "mndStart '",
          mndStart,
          "' not found in loaded month data.\n",
          "Available range: ",
          valid_mnder[1L],
          " ... ",
          valid_mnder[length(valid_mnder)],
          call. = FALSE
        )
      }

      valid_starts <- available_start_months(
        list(
          aktiv = self$LD$aktiv,
          tminusentilen_alle = self$tminusentilen_alle
        ),
        lokStart,
        predMnder
      )
      if (!mndStart %in% valid_starts) {
        stop(
          "mndStart '",
          mndStart,
          "' is not a valid start for lokStart '",
          lokStart,
          "' with predMnder = ",
          predMnder,
          ".\n",
          "The farm must be active at mndStart and the whole simulation ",
          "window must lie within the loaded months.\n",
          "Valid start months: ",
          if (length(valid_starts) > 0L) {
            paste(valid_starts, collapse = ", ")
          } else {
            "none (try a smaller predMnder)"
          },
          call. = FALSE
        )
      }

      mndBrukt <- self$model_methods$seqMonth(mndStart, predMnder)
      n_mnd <- length(mndBrukt)

      naboLok <- self$model_methods$find_neighbors(
        lokStart = lokStart,
        innenKm = innenKm,
        PO = PO
      )
      self$SV$sims <- sims
      # Prepare data subsets
      start_index <- which(colnames(self$LD$aLaksOgOrretAlle) == mndStart)
      sim_months <- colnames(self$LD$aLaksOgOrretAlle)[
        start_index:(start_index + predMnder)
      ]
      sim_months_indices <- which(
        colnames(self$LD$aLaksOgOrretAlle) %in% sim_months
      )

      # Filter out rows with all zeros and keep only neighbors
      aLaksOgOrret_subset <- self$LD$aLaksOgOrretAlle[,
        sim_months_indices,
        drop = FALSE
      ]
      aLaksOgOrret_subset <- aLaksOgOrret_subset[
        which(rowSums(aLaksOgOrret_subset, na.rm = TRUE) != 0),
        ,
        drop = FALSE
      ]

      location_indices <- which(rownames(aLaksOgOrret_subset) %in% naboLok)
      aLaksOgOrret_subset <- aLaksOgOrret_subset[
        location_indices,
        ,
        drop = FALSE
      ]
      aktiveNaboNu <- rownames(aLaksOgOrret_subset)

      # Replace NAs with 0
      aLaksOgOrret_subset[is.na(aLaksOgOrret_subset)] <- 0

      # Prepare log-transformed data as well
      location_names <- rownames(aLaksOgOrret_subset)
      month_names <- colnames(aLaksOgOrret_subset)

      logvektetaLaksOgOrret_subset <- self$LD$logvektetaLaksOgOrretAlle[
        location_names,
        month_names,
        drop = FALSE
      ]
      logvektetaLaksOgOrret_subset[is.na(logvektetaLaksOgOrret_subset)] <- 0

      logvektetvLaksOgOrret_subset <- self$LD$logvektetvLaksOgOrretAlle[
        location_names,
        month_names,
        drop = FALSE
      ]
      logvektetvLaksOgOrret_subset[is.na(logvektetvLaksOgOrret_subset)] <- 0

      # Attach them back to self if needed in lambdait(), kappait(), etc.
      self$aLaksOgOrret <- aLaksOgOrret_subset
      self$logvektetaLaksOgOrret <- logvektetaLaksOgOrret_subset
      self$logvektetvLaksOgOrret <- logvektetvLaksOgOrret_subset
      self$company <- self$LD$CompanyAlle[
        aktiveNaboNu,
        month_names,
        drop = FALSE
      ]
      self$dist <- self$LD$distAlle[aktiveNaboNu, aktiveNaboNu, drop = FALSE]

      self$contact <- lapply(self$LD$contact_list, function(x) {
        self$model_methods$align_A_to_B(x, self$dist, fill = NA)
      })

      ## -----------------------------------------------------------
      ## 1b) Pre-compute fixed matrices (constant across all sims)
      ##     These are passed to the C++ core (run_one_sim_cpp) to
      ##     avoid recomputation. The C++ function is compiled as part
      ##     of the optilok package -- no sourceCpp() needed here.
      ## -----------------------------------------------------------

      # lambdabt varies by month via tminusentilen (linear time index, -1 to 1).
      # tminusentilen_alle must be set on the model before calling run_simulation().
      if (is.null(self$tminusentilen_alle)) {
        stop(
          "self$tminusentilen_alle must be set before calling run_simulation(). ",
          "See README for details."
        )
      }
      tmq_idx <- match(month_names, self$tminusentilen_alle$Months)
      if (anyNA(tmq_idx)) {
        stop(
          "Simulation months missing from tminusentilen_alle: ",
          paste(month_names[is.na(tmq_idx)], collapse = ", ")
        )
      }
      lambdabt_vec <- exp(
        self$params$psi0 +
          self$params$psi1 * self$tminusentilen_alle$tminusentilen[tmq_idx]
      )

      # lambdajz[j,t] = exp(tauN * logA[j,t] + tauW * logV[j,t])
      lambdajz_mat <- exp(
        self$params$tauN *
          logvektetaLaksOgOrret_subset +
          self$params$tauW * logvektetvLaksOgOrret_subset
      )

      # lambdaix[i,t] = exp(betaN * logA[i,t] + betaW * logV[i,t])
      lambdaix_mat <- exp(
        self$params$betaN *
          logvektetaLaksOgOrret_subset +
          self$params$betaW * logvektetvLaksOgOrret_subset
      )

      # deltaiSusc[i,t] = aLaksOgOrret[i,t] > 0  (uses ORIGINAL static data)
      deltaiSusc_mat <- (aLaksOgOrret_subset > 0) * 1.0

      # eta_vec[m]: seasonal transmission multiplier for calendar months 1-12
      # Stored 0-indexed (eta_vec[1] = January, etc.)
      eta_vec <- vapply(
        1:12,
        function(m) {
          t01 <- (m - 1) / 11
          y <- self$params$eta0S2 +
            self$params$etas1S2 * sin(2 * pi * t01) +
            self$params$etac1S2 * cos(2 * pi * t01) +
            self$params$etas2S2 * sin(4 * pi * t01) +
            self$params$etac2S2 * cos(4 * pi * t01)
          10 * exp(y) / (exp(y) + 1)
        },
        numeric(1)
      )

      # Calendar month (0-based: Jan=0, Dec=11) for each simulation month
      cal_months <- as.integer(substr(month_names, 6, 7)) - 1L

      # Company matrix as integers (0 = NA/unknown company)
      company_chr <- self$company
      company_levels <- sort(unique(as.vector(company_chr[
        !is.na(company_chr)
      ])))
      company_int <- matrix(
        match(as.vector(company_chr), company_levels, nomatch = 0L),
        nrow = nrow(company_chr),
        ncol = ncol(company_chr)
      )
      company_int[is.na(company_int)] <- 0L
      storage.mode(company_int) <- "integer"

      # 0-based index of the starting farm
      lokStart_0idx <- which(aktiveNaboNu == lokStart) - 1L

      # Distance matrix as plain matrix (already prepared in self$dist)
      dist_mat <- as.matrix(self$dist)

      # Contact cube: n_loc x n_loc x n_mnd.
      # Each slice is the pre-aligned contact matrix for that simulation month.
      # NA entries mean hydro data unavailable for that farm pair -- C++ falls
      # back to phiF * dist_term for those pairs.
      n_farms_active <- length(aktiveNaboNu)
      contact_cube <- array(
        NA_real_,
        dim = c(n_farms_active, n_farms_active, n_mnd)
      )
      for (mm_idx in seq_len(n_mnd)) {
        cal_m <- cal_months[mm_idx] + 1L # 0-based -> 1-based for R list indexing
        slice <- switch(
          self$contact_mode,
          "hydro_Monthly" = self$contact[[cal_m]],
          "hydro_Yearly" = self$contact[[13]],
          "Distance_only" = ,
          "Distance_only_2020" = matrix(
            NA_real_,
            nrow = n_farms_active,
            ncol = n_farms_active
          )
        )
        contact_cube[,, mm_idx] <- as.matrix(slice)
      }

      # Bundle all fixed data for passing to C++ / workers
      fixed <- list(
        lambdajz_mat = lambdajz_mat,
        lambdaix_mat = lambdaix_mat,
        deltaiSusc_mat = deltaiSusc_mat,
        dist_mat = dist_mat,
        contact_cube = contact_cube,
        company_int = company_int,
        eta_vec = eta_vec,
        cal_months = cal_months,
        lambdabt_vec = lambdabt_vec
      )

      cpp_params <- list(
        phi = self$params$phiS, # distance-term exponent shape
        phiC = self$params$phiC, # hydro contact pre-factor
        phiF = self$params$phiF, # distance pre-factor (NA/unknown pairs)
        alpha_p = self$params$alphaS,
        gamma_p = self$params$gamma,
        theta0 = self$params$theta0,
        zeta = self$params$zeta,
        ny = self$params$ny,
        kappa0 = self$params$kappa0,
        I0 = self$params$I0,
        antallTestes = as.integer(antallTestes),
        tidTilUtslaktet = as.integer(tidTilUtslaktet),
        lokStart_0idx = as.integer(lokStart_0idx)
      )

      ## -----------------------------------------------------------
      ## 2) Set up results storage
      ## -----------------------------------------------------------

      n_lok <- length(aktiveNaboNu)

      InfectedIter_3months <- rep(0, n_lok)
      InfectedIter_6months <- rep(0, n_lok)
      InfectedIter_12months <- rep(0, n_lok)
      InfectedIter_24months <- rep(0, n_lok)

      Infected_total_3months <- numeric(sims)
      Infected_total_6months <- numeric(sims)
      Infected_total_12months <- numeric(sims)
      Infected_total_24months <- numeric(sims)

      Infected_all <- array(
        NA,
        dim = c(n_lok, n_mnd, sims),
        dimnames = list(
          aktiveNaboNu,
          mndBrukt,
          paste0("simulation_", seq_len(sims))
        )
      )

      active_LaksOgOrret_sim_all <- Infected_all

      ## -----------------------------------------------------------
      ## 3) Main simulation loop
      ##    Each iteration is independent -- run in parallel via mirai.
      ##    Falls back to sequential lapply if mirai is not installed.
      ## -----------------------------------------------------------

      make_init_matrices <- function() {
        aLaksOgOrret_sim <- aLaksOgOrret_subset
        Infected <- matrix(0., nrow = n_lok, ncol = n_mnd)
        Suscept <- matrix(1., nrow = n_lok, ncol = n_mnd)
        Recovered <- matrix(0., nrow = n_lok, ncol = n_mnd)
        Suscept[lokStart_0idx + 1L, 1L] <- 1 - cpp_params$I0
        Infected[lokStart_0idx + 1L, 1L] <- cpp_params$I0
        list(
          aLaksOgOrret_sim = aLaksOgOrret_sim,
          Infected = Infected,
          Suscept = Suscept,
          Recovered = Recovered
        )
      }

      # Parallelism via mirai (optional dependency).
      #
      # Auto-start behaviour:
      #   - Skipped when optilok.sequential = TRUE or mirai is not installed.
      #   - Skipped when daemons are already running (caller pre-started them).
      #   - Auto-starts min(detectCores()-1, optilok.max_workers) daemons
      #     (default cap: 8) and loads optilok on each worker.
      #   - Auto-started daemons are shut down after the call completes.
      #
      # For repeated calls or large sims on many-core machines, pre-start
      # daemons once to amortise startup cost across calls:
      #   mirai::daemons(32L)
      #   mirai::everywhere(library(optilok))
      #   model$run_simulation(...)
      #   mirai::daemons(0)
      use_mirai <- requireNamespace("mirai", quietly = TRUE) &&
        !isTRUE(getOption("optilok.sequential"))
      own_daemons <- FALSE
      if (use_mirai) {
        active <- tryCatch(mirai::status()$connections, error = function(e) 0L)
        if (active == 0L) {
          n_cores <- min(
            max(1L, parallel::detectCores() - 1L),
            getOption("optilok.max_workers", 8L)
          )
          mirai::daemons(n_cores)
          own_daemons <- TRUE
          mirai::everywhere(library(optilok))
        }
      }

      seed_base <- if (is.null(seed)) NA_integer_ else as.integer(seed)
      iter_seed <- function(iter) {
        if (is.na(seed_base)) NA_integer_ else seed_base + iter - 1L
      }

      if (use_mirai) {
        n_workers <- mirai::status()$connections
        # One batch per worker; fixed matrices serialised once per batch rather
        # than once per simulation, which is critical at sims = 10 000.
        batches <- parallel::splitIndices(sims, min(n_workers, sims))

        # When mori is available, place large read-only arrays in shared memory.
        # mirai then serialises each as a short name string instead of the full
        # array, so the data crosses the process boundary exactly once regardless
        # of the number of workers or batches.
        sh <- if (
          requireNamespace("mori", quietly = TRUE) &&
            utils::packageVersion("mori") >= "0.2.1"
        ) {
          get("prune_shared", envir = asNamespace("mori"))()
          function(x) {
            tryCatch(
              mori::share(x),
              error = function(e) {
                warning(
                  "mori::share() failed (",
                  conditionMessage(e),
                  "); using plain matrix",
                  call. = FALSE
                )
                x
              }
            )
          }
        } else {
          identity
        }

        shared <- lapply(
          list(
            lambdajz_mat = fixed$lambdajz_mat,
            lambdaix_mat = fixed$lambdaix_mat,
            deltaiSusc_mat = fixed$deltaiSusc_mat,
            dist_mat = fixed$dist_mat,
            contact_cube = fixed$contact_cube,
            company_int = fixed$company_int,
            aLaks_template = aLaksOgOrret_subset,
            eta_vec = fixed$eta_vec,
            cal_months = fixed$cal_months,
            lambdabt_vec = fixed$lambdabt_vec
          ),
          sh
        )

        use_r_backend <- (backend == "r")
        rng_kind <- RNGkind()

        tasks <- lapply(batches, function(batch_iters) {
          mirai::mirai(
            {
              RNGkind(
                kind = rng_kind[[1L]],
                normal.kind = rng_kind[[2L]],
                sample.kind = rng_kind[[3L]]
              )
              lapply(batch_iters, function(iter) {
                iter_seed_val <- if (is.na(seed_base)) {
                  NA_integer_
                } else {
                  seed_base + iter - 1L
                }
                aLaksOgOrret_sim <- aLaksOgOrret_template
                Infected <- matrix(0., nrow = n_lok, ncol = n_mnd)
                Suscept <- matrix(1., nrow = n_lok, ncol = n_mnd)
                Recovered <- matrix(0., nrow = n_lok, ncol = n_mnd)
                Suscept[lokStart_r1idx, 1L] <- 1 - I0
                Infected[lokStart_r1idx, 1L] <- I0
                if (use_r_backend) {
                  optilok::run_one_sim_r(
                    aLaksOgOrret_sim,
                    Infected,
                    Suscept,
                    Recovered,
                    lambdajz_mat,
                    lambdaix_mat,
                    deltaiSusc_mat,
                    dist_mat,
                    contact_cube,
                    company_int,
                    eta_vec,
                    cal_months,
                    lambdabt_vec,
                    phi,
                    phiC,
                    phiF,
                    alpha_p,
                    gamma_p,
                    theta0,
                    zeta,
                    ny,
                    kappa0,
                    I0,
                    antallTestes,
                    tidTilUtslaktet,
                    lokStart_0idx,
                    seed = iter_seed_val
                  )
                } else {
                  optilok::run_one_sim_cpp(
                    aLaksOgOrret_sim,
                    Infected,
                    Suscept,
                    Recovered,
                    lambdajz_mat,
                    lambdaix_mat,
                    deltaiSusc_mat,
                    dist_mat,
                    contact_cube,
                    company_int,
                    eta_vec,
                    cal_months,
                    lambdabt_vec,
                    phi,
                    phiC,
                    phiF,
                    alpha_p,
                    gamma_p,
                    theta0,
                    zeta,
                    ny,
                    kappa0,
                    I0,
                    antallTestes,
                    tidTilUtslaktet,
                    lokStart_0idx,
                    seed = iter_seed_val
                  )
                }
              })
            },
            batch_iters = batch_iters,
            seed_base = seed_base,
            use_r_backend = use_r_backend,
            rng_kind = rng_kind,
            aLaksOgOrret_template = shared$aLaks_template,
            n_lok = n_lok,
            n_mnd = n_mnd,
            lokStart_r1idx = cpp_params$lokStart_0idx + 1L,
            lokStart_0idx = cpp_params$lokStart_0idx,
            I0 = cpp_params$I0,
            lambdajz_mat = shared$lambdajz_mat,
            lambdaix_mat = shared$lambdaix_mat,
            deltaiSusc_mat = shared$deltaiSusc_mat,
            dist_mat = shared$dist_mat,
            contact_cube = shared$contact_cube,
            company_int = shared$company_int,
            eta_vec = shared$eta_vec,
            cal_months = shared$cal_months,
            lambdabt_vec = shared$lambdabt_vec,
            phi = cpp_params$phi,
            phiC = cpp_params$phiC,
            phiF = cpp_params$phiF,
            alpha_p = cpp_params$alpha_p,
            gamma_p = cpp_params$gamma_p,
            theta0 = cpp_params$theta0,
            zeta = cpp_params$zeta,
            ny = cpp_params$ny,
            kappa0 = cpp_params$kappa0,
            antallTestes = cpp_params$antallTestes,
            tidTilUtslaktet = cpp_params$tidTilUtslaktet
          )
        })

        batch_results <- lapply(tasks, function(t) t[])
        if (own_daemons) {
          mirai::daemons(0)
        }

        for (i in seq_along(batch_results)) {
          r <- batch_results[[i]]
          if (
            isTRUE(tryCatch(mirai::is_error_value(r), error = function(e) {
              FALSE
            }))
          ) {
            iters <- batches[[i]]
            stop(
              "mirai worker failed on iterations ",
              iters[1L],
              "-",
              iters[length(iters)],
              " (batch ",
              i,
              "): ",
              tryCatch(as.character(r), error = function(e) {
                "(unserializable error)"
              }),
              call. = FALSE
            )
          }
        }
        sim_results <- unlist(batch_results, recursive = FALSE)
      } else {
        sim_results <- lapply(seq_len(sims), function(iter) {
          init <- make_init_matrices()
          if (backend == "r") {
            run_one_sim_r(
              init$aLaksOgOrret_sim,
              init$Infected,
              init$Suscept,
              init$Recovered,
              fixed$lambdajz_mat,
              fixed$lambdaix_mat,
              fixed$deltaiSusc_mat,
              fixed$dist_mat,
              fixed$contact_cube,
              fixed$company_int,
              fixed$eta_vec,
              fixed$cal_months,
              fixed$lambdabt_vec,
              cpp_params$phi,
              cpp_params$phiC,
              cpp_params$phiF,
              cpp_params$alpha_p,
              cpp_params$gamma_p,
              cpp_params$theta0,
              cpp_params$zeta,
              cpp_params$ny,
              cpp_params$kappa0,
              cpp_params$I0,
              cpp_params$antallTestes,
              cpp_params$tidTilUtslaktet,
              cpp_params$lokStart_0idx,
              seed = iter_seed(iter)
            )
          } else {
            run_one_sim_cpp(
              init$aLaksOgOrret_sim,
              init$Infected,
              init$Suscept,
              init$Recovered,
              fixed$lambdajz_mat,
              fixed$lambdaix_mat,
              fixed$deltaiSusc_mat,
              fixed$dist_mat,
              fixed$contact_cube,
              fixed$company_int,
              fixed$eta_vec,
              fixed$cal_months,
              fixed$lambdabt_vec,
              cpp_params$phi,
              cpp_params$phiC,
              cpp_params$phiF,
              cpp_params$alpha_p,
              cpp_params$gamma_p,
              cpp_params$theta0,
              cpp_params$zeta,
              cpp_params$ny,
              cpp_params$kappa0,
              cpp_params$I0,
              cpp_params$antallTestes,
              cpp_params$tidTilUtslaktet,
              cpp_params$lokStart_0idx,
              seed = iter_seed(iter)
            )
          }
        })
      }

      ## --- Aggregate results ---
      idx_3m <- horizon_idx(n_mnd, 3L)
      idx_6m <- horizon_idx(n_mnd, 6L)
      idx_12m <- horizon_idx(n_mnd, 12L)
      idx_24m <- horizon_idx(n_mnd, 24L)

      for (iter in seq_len(sims)) {
        res <- sim_results[[iter]]
        Infected <- res$Infected
        aLaksOgOrret_sim <- res$aLaksOgOrret_sim

        if (is.null(dim(Infected))) {
          stop(
            "Infected has no dim -- class: ",
            class(Infected),
            " length: ",
            length(Infected)
          )
        }
        if (!identical(dim(Infected), c(n_lok, n_mnd))) {
          stop(
            "Infected dim mismatch: got ",
            paste(dim(Infected), collapse = "x"),
            " expected ",
            n_lok,
            "x",
            n_mnd,
            "\n  n_lok=",
            n_lok,
            " n_mnd=",
            n_mnd,
            "\n  aktiveNaboNu length=",
            length(aktiveNaboNu),
            "\n  cal_months length=",
            length(cal_months)
          )
        }

        Infected_all[,, iter] <- Infected
        active_LaksOgOrret_sim_all[,, iter] <- !is.na(aLaksOgOrret_sim) &
          (aLaksOgOrret_sim != 0)

        infDenneIter_3months <- as.numeric(
          rowSums(Infected[, idx_3m, drop = FALSE], na.rm = TRUE) > 0
        )
        infDenneIter_6months <- as.numeric(
          rowSums(Infected[, idx_6m, drop = FALSE], na.rm = TRUE) > 0
        )
        infDenneIter_12months <- as.numeric(
          rowSums(Infected[, idx_12m, drop = FALSE], na.rm = TRUE) > 0
        )
        infDenneIter_24months <- as.numeric(
          rowSums(Infected[, idx_24m, drop = FALSE], na.rm = TRUE) > 0
        )

        InfectedIter_3months <- InfectedIter_3months + infDenneIter_3months
        InfectedIter_6months <- InfectedIter_6months + infDenneIter_6months
        InfectedIter_12months <- InfectedIter_12months + infDenneIter_12months
        InfectedIter_24months <- InfectedIter_24months + infDenneIter_24months

        Infected_total_3months[iter] <- sum(infDenneIter_3months)
        Infected_total_6months[iter] <- sum(infDenneIter_6months)
        Infected_total_12months[iter] <- sum(infDenneIter_12months)
        Infected_total_24months[iter] <- sum(infDenneIter_24months)
      }

      ## -----------------------------------------------------------
      ## 4) Build output matrices
      ## -----------------------------------------------------------

      output_matrix_farms <- cbind(
        inf_3_months = InfectedIter_3months * 100 / sims,
        inf_6_months = InfectedIter_6months * 100 / sims,
        inf_12_months = InfectedIter_12months * 100 / sims,
        inf_24_months = InfectedIter_24months * 100 / sims
      )
      rownames(output_matrix_farms) <- aktiveNaboNu

      output_matrix_total <- cbind(
        inf_3_months = Infected_total_3months,
        inf_6_months = Infected_total_6months,
        inf_12_months = Infected_total_12months,
        inf_24_months = Infected_total_24months
      )
      rownames(output_matrix_total) <- paste0("Sim_", seq_len(sims))

      self$simulations <- list(
        lokStart = lokStart,
        mndStart = mndStart,
        Infected_all = Infected_all,
        output_matrix_farms = output_matrix_farms,
        output_matrix_total = output_matrix_total,
        active_LaksOgOrret_sim_all = active_LaksOgOrret_sim_all
      )

      invisible(self$simulations)
    }
  )
}
