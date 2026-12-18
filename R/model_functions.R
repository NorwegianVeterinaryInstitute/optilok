# Model Functions for optilok
#
# Defines `model_functions`, a named list of sub-functions used in the
# epidemic simulation. Each function references `self` (the PDModel R6
# instance) — this works because PDModel$initialize() rebinds every
# function's enclosing environment to the instance before storing them
# in self$model_methods.

model_functions <- list(
  find_stamp_out_index = function(stamp_out_site, ttUtslakt) {
    ## The variable stamp_out_site takes the form: aLaksOgOrret_sim[lokj, ttUtslakt:length(mndBrukt)]
    ## Here I find the consecutive generation, to find the end of the generation. This way, the model
    ## will not affect future generations after stamping out.
    ## I define the consecutive generation as the continuous production, ending at the first zero.
    ## Note that we here assume that the imputation in the data handling is correct.
    stamp_out_site <- stamp_out_site[is.na(stamp_out_site)] <- 0
    stamp_out_site_active <- stamp_out_site < 0
    end_generation <- which(cumsum(stamp_out_site_active) == 1)
    ## We must add ttUtslakt to the end_generation, because stamp_out_site is limited to [ttUtslakt : length(mndBrukt)]
    return(ttUtslakt + end_generation)
  },

  seqMonth = function(mndStart, predMnder) {
    start_year <- substr(mndStart, 2, 5)
    start_month <- substr(mndStart, 6, 7)
    start_date <- as.Date(paste0(start_year, "-", start_month, "-01"))
    seq_date <- seq.Date(start_date, by = "month", length.out = predMnder + 1)
    formatted_seq_date <- paste0("X", format(seq_date, "%Y%m"))
    return(formatted_seq_date)
  },

  find_neighbors = function(lokStart, innenKm = NA, PO = NA) {
    if (!is.na(innenKm)) {
      if (!any(is.na(innenKm), is.na(PO))) {
        stop(
          "You have given values both for within kilometers and chose PO; ",
          "you can only provide numbers for one of these values"
        )
      }
      neighbors <- colnames(self$LD$distAlle)[which(
        self$LD$distAlle[lokStart, ] <= innenKm
      )]
    } else {
      if (is.na(PO)) {
        stop("find_neighbors() has no defined PO or radius")
      }
      farms_in_PO <- self$LD$zone_data[self$LD$zone_data$sone %in% PO, ] |>
        dplyr::select(LokNr) |>
        unlist()
      neighbors <- colnames(self$LD$distAlle)[
        which(substring(colnames(self$LD$distAlle), 1, 5) %in% farms_in_PO)
      ]
    }
    if (length(neighbors) == 0) {
      stop("there are no other farms in the PO")
    }
    if (!(lokStart %in% neighbors)) {
      stop("the index farm is not in PO")
    }
    return(neighbors)
  },

  # Infection Dynamics Functions -------------------------------------------

  lambdait = function(Susce, Infe, ilok, jlok, t, i) {
    dij <- self$dist[ilok, jlok]
    month_2digits <- as.numeric(substring(t, 6, 7))
    # For Distance_only, set hij = NA so lambdaijDistance falls back to
    # the phiF * dist_term branch (hij = 0 would give zero spread with phiC = 0).
    hij <- switch(
      self$contact_mode,
      "hydro_Monthly" = self$contact[[month_2digits]][ilok, jlok],
      "hydro_Yearly" = self$contact[[13]][ilok, jlok],
      "Distance_only" = NA
    )
    tminusentilen <- self$tminusentilen_alle[
      self$tminusentilen_alle$Months == t,
    ]$tminusentilen
    x <- self$model_methods$deltaiSusc(ilok, t) *
      self$model_methods$lambdabt(tminusentilen) *
      self$model_methods$lambdaix(ilok, t) *
      (self$model_methods$lambdaijDistance(Susce, Infe, dij, hij, jlok, t) +
        self$model_methods$lambdaijContact(Susce, Infe, ilok, jlok, t) +
        self$model_methods$lambdaiprev(Infe, ilok, i) +
        self$model_methods$lambdaiOther())
    return(x)
  },

  lambdaijDistance = function(Suscc, Infec, dij, hij, jlok, t) {
    params <- self$params
    phiS <- params$phiS
    phiF <- params$phiF
    phiC <- params$phiC
    aS <- params$alphaS

    mm <- self$model_methods
    lj <- mm$lambdajz(jlok, t)
    Ij <- mm$Ij(Suscc, Infec, jlok, t)
    prefactor <- lj * Ij

    dist_term <- exp(-phiS * (dij^aS) / aS)

    # When hydro contact is known, use phiC * dist + hij.
    # When hij is NA (unknown or Distance_only), fall back to phiF * dist_term.
    x <- (phiC * dist_term + hij) * prefactor

    na_idx <- is.na(hij)
    if (any(na_idx)) {
      x[na_idx] <- (phiF * dist_term[na_idx]) * prefactor
    }

    return(x)
  },

  lambdajz = function(jlok, t) {
    x <- exp(
      self$params$tauN *
        self$logvektetaLaksOgOrret[jlok, t] +
        self$params$tauW * self$logvektetvLaksOgOrret[jlok, t]
    )
    return(x)
  },

  lambdaix = function(ilok, t) {
    x <- exp(
      self$params$betaN *
        self$logvektetaLaksOgOrret[ilok, t] +
        self$params$betaW * self$logvektetvLaksOgOrret[ilok, t]
    )
    return(x)
  },

  logitEtaDeltPaa10 = function(t01) {
    linpred <- self$params$eta0S2 +
      self$params$etas1S2 * sin(2 * pi * t01) +
      self$params$etac1S2 * cos(2 * pi * t01) +
      self$params$etas2S2 * sin(4 * pi * t01) +
      self$params$etac2S2 * cos(4 * pi * t01)
    return(linpred)
  },

  eta = function(t) {
    t01 <- (t - 1) / 11
    y <- self$model_methods$logitEtaDeltPaa10(t01)
    x <- 10 * exp(y) / (exp(y) + 1)
    return(x)
  },

  lambdaiOther = function() {
    return(self$params$theta0)
  },

  lambdaijContact = function(Suscc, Infec, ilok, jlok, t) {
    sammeCompany <- as.numeric(self$company[ilok, t] == self$company[jlok, t])
    sammeCompany[is.na(sammeCompany)] <- 0
    x <- self$params$gamma *
      sammeCompany *
      self$model_methods$lambdajz(jlok, t) *
      self$model_methods$Ij(Suscc, Infec, jlok, t)
    return(x)
  },

  lambdabt = function(tminusentilen) {
    x <- exp(self$params$psi0 + self$params$psi1 * tminusentilen)
    return(x)
  },

  deltaiSusc = function(ilok, t) {
    x <- as.numeric(self$aLaksOgOrret[ilok, t] > 0)
    return(x)
  },

  Ij = function(Suscc, Infec, jlok, t) {
    tMndi <- as.integer(substr(t, 6, 7))
    etaGangerInfected <- min(self$model_methods$eta(tMndi) * Infec[jlok, t], 1)
    x <- Infec[jlok, t] +
      etaGangerInfected * Suscc[jlok, t] -
      self$params$ny * Infec[jlok, t]
    return(x)
  },

  lambdaiprev = function(Infec, ilok, i) {
    tamed <- (i - 6):i
    tamed <- tamed[tamed > 0]
    previous <- rowSums(Infec[, tamed, drop = FALSE], na.rm = TRUE)
    previous <- previous / previous # 1 if any infection, NaN if none
    previous[is.na(previous)] <- 0
    x <- self$params$zeta * previous[ilok]
    return(x)
  },

  kappait = function(Infe, ilok, t) {
    x <- exp(self$params$kappa0) * Infe[ilok, t]
    return(x)
  },

  # Align A to B on both dimensions:
  #  - Keep overlap (by names) and preserve B's order
  #  - Add any rows/columns present in B but missing in A, filled with `fill`
  #  - Return a matrix whose dimnames are exactly rownames(B) x colnames(B)
  align_A_to_B = function(A, B, fill = NA) {
    stopifnot(is.matrix(A), is.matrix(B))

    rB <- rownames(B)
    cB <- colnames(B)
    if (is.null(rB) || is.null(cB)) {
      stop("B must have both rownames and colnames.")
    }
    rA <- rownames(A)
    cA <- colnames(A)
    if (is.null(rA) || is.null(cA)) {
      stop("A must have both rownames and colnames.")
    }

    if (anyDuplicated(rB)) {
      warning(
        "B has duplicated rownames; only the first occurrence/order is used."
      )
    }
    if (anyDuplicated(cB)) {
      warning(
        "B has duplicated colnames; only the first occurrence/order is used."
      )
    }
    if (anyDuplicated(rA)) {
      warning("A has duplicated rownames; only the first occurrence is used.")
    }
    if (anyDuplicated(cA)) {
      warning("A has duplicated colnames; only the first occurrence is used.")
    }

    cols_overlap <- cB[cB %in% cA]
    A1 <- A[, cols_overlap, drop = FALSE]

    rows_overlap <- rB[rB %in% rA]
    A2 <- A1[rows_overlap, , drop = FALSE]

    rows_missing <- setdiff(rB, rows_overlap)
    if (length(rows_missing) > 0) {
      add_rows <- matrix(
        fill,
        nrow = length(rows_missing),
        ncol = ncol(A2),
        dimnames = list(rows_missing, colnames(A2))
      )
      A3 <- rbind(A2, add_rows)
    } else {
      A3 <- A2
    }

    cols_missing <- setdiff(cB, colnames(A3))
    if (length(cols_missing) > 0) {
      add_cols <- matrix(
        fill,
        nrow = nrow(A3),
        ncol = length(cols_missing),
        dimnames = list(rownames(A3), cols_missing)
      )
      A4 <- cbind(A3, add_cols)
    } else {
      A4 <- A3
    }

    A4[rB, cB, drop = FALSE]
  }
)
