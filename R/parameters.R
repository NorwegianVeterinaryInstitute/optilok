# Model parameter sets
#
# Each object is a named list of fitted model coefficients.
# Values are from Aldrin et al. (2015) and subsequent refitting.
# 95% confidence intervals are given in parentheses after each value.
#
# Leading-dot names keep these internal to the package.
# To inspect them from user code: optilok:::.pd_params_constHC

# ── PD: constant hydrodynamic contact ────────────────────────────────────────
.pd_params_constHC <- list(
  rho0 = 6e-04, # infected at stocking (3.5e-05, 0.0016)
  rhoR = 0.0032, # infected at stocking relocated (5e-04, 0.0059)
  phiC = 2.7763, # hydrodynamic contact effect (0.3229, 1.2451)
  phiF = 8.1371, # distance effect, unknown hydro contact (0.4854, 9.7593)
  phiS = 0.648, # distance factor (0.4356, 0.5726)
  alphaS = 0.2438, # distance transformation (0.1647, 0.3155)
  gamma = 0, # contact network effect (not present)
  zeta = 0, # previously infected cohort effect (0.0018, 0.0056)
  theta0 = 0, # other sources effect (5.7e-06, 4.4e-05)
  psi0 = 1.193, # log baseline hazard intercept (1.1042, 1.8623)
  psi1 = -0.3478, # log baseline hazard coef. time (-0.5573, -0.3021)
  betaN = 0.2318, # log susceptibility coef. log(n fish) (0.1146, 0.3058)
  betaW = 0.6053, # log susceptibility coef. log(weight) (0.5097, 0.6825)
  tauN = 0.2644, # log infectiousness coef. log(n fish) (0.4611, 0.9202)
  tauW = -0.2311, # log infectiousness coef. log(weight) (9e-04, 0.1148)
  I0 = 0.1527, # initial infection proportion (0.0885, 0.1692)
  ny = 0.7234, # SIR recovery rate (0.6992, 0.9903)
  eta0S2 = -2.5113, # SIR logit transmission intercept (-2.5055, -1.9724)
  etas1S2 = 0.3441, # SIR seasonal coef. sin(2pi t) (0.1928, 0.3707)
  etac1S2 = 0.0371, # SIR seasonal coef. cos(2pi t) (-0.0552, 0.1121)
  etas2S2 = -0.5103, # SIR seasonal coef. sin(4pi t) (-0.5753, -0.266)
  etac2S2 = -0.0489, # SIR seasonal coef. cos(4pi t) (-0.1889, 0.0886)
  kappa0 = 0.0904, # log outbreak rate intercept pre-Oct 2017 (-0.3976, 0.4368)
  kappa1 = 1.976, # log outbreak rate intercept from Oct 2017 (1.6839, 2.4837)
  meanLogAntall = -0.6265,
  meanLogVekt = 0.4328
)

# ── PD: distance only — refitted April 2020 (Ragnar Huseby) ─────────────────
# Source: root parameters.R. phi/alpha mapped to phiS=phiF, alphaS; phiC=0.
# Note: meanLogAntall/meanLogVekt differ from the 2015 Aldrin paper fits below.
# read_data.R uses these two values when constructing logvektet* matrices, so
# the entry used in PDModel$new() and the entry used in read_data.R must match.
.pd_params_withoutHC_2020 <- list(
  rho0 = 0.0012, # infected at stocking (0.0002, 0.0026)
  rhoR = 0.0032, # infected at stocking relocated (0.0009, 0.0065)
  phiC = 0, # h_ij(t) = 0 (no hydro contact)
  phiF = 0.9906, # distance effect (== phiS for Distance_only) (0.8596, 1.1031)
  phiS = 0.9906, # distance factor (0.8596, 1.1031)
  alphaS = 0.2576, # distance transformation (0.2167, 0.3089)
  gamma = 0, # contact network effect (not present)
  zeta = 0, # previously infected cohort effect (5.5e-06, 0.0002)
  theta0 = 0, # other sources effect (5.7e-08, 1.9e-06)
  psi0 = 4.9666, # log baseline hazard intercept (3.7543, 6.5679)
  psi1 = -0.2057, # log baseline hazard coef. time (-0.347, -0.0774)
  betaN = 0.6783, # log susceptibility coef. log(n fish) (0.5404, 0.7914)
  betaW = 0.2465, # log susceptibility coef. log(weight) (0.167, 0.3313)
  tauN = 0.5672, # log infectiousness coef. log(n fish) (0.3073, 0.8166)
  tauW = 0.2928, # log infectiousness coef. log(weight) (0.1003, 0.4821)
  I0 = 0.1331, # initial infection proportion (0.0564, 0.2086)
  ny = 0.4979, # SIR recovery rate (0.3976, 0.6399)
  eta0S2 = -3.1537, # SIR logit transmission intercept (-3.777, -2.4683)
  etas1S2 = 1.137, # SIR seasonal coef. sin(2pi t) (0.5872, 1.7516)
  etac1S2 = 0.0012, # SIR seasonal coef. cos(2pi t) (-0.26, 0.2921)
  etas2S2 = -0.9355, # SIR seasonal coef. sin(4pi t) (-1.3892, -0.5442)
  etac2S2 = 0.9184, # SIR seasonal coef. cos(4pi t) (0.3529, 1.4503)
  kappa0 = 0.8495, # log outbreak rate intercept (0.2409, 1.7761)
  meanLogAntall = -0.9333,
  meanLogVekt = 0.3551
)

# ── PD: distance only (no hydrodynamic contact) ───────────────────────────────
.pd_params_withoutHC <- list(
  rho0 = 6e-04, # infected at stocking (3.9e-05, 0.0018)
  rhoR = 0.0027, # infected at stocking relocated (5e-04, 0.0058)
  phiC = 0, # h_ij(t) = 0 (no hydro contact)
  phiF = 0.9422, # distance effect, unknown hydro contact (0.818, 1.0389)
  phiS = 0.9422, # distance factor (0.818, 1.0389)
  alphaS = 0.2401, # distance transformation (0.2012, 0.2947)
  gamma = 0, # contact network effect (not present)
  zeta = 0, # previously infected cohort effect (5e-05, 5e-04)
  theta0 = 0, # other sources effect (1.6e-07, 2.5e-06)
  psi0 = 4.9198, # log baseline hazard intercept (3.7677, 5.9635)
  psi1 = -0.4614, # log baseline hazard coef. time (-0.592, -0.3332)
  betaN = 0.2117, # log susceptibility coef. log(n fish) (0.1287, 0.2953)
  betaW = 0.6549, # log susceptibility coef. log(weight) (0.5643, 0.742)
  tauN = 0.3579, # log infectiousness coef. log(n fish) (0.1075, 0.6577)
  tauW = -0.207, # log infectiousness coef. log(weight) (-0.3595, -0.0477)
  I0 = 0.3167, # initial infection proportion (0.223, 0.467)
  ny = 0.5475, # SIR recovery rate (0.4626, 0.631)
  eta0S2 = -2.8062, # SIR logit transmission intercept (-3.357, -2.3031)
  etas1S2 = 0.6617, # SIR seasonal coef. sin(2pi t) (0.4071, 1.0387)
  etac1S2 = -0.0316, # SIR seasonal coef. cos(2pi t) (-0.318, 0.2513)
  etas2S2 = -0.5698, # SIR seasonal coef. sin(4pi t) (-0.9383, -0.3102)
  etac2S2 = 0.0806, # SIR seasonal coef. cos(4pi t) (-0.1591, 0.3202)
  kappa0 = -0.6021, # log outbreak rate intercept pre-Oct 2017 (-0.9114, -0.2402)
  kappa1 = 1.1971, # log outbreak rate intercept from Oct 2017 (0.7895, 1.6606)
  meanLogAntall = -0.6265,
  meanLogVekt = 0.4328
)

# ── ISA: constant hydrodynamic contact ───────────────────────────────────────
.isa_params_constHC <- list(
  rho0 = 0.0016, ##infected at stocking (1e-04, 0.0046)
  rhoR = 0.0116, ##infected at stocking relocated (0.0015, 0.0253)
  phiC = 3.4851, ##distance effect (0.2293, 9.0725)
  phiF = 7.2575, ##distance effect if hydrodynamic contact is unknown (2.9679, 9.9008)
  phiS = 0.6569, ##distance factor (0.3769, 0.9453)
  alphaS = 0.8323, ##distance transformation (0.48, 1.2547)
  gamma = 0, # contact network effect (not present)
  zeta = 0, ##effect of previously infected cohorts (2e-04, 0.0142)
  theta0 = 0, ##effect of other sources (8e-04, 0.0035)
  psi0 = 0.4029, ##log baseline hazard intercept (-0.5649, 1.3483)
  psi1 = 0, ##log baseline coef. time (0, 0)
  betaN = 0.1872, ##log susceptibility coef. log number of fish (-0.1013, 0.684)
  betaW = 0, ##log susceptibility coef. log weight of fish (0, 0)
  tauN = 0, ##log infectiousness coef. log number of fish (0, 0)
  tauW = 0, ##log infectiousness coef. log weight of fish (0, 0)
  I0 = 0.241, ##initial proportion of infection in SIR (0.0701, 0.4759)
  ny = 0.5942, ##recovery rate in SIR (0.3975, 0.789)
  eta0S2 = -3.9602, ##logit transmission rate in SIR, intercept (-6.1504, -0.5454)
  etas1S2 = 1.3578, ##logit transmission rate in SIR, seasonal coef. (–0.614, 3.0461)
  etac1S2 = -0.8136, ##logit transmission rate in SIR, seasonal coef. (–2.3768, 0.2019)
  etas2S2 = 0, ##logit transmission rate in SIR, seasonal coef. (0, 0)
  etac2S2 = 0, ##logit transmission rate in SIR, seasonal coef. (0, 0)
  kappa0 = -0.4329, ##log outbreak rate intercept (–1.9113, 0.8358)
  meanLogAntall = -0.6265,
  meanLogVekt = 0.4328
)

# ── ISA: monthly (varying) hydrodynamic contact ───────────────────────────────
.isa_params_monthlyHC <- list(
  rho0 = 0.0042, # infected at stocking (1e-04, 0.0174)
  rhoR = 0.0192, # infected at stocking relocated (0.0021, 0.0504)
  phiC = 1.409, # hydrodynamic contact effect (0.276, 3.0015)
  phiF = 6.2951, # distance effect, unknown hydro contact (1.1123, 9.8226)
  phiS = 0.2185, # distance factor (0.0474, 0.5765)
  alphaS = 1.3078, # distance transformation (0.5884, 1.9478)
  gamma = 0, # contact network effect (not present)
  zeta = 0, # previously infected cohort effect (5e-04, 0.0763)
  theta0 = 0, # other sources effect (0.0041, 0.0444)
  psi0 = -1.0432, # log baseline hazard intercept (-2.2156, -0.1489)
  psi1 = 0, # log baseline hazard coef. time (fixed at 0)
  betaN = 0.1931, # log susceptibility coef. log(n fish) (-0.0693, 0.4693)
  betaW = 0, # log susceptibility coef. log(weight) (fixed at 0)
  tauN = 0, # log infectiousness coef. log(n fish) (fixed at 0)
  tauW = 0, # log infectiousness coef. log(weight) (fixed at 0)
  I0 = 0.2385, # initial infection proportion (0.079, 0.687)
  ny = 0.8031, # SIR recovery rate (0.5455, 0.9887)
  eta0S2 = -0.5826, # SIR logit transmission intercept (-2.2593, 0.7267)
  etas1S2 = -0.7026, # SIR seasonal coef. sin(2pi t) (-1.6086, 0.3585)
  etac1S2 = -1.1134, # SIR seasonal coef. cos(2pi t) (-1.8585, -0.3628)
  etas2S2 = 0, # SIR seasonal coef. sin(4pi t) (fixed at 0)
  etac2S2 = 0, # SIR seasonal coef. cos(4pi t) (fixed at 0)
  kappa0 = -1.1918, # log outbreak rate intercept (-1.661, -0.7799)
  meanLogAntall = -0.6265
)

# ── ISA: distance only (no hydrodynamic contact) ─────────────────────────────
.isa_params_withoutHC <- list(
  rho0 = 0.0028, # infected at stocking (1e-04, 0.0089)
  rhoR = 0.014, # infected at stocking relocated (0.0023, 0.0326)
  phiC = 0, # h_ij(t) = 0 (no hydro contact)
  phiF = 0.4675, # distance effect, unknown hydro contact (0.1833, 0.7761)
  phiS = 0.4675, # distance factor (0.1833, 0.7761)
  alphaS = 0.9589, # distance transformation (0.5676, 1.4995)
  gamma = 0, # contact network effect (not present)
  zeta = 0, # previously infected cohort effect (3.7e-05, 0.0051)
  theta0 = 0, # other sources effect (4e-04, 0.0021)
  psi0 = 1.231, # log baseline hazard intercept (0.5909, 1.8844)
  psi1 = 0, # log baseline hazard coef. time (fixed at 0)
  betaN = 0.4088, # log susceptibility coef. log(n fish) (0.1456, 0.7345)
  betaW = 0, # log susceptibility coef. log(weight) (fixed at 0)
  tauN = 0, # log infectiousness coef. log(n fish) (fixed at 0)
  tauW = 0, # log infectiousness coef. log(weight) (fixed at 0)
  I0 = 0.1945, # initial infection proportion (0.0524, 0.3443)
  ny = 0.4739, # SIR recovery rate (0.3523, 0.6247)
  eta0S2 = -0.8691, # SIR logit transmission intercept (-1.6388, 0.0417)
  etas1S2 = -0.5143, # SIR seasonal coef. sin(2pi t) (-1.3667, 0.208)
  etac1S2 = -1.5815, # SIR seasonal coef. cos(2pi t) (-2.4738, -0.8516)
  etas2S2 = 0, # SIR seasonal coef. sin(4pi t) (fixed at 0)
  etac2S2 = 0, # SIR seasonal coef. cos(4pi t) (fixed at 0)
  kappa0 = -1.7396, # log outbreak rate intercept (-2.1447, -1.3125)
  meanLogAntall = -0.6265
)
