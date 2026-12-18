<!-- badges start -->
[![R CMD Check](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/R-CMD-check.yml)
[![Release Please](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/release-please.yml/badge.svg)](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/release-please.yml)
[![Citation](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/cffconvert.yml/badge.svg)](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/cffconvert.yml)
[![Dependabot Updates](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/dependabot/dependabot-updates/badge.svg)](https://github.com/NorwegianVeterinaryInstitute/optilok/actions/workflows/dependabot/dependabot-updates)
<!-- badges end -->

# optilok

Stochastic discrete-time SIR simulation of PD and ISA viral spread between Norwegian salmon farms, based on Aldrin et al. (2015) ([doi:10.1016/j.prevetmed.2015.06.005](https://doi.org/10.1016/j.prevetmed.2015.06.005)). Each monthly time step uses an event-driven stochastic infection process.

The simulation core is implemented in C++ (RcppArmadillo). Optional parallel execution across simulation iterations is available via `mirai`.

---

## Installation

Requires [Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows to compile the C++ source.

## Install from Github

```r
remotes::install_github("NorwegianVeterinaryInstitute/optilok")
```

## Build from source

```r
# From GitHub:
remotes::install_github("NorwegianVeterinaryInstitute/optilok")

# From the package root directory:
remotes::install_local(".")

# Or build and install manually:
# R CMD build .
# R CMD INSTALL optilok_*.tar.gz
```

---

## Prerequisites

All input data is loaded from disk with `load_simulation_data()` and passed to
`new_model()` as a single list. The list contains:

| Field | Type | Description |
|---|---|---|
| `distAlle` | matrix | Pairwise farm distances (km); farms × farms, named |
| `contact_list` | list | Hydrodynamic contact matrices (slices 1–12 = monthly, 13 = yearly); each n_farms × n_farms |
| `CompanyAlle` | matrix | Company IDs per farm × month |
| `aLaksOgOrretAlle` | matrix | Salmon/trout counts; farms × months |
| `vLaksOgOrretAlle` | matrix | Salmon/trout weights; farms × months |
| `logvektetaLaksOgOrretAlle` | matrix | Log-weighted counts; farms × months |
| `logvektetvLaksOgOrretAlle` | matrix | Log-weighted weights; farms × months |
| `aktiv` | matrix | Active-farm indicator; farms × months |
| `zone_data` | data.frame | Production zone assignments and farm coordinates; columns `LokNr`, `sone`, `EastUTM_33N_WGS84`, `NorthUTM_33N_WGS84`, `Longitude_WGS84`, `Latitude_WGS84` |
| `tminusentilen_alle` | data.frame | Time-since-start percentile lookup; columns `Months` and `tminusentilen` |

### Test and demo data

The data shipped with the package (`inst/testdata/`, including
`demo.qdata`) is synthetic. Farm IDs, coordinates, fish counts, companies
and contact matrices are made up for tests and examples. Coordinates were
placed along the Norwegian coast to look realistic, so a point may lie
close to a real site by chance; it does not describe that site. Real
farm data is not part of this repository.

---

## Basic usage

```r
library(optilok)

# 1. Load data
# First time: read from raw text files and save for fast reuse
sim_data <- load_simulation_data(
  data_path          = "/path/to/data",
  company_last_month = "X202405",
  tmin_start         = "X201301",
  tmin_end           = "X202412"
)
save_simulation_data(sim_data, "simulation_data.qdata")

# Subsequent sessions: instant load from pre-processed file (~4 GB, seconds not minutes)
sim_data <- load_simulation_data_qs2("simulation_data.qdata")

# 2. Create model instance (one line — no separate tminusentilen assignment needed)
model <- new_model(sim_data)   # defaults: disease = "PD", contact_mode = "Distance_only"
print(model)
#> <PDModel>
#>   Disease     : PD
#>   contact_mode: Distance_only
#>   Farms       : 142
#>   Months      : 144
#>   Simulations : not yet run

# 3. Run the simulation
# Valid mndStart values: months where the farm is active and the whole
# window fits in the data.
available_start_months(sim_data, "12345_gen1", predMnder = 23L)

model$run_simulation(
  lokStart        = "12345_gen1",  # generation-expanded farm ID
  mndStart        = "X202201",     # first month (column name format)
  predMnder       = 23L,           # additional months to simulate
  innenKm         = 30,            # farms within 30 km  (or use PO = <zone_number>)
  antallTestes    = 10L,           # tests applied at each stamp-out
  tidTilUtslaktet = 2L,            # months from detection to depopulation
  sims            = 1000L          # Monte Carlo iterations
)

# 4. Inspect results
print(model)
#>   Simulations : run

# Per-farm infection probability (%) over four horizons:
model$simulations$output_matrix_farms

# Total farms infected per simulation iteration:
model$simulations$output_matrix_total

# Full 3-D array [farms × months × sims]:
model$simulations$Infected_all
```

### Advanced: construct with explicit arguments

`PDModel$new()` still accepts all data matrices individually (backward-compatible),
and `tminusentilen_alle` can now optionally be passed as a constructor argument:

```r
model <- PDModel$new(
  Disease            = "PD",
  contact_mode       = "Distance_only",
  distAlle_ref       = sim_data$distAlle,
  # ... (remaining _ref arguments)
  tminusentilen_alle = sim_data$tminusentilen_alle
)
```

### Parallel execution (optional)

Install `mirai`; `run_simulation()` will auto-start up to 8 workers and shut them down after each call:

```r
install.packages("mirai")
model$run_simulation(...)   # parallelism happens automatically
```

Override the worker cap with `options(optilok.max_workers = 32)`, or pre-start daemons once to avoid per-call startup cost across multiple runs:

```r
library(mirai)
daemons(32L)
everywhere(library(optilok))
model$run_simulation(...)   # reuses existing workers
daemons(0)
```

On Linux, install `mori` for zero-copy shared memory — large fixed matrices are placed in shared memory once and accessed by all workers without copying:

```r
install.packages("mori")
```

See `vignette("parallel-execution", package = "optilok")` for full details.

---

## Supported parameter combinations

| Disease | contact_mode | Notes |
|---|---|---|
| PD | `Distance_only` | Original Aldrin et al. (2015) distance-decay parameters |
| PD | `Distance_only_2020` | Distance-decay, refitted April 2020 |
| PD | `hydro_Yearly` | Yearly-average hydrodynamic contacts |
| ISA | `Distance_only` | |
| ISA | `hydro_Yearly` | |
| ISA | `hydro_Monthly` | Monthly hydrodynamic contacts |



---

## Developer start

Suggested reading order for someone new to the package:

1. This README: installation, basic use, supported parameter combinations.
2. Vignettes: `overview` → `getting-started` → `simulation-flow` → `cpp-internals` → `reference-code` (→ `parallel-execution` if needed).
3. Code in the order it runs:
   - `R/PDModel.R` / `new_model()`: parameter set selection.
   - `R/parameters.R`: the parameter sets.
   - `run_simulation()` in `R/sim_function.R`: shared setup and backend dispatch.
   - `src/sim_core.cpp`: `run_one_sim_cpp()`, the default simulation loop. `run_one_sim_r()` in `R/sim_function.R` is its pure-R mirror.

The infection functions in `R/model_functions.R` (`lambdait`, `Ij`, `eta`, `kappait`, …) are **not used** by either backend. Only `seqMonth`, `find_neighbors` and `align_A_to_B` are called. Model changes go in the `run_simulation()` setup and in both loops (`run_one_sim_r()` and `src/sim_core.cpp`).

## Funding

This work is co-funded by the European Union under project 101136346
EUPAHW. Views and opinions expressed are, however, those of the author(s)
only and do not necessarily reflect those of the European Union or the
European Research Executive Agency. Neither the European Union nor the
granting authority can be held responsible for them.

## Use of generative AI

Generative artificial intelligence tools, including large language models
(LLMs), were used to assist in the development of this R package. These
tools supported code generation, debugging, refactoring, and documentation.
The scientific methodology, software specifications, and final
implementation remain the responsibility of the project team. AI-generated
code was reviewed, tested, and modified by the developers before inclusion
in the repository.
