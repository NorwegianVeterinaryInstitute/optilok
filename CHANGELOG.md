## [0.10.0](https://github.com/NorwegianVeterinaryInstitute/optilok/compare/v0.9.5...v0.10.0) (2026-12-18)


### Documentation

* prepare first public release ([#1](https://github.com/NorwegianVeterinaryInstitute/optilok/issues/1)) ([43b604e](https://github.com/NorwegianVeterinaryInstitute/optilok/commit/43b604ee7d91625396710a6833c347ec240f0087))

## 0.9.5 (2026-12-18)

Development up to and including 0.9.5 happened in a private repository;
its history is summarised here.

### New features

* `PDModel` R6 class and `new_model()` for the stochastic discrete-time SIR
  model of PD and ISA spread between salmon farms, based on Aldrin et al.
  (2015). PD supports `Distance_only`, `Distance_only_2020` and
  `hydro_Yearly` contact modes; ISA supports `Distance_only`, `hydro_Yearly`
  and `hydro_Monthly`. Parameters follow the fall 2026 model fit.
  Background infection and previous-infection effects are switched off.
* Compiled C++ simulation core (Rcpp, RcppArmadillo) with a pure-R backend
  (`run_one_sim_r()`) for readability and verification.
* Optional parallel execution with mirai; a fixed `seed` gives reproducible
  runs within one backend.
* `load_simulation_data()`, `save_simulation_data()` and
  `load_simulation_data_qs2()` for reading raw input files and fast reloading
  of large datasets.
* `available_start_months()` to list valid start months for a farm and
  prediction horizon.
* `summarise_infection_probabilities()`, `plot_simulation_results()` (with the
  starting farm highlighted) and `draft_simulation_report()` for results.
* Demo Shiny app (`app/`) with bundled synthetic demo data, production zone
  borders and a ranked farm table, and a plumber2 API (`api/`).

### Documentation

* Vignettes: overview, getting started, simulation flow, C++ internals,
  relationship to the original R reference code, and parallel execution.
* Test and demo data shipped with the package are synthetic.
