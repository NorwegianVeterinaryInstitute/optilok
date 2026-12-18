#' optilok: Fish Farm PD/ISA Epidemic Simulation
#'
#' @importFrom R6 R6Class
#' @importFrom Rcpp sourceCpp
#' @useDynLib optilok, .registration = TRUE
#' @keywords internal
"_PACKAGE"

# The following block is used by usethis to automatically manage
# roxygen namespace tags. Modify with care!
## usethis namespace: start
#' @importFrom glue glue_collapse
## usethis namespace: end
NULL

#' C++ simulation core
#'
#' Low-level C++ function called by \code{run_simulation()}. Exported so that
#' \pkg{mirai} worker processes can resolve it via
#' \code{optilok::run_one_sim_cpp}. Not intended for direct use.
#'
#' @name run_one_sim_cpp
#' @keywords internal
#' @export
NULL
