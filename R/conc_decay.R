#' Concentration after a period without production
#'
#' Radioactive decay of a concentration over a period during which the
#' sample receives no production, for instance when it is buried deep
#' enough to be shielded from cosmic rays:
#' \deqn{C(t) = C_0\, e^{-\lambda t}}{C(t) = C0 exp(-lambda t)}
#' For a stable nuclide (\nuclide{21}{Ne}, \eqn{\lambda = 0}{lambda = 0})
#' the concentration does not change.
#'
#' @param concentration Numeric vector. Concentration at the start of the
#'   period (at/g), 0 or more.
#' @param time Numeric vector. Duration of the period (yr), 0 or more.
#' @param params A [tcn_params()] object or a production profile from
#'   [prod_profile()]: only the decay constant of the nuclide is used.
#'
#' @return Data frame with one row per element and columns `initial`
#'   (at/g), `time` (yr) and `concentration` (at/g).
#'
#' @section Vectorisation:
#' `concentration` and `time` are recycled to a common length.
#'
#' @seealso [conc_eulerian()] and [conc_lagrangian()] for histories with
#'   production.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' # one half-life of 10Be halves the concentration
#' conc_decay(1e5, be$nuclide$half_life[["value"]], be)
#' conc_decay(1e5, c(0, 1e5, 1e6, 5e6), be)
#' @export
conc_decay <- function(concentration, time, params) {
  if (inherits(params, "tcn_params")) {
    lambda <- params$nuclide$lambda[["value"]]
  } else if (inherits(params, "tcn_production")) {
    lambda <- params$lambda
  } else {
    stop("`params` must be a `tcn_params` object or a production profile, ",
         "see tcn_params() and prod_profile().", call. = FALSE)
  }
  check_finite_numeric(concentration, "concentration")
  check_finite_numeric(time, "time")
  if (any(concentration < 0)) {
    stop("`concentration` must be >= 0 (at/g).", call. = FALSE)
  }
  if (any(time < 0)) {
    stop("`time` must be >= 0 (yr).", call. = FALSE)
  }
  n <- recycled_length(concentration = concentration, time = time)
  concentration <- rep_len(concentration, n)
  time <- rep_len(time, n)
  data.frame(initial = concentration, time = time,
             concentration = concentration * exp(-lambda * time))
}
