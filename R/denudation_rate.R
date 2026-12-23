#' Convert denudation rates between units
#'
#' The concentration models of the package take denudation rates as mass
#' fluxes, in g/cm2/a. Rates are often given as velocities, in m/Ma
#' (identical to mm/ka) or cm/a. `denudation_rate()` converts between
#' these units: a velocity is turned into a mass flux by multiplying it by
#' the density of the eroded material, and back by dividing by it.
#'
#' Units: `"m/Ma"` and `"mm/ka"` (1e-4 cm/a), `"cm/a"`, `"mm/a"`
#' (0.1 cm/a) and `"g/cm2/a"` (mass flux).
#'
#' @param x Numeric vector. Denudation rates in unit `from`, 0 or more. `NA`
#'   is accepted and gives `NA`, so that the rates of [solve_denudation()]
#'   can be converted when some samples have no solution.
#' @param density Numeric vector. Density of the eroded material (g/cm3,
#'   strictly positive). Required when exactly one of `from` and `to` is
#'   `"g/cm2/a"`, ignored otherwise.
#' @param from,to Character scalars. Units of `x` and of the result:
#'   `"m/Ma"`, `"mm/ka"`, `"cm/a"`, `"mm/a"` or `"g/cm2/a"`. Default from
#'   m/Ma to g/cm2/a.
#'
#' @return Numeric vector of rates in unit `to`.
#'
#' @section Vectorisation:
#' `x` and `density` are recycled to a common length.
#'
#' @seealso [conc_steady_state()], [conc_eulerian()], [conc_lagrangian()],
#'   [solve_denudation()].
#'
#' @examples
#' # 20 m/Ma in granite (2.65 g/cm3), as used by the concentration models
#' denudation_rate(20, density = 2.65)
#' # and back
#' denudation_rate(0.0053, density = 2.65, from = "g/cm2/a", to = "m/Ma")
#' # between velocities, no density needed
#' denudation_rate(0.1, from = "mm/a", to = "m/Ma")
#' @export
denudation_rate <- function(x, density = NULL, from = "m/Ma",
                            to = "g/cm2/a") {
  # factor to cm/a, NA for the mass flux
  units <- c("m/Ma" = 1e-4, "mm/ka" = 1e-4, "cm/a" = 1, "mm/a" = 0.1,
             "g/cm2/a" = NA)
  check_choice(from, names(units))
  check_choice(to, names(units))
  # NA is kept: solve_denudation() gives it for samples without solution
  if (!is.numeric(x) || length(x) == 0L || any(is.nan(x) | is.infinite(x))) {
    stop("`x` must be a non-empty numeric vector of finite values or NA.",
         call. = FALSE)
  }
  if (any(x < 0, na.rm = TRUE)) {
    stop("`x` must be >= 0.", call. = FALSE)
  }
  mass_from <- from == "g/cm2/a"
  mass_to <- to == "g/cm2/a"
  if (mass_from == mass_to) {
    if (mass_from) return(x)
    return(x * units[[from]] / units[[to]])
  }
  if (is.null(density)) {
    stop("`density` (g/cm3) is required to convert between ", from,
         " and ", to, ".", call. = FALSE)
  }
  check_finite_numeric(density, "density")
  if (any(density <= 0)) {
    stop("`density` must be > 0 (g/cm3).", call. = FALSE)
  }
  n <- recycled_length(x = x, density = density)
  x <- rep_len(x, n)
  density <- rep_len(density, n)
  if (mass_to) {
    x * units[[from]] * density
  } else {
    x / density / units[[to]]
  }
}
