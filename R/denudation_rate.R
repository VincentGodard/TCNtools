#' Convert denudation rates between units
#'
#' The concentration models of the package take denudation rates as mass
#' fluxes, in g/cm2/yr. Rates are often given as velocities, in m/Ma
#' (identical to mm/ka) or cm/yr. `denudation_rate()` converts between
#' these units: a velocity is turned into a mass flux by multiplying it by
#' the density of the eroded material, and back by dividing by it.
#'
#' Units: `"m/Ma"` and `"mm/ka"` (1e-4 cm/yr), `"cm/yr"`, `"mm/yr"`
#' (0.1 cm/yr) and `"g/cm2/yr"` (mass flux).
#'
#' @param x Numeric vector. Denudation rates in unit `from`, 0 or more.
#' @param density Numeric vector. Density of the eroded material (g/cm3),
#'   > 0. Required when exactly one of `from` and `to` is `"g/cm2/yr"`,
#'   ignored otherwise.
#' @param from,to Character scalars. Units of `x` and of the result:
#'   `"m/Ma"`, `"mm/ka"`, `"cm/yr"`, `"mm/yr"` or `"g/cm2/yr"`. Default from
#'   m/Ma to g/cm2/yr.
#'
#' @return Numeric vector of rates in unit `to`.
#'
#' @section Vectorisation:
#' `x` and `density` are recycled to a common length.
#'
#' @seealso [conc_steady_state()], [conc_eulerian()], [conc_lagrangian()].
#'
#' @examples
#' # 20 m/Ma in granite (2.65 g/cm3), as used by the concentration models
#' denudation_rate(20, density = 2.65)
#' # and back
#' denudation_rate(0.0053, density = 2.65, from = "g/cm2/yr", to = "m/Ma")
#' # between velocities, no density needed
#' denudation_rate(0.1, from = "mm/yr", to = "m/Ma")
#' @export
denudation_rate <- function(x, density = NULL, from = "m/Ma",
                            to = "g/cm2/yr") {
  # factor to cm/yr, NA for the mass flux
  units <- c("m/Ma" = 1e-4, "mm/ka" = 1e-4, "cm/yr" = 1, "mm/yr" = 0.1,
             "g/cm2/yr" = NA)
  check_choice(from, names(units))
  check_choice(to, names(units))
  check_finite_numeric(x, "x")
  if (any(x < 0)) {
    stop("`x` must be >= 0.", call. = FALSE)
  }
  mass_from <- from == "g/cm2/yr"
  mass_to <- to == "g/cm2/yr"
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
