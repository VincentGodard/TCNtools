#' Steady-state concentration under constant denudation
#'
#' Concentration at depth below the surface of a rock or soil column eroded
#' at a constant denudation rate for long enough that production, decay
#' and removal balance \insertCite{lal1991cosmic}{TCNtools}. This is the
#' concentration used to infer catchment-wide or outcrop denudation rates,
#' and the starting point of the other concentration models.
#'
#' A particle now at depth \eqn{z} was at depth \eqn{z + \varepsilon t} a
#' time \eqn{t} ago, so
#' \deqn{C(z) = \int_0^\infty P(z + \varepsilon t, t)\, e^{-\lambda t}\, dt}{C(z) = integral from 0 to Inf of P(z + e t, t) exp(-lambda t) dt}
#' where \eqn{P(z, t)}{P(z, t)} is the production profile (`profile`) at
#' depth \eqn{z} and time \eqn{t} before sampling, \eqn{\varepsilon}{e} the
#' denudation rate and \eqn{\lambda}{lambda} the decay constant. For an
#' exponential term \eqn{P_0 e^{-z/\Lambda}}{P0 exp(-z/L)} with constant
#' scaling this gives the classical
#' \eqn{P_0 e^{-z/\Lambda} / (\lambda + \varepsilon/\Lambda)}{P0 exp(-z/L) / (lambda + e/L)}.
#'
#' The integral is computed in closed form for every profile of
#' [prod_profile()], with no numerical integration:
#' \itemize{
#'   \item exponential terms, with scaling factors constant or piecewise
#'     constant in time;
#'   \item tabulated muons (model 1A of Balco 2017, the default with
#'     `muon_model = "balco2017_1a"`), which are an exponential between two
#'     consecutive depth nodes. Going back in time, the particle crosses
#'     these node depths one after the other. The integral is cut into
#'     pieces at the times of these crossings: within each piece the
#'     particle stays between two nodes, production is one exponential of
#'     time and its integral has a closed form. The pieces are then summed.
#' }
#'
#' **Time-dependent scaling** (for instance the Lm scheme): the variation
#' of production with time is carried by the profile itself, as the table
#' of scaling factors through time given to [prod_profile()] (element
#' `scaling_factors` of `profile`, from [scaling_factor()] with a vector of
#' times). Sampling is at time 0 (years before 2010, the time origin of
#' [scaling_factor()]), and the particle meets these scaling factors back
#' in time along its path. The integral is also cut at the times of the
#' table, the factors being constant between two of them. Before the oldest
#' time of the scaling table, the factors of its last row apply. A steady
#' state is reached only if that table covers several times the integration
#' time of the nuclide.
#'
#' **Stable nuclides** (\nuclide{21}{Ne}): without denudation the
#' concentration never stops growing. The result is then `Inf`, with a
#' warning.
#'
#' @param depth Numeric vector. Mass depth below the surface (g/cm2), 0 or
#'   more.
#' @param denudation Numeric vector. Denudation rate (g/cm2/a), 0 or more.
#'   Multiply a rate in cm/a by the density (g/cm3) to convert it.
#' @param profile A production profile from [prod_profile()]. It gives the
#'   nuclide, its decay constant and the scaling of the site.
#'
#' @return Data frame with one row per element and columns `depth`,
#'   `denudation`, `spallation`, `muon_stop`, `muon_fast` (contribution of
#'   each production pathway, at/g) and `concentration` (their sum, at/g).
#'
#' @section Vectorisation:
#' `depth` and `denudation` are recycled to a common length. `profile` is
#' one profile.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [prod_profile()] for the production profile.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(1000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prof <- prod_profile(be, s, muon_model = "balco2017_1a", pressure = p)
#'
#' # surface concentration for denudation rates of 10 and 100 m/Ma,
#' # density 2.65 g/cm3 (1 m/Ma = 1e-4 cm/a)
#' conc_steady_state(0, c(10, 100) * 1e-4 * 2.65, prof)
#'
#' # depth profile at 20 m/Ma
#' conc_steady_state(c(0, 100, 500, 2000), 20e-4 * 2.65, prof)
#' @export
conc_steady_state <- function(depth, denudation, profile) {
  check_production(profile)
  check_finite_numeric(depth, "depth")
  check_finite_numeric(denudation, "denudation")
  if (any(depth < 0)) {
    stop("`depth` must be >= 0 (g/cm2).", call. = FALSE)
  }
  if (any(denudation < 0)) {
    stop("`denudation` must be >= 0 (g/cm2/a).", call. = FALSE)
  }
  n <- recycled_length(depth = depth, denudation = denudation)
  depth <- rep_len(depth, n)
  denudation <- rep_len(denudation, n)

  never <- profile$lambda == 0 & denudation == 0
  value <- matrix(Inf, nrow = n, ncol = 3L,
                  dimnames = list(NULL, c("spallation", "muon_stop",
                                          "muon_fast")))
  for (i in which(!never)) {
    value[i, ] <- path_integral(profile, z1 = depth[i], eps = denudation[i],
                                tau0 = 0, r0 = 0, r1 = Inf)
  }
  if (any(never)) {
    # Inf only where the pathway produces something
    time <- if (nrow(profile$scaling_factors) > 1L) 0 else NULL
    p <- predict.tcn_production(profile, depth = depth[never], time = time)
    value[never, ] <- ifelse(as.matrix(p[colnames(value)]) > 0, Inf, 0)
    warning("No steady state for a stable nuclide without denudation: ",
            "concentration set to Inf.", call. = FALSE)
  }
  out <- data.frame(depth = depth, denudation = denudation, value)
  out$concentration <- rowSums(value)
  out
}
