#' Concentration along the path of a rock particle
#'
#' Concentration history of a rock particle brought towards the surface by
#' a denudation history (Lagrangian frame): at each time the particle
#' receives the production of its current depth, and its nuclides decay.
#' The last value is the concentration of a sample collected at `depth` at
#' the end of the history.
#'
#' Along the path, \eqn{dC/dt = P(z(t), t) - \lambda C}{dC/dt = P(z(t), t) - lambda C}.
#' Over each interval the depth of the particle is linear in time, and the
#' production profile is exponential (exponential terms) or piecewise
#' exponential (tabulated muons) in depth, with scaling factors piecewise
#' constant in time. Each step is therefore integrated in closed form, as
#' in [conc_steady_state()]: the result is exact whatever the length of the
#' intervals, and no time step has to be chosen.
#'
#' See [particle_path()] for the format of `history` and the time
#' convention (model time, the end of the history being the sampling time,
#' taken as the year 2010 for time-dependent scaling).
#'
#' @inheritParams particle_path
#' @param profile A production profile from [prod_profile()].
#' @param depth Numeric scalar. Mass depth of the sample at the end of the
#'   history (g/cm2), 0 (default) for a surface sample.
#' @param initial Concentration of the particle at the start of the
#'   history: `"steady_state"` (default), the steady state under the
#'   denudation rate of the first interval (as if it had lasted forever,
#'   see [conc_steady_state()]), or a number (at/g), for instance 0 for a
#'   particle with no inheritance.
#' @param time Numeric vector. Model times (a, between 0 and the total
#'   duration) at which the concentration is returned. `NULL` (default)
#'   for the bounds of the intervals.
#'
#' @return Data frame with one row per time (in increasing order, without
#'   duplicates, whatever their order in `time`) and columns `time` (model
#'   time, a), `depth` (depth of the particle, g/cm2), `spallation`,
#'   `muon_stop`, `muon_fast` (concentration produced by each pathway,
#'   at/g), `inherited` (what is left of a numeric `initial`, at/g) and
#'   `concentration` (their sum, at/g). With `initial = "steady_state"` the
#'   initial concentration is attributed to the pathways and `inherited` is
#'   0.
#'
#' @section Vectorisation:
#' One history, one profile and one final depth per call. `time` may have
#' any length.
#'
#' @seealso [particle_path()], [conc_eulerian()] for concentrations at fixed
#'   depths below the surface, [conc_steady_state()].
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(1000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prof <- prod_profile(be, s, muon_model = "balco2017_1a", pressure = p)
#'
#' # steady state at 20 m/Ma, then 100 ka at 100 m/Ma (density 2.65 g/cm3)
#' history <- data.frame(duration = c(1e6, 1e5),
#'                       denudation = c(20, 100) * 1e-4 * 2.65)
#' conc_lagrangian(history, prof, time = seq(9e5, 1.1e6, by = 2e4))
#' @export
conc_lagrangian <- function(history, profile, depth = 0,
                            initial = "steady_state", time = NULL) {
  check_production(profile)
  history <- check_history(history)
  check_final_depth(depth)
  c0 <- check_initial(initial)
  out_time <- output_times(history, time)

  bounds <- history_bounds(history)
  total <- bounds[length(bounds)]
  grid <- sort(unique(c(bounds, out_time)))
  z <- path_depth(history, depth, grid)
  lambda <- profile$lambda
  value <- matrix(0, nrow = length(grid), ncol = 4L,
                  dimnames = list(NULL, c("spallation", "muon_stop",
                                          "muon_fast", "inherited")))

  if (is.null(c0)) {
    eps1 <- history$denudation[1L]
    if (lambda == 0 && eps1 == 0) {
      stop("No steady state for a stable nuclide without denudation: give ",
           "a numeric `initial`.", call. = FALSE)
    }
    value[1L, 1:3] <- path_integral(profile, z1 = z[1L], eps = eps1,
                                    tau0 = total, r0 = 0, r1 = Inf)
  } else {
    value[1L, "inherited"] <- c0
  }

  step <- diff(grid)
  eps <- history$denudation[interval_of(history, grid[-1L] - step / 2)]
  for (s in seq_along(step)) {
    value[s + 1L, ] <- value[s, ] * exp(-lambda * step[s]) +
      c(path_integral(profile, z1 = z[s + 1L], eps = eps[s],
                      tau0 = total - grid[s + 1L], r0 = 0, r1 = step[s]), 0)
  }

  keep <- match(out_time, grid)
  out <- data.frame(time = grid[keep], depth = z[keep],
                    value[keep, , drop = FALSE])
  out$concentration <- rowSums(value[keep, , drop = FALSE])
  out
}
