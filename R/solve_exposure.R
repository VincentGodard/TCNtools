#' Exposure age from a measured concentration
#'
#' Duration of exposure that explains the concentration of a sample, with
#' optional denudation during the exposure and concentration inherited from
#' before: the inverse of [conc_eulerian()] for a history of one interval
#' and a numeric `initial`.
#'
#' After an exposure of duration \eqn{t}, the concentration at depth
#' \eqn{z} is
#' \deqn{C(t) = \int_0^t P(z + \varepsilon r, r)\, e^{-\lambda r}\, dr + C_0 e^{-\lambda t}}{C(t) = integral from 0 to t of P(z + e r, r) exp(-lambda r) dr + C0 exp(-lambda t)}
#' where \eqn{P(z, r)}{P(z, r)} is the production profile at depth
#' \eqn{z} and time \eqn{r} before sampling, \eqn{\varepsilon}{e} the
#' denudation rate, \eqn{\lambda}{lambda} the decay constant and
#' \eqn{C_0}{C0} the inheritance.
#'
#' **Without inheritance** the concentration increases with time towards a
#' limit: there is one age, or none for a concentration above this limit
#' (`"saturated"`).
#'
#' **With inheritance and denudation** the concentration may rise to a
#' maximum, then decrease, because the inheritance keeps decaying once the
#' production has levelled off. Some concentrations are then reached twice:
#' `age` is the younger age and `age_2` the older one.
#'
#' Ages are counted from the sampling, taken as the year 2010 for scaling
#' factors that vary with time (see [scaling_factor()]). The table of factors
#' given to [prod_profile()] should cover the exposure: beyond its last time
#' the last factors are used, with a warning if an age is concerned.
#'
#' @inheritSection solve_denudation Thickness and shielding
#'
#' @section Uncertainties:
#' They are computed as in [solve_denudation()], where the internal and
#' external uncertainties and the two methods are described. They are those
#' of `age`: with two solutions, the draws of `"monte_carlo"` are read on
#' the same side of the maximum as `age`. The uncertainties of `denudation`
#' and `inheritance` are not included.
#'
#' @inheritParams solve_denudation
#' @param denudation Numeric vector. Constant denudation rate during the
#'   exposure (g/cm2/a). Default 0.
#' @param inheritance Numeric vector. Concentration of the sample at the
#'   beginning of the exposure (at/g). Default 0.
#'
#' @return Data frame with one row per sample and columns
#'   \describe{
#'     \item{`concentration`, `sd`, `denudation`, `inheritance`, `depth`,
#'       `thickness`, `shielding`}{the arguments (`sd` only if given).}
#'     \item{`age`}{exposure age (a), `NA` without solution.}
#'     \item{`age_2`}{second possible age (a), `NA` if there is none.}
#'     \item{`sd_internal`, `sd_external`}{for `"linear"`, standard
#'       deviations of `age` (a).}
#'     \item{`lower_internal`, `upper_internal`, `lower_external`,
#'       `upper_external`, `n_failed`}{for `"monte_carlo"`, 16% and 84%
#'       quantiles of `age` (a), and number of draws of the external
#'       uncertainty without solution.}
#'     \item{`draws_internal`, `draws_external`}{with `keep_draws = TRUE`,
#'       list columns of `n` ages (a), `NA` for draws without solution.}
#'     \item{`status`}{`"ok"`, `"two_solutions"`, `"saturated"`
#'       (concentration above the highest one that can be reached) or
#'       `"below_inheritance"` (concentration too low to be explained with
#'       this inheritance).}
#'   }
#'
#' @section Vectorisation:
#' `concentration`, `sd`, `denudation`, `inheritance`, `depth`, `thickness`,
#' `shielding` and a list of profiles are recycled: each has length 1 or the
#' number of samples. The other arguments are scalars.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [solve_denudation()] for steady-state denudation rates,
#'   [conc_eulerian()] for the concentration after a given exposure.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(1000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prof <- prod_profile(be, s, muon_model = "exponential")
#'
#' conc <- c(5e4, 2e5, 1e6)
#' solve_exposure(conc, prof, sd = 0.03 * conc)
#'
#' # with denudation at 2 m/Ma during the exposure (density 2.65 g/cm3)
#' solve_exposure(conc, prof, denudation = denudation_rate(2, density = 2.65))
#'
#' # inheritance and denudation: two ages are possible
#' solve_exposure(6.2e5, prof, denudation = denudation_rate(10, density = 2.65),
#'                inheritance = 1e5)
#' @export
solve_exposure <- function(concentration, profile, sd = NULL, denudation = 0,
                           inheritance = 0, depth = 0, thickness = 0,
                           shielding = 1, uncertainty = "linear", n = 10000,
                           keep_draws = FALSE) {
  check_uncertainty(uncertainty, n, keep_draws)
  input <- check_samples(list(concentration = concentration, sd = sd,
                              denudation = denudation,
                              inheritance = inheritance, depth = depth,
                              thickness = thickness, shielding = shielding),
                         profile)
  out <- input$data
  samples <- lapply(seq_len(nrow(out)), function(i) {
    row <- out[i, ]
    prof <- sample_profile(input$profiles[[i]], row$thickness, row$shielding)
    model <- model_exposure(prof, row$depth, row$denudation, row$inheritance)
    solution <- invert_exposure(model, row$concentration, prof, row$depth,
                                row$denudation, row$inheritance)
    list(
      x = solution$x, x_2 = solution$x_2, status = solution$status,
      concentration = row$concentration, sd = row$sd, profile = prof,
      model = model, highest = solution$highest, reciprocal = FALSE,
      slope = function(x) {
        exposure_slope(prof, row$depth, row$denudation, row$inheritance, x)
      },
      grid = function(margin) {
        exposure_grid(model, solution$x, row$concentration, margin,
                      exposure_peak(prof, row$depth, row$denudation,
                                    row$inheritance))
      }
    )
  })
  out$age <- vapply(samples, `[[`, numeric(1), "x")
  out$age_2 <- vapply(samples, `[[`, numeric(1), "x_2")
  warn_short_scaling(pmax(out$age, out$age_2, na.rm = TRUE), input$profiles)
  if (!is.null(sd)) {
    out <- cbind(out, uncertainty_columns(samples, uncertainty, n,
                                          keep_draws))
  }
  out$status <- vapply(samples, `[[`, character(1), "status")
  out
}

#' Warn when an age exceeds the table of scaling factors of its profile
#' @param age Oldest solution of each sample (a), possibly `NA`.
#' @noRd
warn_short_scaling <- function(age, profiles) {
  last <- vapply(profiles, function(p) {
    sc <- p$scaling_factors
    varies <- any(sc$spallation != sc$spallation[1L]) ||
      any(sc$muons != sc$muons[1L])
    if (varies) sc$time[nrow(sc)] else Inf
  }, numeric(1))
  short <- which(age > last)
  if (length(short) > 0L) {
    warning("Age beyond the last time of the scaling factors (",
            paste(unique(format(last[short], trim = TRUE)), collapse = ", "),
            " a) for sample(s) ", paste(short, collapse = ", "),
            ": the last factors are used beyond it. Build the profile with ",
            "a longer series of times.", call. = FALSE)
  }
}

#' Grid of exposure times around a solution
#'
#' Covers the ages for concentrations within `margin` of the target, on the
#' monotonic piece that holds the solution, extended a little beyond a
#' maximum since the draws move it.
#' @noRd
exposure_grid <- function(model, x, target, margin, peaks) {
  bounds <- c(0, peaks, Inf)
  i <- findInterval(x, bounds, all.inside = TRUE)
  a <- bounds[i]
  b <- bounds[i + 1L]
  conc <- function(t) sum(model(t))
  mid <- if (is.finite(b)) (a + b) / 2 else max(2 * a, 1)
  rising <- conc(mid) > conc(a)

  # far end: widen until the margin is covered or the piece ends
  level <- if (rising) target + margin else target - margin
  to <- max(x, 1)
  repeat {
    before <- conc(to)
    if (to >= b || (if (rising) before >= level else before <= level)) break
    after <- conc(2 * to)
    to <- 2 * to
    if (abs(after / before - 1) < 1e-7 || to > 1e12) break
  }
  to <- 1.5 * min(to, b)

  from <- a / 1.5
  if (a == 0) {
    from <- to * 1e-6
    low <- target - margin
    if (rising && low > conc(0)) {
      while (conc(from * 2) < low) from <- from * 2
    }
  }
  geometric_grid(from, to)
}
