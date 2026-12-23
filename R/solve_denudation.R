#' Denudation rate from a measured concentration
#'
#' Steady-state denudation rate that explains the concentration of a
#' sample: the inverse of [conc_steady_state()]. The surface is assumed to
#' have been eroding at a constant rate for long enough that production,
#' decay and removal balance \insertCite{lal1991cosmic}{TCNtools}. If this
#' is not the case, the result is an apparent rate.
#'
#' The concentration decreases when the denudation rate increases, so there
#' is one solution, or none when the measured concentration is above that of
#' a surface without denudation (saturation).
#'
#' When the scaling factors vary with time (Lm scheme), those of the last
#' time given to [prod_profile()] are used for all older times. The table
#' should cover several times the time needed to erode one attenuation length
#' of spallation (160 g/cm2), i.e. 60 ka at 10 m/Ma.
#'
#' @section Thickness and shielding:
#' Concentrations are averaged over the thickness of the sample: exactly for
#' exponential production terms, and with the production at mid-thickness for
#' the tabulated muons of model 1A. The shielding factor multiplies
#' spallation only, production by muons being little affected by the
#' surrounding topography
#' \insertCite{balco2008complete}{TCNtools}. This does not hold
#' for heavily shielded sites, such as the foot of a cliff.
#'
#' @section Uncertainties:
#' They are computed when `sd` is given:
#' \itemize{
#'   \item the **internal** uncertainty comes from the measurement only. Use
#'     it to compare samples of the same area measured with the same nuclide.
#'   \item the **external** uncertainty adds those of the reference
#'     production rates and of the half-life. Use it to compare with other
#'     methods or other nuclides.
#' }
#' With `uncertainty = "linear"`, the uncertainties are propagated to first
#' order from the derivatives of the concentration. This is not reliable
#' close to saturation, where a warning is given. With
#' `uncertainty = "monte_carlo"`, `n` values of the measurement and of the
#' parameters are drawn from normal distributions, and the 16% and 84%
#' quantiles of the solutions are returned. The draws of the production
#' rates and of the half-life are the same for all samples of a nuclide and
#' scaling scheme. Draws without solution are counted in `n_failed`, and the
#' quantiles are those of the other draws, with a warning when more than 5%
#' of the draws have no solution. Use [set.seed()] for reproducible results.
#'
#' Some parameters have no published standard deviation in
#' [tcn_params_table()] (for instance the production rates of
#' \nuclide{14}{C}, or the parameters of muon model 1A). They are then
#' missing from the external uncertainty, and a warning lists them. The
#' uncertainties of the scaling factors, attenuation lengths, `depth`,
#' `thickness` and `shielding` are not included.
#'
#' @param concentration Numeric vector. Measured concentrations (at/g),
#'   strictly positive.
#' @param profile A production profile from [prod_profile()], used for all
#'   samples, or a list with one profile per sample.
#' @param sd Numeric vector. Standard deviations of the measured
#'   concentrations (at/g). `NULL` (default) to skip the uncertainties.
#' @param depth Numeric vector. Mass depth of the top of the sample below the
#'   surface (g/cm2). Default 0.
#' @param thickness Numeric vector. Thickness of the sample as a mass depth
#'   (g/cm2): thickness in cm times density in g/cm3. Default 0.
#' @param shielding Numeric vector. Topographic shielding factor, ratio of
#'   the production rate at the site to that under an open sky, above 0 and
#'   up to 1 (default, no shielding).
#' @param uncertainty Character scalar, `"linear"` (default) or
#'   `"monte_carlo"`. Ignored without `sd`.
#' @param n Number of draws per sample for `"monte_carlo"`. Default 10000.
#' @param keep_draws Logical scalar. Return the draws of `"monte_carlo"`?
#'   Default `FALSE`.
#'
#' @return Data frame with one row per sample and columns
#'   \describe{
#'     \item{`concentration`, `sd`, `depth`, `thickness`, `shielding`}{the
#'       arguments (`sd` only if given).}
#'     \item{`denudation`}{denudation rate (g/cm2/a), `NA` without solution.
#'       See [denudation_rate()] to convert it to m/Ma.}
#'     \item{`sd_internal`, `sd_external`}{for `"linear"`, standard
#'       deviations of the rate (g/cm2/a).}
#'     \item{`lower_internal`, `upper_internal`, `lower_external`,
#'       `upper_external`, `n_failed`}{for `"monte_carlo"`, 16% and 84%
#'       quantiles of the rate (g/cm2/a), and number of draws of the external
#'       uncertainty without solution.}
#'     \item{`draws_internal`, `draws_external`}{with `keep_draws = TRUE`,
#'       list columns of `n` rates (g/cm2/a), `NA` for draws without
#'       solution.}
#'     \item{`status`}{`"ok"`, or `"saturated"` for a concentration above
#'       that of a surface without denudation.}
#'   }
#'
#' @section Vectorisation:
#' `concentration`, `sd`, `depth`, `thickness`, `shielding` and a list of
#' profiles are recycled: each has length 1 or the number of samples. The
#' other arguments are scalars.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [solve_exposure()] for exposure ages, [conc_steady_state()] for
#'   the concentration at a given rate, [denudation_rate()] for units.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(1000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prof <- prod_profile(be, s, muon_model = "exponential")
#'
#' # three samples measured with a 3% uncertainty
#' conc <- c(5e4, 2e5, 1e6)
#' res <- solve_denudation(conc, prof, sd = 0.03 * conc)
#' res
#' # in m/Ma, density 2.65 g/cm3
#' denudation_rate(res$denudation, density = 2.65, from = "g/cm2/a",
#'                 to = "m/Ma")
#'
#' # sample 3 cm thick, partly shielded by the relief
#' solve_denudation(2e5, prof, thickness = 3 * 2.65, shielding = 0.95)
#'
#' # Monte Carlo
#' set.seed(1)
#' solve_denudation(conc, prof, sd = 0.03 * conc,
#'                  uncertainty = "monte_carlo", n = 2000)
#' @export
solve_denudation <- function(concentration, profile, sd = NULL, depth = 0,
                             thickness = 0, shielding = 1,
                             uncertainty = "linear", n = 10000,
                             keep_draws = FALSE) {
  check_uncertainty(uncertainty, n, keep_draws)
  input <- check_samples(list(concentration = concentration, sd = sd,
                              depth = depth, thickness = thickness,
                              shielding = shielding), profile)
  out <- input$data
  samples <- lapply(seq_len(nrow(out)), function(i) {
    row <- out[i, ]
    prof <- sample_profile(input$profiles[[i]], row$thickness, row$shielding)
    model <- model_denudation(prof, row$depth)
    solve_at <- function(target) {
      invert_denudation(model, target, prof, row$depth)
    }
    solution <- solve_at(row$concentration)
    highest <- sum(model(0))
    list(
      x = solution$x, status = solution$status,
      concentration = row$concentration, sd = row$sd, profile = prof,
      model = model, highest = highest, reciprocal = TRUE,
      slope = function(x) {
        if (x == 0) {
          h <- 1e-4 * prof$lambda * 160
          return((sum(model(h)) - highest) / h)
        }
        h <- 1e-4
        (sum(model(x * (1 + h))) - sum(model(x * (1 - h)))) / (2 * h * x)
      },
      grid = function(margin) {
        to <- 1.01 *
          solve_at(max(row$concentration - margin, 0.01 * row$concentration))$x
        from <- solve_at(row$concentration + margin)$x
        if (is.na(from) || from < 1e-6 * to) {
          from <- 1e-6 * to
        }
        geometric_grid(from, to)
      }
    )
  })
  out$denudation <- vapply(samples, `[[`, numeric(1), "x")
  if (!is.null(sd)) {
    out <- cbind(out, uncertainty_columns(samples, uncertainty, n,
                                          keep_draws))
  }
  out$status <- vapply(samples, `[[`, character(1), "status")
  out
}
