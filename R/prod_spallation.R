#' Production rate by spallation at depth
#'
#' Production rate of a nuclide by spallation of target nuclei at mass
#' depths below the surface of one site, decreasing exponentially with depth
#' \insertCite{lal1991cosmic}{TCNtools}:
#' \deqn{P(z) = S \, P_{sp} \, e^{-z / \Lambda}}{P(z) = S P_sp exp(-z / Lambda)}
#' with the sea-level high-latitude rate \eqn{P_{sp}}{P_sp} of the scaling
#' scheme of `params` (`params$production`), the attenuation length
#' \eqn{\Lambda}{Lambda} of `params$attenuation` (160 g/cm2 by default) and
#' the spallation scaling factor \eqn{S}{S} of the site (column
#' `spallation` of [scaling_factor()], computed with the same scheme).
#'
#' @param depth Numeric vector. Mass depths below the surface (g/cm2, 0 or
#'   more).
#' @param params A [tcn_params()] object for the nuclide.
#' @param scaling_factors Numeric scalar. Spallation scaling factor of the
#'   site, 0 or more (column `spallation` of [scaling_factor()]).
#'
#' @return Data frame with one row per depth and columns `depth` (g/cm2)
#'   and `spallation` (production rate, at/g/a).
#'
#' @section Vectorisation:
#' `depth` is a vector. `params` and `scaling_factors` describe one site and
#' are scalars. For a scaling factor that varies with time, see
#' [prod_profile()].
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [prod_muons()] for the muon pathways, [prod_profile()] for the
#'   complete production profile of a site.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(2000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prod_spallation(c(0, 50, 160, 500), be, scaling_factors = s$spallation)
#' @export
prod_spallation <- function(depth, params, scaling_factors) {
  check_finite_numeric(depth, "depth")
  if (any(depth < 0)) {
    stop("`depth` must be >= 0 (g/cm2).", call. = FALSE)
  }
  check_tcn_params(params)
  if (missing(scaling_factors) || length(scaling_factors) != 1L) {
    stop("`scaling_factors` (spallation scaling factor, one value) is ",
         "required.", call. = FALSE)
  }
  check_scaling_value(scaling_factors)
  p <- params$production$value[params$production$pathway == "spallation"]
  l <- params$attenuation$value[params$attenuation$pathway == "spallation"]
  data.frame(depth = depth, spallation = scaling_factors * p * exp(-depth / l))
}

#' Check the value of a scaling factor
#' @noRd
check_scaling_value <- function(scaling_factors) {
  check_finite_numeric(scaling_factors, "scaling_factors")
  if (any(scaling_factors < 0)) {
    stop("`scaling_factors` must be >= 0.", call. = FALSE)
  }
  invisible(scaling_factors)
}

#' Check a tcn_params argument
#' @noRd
check_tcn_params <- function(params) {
  if (!inherits(params, "tcn_params")) {
    stop("`params` must be a `tcn_params` object, see tcn_params().",
         call. = FALSE)
  }
  invisible(params)
}
