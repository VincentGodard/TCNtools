#' Production rate by muons at depth
#'
#' Production rate of a nuclide by negative muon capture (`muon_stop`) and
#' fast muon interactions (`muon_fast`) at mass depths below the surface of
#' one site, with one of two models.
#'
#' **`model = "exponential"`.** Each pathway decreases exponentially with
#' depth,
#' \deqn{P_i(z) = S_\mu \, P_i \, e^{-z / L_i}}{P_i(z) = S_mu P_i exp(-z / L_i)}
#' with the sea-level high-latitude rates \eqn{P_i}{P_i} of
#' `params$production` (stopped and fast muons), the attenuation lengths
#' \eqn{L_i}{L_i} of `params$attenuation`, and the muon scaling factor
#' \eqn{S_\mu}{S_mu} of the site (column `muons` of [scaling_factor()]).
#' This is the approximation of \insertCite{braucher2011production;textual}{TCNtools}.
#'
#' **`model = "balco2017_1a"`.** Model 1A of
#' \insertCite{balco2017production;textual}{TCNtools}: the framework of
#' \insertCite{heisinger2002productiona;textual}{TCNtools} and
#' \insertCite{heisinger2002production;textual}{TCNtools} as implemented by
#' \insertCite{balco2008complete;textual}{TCNtools}. The vertical muon flux
#' and stopping rate at sea level are propagated to the site pressure with
#' momentum-dependent atmospheric attenuation lengths
#' \insertCite{boezio2000measurement}{TCNtools}, using the range-momentum
#' relation of muons in standard rock of Groom et al. (2001). With
#' \eqn{\phi(z)}{phi(z)} the total muon flux, \eqn{R(z)}{R(z)} the stopping
#' rate of negative muons and \eqn{\bar{E}(z)}{Ebar(z)} their mean energy
#' (GeV),
#' \deqn{P_{stop}(z) = R(z) \, f^* f_C f_D}{P_stop(z) = R(z) f* f_C f_D}
#' \deqn{P_{fast}(z) = \phi(z) \, \beta(z) \, \bar{E}(z)^\alpha \, \sigma_0 \, N}{P_fast(z) = phi(z) beta(z) Ebar(z)^alpha sigma0 N}
#' with the parameters of `params$muon_model1a` (\eqn{\sigma_0}{sigma0}
#' converted from microbarn to cm2). \eqn{\beta = 1}{beta = 1} for
#' \eqn{\alpha = 1}{alpha = 1}, the value used for every nuclide in
#' TCNtools. \eqn{\alpha = 0.75}{alpha = 0.75}, the original choice of
#' Heisinger et al., is accepted (through an override of `alpha_muon_fast`
#' and `sigma0_muon_fast`) with its depth-dependent \eqn{\beta}{beta}. The
#' model depends on site pressure only, not on cutoff rigidity, so it does
#' not vary with time. The flux formula is valid down to 2e5 g/cm2.
#'
#' The muon flux at depth z is the integral of the stopping rate from z to
#' 2e5 g/cm2, plus the flux at 2e5 g/cm2. In the MATLAB code of Balco et al.
#' (2008) and Balco (2017) (`P_mu_total.m`, `P_mu_total_alpha1.m`), the
#' coefficient of that last term is overwritten by a loop index, so the flux
#' at 2e5 g/cm2 is practically dropped. TCNtools adds it, as the code
#' intends (and as v0.1.0 did). The flux is then higher by about 8
#' muons/cm2/yr at sea level: a relative difference of 1e-5 at the surface,
#' 4e-4 at 1e4 g/cm2 and 1.5% at 5e4 g/cm2.
#'
#' Model 1B of Balco (2017), based on the muon fluxes of Sato et al., comes
#' with the Sf and Sa scaling schemes in v1.1.
#'
#' @param depth Numeric vector. Mass depths below the surface (g/cm2,
#'   0 or more, below 2e5 for `"balco2017_1a"`).
#' @param params A [tcn_params()] object for the nuclide.
#' @param model Character scalar, `"exponential"` or `"balco2017_1a"`. No
#'   default.
#' @param pressure Numeric scalar. Atmospheric pressure at the site (hPa),
#'   from [atm_pressure()]. Required by `"balco2017_1a"`, ignored by
#'   `"exponential"`.
#' @param scaling Numeric scalar. Muon scaling factor of the site (column
#'   `muons` of [scaling_factor()]). Required by `"exponential"`, ignored by
#'   `"balco2017_1a"`, whose scaling comes from `pressure`.
#'
#' @return Data frame with one row per depth and columns `depth` (g/cm2),
#'   `muon_stop` and `muon_fast` (production rates, at/g/yr).
#'
#' @section Vectorisation:
#' `depth` is a vector. `params`, `model`, `pressure` and `scaling` describe
#' one site and are scalars.
#'
#' @references
#' \insertAllCited{}
#'
#' Groom, D. E., Mokhov, N. V. and Striganov, S. I. (2001). Muon stopping
#' power and range tables 10 MeV--100 TeV. Atomic Data and Nuclear Data
#' Tables 78, 183--356. \doi{10.1006/adnd.2001.0861}
#'
#' @seealso [tcn_params()] for the parameters, [scaling_factor()] for the
#'   muon scaling factor, [atm_pressure()] for the site pressure.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' z <- c(0, 100, 1000, 5000)
#'
#' # Balco (2017) model 1A at sea level
#' prod_muons(z, be, model = "balco2017_1a", pressure = 1013.25)
#'
#' # exponential approximation at a site
#' p <- atm_pressure(2000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_st(latitude = 45, pressure = p)
#' prod_muons(z, be, model = "exponential", scaling = s$muons)
#' prod_muons(z, be, model = "balco2017_1a", pressure = p)
#' @export
prod_muons <- function(depth, params, model, pressure = NULL,
                       scaling = NULL) {
  check_finite_numeric(depth, "depth")
  if (any(depth < 0)) {
    stop("`depth` must be >= 0 (g/cm2).", call. = FALSE)
  }
  if (!inherits(params, "tcn_params")) {
    stop("`params` must be a `tcn_params` object, see tcn_params().",
         call. = FALSE)
  }
  if (identical(model, "balco2017_1b")) {
    stop("Muon model 1B of Balco (2017) not available before v1.1.",
         call. = FALSE)
  }
  check_choice(model, c("exponential", "balco2017_1a"))

  if (model == "exponential") {
    if (is.null(scaling) || length(scaling) != 1L) {
      stop("`scaling` (muon scaling factor, one value) is required by ",
           "model \"exponential\".", call. = FALSE)
    }
    check_finite_numeric(scaling, "scaling")
    rate <- function(pathway) {
      p <- params$production$value[params$production$pathway == pathway]
      l <- params$attenuation$value[params$attenuation$pathway == pathway]
      scaling * p * exp(-depth / l)
    }
    out <- data.frame(depth = depth, muon_stop = rate("muon_stop"),
                      muon_fast = rate("muon_fast"))
  } else {
    if (is.null(pressure) || length(pressure) != 1L) {
      stop("`pressure` (hPa, one value) is required by model ",
           "\"balco2017_1a\".", call. = FALSE)
    }
    check_pressure(pressure)
    if (any(depth >= 2e5)) {
      stop("`depth` must be < 2e5 g/cm2 for model \"balco2017_1a\".",
           call. = FALSE)
    }
    m <- params$muon_model1a
    v <- stats::setNames(m$value, m$parameter)
    if (!v[["alpha"]] %in% c(1, 0.75)) {
      stop("`alpha_muon_fast` must be 1 or 0.75 for model \"balco2017_1a\".",
           call. = FALSE)
    }
    mu <- muon_model1a_flux(depth, pressure)
    beta <- if (v[["alpha"]] == 1) 1 else heisinger_beta(depth)
    out <- data.frame(
      depth = depth,
      muon_stop = mu$R * v[["f_star"]] * v[["f_c"]] * v[["f_d"]],
      muon_fast = mu$phi * beta * mu$Ebar^v[["alpha"]] *
        v[["sigma0"]] * 1e-30 * v[["target_atoms"]]
    )
  }
  out
}

# Muon flux, stopping rate and mean energy of model 1A ------------------------

# Seconds per year used by Balco et al. (2008) for the muon fluxes
muon_seconds_per_year <- 60 * 60 * 24 * 365

# Range (g/cm2) of muons in standard rock as a function of momentum (MeV/c),
# Groom et al. (2001), as tabulated in Balco et al. (2008), up to 8e5 MeV/c.
muon_range_table <- data.frame(
  momentum = c(4.704e1, 5.616e1, 6.802e1, 8.509e1, 1.003e2, 1.527e2,
               1.764e2, 2.218e2, 2.868e2, 3.917e2, 4.945e2, 8.995e2,
               1.101e3, 1.502e3, 2.103e3, 3.104e3, 4.104e3, 8.105e3,
               1.011e4, 1.411e4, 2.011e4, 3.011e4, 4.011e4, 8.011e4,
               1.001e5, 1.401e5, 2.001e5, 3.001e5, 4.001e5, 8.001e5),
  range = c(8.516e-1, 1.542e0, 2.866e0, 5.698e0, 9.145e0, 2.676e1,
            3.696e1, 5.879e1, 9.332e1, 1.524e2, 2.115e2, 4.418e2,
            5.534e2, 7.712e2, 1.088e3, 1.599e3, 2.095e3, 3.998e3,
            4.920e3, 6.724e3, 9.360e3, 1.362e4, 1.776e4, 3.343e4,
            4.084e4, 5.495e4, 7.459e4, 1.040e5, 1.302e5, 2.129e5)
)

#' Vertical muon flux at sea level and high latitude
#'
#' Heisinger et al. (2002), valid to 2e5 g/cm2.
#' @param z Mass depth (g/cm2).
#' @return Flux (muons/cm2/s/sr).
#' @noRd
muon_flux_vertical_slhl <- function(z) {
  a <- 258.5 * 100^2.66
  b <- 75 * 100^1.66
  a / ((z + 21000) * ((z + 1000)^1.66 + b)) * exp(-5.5e-6 * z)
}

#' Stopping rate of vertical muons at sea level and high latitude
#'
#' Minus the depth derivative of `muon_flux_vertical_slhl()`, with the
#' rounded constants of the published formula (5.401e7, 1.567e5).
#' @param z Mass depth (g/cm2).
#' @return Stopping rate (muons/g/s/sr).
#' @noRd
muon_stopping_vertical_slhl <- function(z) {
  a <- exp(-5.5e-6 * z)
  b <- z + 21000
  c <- (z + 1000)^1.66 + 1.567e5
  dadz <- -5.5e-6 * a
  dcdz <- 1.66 * (z + 1000)^0.66
  -5.401e7 * (b * c * dadz - a * (c + b * dcdz)) / (b^2 * c^2)
}

#' Atmospheric attenuation length of muons stopping at a given depth
#'
#' Boezio et al. (2000): L = 263 + 150 p (g/cm2, p in GeV/c), with the
#' momentum of muons of range z from the Groom et al. (2001) table
#' (log-log interpolation). Depths below 1 g/cm2 are set to 1.
#' @param z Mass depth (g/cm2).
#' @return Attenuation length (g/cm2).
#' @noRd
muon_atm_attenuation <- function(z) {
  z <- pmax(z, 1)
  p <- exp(stats::approx(log(muon_range_table$range),
                         log(muon_range_table$momentum), log(z))$y)
  263 + 150 * p / 1000
}

#' Muon flux, negative muon stopping rate and mean energy at a site
#'
#' @param depth Mass depths (g/cm2), 0 to 2e5.
#' @param pressure Site pressure (hPa), scalar.
#' @param bottom_flux Add the flux at 2e5 g/cm2 to the integral (default).
#'   `FALSE` reproduces the reference MATLAB code, whose constant is
#'   practically zero (see [prod_muons()]). Used in tests only.
#' @return Data frame with `phi` (total flux, muons/cm2/yr), `R` (negative
#'   muon stopping rate, muons/g/yr) and `Ebar` (mean energy, GeV).
#' @noRd
muon_model1a_flux <- function(depth, pressure, bottom_flux = TRUE) {
  h <- (1013.25 - pressure) * 1.019716   # atmospheric depth below SL, g/cm2
  zmax <- 2e5 + 1

  # vertical flux at the site: integral of the stopping rate from z to zmax,
  # plus the flux at 2e5 g/cm2. Integrated segment by segment between the
  # requested depths and the nodes of the range table (where the
  # attenuation length has kinks), then summed from the bottom.
  integrand <- function(x) {
    muon_stopping_vertical_slhl(x) * exp(h / muon_atm_attenuation(x))
  }
  zs <- sort(unique(depth))
  nodes <- sort(unique(c(zs, muon_range_table$range[
    muon_range_table$range > min(zs) & muon_range_table$range < zmax], zmax)))
  seg <- vapply(seq_len(length(nodes) - 1L), function(i) {
    stats::integrate(integrand, nodes[i], nodes[i + 1L],
                     rel.tol = 1e-10)$value
  }, numeric(1))
  above <- rev(cumsum(rev(seg)))        # integral from each node to zmax
  phi_vert <- above[match(depth, nodes)] +
    if (bottom_flux) muon_flux_vertical_slhl(2e5) else 0
  r_vert <- muon_stopping_vertical_slhl(depth) *
    exp(h / muon_atm_attenuation(depth))

  # angular distribution exponent and its depth derivative
  zh <- depth + h
  n <- 3.21 - 0.297 * log(zh / 100 + 42) + 1.21e-5 * zh
  dndz <- (-0.297 / 100) / (zh / 100 + 42) + 1.21e-5

  phi <- phi_vert * 2 * pi / (n + 1) * muon_seconds_per_year
  r <- (2 * pi / (n + 1) * r_vert + phi_vert * 2 * pi * (n + 1)^-2 * dndz) *
    0.44 * muon_seconds_per_year        # fraction of negative muons: 0.44
  ebar <- 7.6 + 321.7 * (1 - exp(-8.059e-6 * depth)) +
    50.7 * (1 - exp(-5.05e-7 * depth))
  data.frame(phi = phi, R = r, Ebar = ebar)
}

#' Depth-dependent factor of the fast-muon cross-section for alpha = 0.75
#'
#' Heisinger et al. (2002), as in Balco et al. (2008).
#' @noRd
heisinger_beta <- function(z) {
  l <- log(z / 100 + 1)
  0.846 - 0.015 * l + 0.003139 * l^2
}
