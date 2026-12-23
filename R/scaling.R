#' Scaling factors of the St scheme (Lal 1991 / Stone 2000)
#'
#' Spallation and muon scaling factors of a site, relative to sea level and
#' high latitude, from its geographic latitude and atmospheric pressure,
#' with the polynomials of \insertCite{lal1991cosmic;textual}{TCNtools} as
#' recast in terms of pressure by
#' \insertCite{stone2000air;textual}{TCNtools}. This is the time-independent
#' St scheme of \insertCite{borchers2016geological;textual}{TCNtools}, as
#' implemented in `stone2000.m` of CRONUScalc
#' \insertCite{marrero2016cosmogenic}{TCNtools}.
#'
#' Spallation (Stone 2000, eq. 2): at each index latitude 0, 10, ..., 60
#' degrees,
#' \deqn{S = a + b \, e^{-P/150} + c P + d P^2 + e P^3}{S = a + b exp(-P/150) + c P + d P^2 + e P^3}
#' with the coefficients of Table 1 of Stone (2000), then linear
#' interpolation in latitude. Above 60 degrees the factor is that of 60
#' degrees.
#'
#' Muons (Stone 2000, eq. 3):
#' \deqn{M = M_\lambda \, e^{(1013.25 - P)/242}}{M = M_lat exp((1013.25 - P)/242)}
#' with \eqn{M_\lambda}{M_lat} interpolated linearly between the index
#' latitudes, from 0.587 at the equator to 1 above 50 degrees.
#'
#' The production rates of [tcn_params()] for `scaling = "St"` are
#' calibrated with the spallation factor. In CRONUScalc the St scheme only
#' scales spallation (`Fsp = 1`), muons being treated by a separate model.
#' The muon factor is given here for the exponential approximation of muon
#' production, whose sea-level rates it brings to the site.
#'
#' @param latitude Numeric vector. Site latitude (degrees, -90 to 90). Only
#'   its absolute value is used.
#' @param pressure Numeric vector. Atmospheric pressure at the site (hPa,
#'   above 0 and up to 1100), from [atm_pressure()] for instance.
#'
#' @section Vectorisation:
#' `latitude` and `pressure` are either of length 1 or of the same length
#' n. The result has n rows. Other lengths give an error.
#'
#' @return Data frame with one row per site and columns
#'   \describe{
#'     \item{`spallation`}{spallation scaling factor (unitless).}
#'     \item{`muons`}{muon scaling factor (unitless).}
#'   }
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [scaling_lm()] for the time-dependent version of the scheme,
#'   [scaling_factor()] for the factors of a site with any scheme.
#'
#' @examples
#' # Sea level and 3000 m, at 45 degrees N
#' p <- atm_pressure(c(0, 3000), 45, 6, model = "stone2000")
#' scaling_st(45, p)
#'
#' # Spallation factor at sea level, from the equator to the pole
#' scaling_st(seq(0, 90, by = 15), 1013.25)
#' @export
scaling_st <- function(latitude, pressure) {
  check_finite_numeric(latitude, "latitude")
  check_pressure(pressure)
  if (any(abs(latitude) > 90)) {
    stop("`latitude` must be between -90 and 90 degrees.", call. = FALSE)
  }
  n <- recycled_length(latitude = latitude, pressure = pressure)
  latitude <- rep_len(latitude, n)
  pressure <- rep_len(pressure, n)

  spallation <- interp_rows(stone_index_latitudes,
                            stone_spallation_table(pressure),
                            pmin(abs(latitude), 60))
  data.frame(spallation = spallation,
             muons = stone_muons(latitude, pressure))
}

#' Scaling factors of the Lm scheme (time-dependent Lal / Stone)
#'
#' Spallation and muon scaling factors of a site from its atmospheric
#' pressure and geomagnetic cutoff rigidity: the time-dependent version of
#' the scheme of \insertCite{lal1991cosmic;textual}{TCNtools} and
#' \insertCite{stone2000air;textual}{TCNtools}, named Lm by
#' \insertCite{balco2008complete;textual}{TCNtools} and
#' \insertCite{borchers2016geological;textual}{TCNtools}. This follows
#' `stone2000Rcsp.m` of CRONUScalc
#' \insertCite{marrero2016cosmogenic}{TCNtools}.
#'
#' Spallation: the polynomials of Stone (2000, eq. 2, see [scaling_st()])
#' are evaluated at the 7 index latitudes 0, 10, ..., 60 degrees, which are
#' turned into cutoff rigidities with \eqn{R_c = 14.9 \cos^4 \lambda}{Rc =
#' 14.9 cos^4(lat)} (14.9 to 0.93 GV). Below 0.93 GV the factor is that of
#' 60 degrees. Above 14.9 GV, the values at 0, 10 and 20 degrees are
#' extended to 21 GV with a straight line in log(factor) against
#' log(rigidity), following CRONUScalc. The factor is then interpolated
#' linearly in rigidity. Rigidities above 21 GV give an error. With the
#' `"lifton2014"` geomagnetic history the rigidity does not exceed 19.7 GV.
#'
#' Muons: Stone (2000, eq. 3, see [scaling_st()]) with the geographic
#' latitude, hence time-independent. Neither Stone (2000) nor CRONUScalc
#' define a rigidity-based muon factor for this scheme. This choice only
#' serves the exponential approximation of muon production (see
#' [tcn_params()]).
#'
#' @param pressure Numeric vector. Atmospheric pressure at the site (hPa,
#'   above 0 and up to 1100).
#' @param rigidity Numeric vector. Geomagnetic cutoff rigidity (GV, 0 to
#'   21), from [cutoff_rigidity()].
#' @param latitude Numeric vector. Geographic latitude of the site
#'   (degrees, -90 to 90), used for the muon factor only.
#'
#' @section Vectorisation:
#' `pressure`, `rigidity` and `latitude` are either of length 1 or of the
#' same length n. The result has n rows. This covers one site through time
#' (pressure and latitude of length 1, rigidity of length n) as well as
#' several sites. Other lengths give an error.
#'
#' @return Data frame with one row per element and columns
#'   \describe{
#'     \item{`spallation`}{spallation scaling factor (unitless).}
#'     \item{`muons`}{muon scaling factor (unitless).}
#'   }
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [cutoff_rigidity()] and [geomag_history()] for the rigidity,
#'   [scaling_factor()] which chains them.
#'
#' @examples
#' # Spallation factor at sea level against cutoff rigidity
#' rc <- seq(0, 21, by = 0.5)
#' plot(rc, scaling_lm(1013.25, rc, latitude = 0)$spallation, type = "l",
#'      xlab = "Cutoff rigidity (GV)", ylab = "Spallation scaling factor")
#'
#' # One site through the last 20 ka
#' h <- geomag_history(seq(0, 20000, by = 1000), model = "lifton2014")
#' rc <- cutoff_rigidity(45.2, 5.7, h$moment_ratio, h$pole_latitude,
#'                       h$pole_longitude, model = "elsasser")
#' scaling_lm(850, rc, latitude = 45.2)
#' @export
scaling_lm <- function(pressure, rigidity, latitude) {
  check_pressure(pressure)
  check_finite_numeric(rigidity, "rigidity")
  check_finite_numeric(latitude, "latitude")
  if (any(rigidity < 0 | rigidity > 21)) {
    stop("`rigidity` must be between 0 and 21 GV.", call. = FALSE)
  }
  if (any(abs(latitude) > 90)) {
    stop("`latitude` must be between -90 and 90 degrees.", call. = FALSE)
  }
  n <- recycled_length(pressure = pressure, rigidity = rigidity,
                       latitude = latitude)
  pressure <- rep_len(pressure, n)
  rigidity <- rep_len(rigidity, n)
  latitude <- rep_len(latitude, n)

  # Factors at the index rigidities (columns from 0 to 60 degrees, i.e.
  # decreasing rigidity).
  sf <- stone_spallation_table(pressure)
  index_rc <- 14.9 * cos(deg2rad(stone_index_latitudes))^4
  # Log-log line through 0, 10 and 20 degrees (rigidity > 10 GV),
  # least-squares slope computed row by row.
  x <- log(index_rc[1:3])
  y <- log(sf[, 1:3, drop = FALSE])
  xc <- x - mean(x)
  slope <- as.vector((y - rowMeans(y)) %*% xc) / sum(xc^2)
  extra_rc <- 16:21
  extra_sf <- exp(log(sf[, 1]) +
                    outer(slope, log(extra_rc) - log(index_rc[1])))
  # Grid in increasing rigidity: 0, index rigidities, 16 to 21 GV.
  grid_rc <- c(0, rev(index_rc), extra_rc)
  grid_sf <- cbind(sf[, 7], sf[, 7:1, drop = FALSE], extra_sf)

  data.frame(spallation = interp_rows(grid_rc, grid_sf, rigidity),
             muons = stone_muons(latitude, pressure))
}

#' Scaling factors of a site
#'
#' Spallation and muon scaling factors of a site, possibly through time,
#' for the scaling scheme of a [tcn_params()] object. This is the function
#' the production and concentration functions of the package rely on: they
#' only see its output, not how it was computed.
#'
#' \itemize{
#'   \item `"St"`: [scaling_st()], independent of time and longitude.
#'   \item `"Lm"`: [geomag_history()] with the record `geomag_model`, then
#'     [cutoff_rigidity()] with the Elsasser dipole relation
#'     (`model = "elsasser"`, the relation the Lm production rates were
#'     calibrated with) and [scaling_lm()].
#'   \item `"Sf"` and `"Sa"`: not available before version 1.1.
#' }
#' The nuclide of `params` is not used by the St and Lm schemes. It is
#' required because the Sa scheme is nuclide-specific.
#'
#' **Choosing the times** (Lm scheme). In a production profile each factor is
#' used until the next time (see [prod_profile()]), so the times must follow
#' the variations of the field. The spacing of the `"lifton2014"` record is
#' suitable: about 100 a over the last 50 ka, then 1000 a up to 2 Ma,
#' `c(seq(0, 5e4, by = 100), seq(51000, 2e6, by = 1000))`. Between the
#' equator and 45 degrees, exposure ages are then within 1% beyond 1 ka, and
#' within about 0.1% beyond 5 ka, of those obtained with much shorter steps. Steps
#' of 1000 a throughout change ages of about 1 ka by about 10% at low
#' latitude.
#'
#' @param latitude Numeric vector. Site latitude (degrees, -90 to 90).
#' @param longitude Numeric vector. Site longitude (degrees east, -180 to
#'   360).
#' @param pressure Numeric vector. Atmospheric pressure at the site (hPa,
#'   above 0 and up to 1100), from [atm_pressure()] for instance.
#' @param time Numeric vector. Time before 2010 CE (years, >= 0). Default
#'   0 (present day). Ignored by the St scheme.
#' @param params A [tcn_params()] object, giving the scaling scheme
#'   (`params$scaling`) and the nuclide.
#' @param geomag_model Character scalar. Geomagnetic record used by the Lm
#'   scheme, passed to [geomag_history()]: `"lifton2014"` only for now, the
#'   record the Lm production rates of [tcn_params()] were calibrated with.
#'   No default: required for the Lm scheme, ignored by the St scheme.
#'
#' @section Vectorisation:
#' `latitude`, `longitude`, `pressure` and `time` are either of length 1 or
#' of the same length n. The result has n rows. This covers one site
#' through time as well as several sites at one time. Other lengths give
#' an error. `params` is a single object and `geomag_model` a scalar.
#'
#' @return Data frame with one row per element and columns
#'   \describe{
#'     \item{`time`}{time before 2010 (years).}
#'     \item{`rigidity`}{cutoff rigidity (GV), `NA` for the St scheme.}
#'     \item{`spallation`}{spallation scaling factor (unitless).}
#'     \item{`muons`}{muon scaling factor (unitless).}
#'   }
#'
#' @references
#' \insertRef{borchers2016geological}{TCNtools}
#'
#' @seealso [scaling_st()], [scaling_lm()].
#'
#' @examples
#' p <- atm_pressure(1500, 45.2, 5.7, model = "era40")
#'
#' # Present-day factors with both schemes
#' scaling_factor(45.2, 5.7, p, params = tcn_params("Be10", scaling = "St"))
#' scaling_factor(45.2, 5.7, p, params = tcn_params("Be10", scaling = "Lm"),
#'                geomag_model = "lifton2014")
#'
#' # Lm spallation factor through the last 50 ka
#' t <- seq(0, 50000, by = 500)
#' s <- scaling_factor(45.2, 5.7, p, time = t,
#'                     params = tcn_params("Be10", scaling = "Lm"),
#'                     geomag_model = "lifton2014")
#' plot(t / 1000, s$spallation, type = "l", xlab = "Time before 2010 (ka)",
#'      ylab = "Spallation scaling factor")
#' @export
scaling_factor <- function(latitude, longitude, pressure, time = 0,
                           params, geomag_model) {
  if (missing(params) || !inherits(params, "tcn_params")) {
    stop("`params` must be a `tcn_params` object, see `tcn_params()`.",
         call. = FALSE)
  }
  scaling <- params$scaling
  if (scaling %in% c("Sf", "Sa")) {
    stop("Sf/Sa scaling not available before v1.1.", call. = FALSE)
  }
  if (scaling == "Lm") {
    if (missing(geomag_model)) {
      stop("`geomag_model` must be given for the Lm scheme: \"lifton2014\".",
           call. = FALSE)
    }
    check_choice(geomag_model, "lifton2014")
  }
  check_finite_numeric(latitude, "latitude")
  check_finite_numeric(longitude, "longitude")
  check_finite_numeric(time, "time")
  check_pressure(pressure)
  if (any(time < 0)) {
    stop("`time` must be >= 0 (years before 2010).", call. = FALSE)
  }
  n <- recycled_length(latitude = latitude, longitude = longitude,
                       pressure = pressure, time = time)
  latitude <- rep_len(latitude, n)
  longitude <- rep_len(longitude, n)
  pressure <- rep_len(pressure, n)
  time <- rep_len(time, n)

  if (scaling == "St") {
    rigidity <- rep(NA_real_, n)
    s <- scaling_st(latitude, pressure)
  } else {
    h <- geomag_history(time, model = geomag_model)
    # The Lm scheme, as calibrated, uses the Elsasser dipole relation.
    rigidity <- cutoff_rigidity(latitude, longitude, h$moment_ratio,
                                h$pole_latitude, h$pole_longitude,
                                model = "elsasser")
    s <- scaling_lm(pressure, rigidity, latitude)
  }
  data.frame(time = time, rigidity = rigidity,
             spallation = s$spallation, muons = s$muons)
}

# Stone (2000) constants -------------------------------------------------

#' Index latitudes of Stone (2000), Table 1 (degrees)
#' @noRd
stone_index_latitudes <- c(0, 10, 20, 30, 40, 50, 60)

#' Coefficients of Stone (2000) eq. 2, Table 1, one column per index
#' latitude
#' @noRd
stone_coefficients <- rbind(
  a = c(31.8518, 34.3699, 40.3153, 42.0983, 56.7733, 69.0720, 71.8733),
  b = c(250.3193, 258.4759, 308.9894, 512.6857, 649.1343, 832.4566,
        863.1927),
  c = c(-0.083393, -0.089807, -0.106248, -0.120551, -0.160859, -0.199252,
        -0.207069),
  d = c(7.4260e-5, 7.9457e-5, 9.4508e-5, 1.1752e-4, 1.5463e-4, 1.9391e-4,
        2.0127e-4),
  e = c(-2.2397e-8, -2.3697e-8, -2.8234e-8, -3.8809e-8, -5.0330e-8,
        -6.3653e-8, -6.6043e-8)
)

#' Muon coefficients of Stone (2000) eq. 3, Table 1
#' @noRd
stone_muon_coefficients <- c(0.587, 0.600, 0.678, 0.833, 0.933, 1.000, 1.000)

#' Stone (2000) eq. 2 at the index latitudes
#' @param pressure Numeric vector (hPa).
#' @return Matrix, one row per pressure, one column per index latitude.
#' @noRd
stone_spallation_table <- function(pressure) {
  k <- stone_coefficients
  outer(rep(1, length(pressure)), k["a", ]) +
    outer(exp(-pressure / 150), k["b", ]) +
    outer(pressure, k["c", ]) +
    outer(pressure^2, k["d", ]) +
    outer(pressure^3, k["e", ])
}

#' Stone (2000) eq. 3, muon scaling factor
#' @param latitude,pressure Numeric vectors of the same length.
#' @noRd
stone_muons <- function(latitude, pressure) {
  m <- stats::approx(stone_index_latitudes, stone_muon_coefficients,
                     xout = pmin(abs(latitude), 60))$y
  m * exp((1013.25 - pressure) / 242)
}

#' Row-wise linear interpolation on a common grid
#' @param x Increasing numeric vector, the grid (length k).
#' @param y Matrix n x k, values on the grid for each row.
#' @param xout Numeric vector of length n, within the range of `x`.
#' @return Numeric vector of length n.
#' @noRd
interp_rows <- function(x, y, xout) {
  i <- findInterval(xout, x, rightmost.closed = TRUE)
  rows <- seq_along(xout)
  u <- (xout - x[i]) / (x[i + 1L] - x[i])
  (1 - u) * y[cbind(rows, i)] + u * y[cbind(rows, i + 1L)]
}

#' Check an atmospheric pressure argument
#'
#' The upper limit catches pressures given in Pa. It leaves room for sites
#' below sea level (1066 hPa on the shore of the Dead Sea). The polynomials
#' of Stone (2000) become negative above 1137 (60 degrees) to 1283 hPa.
#' @noRd
check_pressure <- function(pressure) {
  check_finite_numeric(pressure, "pressure")
  if (any(pressure <= 0)) {
    stop("`pressure` must be > 0 (hPa).", call. = FALSE)
  }
  if (any(pressure > 1100)) {
    stop("`pressure` must be in hPa and at most 1100 (1 hPa = 100 Pa).",
         call. = FALSE)
  }
  invisible(pressure)
}
