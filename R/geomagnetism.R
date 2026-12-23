#' Geomagnetic field history
#'
#' Dipole moment and geomagnetic pole position through time, as used by
#' the Lm scaling scheme (time-dependent Lal 1991 / Stone 2000 scaling) in
#' the CRONUScalc code \insertCite{marrero2016cosmogenic}{TCNtools}, with
#' which the production rates of
#' \insertCite{borchers2016geological;textual}{TCNtools} returned by
#' [tcn_params()] were calibrated.
#'
#' One model is available for now, `"lifton2014"`: the framework of
#' \insertCite{lifton2014scaling;textual}{TCNtools}, based on the file
#' `pmag_consts.mat` of CRONUScalc (times in years before 2010):
#' \itemize{
#'   \item 0 to 60 a (2010 to 1950 CE): DGRF / IGRF-11
#'     \insertCite{finlay2010international}{TCNtools},
#'   \item 60 a to 3 ka: CALS3k.3 \insertCite{korte2009geomagnetic}{TCNtools},
#'   \item 3 to 7 ka: CALS7k.2 \insertCite{korte2005continuous}{TCNtools},
#'   \item 7 to 18 ka: GLOPIS-75 \insertCite{laj2004high}{TCNtools},
#'   \item 18 ka to 2 Ma: PADM2M \insertCite{ziegler2011padm2m}{TCNtools},
#'   \item 2 to 10 Ma: constant moment ratio 0.7048, the value used by
#'     CRONUScalc (its origin is not documented, it is not the mean of the
#'     record).
#' }
#' Up to 6960 a before 2010 the pole is that of the geocentric dipole
#' fitted to the field models. From 7060 a before 2010 the field is taken
#' as a geocentric axial dipole and the pole is the geographic north pole.
#'
#' Between the nodes of the record (10 a apart before 60 a, 100 a to
#' 50 ka, then 1 ka to 2 Ma), the moment ratio is interpolated linearly
#' and the pole along the great circle (linear interpolation of the unit
#' vectors, then normalisation). Beyond 10 Ma, the moment ratio and the
#' pole of the last node (10 Ma: 0.7048 and the geographic north pole) are
#' kept.
#' CRONUScalc only evaluates the history at the nodes, so the two agree
#' there.
#'
#' The production rates of [tcn_params()] were calibrated with the
#' `"lifton2014"` history. Another geomagnetic record is only consistent
#' with production rates recalibrated with it. A record of one's own can be
#' used directly in [cutoff_rigidity()], which takes the moment ratio and
#' the pole position as plain vectors.
#'
#' @param time Numeric vector. Time before 2010 CE (years, >= 0), counted
#'   backwards from 2010, the reference year of the dipole moment
#'   \eqn{M_0}. All scaling and geomagnetic functions use this time axis.
#'   The denudation histories of the concentration models use model time
#'   instead, counted forwards from the start of the history (see
#'   [particle_path()]).
#' @param model Character scalar. Geomagnetic record, `"lifton2014"` only
#'   for now. No default: the model must be chosen explicitly.
#'
#' @section Vectorisation:
#' `time` is a vector of any length, the result has one row per element.
#' `model` is a scalar.
#'
#' @return Data frame with one row per element of `time` and columns
#'   \describe{
#'     \item{`time`}{time before 2010 (years).}
#'     \item{`moment_ratio`}{dipole moment relative to the 2010 DGRF value
#'       \eqn{M_0 = 7.746 \times 10^{22}}{M0 = 7.746e22} A m², unitless.}
#'     \item{`pole_latitude`}{latitude of the geomagnetic north pole
#'       (degrees).}
#'     \item{`pole_longitude`}{longitude of the geomagnetic north pole
#'       (degrees east, 0 to 360).}
#'   }
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [cutoff_rigidity()], which takes these columns as input.
#'
#' @examples
#' # Last 20 ka
#' h <- geomag_history(seq(0, 20000, by = 2000), model = "lifton2014")
#' h
#'
#' # Dipole moment over the last 2 Ma
#' t <- seq(0, 2e6, by = 1000)
#' plot(t / 1000, geomag_history(t, model = "lifton2014")$moment_ratio,
#'      type = "l", xlab = "Time before 2010 (ka)", ylab = "M / M0")
#' @export
geomag_history <- function(time, model) {
  if (missing(model)) {
    stop("`model` must be given: \"lifton2014\".", call. = FALSE)
  }
  check_choice(model, "lifton2014")
  check_finite_numeric(time, "time")
  if (any(time < 0)) {
    stop("`time` must be >= 0 (years before 2010).", call. = FALSE)
  }

  nodes <- geomag
  moment_ratio <- stats::approx(nodes$time, nodes$moment_ratio, xout = time,
                                rule = 2, ties = "ordered")$y

  # Pole: interpolate the unit vectors, then normalise.
  i <- findInterval(time, nodes$time, rightmost.closed = TRUE)
  i[i == nrow(nodes)] <- nrow(nodes) - 1L
  u <- (time - nodes$time[i]) / (nodes$time[i + 1L] - nodes$time[i])
  u <- pmin(u, 1)
  v0 <- unit_vector(nodes$pole_latitude[i], nodes$pole_longitude[i])
  v1 <- unit_vector(nodes$pole_latitude[i + 1L], nodes$pole_longitude[i + 1L])
  v <- (1 - u) * v0 + u * v1
  v <- v / sqrt(rowSums(v^2))
  pole_latitude <- rad2deg(asin(pmin(pmax(v[, 3], -1), 1)))
  pole_longitude <- rad2deg(atan2(v[, 2], v[, 1])) %% 360
  # Longitude is undefined at the geographic pole: use 0, as in the data.
  at_pole <- abs(pole_latitude) > 90 - 1e-9
  pole_latitude[at_pole] <- sign(pole_latitude[at_pole]) * 90
  pole_longitude[at_pole] <- 0

  data.frame(time = time, moment_ratio = moment_ratio,
             pole_latitude = pole_latitude, pole_longitude = pole_longitude)
}

#' Geomagnetic cutoff rigidity
#'
#' Effective vertical cutoff rigidity \eqn{R_c}{Rc} of a site for a
#' geocentric dipole field. The cutoff rigidity is the minimum rigidity
#' (momentum per unit charge, in GV) that a primary cosmic-ray particle
#' must have to reach the atmosphere at a given location. The effective
#' vertical cutoff rigidity applies to vertically incident particles and
#' accounts for the penumbral region of alternating allowed and forbidden
#' trajectories \insertCite{lifton2014scaling}{TCNtools}. Particles of
#' lower rigidity are deflected by the geomagnetic field, so that the
#' flux of primary cosmic rays, and the production of cosmogenic nuclides,
#' increases with decreasing \eqn{R_c}{Rc}: towards the geomagnetic poles,
#' and when the dipole moment is weaker.
#'
#' Two relations between dipole moment, geomagnetic latitude and cutoff
#' rigidity are available through `model`:
#' \describe{
#'   \item{`"elsasser"`}{the dipole relation of
#'     \insertCite{elsasser1956cosmicray;textual}{TCNtools}, in the form of
#'     equation 1 of \insertCite{dunai2001influence;textual}{TCNtools}:
#'     \deqn{R_c = 14.9 \, \frac{M}{M_0} \cos^4 \lambda_m}{Rc = 14.9 (M/M0) cos^4(lambda_m)}
#'     This is the relation of the Lm scaling scheme in CRONUScalc
#'     \insertCite{marrero2016cosmogenic}{TCNtools}, with which the Lm
#'     production rates of [tcn_params()] were calibrated, and the one
#'     [scaling_factor()] uses.}
#'   \item{`"lifton"`}{the sixth-order polynomial in
#'     \eqn{\cos \lambda_m}{cos(lambda_m)} fitted by
#'     \insertCite{lifton2014scaling;textual}{TCNtools} (their equation 2)
#'     to cutoff rigidities computed by trajectory tracing in a geocentric
#'     axial dipole field, for \eqn{0 \le M/M_0 \le 1.5}{0 <= M/M0 <= 1.5}:
#'     \deqn{R_c = \frac{M}{M_0} \left(6.89901 \cos \lambda_m - 103.241 \cos^2 \lambda_m + 522.061 \cos^3 \lambda_m - 1152.15 \cos^4 \lambda_m + 1189.18 \cos^5 \lambda_m - 448.004 \cos^6 \lambda_m\right)}{Rc = (M/M0) (6.89901 c - 103.241 c^2 + 522.061 c^3 - 1152.15 c^4 + 1189.18 c^5 - 448.004 c^6), c = cos(lambda_m)}
#'     It is the relation used by the Sf and Sa schemes beyond 7 ka. The
#'     polynomial oscillates around zero between about 75 and 82 degrees
#'     of geomagnetic latitude: negative values are set to 0, as in
#'     CRONUScalc.}
#' }
#' \eqn{\lambda_m}{lambda_m} is the geomagnetic latitude of the site,
#' \eqn{90 - \theta}{90 - theta}, \eqn{\theta}{theta} being the angular
#' distance between the site and the geomagnetic north pole. With the
#' default pole (geographic north pole, axial dipole) the geomagnetic
#' latitude is the geographic latitude. \eqn{M_0}{M0} is the 2010 dipole
#' moment, \eqn{7.746 \times 10^{22}}{7.746e22} A m².
#'
#' The function only does the physics: the moment ratio and the pole
#' position at a given time come from [geomag_history()].
#'
#' @param latitude Numeric vector. Site latitude (degrees, -90 to 90).
#' @param longitude Numeric vector. Site longitude (degrees east, -180 to
#'   360).
#' @param moment_ratio Numeric vector. Dipole moment relative to the 2010
#'   value \eqn{M_0}{M0} (unitless, >= 0).
#' @param pole_latitude Numeric vector. Latitude of the geomagnetic north
#'   pole (degrees, -90 to 90). Default 90 (axial dipole).
#' @param pole_longitude Numeric vector. Longitude of the geomagnetic north
#'   pole (degrees east). Default 0.
#' @param model Character scalar. Relation between dipole moment and
#'   cutoff rigidity, `"elsasser"` or `"lifton"` (see Description). No
#'   default: the relation must be chosen explicitly.
#'
#' @section Vectorisation:
#' `latitude`, `longitude`, `moment_ratio`, `pole_latitude` and
#' `pole_longitude` are either of length 1 or of the same length n. The
#' result has length n. This covers one site through time (site of length
#' 1, history of length n) as well as several sites at one time. Other
#' lengths give an error. `model` is a scalar.
#'
#' @return Numeric vector of cutoff rigidity (GV).
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [geomag_history()].
#'
#' @examples
#' # Present-day axial dipole, from the equator to the pole
#' cutoff_rigidity(c(0, 30, 60, 90), 0, moment_ratio = 1, model = "elsasser")
#' cutoff_rigidity(c(0, 30, 60, 90), 0, moment_ratio = 1, model = "lifton")
#'
#' # One site through the last 10 ka
#' h <- geomag_history(seq(0, 10000, by = 1000), model = "lifton2014")
#' cutoff_rigidity(45.2, 5.7, h$moment_ratio, h$pole_latitude,
#'                 h$pole_longitude, model = "elsasser")
#' @export
cutoff_rigidity <- function(latitude, longitude, moment_ratio,
                            pole_latitude = 90, pole_longitude = 0,
                            model) {
  if (missing(model)) {
    stop("`model` must be given: \"elsasser\" or \"lifton\".",
         call. = FALSE)
  }
  check_choice(model, c("elsasser", "lifton"))
  check_finite_numeric(latitude, "latitude")
  check_finite_numeric(longitude, "longitude")
  check_finite_numeric(moment_ratio, "moment_ratio")
  check_finite_numeric(pole_latitude, "pole_latitude")
  check_finite_numeric(pole_longitude, "pole_longitude")
  if (any(abs(latitude) > 90)) {
    stop("`latitude` must be between -90 and 90 degrees.", call. = FALSE)
  }
  if (any(longitude < -180 | longitude > 360)) {
    stop("`longitude` must be between -180 and 360 degrees.", call. = FALSE)
  }
  if (any(abs(pole_latitude) > 90)) {
    stop("`pole_latitude` must be between -90 and 90 degrees.",
         call. = FALSE)
  }
  if (any(moment_ratio < 0)) {
    stop("`moment_ratio` must be >= 0.", call. = FALSE)
  }
  recycled_length(latitude = latitude, longitude = longitude,
                  moment_ratio = moment_ratio, pole_latitude = pole_latitude,
                  pole_longitude = pole_longitude)

  geomag_latitude <- 90 - angdist(latitude, longitude,
                                  pole_latitude, pole_longitude)
  c_lat <- cos(deg2rad(geomag_latitude))
  if (model == "elsasser") {
    14.9 * moment_ratio * c_lat^4
  } else {
    # Lifton et al. (2014), equation 2.
    d <- c(6.89901, -103.241, 522.061, -1152.15, 1189.18, -448.004)
    rc <- moment_ratio * (d[1] * c_lat + d[2] * c_lat^2 + d[3] * c_lat^3 +
                            d[4] * c_lat^4 + d[5] * c_lat^5 + d[6] * c_lat^6)
    # The fit is slightly negative from 75 to 82 degrees: clamp, as CRONUScalc.
    pmax(rc, 0)
  }
}

#' Unit vectors from latitude and longitude
#' @param latitude,longitude Angles (degrees), same length.
#' @return Matrix with columns x, y, z.
#' @noRd
unit_vector <- function(latitude, longitude) {
  lat <- deg2rad(latitude)
  lon <- deg2rad(longitude)
  cbind(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat))
}
