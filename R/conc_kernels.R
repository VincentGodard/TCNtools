# Internal building blocks of the concentration models (layer 6).
#
# Every closed form of the package reduces to one integral along the path
# of a rock particle, written in "look-back" time r (years before the end
# of the path):
#
#   I = integral over r in [r0, r1] of P(z1 + eps r, tau0 + r) exp(-lambda r) dr
#
# where P(depth, time) is the production profile (time in years before
# 2010), eps the denudation rate (g/cm2/a, constant over [r0, r1]) and
# z1 + eps r the depth of the particle at look-back time r. tau0 is the
# time before 2010 of the end of the path (r = 0).
#
# The profile is a sum of exponential terms, scaled by factors that are
# piecewise constant in time, plus (tabulated model 1A muons) a piecewise
# exponential function of depth, not scaled. On each piece where both the
# scaling and the exponential are fixed, the integrand is an exponential in
# r, integrated exactly with phi().

#' Exact integral of an exponential over a duration
#'
#' phi(a, d) = integral from 0 to d of exp(-a s) ds = (1 - exp(-a d)) / a,
#' equal to d when a = 0, 1/a when d = Inf and a > 0, Inf when d = Inf and
#' a <= 0.
#' @param a Numeric vector, rate (1/a).
#' @param d Numeric vector, duration (a), 0 or more, possibly Inf.
#' @noRd
phi <- function(a, d) {
  n <- max(length(a), length(d))
  a <- rep_len(a, n)
  d <- rep_len(d, n)
  out <- -expm1(-a * d) / a
  zero <- a == 0
  out[zero] <- d[zero]
  out
}

#' Check a production profile argument
#' @noRd
check_production <- function(profile) {
  if (!inherits(profile, "tcn_production")) {
    stop("`profile` must be a production profile from prod_profile().",
         call. = FALSE)
  }
  invisible(profile)
}

#' Integral of production along a path of constant denudation
#'
#' See the header of this file. All arguments are scalars.
#' @param profile `tcn_production` object.
#' @param z1 Depth (g/cm2) the path would have at r = 0 if extended: the
#'   depth at look-back time r is z1 + eps r. It may be negative when the
#'   path segment starts at r0 > 0, but z1 + eps r0 must be >= 0.
#' @param eps Denudation rate (g/cm2/a), 0 or more.
#' @param tau0 Time before 2010 (a) at r = 0.
#' @param r0,r1 Look-back time interval (a), 0 <= r0 <= r1, r1 may be Inf.
#' @return Named numeric vector: `spallation`, `muon_stop`, `muon_fast`
#'   (at/g).
#' @noRd
path_integral <- function(profile, z1, eps, tau0, r0, r1) {
  lambda <- profile$lambda
  out <- c(spallation = 0, muon_stop = 0, muon_fast = 0)
  if (r1 <= r0) {
    return(out)
  }

  # exponential terms, split where the scaling factors change
  sc <- profile$scaling_factors
  nr <- nrow(sc)
  if (nr == 1L) {
    lo <- r0
    hi <- r1
    rows <- 1L
  } else {
    bounds <- c(-Inf, sc$time[-1L], Inf) - tau0
    lo <- pmax(r0, bounds[-(nr + 1L)])
    hi <- pmin(r1, bounds[-1L])
    rows <- which(hi > lo)
    lo <- lo[rows]
    hi <- hi[rows]
  }
  factor <- cbind(spallation = sc$spallation[rows], muons = sc$muons[rows],
                  none = 1)
  terms <- profile$terms
  for (k in seq_len(nrow(terms))) {
    len <- terms$length[k]
    value <- factor[, terms$scaled_by[k]] * terms$amplitude[k] *
      exp(-(z1 + eps * lo) / len - lambda * lo) *
      phi(lambda + eps / len, hi - lo)
    out[terms$pathway[k]] <- out[terms$pathway[k]] + sum(value)
  }

  # tabulated muons: piecewise exponential in depth, not scaled in time
  tab <- profile$table
  if (!is.null(tab)) {
    x <- tab$depth
    nx <- length(x)
    for (pw in c("muon_stop", "muon_fast")) {
      y <- tab[[pw]]
      if (all(y == 0)) next
      if (eps == 0) {
        p <- interp_log_linear(x, y, z1)
        out[pw] <- out[pw] + p * exp(-lambda * r0) * phi(lambda, r1 - r0)
        next
      }
      # segment j covers [x_j, x_{j+1}], the last one is extended
      k <- -diff(log(y)) / diff(x)
      xj <- x[-nx]
      rlo <- (xj - z1) / eps
      rhi <- c((x[-c(1L, nx)] - z1) / eps, Inf)
      lo <- pmax(r0, rlo)
      hi <- pmin(r1, rhi)
      j <- which(hi > lo)
      if (length(j) == 0L) next
      u <- z1 + eps * lo[j]
      value <- y[j] * exp(-k[j] * (u - xj[j]) - lambda * lo[j]) *
        phi(lambda + eps * k[j], hi[j] - lo[j])
      out[pw] <- out[pw] + sum(value)
    }
  }
  out
}
