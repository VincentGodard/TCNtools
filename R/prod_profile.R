#' Production profile of a site
#'
#' Builds the production profile of one nuclide at one site: production
#' rate as a function of mass depth (and of time when the scaling factor
#' varies with time), for spallation, stopped muons and fast muons. The
#' result, of class `tcn_production`, is the input of the concentration
#' models: they do not need to know how each pathway was computed.
#'
#' **Spallation** is always one exponential term, as in [prod_spallation()],
#' multiplied by the spallation scaling factor.
#'
#' **Muons** follow `muon_model` (see [prod_muons()]):
#' \itemize{
#'   \item `"exponential"`: two exponential terms, multiplied by the muon
#'     scaling factor. The profile is a sum of three exponentials.
#'   \item `"balco2017_1a"`: model 1A of
#'     \insertCite{balco2017production;textual}{TCNtools} at the pressure of
#'     the site, which already includes the site scaling (the `muons` column
#'     of `scaling_factors` is not used). It is represented according to
#'     `representation`:
#'     \itemize{
#'       \item `"tabulated"` (default): model 1A computed on a grid of depths
#'         (`nodes`) and interpolated linearly in log space, i.e. an
#'         exponential on each segment. With the default grid of 250 nodes
#'         between 0 and 2e5 g/cm2, the interpolation error is below 0.2%.
#'         Beyond the last node the last segment is extended.
#'       \item `"fit"`: each muon pathway is approximated by a sum of
#'         exponentials with the attenuation lengths `fit_lengths` and
#'         non-negative amplitudes, fitted by least squares on the relative
#'         error over the nodes between 0 and 2e4 g/cm2. The profile is then
#'         a sum of exponentials. Model 1A cannot always be represented this
#'         way: at low elevation the local attenuation length of stopped
#'         muons decreases with depth over the first 600 g/cm2, which a sum
#'         of exponentials with positive amplitudes cannot follow (errors of
#'         a few percent). The maximum relative error and the error on the
#'         depth integral are stored in the result, with a warning when the
#'         first exceeds `tolerance`.
#'     }
#' }
#'
#' **`scaling_factors`** is a data frame of scaling factors as returned by
#' [scaling_factor()] (columns `spallation` and `muons`, and `time` when
#' there are several rows). With several rows, the factors are taken as
#' constant from each time to the next (piecewise constant in time), and
#' the profile depends on time. See [scaling_factor()] for the choice of the
#' times.
#'
#' The factors must be those of the scheme of `params`. A warning is given
#' when they are known to come from another one (column `rigidity` of
#' [scaling_factor()]), when the scheme is Lm and there is a single row,
#' which would apply the factors of one time to the whole past, and for the
#' Sf and Sa schemes, whose factors are not computed by TCNtools before
#' version 1.1.
#'
#' @param params A [tcn_params()] object for the nuclide.
#' @param scaling_factors Data frame of scaling factors of the site, from
#'   [scaling_factor()] with the scheme of `params`: one row (constant
#'   factors), or several rows with an increasing `time` column (years
#'   before 2010).
#' @param muon_model Character scalar, `"exponential"` or `"balco2017_1a"`,
#'   as in [prod_muons()]. No default.
#' @param pressure Numeric scalar. Site pressure (hPa). Required by
#'   `"balco2017_1a"`.
#' @param representation Character scalar, `"tabulated"` (default) or
#'   `"fit"`. Representation of the `"balco2017_1a"` muon profile, ignored
#'   by `"exponential"`.
#' @param nodes Numeric vector. Depths (g/cm2) at which model 1A is
#'   computed: at least two, increasing, from 0 and below 2e5. `NULL`
#'   (default) for 250 nodes: 200 log-spaced from 1 to 1.999e5 g/cm2 and 50
#'   evenly spaced from 0 to 2e4 g/cm2.
#' @param fit_lengths Numeric vector. Attenuation lengths (g/cm2) of the
#'   exponential terms for `representation = "fit"`. `NULL` (default) for 10
#'   values log-spaced from 100 to 1e5 g/cm2. Terms whose fitted amplitude
#'   is zero are dropped.
#' @param tolerance Numeric scalar. Maximum relative error of the fit above
#'   which `representation = "fit"` warns. Default 0.01.
#'
#' @return An object of class `tcn_production`, a list with elements
#'   \describe{
#'     \item{`nuclide`}{nuclide name.}
#'     \item{`lambda`}{decay constant (1/a), 0 for a stable nuclide.}
#'     \item{`scaling_scheme`}{scaling scheme of `params`.}
#'     \item{`muon_model`, `representation`}{as requested (`representation`
#'       is `"exponential"` for the exponential muon model).}
#'     \item{`pressure`}{site pressure (hPa), `NA` if not used.}
#'     \item{`terms`}{data frame of exponential terms: `pathway`,
#'       `amplitude` (at/g/a, before scaling), `length` (attenuation length,
#'       g/cm2) and `scaled_by` (`"spallation"`, `"muons"` or `"none"`, the
#'       scaling factor applied).}
#'     \item{`table`}{for `representation = "tabulated"`, data frame of
#'       `depth`, `muon_stop` and `muon_fast` (at/g/a) at the nodes,
#'       otherwise `NULL`.}
#'     \item{`scaling_factors`}{data frame of `time`, `spallation` and `muons`.}
#'     \item{`fit`}{for `representation = "fit"`, data frame of the fit
#'       diagnostics per muon pathway: number of terms, maximum relative
#'       error, relative error on the integral over 0 to 2e4 g/cm2.
#'       Otherwise `NULL`.}
#'     \item{`params`}{the [tcn_params()] object of the nuclide, which holds
#'       the standard deviations and the sources of the parameters.}
#'   }
#'   Production rates are obtained with `predict()`, see
#'   [predict.tcn_production()].
#'
#' @section Vectorisation:
#' All arguments describe one nuclide at one site and are scalars, except
#' `scaling_factors` (one row per time), `nodes` and `fit_lengths`.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [predict.tcn_production()] to evaluate the profile,
#'   [prod_spallation()] and [prod_muons()] for the pathways.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(2000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#'
#' # sum of three exponentials
#' prof <- prod_profile(be, s, muon_model = "exponential")
#' prof
#' predict(prof, depth = c(0, 100, 1000))
#'
#' # Balco (2017) model 1A muons, tabulated
#' prof1a <- prod_profile(be, s, muon_model = "balco2017_1a", pressure = p)
#' predict(prof1a, depth = c(0, 100, 1000))
#'
#' # time-dependent Lm scaling: steps of 100 a over the last 50 ka, then
#' # 1000 a
#' lm <- tcn_params("Be10", scaling = "Lm")
#' times <- c(seq(0, 5e4, by = 100), seq(51000, 2e6, by = 1000))
#' s_lm <- scaling_factor(45, 6, p, time = times,
#'                        params = lm, geomag_model = "lifton2014")
#' prof_lm <- prod_profile(lm, s_lm, muon_model = "exponential")
#' predict(prof_lm, depth = 0, time = c(0, 5000, 15000))
#' @export
prod_profile <- function(params, scaling_factors, muon_model, pressure = NULL,
                         representation = "tabulated", nodes = NULL,
                         fit_lengths = NULL, tolerance = 0.01) {
  check_tcn_params(params)
  warn_scaling_scheme(params$scaling, scaling_factors)
  scaling_factors <- check_scaling_table(scaling_factors)
  if (identical(muon_model, "balco2017_1b")) {
    stop("Muon model 1B of Balco (2017) not available before v1.1.",
         call. = FALSE)
  }
  check_choice(muon_model, c("exponential", "balco2017_1a"))
  check_choice(representation, c("tabulated", "fit"))

  value <- function(tab, pathway) tab$value[tab$pathway == pathway]
  terms <- data.frame(
    pathway = "spallation",
    amplitude = value(params$production, "spallation"),
    length = value(params$attenuation, "spallation"),
    scaled_by = "spallation"
  )
  table <- NULL
  fit <- NULL

  if (muon_model == "exponential") {
    representation <- "exponential"
    pressure <- NA_real_
    terms <- rbind(terms, data.frame(
      pathway = c("muon_stop", "muon_fast"),
      amplitude = c(value(params$production, "muon_stop"),
                    value(params$production, "muon_fast")),
      length = c(value(params$attenuation, "muon_stop"),
                 value(params$attenuation, "muon_fast")),
      scaled_by = "muons"
    ))
  } else {
    if (is.null(pressure) || length(pressure) != 1L) {
      stop("`pressure` (hPa, one value) is required by muon model ",
           "\"balco2017_1a\".", call. = FALSE)
    }
    check_pressure(pressure)
    if (is.null(nodes)) {
      nodes <- default_profile_nodes()
    }
    check_finite_numeric(nodes, "nodes")
    if (length(nodes) < 2L) {
      stop("`nodes` must hold at least two depths.", call. = FALSE)
    }
    if (nodes[1] != 0 || any(diff(nodes) <= 0) || max(nodes) >= 2e5) {
      stop("`nodes` must be increasing, start at 0 and stay below 2e5 g/cm2.",
           call. = FALSE)
    }
    mu <- prod_muons(nodes, params, model = "balco2017_1a",
                     pressure = pressure)
    if (representation == "tabulated") {
      table <- mu
    } else {
      if (is.null(fit_lengths)) {
        fit_lengths <- exp(seq(log(100), log(1e5), length.out = 10))
      }
      check_finite_numeric(fit_lengths, "fit_lengths")
      if (any(fit_lengths <= 0)) {
        stop("`fit_lengths` must be > 0 (g/cm2).", call. = FALSE)
      }
      check_finite_numeric(tolerance, "tolerance")
      in_range <- mu$depth <= 2e4
      if (sum(in_range) < 2L) {
        stop("`nodes` must hold at least two depths up to 2e4 g/cm2 for ",
             "representation = \"fit\".", call. = FALSE)
      }
      fit <- NULL
      for (pw in c("muon_stop", "muon_fast")) {
        f <- fit_exponentials(mu$depth[in_range], mu[[pw]][in_range],
                              fit_lengths)
        if (nrow(f$terms) > 0) {
          terms <- rbind(terms, data.frame(pathway = pw,
                                           amplitude = f$terms$amplitude,
                                           length = f$terms$length,
                                           scaled_by = "none"))
        }
        fit <- rbind(fit, data.frame(pathway = pw, terms = nrow(f$terms),
                                     max_error = f$max_error,
                                     integral_error = f$integral_error))
      }
      bad <- fit$max_error > tolerance
      if (any(bad)) {
        warning(sprintf(paste(
          "Exponential fit of muon model 1A above tolerance (%s):",
          "max relative error %s. Consider representation = \"tabulated\"."),
          format(tolerance),
          paste(sprintf("%s %.3g", fit$pathway[bad], fit$max_error[bad]),
                collapse = ", ")), call. = FALSE)
      }
    }
  }

  structure(
    list(
      nuclide = params$nuclide$name,
      lambda = params$nuclide$lambda[["value"]],
      scaling_scheme = params$scaling,
      muon_model = muon_model,
      representation = representation,
      pressure = if (is.null(pressure)) NA_real_ else pressure,
      terms = terms,
      table = table,
      scaling_factors = scaling_factors,
      fit = fit,
      params = params
    ),
    class = "tcn_production"
  )
}

#' Production rates of a production profile
#'
#' Evaluates a [prod_profile()] at given depths (and times), per pathway.
#'
#' @param object A `tcn_production` object from [prod_profile()].
#' @param depth Numeric vector. Mass depths (g/cm2, 0 or more).
#' @param time Numeric vector. Times before 2010 (years). Required when the
#'   scaling factors of the profile vary with time, ignored otherwise. The
#'   factors are piecewise constant: each row of the scaling table applies
#'   from its own time back to the time of the next row. At time t, the
#'   factors used are those of the row with the largest time that does not
#'   exceed t (for rows at 0, 1000 and 2000 a, t = 1500 a takes the row at
#'   1000 a).
#' @param ... Not used.
#'
#' @return Data frame with one row per element and columns `depth`, `time`
#'   (`NA` for time-independent profiles), `spallation`, `muon_stop`,
#'   `muon_fast` and `total` (production rates, at/g/a).
#'
#' @section Vectorisation:
#' `depth` and `time` are either of length 1 or of the same length n: the
#' profile is evaluated at the pairs (`depth[i]`, `time[i]`), one row per
#' pair, not on a grid. A single depth is evaluated at every time, and a
#' single time at every depth. For a depth-time grid, build the pairs
#' first, for instance with [expand.grid()].
#'
#' @seealso [prod_profile()].
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' prof <- prod_profile(be, data.frame(spallation = 1, muons = 1),
#'                      muon_model = "balco2017_1a", pressure = 1013.25)
#' predict(prof, depth = c(0, 160, 1000, 5000))
#' @export
predict.tcn_production <- function(object, depth, time = NULL, ...) {
  check_finite_numeric(depth, "depth")
  if (any(depth < 0)) {
    stop("`depth` must be >= 0 (g/cm2).", call. = FALSE)
  }
  sc <- object$scaling_factors
  if (nrow(sc) > 1L) {
    if (is.null(time)) {
      stop("`time` is required: the scaling factors of this profile vary ",
           "with time.", call. = FALSE)
    }
    check_finite_numeric(time, "time")
    if (any(time < 0)) {
      stop("`time` must be >= 0 (years before 2010).", call. = FALSE)
    }
  } else {
    time <- NA_real_
  }
  n <- recycled_length(depth = depth, time = time)
  depth <- rep_len(depth, n)
  time <- rep_len(time, n)
  i <- if (nrow(sc) > 1L) pmax(findInterval(time, sc$time), 1L) else rep(1L, n)
  factor <- cbind(spallation = sc$spallation[i], muons = sc$muons[i],
                  none = 1)

  out <- data.frame(depth = depth, time = time, spallation = 0,
                    muon_stop = 0, muon_fast = 0)
  for (k in seq_len(nrow(object$terms))) {
    tk <- object$terms[k, ]
    out[[tk$pathway]] <- out[[tk$pathway]] +
      factor[, tk$scaled_by] * tk$amplitude * exp(-depth / tk$length)
  }
  if (!is.null(object$table)) {
    for (pw in c("muon_stop", "muon_fast")) {
      out[[pw]] <- out[[pw]] +
        interp_log_linear(object$table$depth, object$table[[pw]], depth)
    }
  }
  out$total <- out$spallation + out$muon_stop + out$muon_fast
  out
}

#' @export
print.tcn_production <- function(x, ...) {
  cat(sprintf("<tcn_production> %s, scaling scheme %s, muon model %s (%s)\n",
              x$nuclide, x$scaling_scheme, x$muon_model, x$representation))
  if (!is.na(x$pressure)) {
    cat(sprintf("site pressure: %.2f hPa\n", x$pressure))
  }
  sc <- x$scaling_factors
  if (nrow(sc) == 1L) {
    cat(sprintf("scaling factors: spallation %.4g, muons %.4g\n",
                sc$spallation, sc$muons))
  } else {
    cat(sprintf(paste0("scaling factors: %d times from %g to %g a, ",
                       "spallation %.4g to %.4g\n"),
                nrow(sc), min(sc$time), max(sc$time), min(sc$spallation),
                max(sc$spallation)))
  }
  cat("exponential terms (amplitude before scaling, at/g/a):\n")
  print(data.frame(pathway = x$terms$pathway,
                   amplitude = signif(x$terms$amplitude, 4),
                   length = signif(x$terms$length, 4),
                   scaled_by = x$terms$scaled_by),
        row.names = FALSE, right = FALSE)
  if (!is.null(x$table)) {
    cat(sprintf("muons tabulated at %d depths from 0 to %g g/cm2\n",
                nrow(x$table), max(x$table$depth)))
  }
  if (!is.null(x$fit)) {
    cat("fit of muon model 1A (relative errors over 0 to 2e4 g/cm2):\n")
    print(data.frame(pathway = x$fit$pathway, terms = x$fit$terms,
                     max_error = signif(x$fit$max_error, 3),
                     integral_error = signif(x$fit$integral_error, 3)),
          row.names = FALSE, right = FALSE)
  }
  invisible(x)
}

# Internal helpers ------------------------------------------------------------

#' Default depth nodes of a tabulated model 1A profile
#' @noRd
default_profile_nodes <- function() {
  sort(unique(c(0, exp(seq(0, log(1.999e5), length.out = 200)),
                seq(0, 2e4, length.out = 50))))
}

#' Warn when scaling factors do not fit the scheme of the parameters
#'
#' The `rigidity` column of `scaling_factor()` tells the scheme: `NA` for St,
#' a value for Lm. Tables made by hand may not have it.
#' @noRd
warn_scaling_scheme <- function(scheme, scaling_factors) {
  if (!is.data.frame(scaling_factors)) {
    return(invisible())
  }
  if (scheme %in% c("Sf", "Sa")) {
    warning("The scaling factors of the ", scheme, " scheme are not ",
            "available before v1.1: those given in `scaling_factors` are ",
            "used without any check.", call. = FALSE)
    return(invisible())
  }
  rigidity <- scaling_factors[["rigidity"]]
  if (!is.null(rigidity)) {
    found <- if (all(is.na(rigidity))) "St" else "Lm"
    if (found != scheme) {
      warning("The parameters are those of the ", scheme, " scheme, but the ",
              "scaling factors are those of the ", found, " scheme. ",
              "Production rates are only valid with the factors of their ",
              "own scheme.", call. = FALSE)
      return(invisible())
    }
  }
  if (scheme == "Lm" && nrow(scaling_factors) == 1L) {
    warning("Lm scheme with scaling factors at a single time: they are ",
            "applied to the whole past. Give scaling_factor() a vector of ",
            "times that covers the exposure.", call. = FALSE)
  }
  invisible()
}

#' Check a table of scaling factors
#' @noRd
check_scaling_table <- function(scaling_factors) {
  if (!is.data.frame(scaling_factors) ||
      !all(c("spallation", "muons") %in% names(scaling_factors)) ||
      nrow(scaling_factors) == 0L) {
    stop("`scaling_factors` must be a data frame with columns `spallation` ",
         "and `muons`, as returned by scaling_factor().", call. = FALSE)
  }
  check_finite_numeric(scaling_factors$spallation,
                       "scaling_factors$spallation")
  check_finite_numeric(scaling_factors$muons, "scaling_factors$muons")
  if (any(scaling_factors$spallation < 0) || any(scaling_factors$muons < 0)) {
    stop("Scaling factors must be >= 0.", call. = FALSE)
  }
  if (nrow(scaling_factors) > 1L) {
    if (is.null(scaling_factors$time) || anyNA(scaling_factors$time) ||
        any(diff(scaling_factors$time) <= 0)) {
      stop("With several rows, `scaling_factors` needs a strictly increasing ",
           "`time` column.", call. = FALSE)
    }
  }
  time <- if (is.null(scaling_factors$time)) NA_real_ else scaling_factors$time
  data.frame(time = time, spallation = scaling_factors$spallation,
             muons = scaling_factors$muons)
}

#' Log-linear interpolation, extended beyond the last node
#'
#' Exponential on each segment. Zero values give zero. Beyond the last node,
#' the last segment is extended.
#' @noRd
interp_log_linear <- function(x, y, xout) {
  if (all(y == 0)) {
    return(rep(0, length(xout)))
  }
  if (any(y <= 0)) {
    stop("Log-linear interpolation needs positive values.", call. = FALSE)
  }
  n <- length(x)
  i <- pmin(findInterval(xout, x, rightmost.closed = TRUE), n - 1L)
  i <- pmax(i, 1L)
  w <- (xout - x[i]) / (x[i + 1L] - x[i])
  exp(log(y[i]) + w * (log(y[i + 1L]) - log(y[i])))
}

#' Sum of exponentials with fixed lengths and non-negative amplitudes
#'
#' Least squares on the relative error, solved with the Lawson-Hanson
#' algorithm.
#' @param z Depths (g/cm2), increasing.
#' @param y Values to fit, positive (or all zero).
#' @param lengths Attenuation lengths of the candidate terms (g/cm2).
#' @return List with `terms` (data frame of non-zero `amplitude` and
#'   `length`), `max_error` and `integral_error` (relative, trapezoids on z).
#' @noRd
fit_exponentials <- function(z, y, lengths) {
  if (all(y == 0)) {
    return(list(terms = data.frame(amplitude = numeric(0),
                                   length = numeric(0)),
                max_error = 0, integral_error = 0))
  }
  e <- outer(z, lengths, function(z, l) exp(-z / l))
  a <- nnls(e / y, rep(1, length(z)))
  pred <- drop(e %*% a)
  trap <- function(v) sum(diff(z) * (v[-1] + v[-length(v)]) / 2)
  keep <- a > 0
  list(terms = data.frame(amplitude = a[keep], length = lengths[keep]),
       max_error = max(abs(pred / y - 1)),
       integral_error = abs(trap(pred) / trap(y) - 1))
}

#' Non-negative least squares (Lawson and Hanson 1974)
#'
#' Minimises ||A x - b|| subject to x >= 0.
#' @param a Matrix.
#' @param b Vector.
#' @return Vector x.
#' @noRd
nnls <- function(a, b, tol = 1e-12, max_iter = 10L * ncol(a)) {
  n <- ncol(a)
  x <- numeric(n)
  active <- logical(n)                  # the passive set P of Lawson-Hanson
  w <- drop(crossprod(a, b - a %*% x))
  iter <- 0L
  while (any(!active & w > tol) && iter < max_iter) {
    iter <- iter + 1L
    j <- which.max(ifelse(active, -Inf, w))
    active[j] <- TRUE
    repeat {
      s <- numeric(n)
      s[active] <- qr.coef(qr(a[, active, drop = FALSE], tol = 1e-14), b)
      s[is.na(s)] <- 0
      if (all(s[active] > 0)) {
        x <- s
        break
      }
      q <- active & s <= 0
      alpha <- min(x[q] / (x[q] - s[q]))
      x <- x + alpha * (s - x)
      active <- active & x > tol
      x[!active] <- 0
    }
    w <- drop(crossprod(a, b - a %*% x))
  }
  x
}
