# Uncertainties of solve_denudation() and solve_exposure(). Both functions
# describe a sample by the same elements (see uncertainty_columns()), x being
# the unknown: denudation rate (g/cm2/a) or exposure age (a).

#' Relative standard deviations of the production rates and of the half-life
#'
#' @return Named vector: `spallation`, `muon_stop`, `muon_fast`,
#'   `half_life`. `NA` when the parameter table has no standard deviation,
#'   0 for a pathway without production or a stable nuclide.
#' @noRd
relative_sd <- function(profile) {
  params <- profile$params
  if (is.null(params)) {
    stop("`profile` holds no parameters: build it again with ",
         "prod_profile().", call. = FALSE)
  }
  pathways <- c("spallation", "muon_stop", "muon_fast")
  out <- vapply(pathways, function(pw) {
    produces <- any(profile$terms$amplitude[profile$terms$pathway == pw] > 0) ||
      any(profile$table[[pw]] > 0)
    if (!produces) {
      return(0)
    }
    if (pw != "spallation" && profile$muon_model != "exponential") {
      return(NA_real_)
    }
    i <- params$production$pathway == pw
    params$production$sd[i] / params$production$value[i]
  }, numeric(1))
  half_life <- params$nuclide$half_life
  c(out, half_life = if (profile$lambda == 0) 0 else
    half_life[["sd"]] / half_life[["value"]])
}

#' Warn once about the uncertainties that are not known
#' @noRd
warn_missing_sd <- function(profiles) {
  labels <- c(spallation = "spallation", muon_stop = "stopped muons",
              muon_fast = "fast muons", half_life = "half-life")
  missing <- lapply(profiles, function(p) {
    r <- relative_sd(p)
    if (!anyNA(r)) return(NULL)
    sprintf("%s (%s)", p$nuclide,
            paste(labels[names(r)[is.na(r)]], collapse = ", "))
  })
  missing <- unique(unlist(missing))
  if (length(missing) > 0L) {
    warning("No standard deviation available for some production parameters: ",
            paste(missing, collapse = "; "), ". The external uncertainty ",
            "does not include them.", call. = FALSE)
  }
}

#' Change of the concentration for one standard deviation of the half-life
#'
#' Central difference on the decay constant. Its relative standard deviation
#' is that of the half-life.
#' @noRd
decay_effect <- function(model, x, lambda, rel_sd) {
  if (is.na(rel_sd) || rel_sd == 0 || lambda == 0) {
    return(0)
  }
  h <- 1e-3
  (sum(model(x, lambda * (1 + h))) - sum(model(x, lambda * (1 - h)))) /
    (2 * h) * rel_sd
}

#' Standard deviations of the concentration, by source
#' @return List with `internal` and `external` (at/g).
#' @noRd
concentration_sd <- function(s) {
  rel <- relative_sd(s$profile)
  pathways <- c("spallation", "muon_stop", "muon_fast")
  parts <- s$model(s$x)[pathways] * rel[pathways]
  decay <- decay_effect(s$model, s$x, s$profile$lambda, rel[["half_life"]])
  list(internal = s$sd,
       external = sqrt(sum(s$sd^2, parts^2, decay^2, na.rm = TRUE)))
}

#' First-order uncertainty of one sample
#' @return Data frame of one row, `sd_internal` and `sd_external`.
#' @noRd
propagate_linear <- function(s) {
  if (is.na(s$x)) {
    return(data.frame(sd_internal = NA_real_, sd_external = NA_real_))
  }
  sds <- concentration_sd(s)
  slope <- abs(s$slope(s$x))
  data.frame(sd_internal = sds$internal / slope,
             sd_external = sds$external / slope)
}

#' Random draws shared by the samples
#'
#' Production rates and half-life are the same for all samples of a nuclide
#' and scaling scheme: draw i is the same set of parameters for all of them.
#' @return Named list of matrices (n rows, one column per parameter).
#' @noRd
common_draws <- function(profiles, n) {
  keys <- vapply(profiles, draw_key, character(1))
  lapply(stats::setNames(nm = unique(keys)), function(key) {
    matrix(stats::rnorm(4L * n), nrow = n,
           dimnames = list(NULL, c("spallation", "muon_stop", "muon_fast",
                                   "half_life")))
  })
}

#' @noRd
draw_key <- function(profile) paste(profile$nuclide, profile$scaling_scheme)

#' Monte Carlo uncertainty of one sample
#'
#' The concentration of each component is computed once on a grid of x. A
#' draw rescales the components, and x is read where the resulting curve
#' crosses the drawn concentration, on the same side (rising or falling) as
#' the solution without uncertainty.
#' @param s Sample description, see uncertainty_columns().
#' @param draws Matrix of `common_draws()` for the nuclide of the sample.
#' @return List with `summary` (data frame of one row), `internal` and
#'   `external` (draws of x, NA without solution).
#' @noRd
propagate_mc <- function(s, draws) {
  n <- nrow(draws)
  measured <- s$concentration + s$sd * stats::rnorm(n)
  if (is.na(s$x)) {
    none <- rep(NA_real_, n)
    return(list(summary = data.frame(
      lower_internal = NA_real_, upper_internal = NA_real_,
      lower_external = NA_real_, upper_external = NA_real_,
      n_failed = NA_integer_), internal = none, external = none))
  }
  rel <- relative_sd(s$profile)
  rel[is.na(rel)] <- 0
  x <- s$grid(6 * concentration_sd(s)$external)
  parts <- t(vapply(x, s$model, numeric(4)))
  decay <- vapply(x, function(xi) {
    if (is.infinite(sum(s$model(xi)))) return(0)
    decay_effect(s$model, xi, s$profile$lambda, rel[["half_life"]])
  }, numeric(1))
  curve <- cbind(parts, decay = decay)

  pathways <- c("spallation", "muon_stop", "muon_fast")
  # a production rate cannot be negative
  factors <- pmax(1 + sweep(draws[, pathways, drop = FALSE], 2L,
                            rel[pathways], "*"), 0)
  rising <- s$slope(s$x) > 0
  read <- function(weights) {
    read_curves(x, curve, weights, measured, rising, s$reciprocal)
  }
  internal <- read(cbind(matrix(1, n, 4L), 0))
  external <- read(cbind(factors, 1, draws[, "half_life"]))

  q <- function(v) {
    stats::quantile(v, c(0.16, 0.84), na.rm = TRUE, names = FALSE)
  }
  qi <- q(internal)
  qe <- q(external)
  list(summary = data.frame(lower_internal = qi[1L], upper_internal = qi[2L],
                            lower_external = qe[1L], upper_external = qe[2L],
                            n_failed = sum(is.na(external))),
       internal = internal, external = external)
}

#' Abscissa at which each drawn curve crosses its drawn concentration
#'
#' @param x Grid, increasing.
#' @param curve Matrix, one row per element of `x`, one column per component.
#' @param weights Matrix, one row per draw, one column per component.
#' @param target Drawn concentrations.
#' @param rising Direction of the crossing.
#' @param reciprocal Interpolate linearly on 1/C rather than on C (exact for
#'   the steady state of one exponential term).
#' @return Numeric vector, NA for draws without crossing.
#' @noRd
read_curves <- function(x, curve, weights, target, rising, reciprocal) {
  n <- length(target)
  out <- rep(NA_real_, n)
  nx <- length(x)
  infinite <- !is.finite(rowSums(curve))
  curve[infinite, ] <- 0
  # blocks of draws, to bound the size of the matrices
  for (block in split(seq_len(n), (seq_len(n) - 1L) %/% 10000L)) {
    m <- curve %*% t(weights[block, , drop = FALSE])
    m[infinite, ] <- Inf
    level <- rep(target[block], each = nx)
    above <- matrix(m >= level, nrow = nx)
    cross <- if (rising) {
      !above[-nx, , drop = FALSE] & above[-1L, , drop = FALSE]
    } else {
      above[-nx, , drop = FALSE] & !above[-1L, , drop = FALSE]
    }
    ok <- which(colSums(cross) > 0 & target[block] > 0)
    if (length(ok) == 0L) next
    i <- max.col(t(cross[, ok, drop = FALSE]), ties.method = "first")
    c0 <- m[cbind(i, ok)]
    c1 <- m[cbind(i + 1L, ok)]
    ct <- target[block][ok]
    w <- if (reciprocal) {
      (1 / ct - 1 / c0) / (1 / c1 - 1 / c0)
    } else {
      (ct - c0) / (c1 - c0)
    }
    out[block[ok]] <- x[i] + w * (x[i + 1L] - x[i])
  }
  out
}

#' Uncertainty columns of all samples
#'
#' @param samples List of sample descriptions: `x` (solution or NA),
#'   `concentration`, `sd`, `profile` (seen by the sample), `model`
#'   (concentration by component), `slope` (dC/dx), `highest` (largest
#'   possible concentration), `grid` (function giving the grid of x for a
#'   margin on the concentration), `reciprocal` (see `read_curves()`).
#' @return Data frame, one row per sample.
#' @noRd
uncertainty_columns <- function(samples, uncertainty, n, keep_draws) {
  solved <- !is.na(vapply(samples, `[[`, numeric(1), "x"))
  profiles <- lapply(samples, `[[`, "profile")
  warn_missing_sd(profiles)

  if (uncertainty == "linear") {
    out <- do.call(rbind, lapply(samples, propagate_linear))
    close <- vapply(samples, function(s) {
      !is.na(s$x) &&
        s$concentration + 2 * concentration_sd(s)$external > s$highest
    }, logical(1))
    if (any(close)) {
      warning("Concentration close to its maximum possible value for ",
              "sample(s) ", paste(which(close), collapse = ", "),
              ": linear uncertainties are not reliable, use ",
              "`uncertainty = \"monte_carlo\"`.", call. = FALSE)
    }
    return(out)
  }

  draws <- common_draws(profiles, n)
  res <- lapply(samples, function(s) {
    propagate_mc(s, draws[[draw_key(s$profile)]])
  })
  out <- do.call(rbind, lapply(res, `[[`, "summary"))
  failed <- out$n_failed / n
  many <- which(failed > 0.05)
  if (length(many) > 0L) {
    warning("Many draws without solution for sample(s) ",
            paste(sprintf("%d (%.0f%%)", many, 100 * failed[many]),
                  collapse = ", "),
            ": the quantiles only describe the other draws and may leave ",
            "the solution out.", call. = FALSE)
  }
  if (keep_draws) {
    out$draws_internal <- lapply(res, `[[`, "internal")
    out$draws_external <- lapply(res, `[[`, "external")
  }
  out
}

#' Check the arguments that control the uncertainties
#' @noRd
check_uncertainty <- function(uncertainty, n, keep_draws) {
  check_choice(uncertainty, c("linear", "monte_carlo"))
  check_finite_numeric(n, "n")
  if (length(n) != 1L || n < 100 || n != round(n)) {
    stop("`n` must be one whole number, 100 or more.", call. = FALSE)
  }
  if (!isTRUE(keep_draws) && !isFALSE(keep_draws)) {
    stop("`keep_draws` must be TRUE or FALSE.", call. = FALSE)
  }
}

#' Grid of 400 values, 0 and a geometric sequence
#' @noRd
geometric_grid <- function(from, to) {
  c(0, exp(seq(log(from), log(to), length.out = 399L)))
}
