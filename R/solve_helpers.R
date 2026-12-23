# Internal functions shared by solve_denudation() and solve_exposure(): the
# production profile seen by a sample, the root search, and the forward
# models written as functions of the unknown.

#' Production profile seen by a thick, partly shielded sample
#'
#' Returns a profile whose production at depth z is the mean production of
#' a sample with its top at depth z. The concentration models are linear in
#' production, so the result can be used by any of them.
#'
#' Thickness: exact mean for exponential terms, production at
#' mid-thickness for tabulated muons (nodes shifted by thickness / 2). This
#' is the treatment of Balco et al. (2008), eq. 1.
#'
#' Shielding multiplies spallation only, as in Balco et al. (2008).
#' CRONUScalc (`prodz1026.m`, commit cdbc8f2) multiplies muons as well.
#' @param profile `tcn_production` object.
#' @param thickness Sample thickness (g/cm2), 0 or more.
#' @param shielding Topographic shielding factor, in (0, 1].
#' @return `tcn_production` object.
#' @noRd
sample_profile <- function(profile, thickness = 0, shielding = 1) {
  if (thickness > 0) {
    x <- thickness / profile$terms$length
    profile$terms$amplitude <- profile$terms$amplitude * -expm1(-x) / x
    tab <- profile$table
    if (!is.null(tab)) {
      half <- thickness / 2
      keep <- tab$depth > half
      if (sum(keep) < 2L) {
        stop("`thickness` is too large for the depth nodes of `profile`.",
             call. = FALSE)
      }
      shifted <- data.frame(depth = c(0, tab$depth[keep] - half))
      for (pw in c("muon_stop", "muon_fast")) {
        shifted[[pw]] <- c(interp_log_linear(tab$depth, tab[[pw]], half),
                           tab[[pw]][keep])
      }
      profile$table <- shifted
    }
  }
  spallation <- profile$terms$pathway == "spallation"
  profile$terms$amplitude[spallation] <-
    profile$terms$amplitude[spallation] * shielding
  profile
}

#' Root of a monotonic function of a positive variable
#'
#' Starting from `guess`, the bracket is widened by factors of 10 (within
#' `lower` and `upper`) until it contains the root, then
#' [stats::uniroot()] works on the logarithm of the variable, so that the
#' tolerance is relative. The caller guarantees that a root exists between
#' the limits: if rounding hides the change of sign, the limit is returned.
#' @param f Function of one positive number.
#' @param guess Starting value, moved between the limits if needed.
#' @param increasing Is `f` increasing?
#' @param lower,upper Limits, 0 <= lower < upper <= Inf.
#' @noRd
solve_root <- function(f, guess, increasing, lower = 0, upper = Inf) {
  x0 <- min(max(guess, lower), upper)
  f0 <- f(x0)
  if (f0 == 0) {
    return(x0)
  }
  up <- (f0 < 0) == increasing
  repeat {
    x1 <- if (up) min(x0 * 10, upper) else max(x0 / 10, lower)
    if (x1 == x0 || x1 < 1e-300 || x1 > 1e300) {
      return(if (up) upper else lower)
    }
    f1 <- f(x1)
    if (f1 == 0) {
      return(x1)
    }
    if (sign(f1) != sign(f0)) {
      break
    }
    x0 <- x1
    f0 <- f1
  }
  y <- log(c(x0, x1))
  v <- c(f0, f1)
  o <- order(y)
  exp(stats::uniroot(function(u) f(exp(u)), y[o], f.lower = v[o[1L]],
                     f.upper = v[o[2L]], tol = 1e-13, maxiter = 1000)$root)
}

#' Total production rate at given depths and times (years before 2010)
#' @noRd
production_at <- function(profile, depth, time = 0) {
  if (nrow(profile$scaling_factors) == 1L) {
    time <- NULL
  }
  predict.tcn_production(profile, depth = depth, time = time)$total
}

# Steady-state denudation rate ------------------------------------------------

#' Concentration by component at steady state
#' @return Named vector, pathways then `inherited` (always 0).
#' @noRd
model_denudation <- function(profile, depth) {
  function(x, lambda = profile$lambda) {
    if (lambda == 0 && x == 0) {
      return(c(spallation = Inf, muon_stop = 0, muon_fast = 0, inherited = 0))
    }
    profile$lambda <- lambda
    c(path_integral(profile, z1 = depth, eps = x, tau0 = 0, r0 = 0,
                    r1 = Inf), inherited = 0)
  }
}

#' Steady-state denudation rate of one sample, without uncertainty
#' @return List with `x` (g/cm2/a) and `status`.
#' @noRd
invert_denudation <- function(model, target, profile, depth) {
  highest <- sum(model(0))
  if (target >= highest) {
    if (target > highest) {
      return(list(x = NA_real_, status = "saturated"))
    }
    return(list(x = 0, status = "ok"))
  }
  # spallation-like estimate from the total production rate
  len <- profile$terms$length[profile$terms$pathway == "spallation"]
  guess <- len * (production_at(profile, depth) / target - profile$lambda)
  if (guess <= 0) {
    guess <- 1e-3 * len * profile$lambda
  }
  x <- solve_root(function(e) log(sum(model(e)) / target), guess,
                  increasing = FALSE)
  list(x = x, status = "ok")
}

# Exposure age ----------------------------------------------------------------

#' Concentration by component after an exposure
#' @noRd
model_exposure <- function(profile, depth, denudation, inheritance) {
  function(x, lambda = profile$lambda) {
    profile$lambda <- lambda
    # written so that a stable nuclide keeps it after an infinite time
    left <- if (inheritance == 0 || lambda == 0) inheritance else
      inheritance * exp(-lambda * x)
    c(path_integral(profile, z1 = depth, eps = denudation, tau0 = 0, r0 = 0,
                    r1 = x), inherited = left)
  }
}

#' Rate of change of the concentration with exposure time
#'
#' With a longer exposure t, the sample starts deeper: it gains the
#' production at depth z + e t and time t, and the inheritance decays
#' longer, so dC/dt = exp(-lambda t) (P(z + e t, t) - lambda C0).
#' @noRd
exposure_slope <- function(profile, depth, denudation, inheritance, t) {
  exp(-profile$lambda * t) *
    (production_at(profile, depth + denudation * t, t) -
       profile$lambda * inheritance)
}

#' Exposure times at which the concentration stops rising or falling
#'
#' Zeros of `exposure_slope()`. The production met at the start of the
#' exposure decreases with t between two changes of the scaling factors,
#' and may jump at these changes: each interval holds at most one zero, and
#' each jump may be one.
#' @return Numeric vector, increasing, possibly empty. With constant scaling
#'   factors it has at most one element, a maximum.
#' @noRd
exposure_peak <- function(profile, depth, denudation, inheritance) {
  loss <- profile$lambda * inheritance
  if (loss == 0) {
    return(numeric(0))
  }
  from <- 0
  if (nrow(profile$scaling_factors) > 1L) {
    changes <- profile$scaling_factors$time[-1L]
    from <- c(0, changes[changes > 0])
  }
  n <- length(from)
  to <- c(from[-1L], Inf)
  gain <- function(t, row_time) {
    production_at(profile, depth + denudation * t, row_time) - loss
  }
  start <- gain(from, from)
  end <- numeric(n)
  if (n > 1L) {
    end[-n] <- gain(to[-n], from[-n])
  }
  end[n] <- if (denudation > 0) -loss else start[n]

  peaks <- numeric(0)
  for (i in which(start > 0 & end < 0)) {
    guess <- if (is.finite(to[i])) (from[i] + to[i]) / 2 else
      max(from[i], 160 / denudation)
    peaks <- c(peaks, solve_root(function(t) gain(t, from[i]), guess,
                                 increasing = FALSE, lower = from[i],
                                 upper = to[i]))
  }
  if (n > 1L) {
    peaks <- c(peaks, from[-1L][sign(end[-n]) * sign(start[-1L]) < 0])
  }
  sort(unique(peaks))
}

#' Exposure age of one sample, without uncertainty
#'
#' The concentration is monotonic between two consecutive times of
#' `exposure_peak()`, so each piece holds at most one age.
#' @return List with `x` (youngest age, a), `x_2` (next age or NA),
#'   `status`, `highest` (largest concentration that can be reached).
#' @noRd
invert_exposure <- function(model, target, profile, depth, denudation,
                            inheritance) {
  times <- c(0, exposure_peak(profile, depth, denudation, inheritance), Inf)
  reached <- vapply(times, function(t) {
    if (is.infinite(t) && profile$lambda == 0 && denudation == 0) {
      return(Inf)
    }
    sum(model(t))
  }, numeric(1))
  highest <- max(reached)

  guess <- target / production_at(profile, depth)
  ages <- if (target == reached[1L]) 0 else numeric(0)
  for (i in seq_len(length(times) - 1L)) {
    a <- reached[i]
    b <- reached[i + 1L]
    # the far end is included, except an infinite time (never reached)
    inside <- (target > min(a, b) && target < max(a, b)) ||
      (target == b && is.finite(times[i + 1L]))
    if (inside) {
      ages <- c(ages, solve_root(function(t) log(sum(model(t)) / target),
                                 guess, increasing = b > a,
                                 lower = times[i], upper = times[i + 1L]))
    }
  }
  status <- if (length(ages) > 1L) {
    "two_solutions"
  } else if (length(ages) == 1L) {
    "ok"
  } else if (target >= highest) {
    "saturated"
  } else {
    "below_inheritance"
  }
  list(x = ages[1L], x_2 = ages[2L], status = status, highest = highest)
}

# Arguments -------------------------------------------------------------------

#' Check and recycle the arguments of one row per sample
#'
#' @param values Named list of numeric arguments, `sd` possibly `NULL`.
#' @param profile A production profile, or a list of them.
#' @return List with `data` (data frame, one row per sample) and `profiles`
#'   (list, one per sample).
#' @noRd
check_samples <- function(values, profile) {
  if (inherits(profile, "tcn_production")) {
    profile <- list(profile)
  } else if (!is.list(profile) || length(profile) == 0L ||
             !all(vapply(profile, inherits, logical(1), "tcn_production"))) {
    stop("`profile` must be a production profile from prod_profile(), or a ",
         "list with one profile per sample.", call. = FALSE)
  }
  values <- values[!vapply(values, is.null, logical(1))]
  for (nm in names(values)) {
    check_finite_numeric(values[[nm]], nm)
  }
  if (any(values$concentration <= 0)) {
    stop("`concentration` must be > 0 (at/g).", call. = FALSE)
  }
  for (nm in setdiff(names(values), c("concentration", "shielding"))) {
    if (any(values[[nm]] < 0)) {
      stop("`", nm, "` must be >= 0.", call. = FALSE)
    }
  }
  if (any(values$shielding <= 0 | values$shielding > 1)) {
    stop("`shielding` must be > 0 and <= 1.", call. = FALSE)
  }
  n <- do.call(recycled_length, c(values, list(profile = profile)))
  list(data = as.data.frame(lapply(values, rep_len, n)),
       profiles = unname(rep_len(profile, n)))
}
