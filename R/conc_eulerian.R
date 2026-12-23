#' Concentration at fixed depths below an eroding surface
#'
#' Evolution through a denudation history of the concentration at fixed
#' depths below the ground surface (Eulerian frame): what a sample taken
#' at depth `depth` would have measured at each time. With a single
#' interval and `initial = 0`, this is the classical exposure (or
#' exposure with denudation) build-up. With `initial = "steady_state"`, it
#' is the transient response to the changes of denudation rate. A step
#' change of denudation rate is a two-interval history: the first interval
#' sets the initial steady state (its duration does not matter), the second
#' one holds the new rate for the time over which the response is
#' followed.
#'
#' The concentration field obeys
#' \deqn{\frac{\partial C}{\partial t} = P(z, t) - \lambda C + \varepsilon(t) \frac{\partial C}{\partial z}}{dC/dt = P(z, t) - lambda C + e(t) dC/dz}
#' with \eqn{z} the depth below the surface. It is solved exactly, with
#' no time step to choose: the history is cut into intervals of constant
#' denudation rate and scaling (at the bounds of `history`, at the times
#' of the scaling table and at the output times), and the solution is
#' carried from the start to the end of each interval by a closed-form
#' expression.
#' \itemize{
#'   \item Each exponential term \eqn{P_k e^{-z/\Lambda_k}}{Pk exp(-z/Lk)}
#'     of the profile produces a concentration that keeps the same
#'     exponential shape in depth at all times,
#'     \eqn{C_k(z, t) = B_k(t) e^{-z/\Lambda_k}}{Ck(z, t) = Bk(t) exp(-z/Lk)}:
#'     \eqn{B_k(t)}{Bk(t)} is the surface concentration (at/g) due to
#'     that term, and the concentration is the sum of these terms. Over
#'     each interval of length \eqn{\Delta t}{dt} with scaling factor
#'     \eqn{S}, it is updated in closed form:
#'     \eqn{B_k \leftarrow B_k e^{-a_k \Delta t} + S P_k (1 - e^{-a_k \Delta t}) / a_k}{Bk <- Bk exp(-ak dt) + S Pk (1 - exp(-ak dt)) / ak},
#'     with \eqn{a_k = \lambda + \varepsilon / \Lambda_k}{ak = lambda + e / Lk}.
#'   \item Tabulated muons (model 1A of Balco 2017) do not keep their shape
#'     as the surface moves down. Their contribution at each depth and time
#'     is computed along the path of the particle found there, as in
#'     [conc_lagrangian()], which is also exact.
#' }
#' Both frames give the same concentrations (to rounding errors):
#' `conc_eulerian()` at depth z and time t equals `conc_lagrangian()` for
#' the history cut at t with final depth z.
#'
#' See [particle_path()] for the format of `history` and the time
#' convention (model time, the end of the history being the sampling time,
#' taken as the year 2010 for time-dependent scaling).
#'
#' @inheritParams conc_lagrangian
#' @param depth Numeric vector. Mass depths below the surface (g/cm2), 0
#'   or more.
#' @param initial Concentration at the start of the history:
#'   `"steady_state"` (default), the steady-state profile under the
#'   denudation rate of the first interval (see [conc_steady_state()]), or
#'   a number (at/g), uniform with depth, for instance 0 for a surface with
#'   no inheritance.
#'
#' @return Data frame with one row per time and depth (depths varying
#'   fastest, times in increasing order and without duplicates, whatever
#'   their order in `time`) and columns `time` (model time, a), `depth` (g/cm2),
#'   `spallation`, `muon_stop`, `muon_fast` (concentration produced by each
#'   pathway, at/g), `inherited` (what is left of a numeric `initial`,
#'   at/g) and `concentration` (their sum, at/g).
#'
#' @section Vectorisation:
#' One history and one profile per call. `depth` and `time` may have any
#' length: the result has one row per combination.
#'
#' @seealso [conc_lagrangian()], [conc_steady_state()], [particle_path()].
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' p <- atm_pressure(1000, latitude = 45, longitude = 6, model = "stone2000")
#' s <- scaling_factor(45, 6, p, params = be)
#' prof <- prod_profile(be, s, muon_model = "exponential")
#'
#' # exposure without denudation and no inheritance, at the surface
#' exposure <- data.frame(duration = 1e5, denudation = 0)
#' conc_eulerian(exposure, prof, initial = 0, time = c(0, 1e4, 5e4, 1e5))
#'
#' # step change of the denudation rate from 20 to 100 m/Ma (density 2.65),
#' # starting from the steady state at 20 m/Ma, followed over 100 ka
#' step <- data.frame(duration = c(1, 1e5),
#'                    denudation = denudation_rate(c(20, 100), density = 2.65))
#' out <- conc_eulerian(step, prof, depth = c(0, 200),
#'                      time = seq(1, 1e5 + 1, by = 2e4))
#' out[out$depth == 0, ]
#' @export
conc_eulerian <- function(history, profile, depth = 0,
                          initial = "steady_state", time = NULL) {
  check_production(profile)
  history <- check_history(history)
  check_finite_numeric(depth, "depth")
  if (any(depth < 0)) {
    stop("`depth` must be >= 0 (g/cm2).", call. = FALSE)
  }
  c0 <- check_initial(initial)
  out_time <- output_times(history, time)
  lambda <- profile$lambda
  eps1 <- history$denudation[1L]
  if (is.null(c0) && lambda == 0 && eps1 == 0) {
    stop("No steady state for a stable nuclide without denudation: give ",
         "a numeric `initial`.", call. = FALSE)
  }

  bounds <- history_bounds(history)
  total <- bounds[length(bounds)]
  sc <- profile$scaling_factors
  breaks <- if (nrow(sc) > 1L) total - sc$time[-1L] else numeric(0)
  breaks <- breaks[breaks > 0 & breaks < total]
  grid <- sort(unique(c(bounds, out_time, breaks)))

  # exponential terms: amplitude recursion
  terms <- profile$terms
  nk <- nrow(terms)
  if (is.null(c0)) {
    b <- vapply(seq_len(nk), function(k) {
      one <- profile
      one$terms <- terms[k, , drop = FALSE]
      one$table <- NULL
      sum(path_integral(one, z1 = 0, eps = eps1, tau0 = total, r0 = 0,
                        r1 = Inf))
    }, numeric(1))
    uniform <- 0
  } else {
    b <- numeric(nk)
    uniform <- c0
  }
  amplitude <- matrix(0, nrow = length(grid), ncol = nk)
  amplitude[1L, ] <- b
  inherited <- numeric(length(grid))
  inherited[1L] <- uniform
  step <- diff(grid)
  mid <- grid[-1L] - step / 2
  eps <- history$denudation[interval_of(history, mid)]
  row <- if (nrow(sc) > 1L) pmax(findInterval(total - mid, sc$time), 1L) else
    rep(1L, length(step))
  for (s in seq_along(step)) {
    f <- c(spallation = sc$spallation[row[s]], muons = sc$muons[row[s]],
           none = 1)[terms$scaled_by]
    a <- lambda + eps[s] / terms$length
    b <- b * exp(-a * step[s]) + f * terms$amplitude * phi(a, step[s])
    amplitude[s + 1L, ] <- b
    inherited[s + 1L] <- inherited[s] * exp(-lambda * step[s])
  }

  keep <- match(out_time, grid)
  nt <- length(keep)
  nz <- length(depth)
  out <- data.frame(time = rep(out_time, each = nz),
                    depth = rep(depth, times = nt),
                    spallation = 0, muon_stop = 0, muon_fast = 0,
                    inherited = rep(inherited[keep], each = nz))
  shape <- exp(-outer(depth, terms$length, "/"))      # nz x nk
  for (pw in c("spallation", "muon_stop", "muon_fast")) {
    k <- terms$pathway == pw
    if (!any(k)) next
    v <- shape[, k, drop = FALSE] %*% t(amplitude[keep, k, drop = FALSE])
    out[[pw]] <- as.vector(v)                          # depth fastest
  }

  # tabulated muons: along the path of the particle at each (depth, time)
  if (!is.null(profile$table)) {
    tab <- profile
    tab$terms <- terms[0L, , drop = FALSE]
    for (i in seq_len(nrow(out))) {
      v <- tabulated_at(tab, history, out$depth[i], out$time[i],
                        steady = is.null(c0))
      out$muon_stop[i] <- out$muon_stop[i] + v[["muon_stop"]]
      out$muon_fast[i] <- out$muon_fast[i] + v[["muon_fast"]]
    }
  }

  out$concentration <- out$spallation + out$muon_stop + out$muon_fast +
    out$inherited
  out
}

#' Concentration from the tabulated part of a profile at (depth, time)
#'
#' Sum of path integrals over the intervals crossed by the particle found
#' at `depth` at model time `t`, plus the steady-state tail before the
#' history when `steady` is TRUE.
#' @noRd
tabulated_at <- function(tab, history, depth, t, steady) {
  bounds <- history_bounds(history)
  total <- bounds[length(bounds)]
  rem_t <- remaining_denudation(history, t)
  out <- c(spallation = 0, muon_stop = 0, muon_fast = 0)
  for (i in which(bounds[-length(bounds)] < t)) {
    e_i <- min(bounds[i + 1L], t)
    eps <- history$denudation[i]
    # depth at look-back r is z1 + eps r within interval i
    z1 <- depth + remaining_denudation(history, e_i) - rem_t -
      eps * (t - e_i)
    out <- out + path_integral(tab, z1 = z1, eps = eps, tau0 = total - t,
                               r0 = t - e_i, r1 = t - bounds[i])
  }
  if (steady) {
    eps <- history$denudation[1L]
    z1 <- depth + remaining_denudation(history, 0) - rem_t - eps * t
    out <- out + path_integral(tab, z1 = z1, eps = eps, tau0 = total - t,
                               r0 = t, r1 = Inf)
  }
  out
}
