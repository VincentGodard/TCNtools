#' Path of a rock particle through a denudation history
#'
#' Depth of a rock particle brought towards the surface by a denudation
#' history, so that it reaches `depth` at the end of the history (the
#' sampling time). Geometry only: no concentration is computed. The
#' concentration models [conc_lagrangian()] and [conc_eulerian()] use the
#' same convention.
#'
#' **Denudation history.** `history` is a data frame with one row per
#' interval of constant denudation, in chronological order (oldest first),
#' and columns `duration` (a) and `denudation` (g/cm2/a). Time is model
#' time: 0 at the start of the history, increasing up to the total
#' duration, which is the sampling time. When the production profile has
#' time-dependent scaling factors, the end of the history is time 0 of
#' [scaling_factor()] (years before 2010), so that model time \eqn{t}
#' corresponds to \eqn{T - t}{T - t} years before 2010, with \eqn{T} the
#' total duration.
#'
#' The depth of the particle at model time \eqn{t} is
#' \deqn{z(t) = z_{end} + \int_t^T \varepsilon(s)\, ds}{z(t) = z_end + integral from t to T of e(s) ds}
#' which is piecewise linear in time.
#'
#' @param history Data frame of the denudation history: columns `duration`
#'   (a, > 0) and `denudation` (g/cm2/a, 0 or more), oldest interval
#'   first.
#' @param depth Numeric scalar. Mass depth of the particle at the end of
#'   the history (g/cm2), 0 (default) for a surface sample.
#' @param time Numeric vector. Model times (a, between 0 and the total
#'   duration) at which the depth is returned. `NULL` (default) for the
#'   bounds of the intervals.
#'
#' @return Data frame with columns `time` (model time, a) and `depth`
#'   (g/cm2). Times are in increasing order, without duplicates, whatever
#'   their order in `time`.
#'
#' @section Vectorisation:
#' One history and one final depth per call. `time` may have any length.
#'
#' @seealso [conc_lagrangian()], [conc_eulerian()].
#'
#' @examples
#' # 1 Ma at 20 m/Ma then 100 ka at 100 m/Ma (density 2.65 g/cm3)
#' history <- data.frame(duration = c(1e6, 1e5),
#'                       denudation = c(20, 100) * 1e-4 * 2.65)
#' particle_path(history)
#' particle_path(history, depth = 100, time = seq(0, 1.1e6, by = 1e5))
#' @export
particle_path <- function(history, depth = 0, time = NULL) {
  history <- check_history(history)
  check_final_depth(depth)
  time <- output_times(history, time)
  data.frame(time = time, depth = path_depth(history, depth, time))
}

# Internal helpers ------------------------------------------------------------

#' Check and normalise a denudation history
#' @noRd
check_history <- function(history) {
  if (!is.data.frame(history) ||
      !all(c("duration", "denudation") %in% names(history)) ||
      nrow(history) == 0L) {
    stop("`history` must be a data frame with columns `duration` (a) and ",
         "`denudation` (g/cm2/a), one row per interval.", call. = FALSE)
  }
  check_finite_numeric(history$duration, "history$duration")
  check_finite_numeric(history$denudation, "history$denudation")
  if (any(history$duration <= 0)) {
    stop("`history$duration` must be > 0 (a).", call. = FALSE)
  }
  if (any(history$denudation < 0)) {
    stop("`history$denudation` must be >= 0 (g/cm2/a).", call. = FALSE)
  }
  data.frame(duration = history$duration, denudation = history$denudation)
}

#' Check the final depth of a particle
#' @noRd
check_final_depth <- function(depth) {
  check_finite_numeric(depth, "depth")
  if (length(depth) != 1L || depth < 0) {
    stop("`depth` must be one value >= 0 (g/cm2).", call. = FALSE)
  }
  invisible(depth)
}

#' Check the initial concentration argument
#' @return `NULL` for "steady_state", otherwise the number.
#' @noRd
check_initial <- function(initial) {
  if (identical(initial, "steady_state")) {
    return(NULL)
  }
  if (!is.numeric(initial) || length(initial) != 1L || !is.finite(initial) ||
      initial < 0) {
    stop("`initial` must be \"steady_state\" or one concentration >= 0 ",
         "(at/g).", call. = FALSE)
  }
  initial
}

#' Bounds of the intervals of a history (model time)
#' @noRd
history_bounds <- function(history) c(0, cumsum(history$duration))

#' Output times: interval bounds by default, else checked and sorted
#'
#' The total duration is a sum: a time equal to it as typed by the user may
#' exceed it by a rounding error, and is then set to it.
#' @noRd
output_times <- function(history, time) {
  bounds <- history_bounds(history)
  if (is.null(time)) {
    return(bounds)
  }
  check_finite_numeric(time, "time")
  total <- bounds[length(bounds)]
  if (any(time < 0 | time > total * (1 + 1e-9))) {
    stop("`time` must be between 0 and the total duration of `history` (",
         format(total), " a).", call. = FALSE)
  }
  sort(unique(pmin(time, total)))
}

#' Remaining denudation (g/cm2) from model time t to the end of the history
#' @noRd
remaining_denudation <- function(history, t) {
  bounds <- history_bounds(history)
  n <- nrow(history)
  # remaining denudation at the end of each interval
  after <- c(rev(cumsum(rev(history$denudation * history$duration)))[-1L], 0)
  i <- findInterval(t, bounds, rightmost.closed = TRUE, all.inside = TRUE)
  after[i] + history$denudation[i] * (bounds[i + 1L] - t)
}

#' Depth of the particle at model times t
#' @noRd
path_depth <- function(history, depth, t) {
  depth + remaining_denudation(history, t)
}

#' Index of the history interval containing each model time (by midpoints)
#' @noRd
interval_of <- function(history, t) {
  findInterval(t, history_bounds(history), rightmost.closed = TRUE,
               all.inside = TRUE)
}
