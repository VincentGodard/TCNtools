p <- 800
profile_of <- function(nuclide, scaling = "St", muons = "balco2017_1a") {
  prm <- tcn_params(nuclide, scaling = scaling)
  s <- if (scaling == "St") {
    scaling_factor(45, 6, p, params = prm)
  } else {
    # up to 5 Ma: older than the second age of the two-age tests
    scaling_factor(45, 6, p, time = c(seq(0, 1e6, by = 5e3), 5e6),
                   params = prm, geomag_model = "lifton2014")
  }
  prod_profile(prm, s, muon_model = muons, pressure = p)
}
be_exp <- profile_of("Be10", muons = "exponential")
be_1a <- profile_of("Be10")
# concentration after an exposure, from the exported forward model
forward <- function(age, prof, denudation = 0, inheritance = 0, depth = 0) {
  vapply(age, function(t) {
    h <- data.frame(duration = t, denudation = denudation)
    conc_eulerian(h, prof, depth = depth, initial = inheritance,
                  time = t)$concentration
  }, numeric(1))
}

test_that("round trip with conc_eulerian()", {
  for (nuc in c("Be10", "Al26", "C14", "Ne21", "Cl36")) {
    ages <- if (nuc == "C14") c(50, 2e3, 1.5e4) else c(50, 1e4, 3e5)
    for (scaling in c("St", "Lm")) {
      for (muons in c("exponential", "balco2017_1a")) {
        prof <- profile_of(nuc, scaling, muons)
        for (z in c(0, 300)) {
          conc <- forward(ages, prof, denudation = 1e-4, depth = z)
          out <- solve_exposure(conc, prof, denudation = 1e-4, depth = z)
          expect_equal(out$age, ages, tolerance = 1e-8,
                       label = paste(nuc, scaling, muons, z))
          expect_true(all(out$status == "ok"))
          expect_true(all(is.na(out$age_2)))
        }
      }
    }
  }
})

test_that("one exponential term gives the classical formula", {
  prof <- be_exp
  prof$terms <- prof$terms[1, ]
  p0 <- prof$terms$amplitude * prof$scaling_factors$spallation
  a <- prof$lambda + 1e-4 / prof$terms$length
  conc <- c(1e4, 1e6, 5e6)
  expect_equal(solve_exposure(conc, prof, denudation = 1e-4)$age,
               -log(1 - a * conc / p0) / a, tolerance = 1e-9)
})

test_that("the peak is the maximum of the forward model", {
  peak <- exposure_peak(be_1a, 0, 2.65e-3, 1e5)
  expect_length(peak, 1)
  num <- optimize(function(t) forward(t, be_1a, 2.65e-3, 1e5), c(1e3, 5e6),
                  maximum = TRUE, tol = 1)$maximum
  expect_equal(peak, num, tolerance = 1e-3)
  expect_length(exposure_peak(be_1a, 0, 2.65e-3, 0), 0)
  expect_length(exposure_peak(be_1a, 0, 0, 1e5), 0)
  expect_length(exposure_peak(profile_of("Ne21"), 0, 2.65e-3, 1e5), 0)
})

test_that("two ages are returned, both explain the concentration", {
  for (prof in list(be_1a, profile_of("Be10", "Lm"))) {
    peak <- exposure_peak(prof, 0, 2.65e-3, 1e5)
    long <- forward(1e8, prof, 2.65e-3, 1e5)
    target <- (forward(peak[1], prof, 2.65e-3, 1e5) + long) / 2
    out <- solve_exposure(target, prof, denudation = 2.65e-3,
                          inheritance = 1e5)
    expect_equal(out$status, "two_solutions")
    expect_lt(out$age, out$age_2)
    expect_equal(forward(c(out$age, out$age_2), prof, 2.65e-3, 1e5),
                 rep(target, 2), tolerance = 1e-9)
  }
})

test_that("concentrations at or below the inheritance", {
  # inheritance above the long-term limit: one age on the falling side
  low <- 0.05
  limit <- forward(1e8, be_1a, low)
  target <- 2 * limit
  out <- solve_exposure(target, be_1a, denudation = low,
                        inheritance = 1e9)
  expect_equal(out$status, "ok")
  expect_equal(forward(out$age, be_1a, low, 1e9), target, tolerance = 1e-8)

  out <- solve_exposure(c(9e4, 1e5), be_1a, denudation = 2.65e-3,
                        inheritance = 1e5)
  expect_equal(out$status, c("below_inheritance", "ok"))
  expect_equal(out$age, c(NA, 0))
})

test_that("concentrations that cannot be reached are saturated", {
  top <- conc_steady_state(0, 0, be_1a)$concentration
  out <- solve_exposure(c(1e5, 1.01 * top), be_1a)
  expect_equal(out$status, c("ok", "saturated"))
  # stable nuclide: a limit only with denudation
  ne <- profile_of("Ne21")
  expect_equal(solve_exposure(1e12, ne)$status, "ok")
  expect_equal(solve_exposure(1e12, ne, denudation = 1e-3)$status,
               "saturated")
})

test_that("slope is the derivative of the forward model", {
  for (prof in list(be_1a, profile_of("Be10", "Lm"))) {
    t <- 12500
    num <- (forward(t + 1, prof, 1e-3, 1e5) -
              forward(t - 1, prof, 1e-3, 1e5)) / 2
    expect_equal(exposure_slope(prof, 0, 1e-3, 1e5, t), num,
                 tolerance = 1e-5)
  }
})

test_that("linear and Monte Carlo uncertainties agree for small errors", {
  conc <- c(1e5, 1e6)
  lin <- solve_exposure(conc, be_exp, sd = 0.02 * conc, denudation = 1e-4,
                        inheritance = 1e4)
  expect_equal(lin$sd_internal, 0.02 * conc /
                 exposure_slope(be_exp, 0, 1e-4, 1e4, lin$age))
  set.seed(42)
  mc <- solve_exposure(conc, be_exp, sd = 0.02 * conc, denudation = 1e-4,
                       inheritance = 1e4, uncertainty = "monte_carlo",
                       n = 40000)
  expect_equal((mc$upper_internal - mc$lower_internal) / 2, lin$sd_internal,
               tolerance = 0.02)
  expect_equal((mc$upper_external - mc$lower_external) / 2, lin$sd_external,
               tolerance = 0.03)
})

test_that("Monte Carlo stays on the side of the maximum of the solution", {
  set.seed(1)
  expect_warning(
    out <- solve_exposure(6.5e5, be_exp, sd = 1e4, denudation = 5e-3,
                          inheritance = 1e5, uncertainty = "monte_carlo",
                          n = 1000, keep_draws = TRUE), "without solution")
  peak <- exposure_peak(be_exp, 0, 5e-3, 1e5)
  expect_equal(out$n_failed, sum(is.na(out$draws_external[[1]])))
  expect_lt(max(out$draws_internal[[1]], na.rm = TRUE), 1.05 * peak)

  # solution on the falling side
  out <- solve_exposure(1e8, be_exp, sd = 1e6, denudation = 5e-3,
                        inheritance = 2e8, uncertainty = "monte_carlo",
                        n = 1000)
  lin <- solve_exposure(1e8, be_exp, sd = 1e6, denudation = 5e-3,
                        inheritance = 2e8)
  expect_equal(out$n_failed, 0L)
  expect_equal((out$upper_external - out$lower_external) / 2,
               lin$sd_external, tolerance = 0.1)
})

test_that("ages beyond the table of scaling factors give a warning", {
  lm <- tcn_params("Be10", scaling = "Lm")
  profile_to <- function(last, params = lm) {
    s <- scaling_factor(20, 6, p, time = seq(0, last, by = 1000),
                        params = params, geomag_model = "lifton2014")
    prod_profile(params, s, muon_model = "exponential")
  }
  conc <- c(1e5, 2e6)
  expect_warning(short <- solve_exposure(conc, profile_to(2e4)),
                 "sample(s) 2", fixed = TRUE)
  expect_no_warning(full <- solve_exposure(conc, profile_to(1e6)))
  # the last factors are used beyond the table: 9% too young here
  expect_equal(short$age[1], full$age[1])
  expect_equal(short$age[2] / full$age[2], 0.91, tolerance = 0.01)
  # the St factors do not vary: the length of the table does not matter
  st <- tcn_params("Be10", scaling = "St")
  expect_no_warning(solve_exposure(conc, profile_to(2e4, st)))
})

test_that("many draws without solution give a warning", {
  peak <- exposure_peak(be_exp, 0, 5e-3, 1e5)
  top <- forward(peak, be_exp, 5e-3, 1e5)
  mc <- function(conc) {
    solve_exposure(conc, be_exp, sd = 0.02 * conc, denudation = 5e-3,
                   inheritance = 1e5, uncertainty = "monte_carlo", n = 1000)
  }
  set.seed(1)
  # just below the maximum, about half of the draws have no solution and
  # the interval may leave the age out
  expect_warning(out <- mc(c(2e5, 0.999 * top)),
                 "sample\\(s\\) 2 \\([45][0-9]%\\)")
  expect_gt(out$n_failed[2], 400)
  expect_no_warning(mc(2e5))
})

test_that("output and invalid arguments", {
  out <- solve_exposure(c(1e5, 2e5), be_exp, sd = 1e3)
  expect_named(out, c("concentration", "sd", "denudation", "inheritance",
                      "depth", "thickness", "shielding", "age", "age_2",
                      "sd_internal", "sd_external", "status"))
  expect_error(solve_exposure(1e5, be_exp, denudation = -1), "denudation")
  expect_error(solve_exposure(1e5, be_exp, inheritance = -1), "inheritance")
})
