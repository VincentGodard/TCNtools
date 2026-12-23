p <- 800
nuclides <- c("Be10", "Al26", "C14", "Ne21", "Cl36")
profile_of <- function(nuclide, scaling = "St", muons = "balco2017_1a") {
  prm <- tcn_params(nuclide, scaling = scaling)
  s <- if (scaling == "St") {
    scaling_factor(45, 6, p, params = prm)
  } else {
    scaling_factor(45, 6, p, time = seq(0, 1e6, by = 5e3), params = prm,
                   geomag_model = "lifton2014")
  }
  prod_profile(prm, s, muon_model = muons, pressure = p)
}
be_exp <- profile_of("Be10", muons = "exponential")
be_1a <- profile_of("Be10")

test_that("round trip with conc_steady_state()", {
  rates <- c(1e-5, 1e-3, 0.1, 5)
  for (nuc in nuclides) {
    for (scaling in c("St", "Lm")) {
      for (muons in c("exponential", "balco2017_1a")) {
        prof <- profile_of(nuc, scaling, muons)
        for (z in c(0, 300)) {
          conc <- conc_steady_state(z, rates, prof)$concentration
          out <- solve_denudation(conc, prof, depth = z)
          expect_equal(out$denudation, rates, tolerance = 1e-8,
                       label = paste(nuc, scaling, muons, z))
          expect_true(all(out$status == "ok"))
        }
      }
    }
  }
})

test_that("one exponential term gives the classical formula", {
  prof <- be_exp
  prof$terms <- prof$terms[1, ]
  p0 <- prof$terms$amplitude * prof$scaling_factors$spallation
  conc <- c(1e4, 1e6, 1e7)
  expect_equal(solve_denudation(conc, prof)$denudation,
               prof$terms$length * (p0 / conc - prof$lambda),
               tolerance = 1e-9)
})

test_that("saturation gives NA and a status, others are solved", {
  top <- conc_steady_state(0, 0, be_1a)$concentration
  out <- solve_denudation(c(1e5, top, 1.01 * top), be_1a)
  expect_equal(out$status, c("ok", "ok", "saturated"))
  expect_equal(is.na(out$denudation), c(FALSE, FALSE, TRUE))
  expect_equal(out$denudation[2], 0)
  # stable nuclide: always a solution
  expect_equal(solve_denudation(1e12, profile_of("Ne21"))$status, "ok")
})

test_that("thickness is the mean concentration over the sample", {
  thick <- 20
  rate <- 2e-3
  for (prof in list(be_exp, be_1a)) {
    mean_conc <- integrate(function(z) {
      conc_steady_state(z, rate, prof)$concentration
    }, 0, thick, rel.tol = 1e-10)$value / thick
    expect_equal(solve_denudation(mean_conc, prof, thickness = thick)$denudation,
                 rate, tolerance = 1e-4)
  }
  # exact for exponential terms
  seen <- sample_profile(be_exp, thickness = thick)
  expect_equal(
    predict(seen, depth = 0)$total,
    integrate(function(z) predict(be_exp, depth = z)$total, 0, thick,
              rel.tol = 1e-12)$value / thick, tolerance = 1e-10)
})

test_that("shielding multiplies spallation only", {
  a <- predict(be_1a, depth = c(0, 100))
  b <- predict(sample_profile(be_1a, shielding = 0.8), depth = c(0, 100))
  expect_equal(b$spallation, 0.8 * a$spallation)
  expect_equal(b$muon_stop, a$muon_stop)
  expect_equal(b$muon_fast, a$muon_fast)
  expect_lt(solve_denudation(1e5, be_1a, shielding = 0.8)$denudation,
            solve_denudation(1e5, be_1a)$denudation)
})

test_that("linear uncertainties match the analytical derivatives", {
  prof <- be_exp
  prof$terms <- prof$terms[1, ]
  len <- prof$terms$length
  p0 <- prof$terms$amplitude * prof$scaling_factors$spallation
  out <- solve_denudation(1e6, prof, sd = 2e4)
  prm <- prof$params
  d_conc <- len * p0 / 1e6^2 * 2e4
  d_prod <- len * p0 / 1e6 * prm$production$sd[1] / prm$production$value[1]
  hl <- prm$nuclide$half_life
  d_decay <- len * prof$lambda * hl[["sd"]] / hl[["value"]]
  expect_equal(out$sd_internal, d_conc, tolerance = 1e-6)
  expect_equal(out$sd_external, sqrt(d_conc^2 + d_prod^2 + d_decay^2),
               tolerance = 1e-5)
})

test_that("Monte Carlo agrees with the linear method for small errors", {
  conc <- c(1e5, 1e6)
  lin <- solve_denudation(conc, be_exp, sd = 0.02 * conc)
  set.seed(42)
  mc <- solve_denudation(conc, be_exp, sd = 0.02 * conc,
                         uncertainty = "monte_carlo", n = 40000)
  expect_equal(mc$denudation, lin$denudation)
  expect_equal((mc$upper_internal - mc$lower_internal) / 2, lin$sd_internal,
               tolerance = 0.02)
  expect_equal((mc$upper_external - mc$lower_external) / 2, lin$sd_external,
               tolerance = 0.03)
  expect_equal(mc$n_failed, c(0L, 0L))
})

test_that("draws are read accurately on the curve", {
  set.seed(1)
  out <- solve_denudation(1e6, be_exp, sd = 5e4, uncertainty = "monte_carlo",
                          n = 100, keep_draws = TRUE)
  set.seed(1)
  rnorm(400)                     # common draws come first
  measured <- 1e6 + 5e4 * rnorm(100)
  expect_equal(out$draws_internal[[1]],
               solve_denudation(measured, be_exp)$denudation,
               tolerance = 1e-5)
})

test_that("draws without solution are counted and kept as NA", {
  top <- conc_steady_state(0, 0, be_exp)$concentration
  set.seed(1)
  expect_warning(
    out <- solve_denudation(c(0.97 * top, 2 * top), be_exp, sd = 0.05 * top,
                            uncertainty = "monte_carlo", n = 1000,
                            keep_draws = TRUE), "without solution")
  expect_gt(out$n_failed[1], 100)
  expect_equal(sum(is.na(out$draws_external[[1]])), out$n_failed[1])
  expect_length(out$draws_external[[1]], 1000)
  expect_true(is.na(out$n_failed[2]))
  expect_equal(out$status, c("ok", "saturated"))
})

test_that("production and half-life draws are shared by the samples", {
  set.seed(3)
  out <- solve_denudation(c(1e5, 1.2e5), be_exp, sd = c(1, 1),
                          uncertainty = "monte_carlo", n = 500,
                          keep_draws = TRUE)
  expect_gt(cor(out$draws_external[[1]], out$draws_external[[2]]), 0.999)
})

test_that("missing standard deviations and saturation are signalled", {
  expect_warning(solve_denudation(1e5, be_1a, sd = 1e3), "stopped muons")
  expect_warning(solve_denudation(1e4, profile_of("C14", muons = "exponential"),
                                  sd = 1e2), "C14 (spallation", fixed = TRUE)
  expect_no_warning(solve_denudation(1e5, be_exp, sd = 1e3))
  top <- conc_steady_state(0, 0, be_exp)$concentration
  expect_warning(solve_denudation(0.99 * top, be_exp, sd = 0.01 * top),
                 "monte_carlo")
})

test_that("output and vectorisation", {
  out <- solve_denudation(c(1e5, 2e5), list(be_exp, be_1a))
  expect_named(out, c("concentration", "depth", "thickness", "shielding",
                      "denudation", "status"))
  expect_equal(out$denudation,
               c(solve_denudation(1e5, be_exp)$denudation,
                 solve_denudation(2e5, be_1a)$denudation))
  expect_named(solve_denudation(1e5, be_exp, sd = 1e3),
               c("concentration", "sd", "depth", "thickness", "shielding",
                 "denudation", "sd_internal", "sd_external", "status"))
})

test_that("invalid arguments are rejected", {
  expect_error(solve_denudation(0, be_exp), "concentration")
  expect_error(solve_denudation(NA_real_, be_exp), "concentration")
  expect_error(solve_denudation(1e5, 1), "profile")
  expect_error(solve_denudation(1e5, be_exp, sd = -1), "sd")
  expect_error(solve_denudation(1e5, be_exp, shielding = 0), "shielding")
  expect_error(solve_denudation(1e5, be_exp, shielding = 1.1), "shielding")
  expect_error(solve_denudation(1:3, be_exp, depth = 1:2), "length")
  expect_error(solve_denudation(1:3, list(be_exp, be_1a)), "length")
  expect_error(solve_denudation(1e5, be_exp, uncertainty = "mcmc"))
  expect_error(solve_denudation(1e5, be_exp, n = 10), "`n`")
  old <- be_exp
  old$params <- NULL
  expect_error(solve_denudation(1e5, old, sd = 1e3), "prod_profile")
})
