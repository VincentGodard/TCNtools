# Comparison with the online exposure age and erosion rate calculators v3
# (fixtures/cronus_v3_be10.R). The reference spallation production rate of
# the calculator is not reported: it is adjusted on the age of sample 2, and
# every other value is a prediction.
ref <- read.csv(test_path("fixtures", "cronus_v3_be10.csv"),
                comment.char = "#")

compare <- function(scaling) {
  times <- if (scaling == "St") 0 else
    c(seq(0, 14000, by = 100), seq(15000, 3e6, by = 1000))
  profiles <- function(rate) {
    be <- tcn_params("Be10", scaling = scaling, production_spallation = rate)
    lapply(ref$pressure, function(p) {
      s <- if (scaling == "St") {
        scaling_factor(45, 6, p, params = be)
      } else {
        scaling_factor(45, 6, p, time = times, params = be,
                       geomag_model = "lifton2014")
      }
      prod_profile(be, s, muon_model = "balco2017_1a", pressure = p)
    })
  }
  age_ref <- ref[[paste0("age_", scaling)]]
  first <- profiles(4)[[2]]
  rate <- uniroot(function(r) {
    first$terms$amplitude[1] <- r
    solve_exposure(ref$concentration[2], first)$age - age_ref[2]
  }, c(3, 5), tol = 1e-6)$root
  prof <- profiles(rate)
  ages <- suppressWarnings(
    solve_exposure(ref$concentration, prof, sd = ref$sd,
                   denudation = ref$denudation, thickness = ref$thickness,
                   shielding = ref$shielding))
  rates <- solve_denudation(ref$concentration, prof,
                            thickness = ref$thickness,
                            shielding = ref$shielding)
  list(age = ages$age / age_ref - 1,
       age_sd = ages$sd_internal / ref[[paste0("age_sd_", scaling)]] - 1,
       rate = rates$denudation / ref[[paste0("rate_", scaling)]] - 1)
}

test_that("St ages and rates agree with the online calculator", {
  d <- compare("St")
  expect_lt(max(abs(d$age)), 1e-3)
  expect_lt(max(abs(d$age_sd)), 5e-3)
  expect_lt(max(abs(d$rate)), 4e-3)
})

test_that("Lm ages and rates are close to the online calculator", {
  # both use a different geomagnetic history and cutoff rigidity
  d <- compare("Lm")
  expect_lt(max(abs(d$age)), 0.015)
  expect_lt(max(abs(d$rate)), 0.01)
})
