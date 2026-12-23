test_that("velocities convert to mass fluxes with the density", {
  expect_equal(denudation_rate(1, 2.65), 2.65e-4)
  expect_equal(denudation_rate(1, 2.65, from = "mm/ka"), 2.65e-4)
  expect_equal(denudation_rate(1, 2, from = "cm/a"), 2)
  expect_equal(denudation_rate(1, 2, from = "mm/a"), 0.2)
  expect_equal(denudation_rate(c(10, 100), c(2, 2.5)), c(2e-3, 2.5e-2))
})

test_that("conversions round-trip", {
  x <- c(0, 0.5, 20, 1e3)
  for (u in c("m/Ma", "mm/ka", "cm/a", "mm/a")) {
    flux <- denudation_rate(x, 2.7, from = u)
    expect_equal(denudation_rate(flux, 2.7, from = "g/cm2/a", to = u), x)
  }
})

test_that("velocity to velocity needs no density", {
  expect_equal(denudation_rate(0.1, from = "mm/a", to = "m/Ma"), 100)
  expect_equal(denudation_rate(5, from = "m/Ma", to = "mm/ka"), 5)
  expect_equal(denudation_rate(3, from = "g/cm2/a", to = "g/cm2/a"), 3)
})

test_that("missing rates stay missing", {
  expect_equal(denudation_rate(c(5.3e-3, NA), 2.65, from = "g/cm2/a",
                               to = "m/Ma"), c(20, NA))
  expect_equal(denudation_rate(c(NA, 1), from = "mm/a", to = "m/Ma"),
               c(NA, 1000))
  expect_equal(denudation_rate(NA_real_, 2.65), NA_real_)
  expect_equal(denudation_rate(c(1, NA), from = "g/cm2/a", to = "g/cm2/a"),
               c(1, NA))
  expect_error(denudation_rate(c(1, Inf), 2.65), "`x`")
  expect_error(denudation_rate(NaN, 2.65), "`x`")
  expect_error(denudation_rate(numeric(0), 2.65), "`x`")
  expect_error(denudation_rate(1, NA_real_), "density")
  # rates of solve_denudation(), one sample being saturated
  be <- tcn_params("Be10", scaling = "St")
  prof <- prod_profile(be, data.frame(spallation = 1, muons = 1),
                       muon_model = "exponential")
  res <- solve_denudation(c(1e5, 1e9), prof, sd = 1e3)
  rate <- denudation_rate(res$denudation, density = 2.65, from = "g/cm2/a",
                          to = "m/Ma")
  expect_equal(is.na(rate), c(FALSE, TRUE))
})

test_that("arguments are validated", {
  expect_error(denudation_rate(1), "density")
  expect_error(denudation_rate(1, 0), "density")
  expect_error(denudation_rate(-1, 2), "x")
  expect_error(denudation_rate(1, 2, from = "m/My"))
  expect_error(denudation_rate(1:3, c(2, 3)), "length 1 or 3")
})
