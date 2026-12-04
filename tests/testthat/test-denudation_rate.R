test_that("velocities convert to mass fluxes with the density", {
  expect_equal(denudation_rate(1, 2.65), 2.65e-4)
  expect_equal(denudation_rate(1, 2.65, from = "mm/ka"), 2.65e-4)
  expect_equal(denudation_rate(1, 2, from = "cm/yr"), 2)
  expect_equal(denudation_rate(1, 2, from = "mm/yr"), 0.2)
  expect_equal(denudation_rate(c(10, 100), c(2, 2.5)), c(2e-3, 2.5e-2))
})

test_that("conversions round-trip", {
  x <- c(0, 0.5, 20, 1e3)
  for (u in c("m/Ma", "mm/ka", "cm/yr", "mm/yr")) {
    flux <- denudation_rate(x, 2.7, from = u)
    expect_equal(denudation_rate(flux, 2.7, from = "g/cm2/yr", to = u), x)
  }
})

test_that("velocity to velocity needs no density", {
  expect_equal(denudation_rate(0.1, from = "mm/yr", to = "m/Ma"), 100)
  expect_equal(denudation_rate(5, from = "m/Ma", to = "mm/ka"), 5)
  expect_equal(denudation_rate(3, from = "g/cm2/yr", to = "g/cm2/yr"), 3)
})

test_that("arguments are validated", {
  expect_error(denudation_rate(1), "density")
  expect_error(denudation_rate(1, 0), "density")
  expect_error(denudation_rate(-1, 2), "x")
  expect_error(denudation_rate(1, 2, from = "m/My"))
  expect_error(denudation_rate(1:3, c(2, 3)), "length 1 or 3")
})
