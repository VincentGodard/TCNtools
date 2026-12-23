test_that("spallation is the scaled rate attenuated over 160 g/cm2", {
  be <- tcn_params("Be10", scaling = "St")
  out <- prod_spallation(c(0, 160, 320), be, scaling_factors = 2.5)
  expect_equal(out$spallation, 2.5 * 4.01 * exp(-c(0, 1, 2)))
  expect_equal(out$depth, c(0, 160, 320))
})

test_that("spallation follows the scheme and attenuation overrides", {
  sa <- tcn_params("Al26", scaling = "Sa", attenuation_spallation = 150)
  expect_equal(prod_spallation(150, sa, scaling_factors = 1)$spallation,
               28.54 * exp(-1))
})

test_that("spallation arguments are validated", {
  be <- tcn_params("Be10", scaling = "St")
  expect_error(prod_spallation(0, be), "scaling")
  expect_error(prod_spallation(0, be, scaling_factors = c(1, 2)), "scaling")
  expect_error(prod_spallation(-1, be, scaling_factors = 1), ">= 0")
  expect_error(prod_spallation(0, be, scaling_factors = -1), ">= 0")
  expect_error(prod_spallation(0, list(), scaling_factors = 1), "tcn_params")
})
