be <- tcn_params("Be10", scaling = "St")

test_that("one half-life halves the concentration", {
  hl <- be$nuclide$half_life[["value"]]
  expect_equal(conc_decay(1e5, hl, be)$concentration, 5e4)
  expect_equal(conc_decay(1e5, 3 * hl, be)$concentration, 1.25e4)
  expect_equal(conc_decay(1e5, 0, be)$concentration, 1e5)
})

test_that("a production profile gives the same result as its parameters", {
  prof <- prod_profile(be, data.frame(spallation = 1, muons = 1),
                       muon_model = "exponential")
  expect_equal(conc_decay(c(1, 2), 1e6, prof), conc_decay(c(1, 2), 1e6, be))
})

test_that("a stable nuclide does not decay", {
  ne <- tcn_params("Ne21", scaling = "St")
  expect_equal(conc_decay(1e6, c(0, 1e9), ne)$concentration, c(1e6, 1e6))
})

test_that("decay matches burial in conc_eulerian at great depth", {
  prof <- prod_profile(be, data.frame(spallation = 1, muons = 1),
                       muon_model = "exponential")
  h <- data.frame(duration = 1e6, denudation = 0)
  deep <- conc_eulerian(h, prof, depth = 1e7, initial = 3e5, time = 1e6)
  expect_equal(deep$concentration, conc_decay(3e5, 1e6, be)$concentration)
})

test_that("arguments are validated and recycled", {
  out <- conc_decay(c(1, 2, 3), 1e5, be)
  expect_equal(nrow(out), 3)
  expect_named(out, c("initial", "time", "concentration"))
  expect_error(conc_decay(1, 1, "Be10"), "tcn_params")
  expect_error(conc_decay(-1, 1, be), "concentration")
  expect_error(conc_decay(1, -1, be), "time")
  expect_error(conc_decay(1:3, 1:2, be), "length 1 or 3")
})
