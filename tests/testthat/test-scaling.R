read_fixture <- function(name) {
  utils::read.csv(test_path("fixtures", name), comment.char = "#")
}

# scaling_st -------------------------------------------------------------

test_that("scaling_st matches CRONUScalc stone2000.m", {
  ref <- read_fixture("cronuscalc_st.csv")
  s <- scaling_st(ref$latitude, ref$pressure)
  expect_equal(s$spallation, ref$spallation, tolerance = 1e-10)
  expect_equal(s$muons, ref$muons, tolerance = 1e-10)
})

test_that("scaling_st has the expected limits", {
  # Muons: 1 at sea level above 50 degrees
  expect_equal(scaling_st(c(50, 70, -90), 1013.25)$muons, c(1, 1, 1))
  # Above 60 degrees and symmetric about the equator
  expect_equal(scaling_st(c(60, 75, -60, 90), 800)$spallation,
               rep(scaling_st(60, 800)$spallation, 4))
  # Sea level, high latitude: about 1 (polynomial fit)
  expect_equal(scaling_st(60, 1013.25)$spallation, 1, tolerance = 0.005)
  # Increases with latitude and with elevation
  expect_true(all(diff(scaling_st(seq(0, 60, by = 5), 900)$spallation) > 0))
  expect_true(all(diff(scaling_st(30, seq(1013, 500, by = -50))$spallation)
                  > 0))
})

test_that("scaling_st recycles and validates its arguments", {
  expect_equal(nrow(scaling_st(c(10, 20, 30), 900)), 3L)
  expect_equal(nrow(scaling_st(10, c(900, 800))), 2L)
  expect_error(scaling_st(c(10, 20), c(900, 800, 700)), "length 1 or 3")
  expect_error(scaling_st(95, 900), "between -90 and 90")
  expect_error(scaling_st(45, 0), "> 0")
  expect_error(scaling_st(45, NA_real_), "finite")
})

test_that("a pressure that cannot be in hPa is rejected", {
  # 800 hPa given in Pa used to return a factor of -2.8e7
  expect_error(scaling_st(45, 80000), "hPa")
  expect_error(scaling_lm(80000, 5, 45), "hPa")
  expect_error(scaling_st(45, c(900, 1200)), "1100")
  # below sea level (Dead Sea shore, about -430 m) is accepted
  p <- atm_pressure(-430, model = "stone2000")
  expect_gt(p, 1013.25)
  expect_gt(scaling_st(31, p)$spallation, 0)
})

# scaling_lm -------------------------------------------------------------

test_that("scaling_lm matches CRONUScalc stone2000Rcsp.m", {
  ref <- read_fixture("cronuscalc_lm.csv")
  s <- scaling_lm(ref$pressure, ref$rigidity, latitude = 0)
  expect_equal(s$spallation, ref$spallation, tolerance = 1e-10)
})

test_that("scaling_lm equals scaling_st at the index rigidities", {
  lat <- c(0, 10, 20, 30, 40, 50, 60)
  rc <- 14.9 * cos(lat * pi / 180)^4
  for (p in c(1013.25, 750, 500)) {
    expect_equal(scaling_lm(p, rc, lat), scaling_st(lat, p),
                 tolerance = 1e-12)
  }
})

test_that("scaling_lm is flat below 0.93 GV and decreasing above", {
  low <- scaling_lm(800, c(0, 0.5, 14.9 * cos(pi / 3)^4), 0)$spallation
  expect_equal(low, rep(low[1], 3))
  s <- scaling_lm(800, seq(1, 21, by = 0.5), 0)$spallation
  expect_true(all(diff(s) < 0))
})

test_that("scaling_lm muons depend on geographic latitude only", {
  expect_equal(scaling_lm(800, c(2, 15), 45)$muons,
               rep(scaling_st(45, 800)$muons, 2))
})

test_that("scaling_lm recycles and validates its arguments", {
  expect_equal(nrow(scaling_lm(c(900, 800), 5, 10)), 2L)
  expect_error(scaling_lm(900, 21.5, 0), "between 0 and 21")
  expect_error(scaling_lm(900, -1, 0), "between 0 and 21")
  expect_error(scaling_lm(c(900, 800), c(1, 2, 3), 0), "length 1 or 3")
  expect_error(scaling_lm(900, 5, 91), "between -90 and 90")
})

# scaling_factor ---------------------------------------------------------

test_that("scaling_factor Lm matches CRONUScalc get_tdsf.m SF_Lm", {
  ref <- read_fixture("cronuscalc_lm_tdsf.csv")
  p <- tcn_params("Be10", scaling = "Lm")
  for (site in split(ref, ref$latitude)) {
    s <- scaling_factor(site$latitude[1], site$longitude[1],
                        site$pressure[1], time = site$time, params = p,
                        geomag_model = "lifton2014")
    expect_equal(s$spallation, site$spallation, tolerance = 1e-10)
  }
})

test_that("scaling_factor St dispatches to scaling_st", {
  p <- tcn_params("Al26", scaling = "St")
  s <- scaling_factor(c(10, 45), c(0, 100), c(1000, 700), time = 5000,
                      params = p)
  expect_named(s, c("time", "rigidity", "spallation", "muons"))
  expect_true(all(is.na(s$rigidity)))
  expect_equal(s[c("spallation", "muons")],
               scaling_st(c(10, 45), c(1000, 700)))
})

test_that("scaling_factor Lm chains the geomagnetic functions", {
  p <- tcn_params("Be10", scaling = "Lm")
  t <- c(0, 3000, 12000, 1e6)
  s <- scaling_factor(-33.9, 18.4, 900, time = t, params = p,
                      geomag_model = "lifton2014")
  h <- geomag_history(t, model = "lifton2014")
  rc <- cutoff_rigidity(-33.9, 18.4, h$moment_ratio, h$pole_latitude,
                        h$pole_longitude, model = "elsasser")
  expect_equal(s$rigidity, rc)
  expect_equal(s[c("spallation", "muons")], scaling_lm(900, rc, -33.9))
  expect_equal(s$time, t)
})

test_that("scaling_factor requires geomag_model for Lm only", {
  lm <- tcn_params("Be10", scaling = "Lm")
  expect_error(scaling_factor(45, 5, 900, params = lm), "`geomag_model`")
  expect_error(scaling_factor(45, 5, 900, params = lm,
                              geomag_model = "korte2005"), "lifton2014")
  st <- tcn_params("Be10", scaling = "St")
  expect_equal(scaling_factor(45, 5, 900, params = st),
               scaling_factor(45, 5, 900, params = st,
                              geomag_model = "lifton2014"))
})

test_that("scaling_factor validates its arguments", {
  p <- tcn_params("Be10", scaling = "St")
  expect_error(scaling_factor(45, 5, 900), "tcn_params")
  expect_error(scaling_factor(45, 5, 900, params = list(scaling = "St")),
               "tcn_params")
  expect_error(scaling_factor(45, 5, 900,
                              params = tcn_params("Be10", scaling = "Sf")),
               "not available before v1.1")
  expect_error(scaling_factor(45, 5, 900,
                              params = tcn_params("Be10", scaling = "Sa")),
               "not available before v1.1")
  expect_error(scaling_factor(45, 5, 900, time = -1, params = p), ">= 0")
  expect_error(scaling_factor(c(1, 2), 5, c(900, 800, 700), params = p),
               "length 1 or 3")
})
