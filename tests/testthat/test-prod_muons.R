read_fixture <- function(name) {
  utils::read.csv(test_path("fixtures", name), comment.char = "#")
}

ref <- read_fixture("balco2017_model1a.csv")

# The reference code practically drops the flux at 2e5 g/cm2 (its
# coefficient is overwritten by the loop index, here 17 = number of depths),
# so the integration is compared with bottom_flux = FALSE.
test_that("model 1A fluxes match the Balco (2017) code", {
  for (p in unique(ref$pressure)) {
    r <- ref[ref$nuclide == "Be10" & ref$pressure == p, ]
    m <- muon_model1a_flux(r$depth, p, bottom_flux = FALSE)
    # the reference code integrates with a relative tolerance of about 1e-4
    expect_equal(m$phi, r$phi, tolerance = 1e-4, info = paste("phi", p))
    expect_equal(m$R, r$R, tolerance = 1e-4, info = paste("R", p))
    expect_equal(m$Ebar, r$Ebar, tolerance = 1e-9, info = paste("Ebar", p))
  }
})

test_that("the flux difference with the reference code is its dropped constant", {
  r <- ref[ref$nuclide == "Be10" & ref$pressure == 1013.25, ]
  m <- muon_model1a_flux(r$depth, 1013.25)
  b <- 75 * 100^1.66
  f200 <- function(a) {
    a / ((2e5 + 21000) * ((2e5 + 1000)^1.66 + b)) * exp(-5.5e-6 * 2e5)
  }
  n <- 3.21 - 0.297 * log(r$depth / 100 + 42) + 1.21e-5 * r$depth
  dropped <- (f200(258.5 * 100^2.66) - f200(nrow(r))) * 2 * pi / (n + 1) *
    60 * 60 * 24 * 365
  expect_equal(m$phi - r$phi, dropped, tolerance = 1e-3)
})

test_that("model 1A production matches the Balco (2017) code for all nuclides", {
  flux <- muon_model1a_flux
  local_mocked_bindings(muon_model1a_flux = function(depth, pressure) {
    flux(depth, pressure, bottom_flux = FALSE)
  })
  for (n in unique(ref$nuclide)) {
    params <- tcn_params(n, scaling = "St")
    for (p in unique(ref$pressure)) {
      r <- ref[ref$nuclide == n & ref$pressure == p, ]
      out <- prod_muons(r$depth, params, model = "balco2017_1a", pressure = p)
      expect_equal(out$muon_stop, r$P_neg, tolerance = 1e-4,
                   info = paste(n, p, "stop"))
      expect_equal(out$muon_fast, r$P_fast, tolerance = 1e-4,
                   info = paste(n, p, "fast"))
    }
  }
})

test_that("alpha = 0.75 reproduces P_mu_total.m with its own fitted pair", {
  flux <- muon_model1a_flux
  local_mocked_bindings(muon_model1a_flux = function(depth, pressure) {
    flux(depth, pressure, bottom_flux = FALSE)
  })
  r75 <- read_fixture("balco2017_model1a_alpha075.csv")
  params <- tcn_params("Be10", scaling = "St", alpha_muon_fast = 0.75,
                       sigma0_muon_fast = 0.739, f_star_muon_stop = 0.00157)
  for (p in unique(r75$pressure)) {
    r <- r75[r75$pressure == p, ]
    out <- prod_muons(r$depth, params, model = "balco2017_1a", pressure = p)
    expect_equal(out$muon_stop, r$P_neg, tolerance = 1e-4)
    expect_equal(out$muon_fast, r$P_fast, tolerance = 1e-4)
  }
})

test_that("model 1A is consistent between depth vectors and in depth order", {
  be <- tcn_params("Be10", scaling = "St")
  z <- c(5000, 0, 100, 100, 20000)
  all <- prod_muons(z, be, model = "balco2017_1a", pressure = 800)
  one <- do.call(rbind, lapply(z, prod_muons, params = be,
                               model = "balco2017_1a", pressure = 800))
  expect_equal(all, one, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(all$depth, z)
  expect_true(all(diff(prod_muons(c(0, 10, 100, 1e3, 1e4, 1e5), be,
                                  "balco2017_1a", pressure = 1013.25)$muon_fast) < 0))
})

test_that("stopping rate is minus the derivative of the vertical flux", {
  z <- c(10, 500, 5000, 50000)
  h <- 1e-3 * z
  num <- -(muon_flux_vertical_slhl(z + h) - muon_flux_vertical_slhl(z - h)) /
    (2 * h)
  # the published stopping rate rounds its constants (5.401e7, 1.567e5):
  # relative differences of 1e-5 to 3e-5
  expect_equal(muon_stopping_vertical_slhl(z), num, tolerance = 5e-5)
})

test_that("nuclides without a pathway give zero for it", {
  c14 <- prod_muons(c(0, 1000), tcn_params("C14", scaling = "St"),
                    model = "balco2017_1a", pressure = 1013.25)
  ne <- prod_muons(c(0, 1000), tcn_params("Ne21", scaling = "St"),
                   model = "balco2017_1a", pressure = 1013.25)
  expect_equal(c14$muon_fast, c(0, 0))
  expect_equal(ne$muon_stop, c(0, 0))
  expect_true(all(c14$muon_stop > 0) && all(ne$muon_fast > 0))
})

test_that("exponential model scales the sea-level rates and attenuates them", {
  be <- tcn_params("Be10", scaling = "St")
  out <- prod_muons(c(0, 1500, 4320), be, model = "exponential",
                    scaling_factors = 2)
  expect_equal(out$muon_stop, 2 * 0.012 * exp(-c(0, 1500, 4320) / 1500))
  expect_equal(out$muon_fast, 2 * 0.039 * exp(-c(0, 1500, 4320) / 4320))
  # attenuation lengths follow overrides
  be2 <- tcn_params("Be10", scaling = "St", attenuation_muon_fast = 5000)
  expect_equal(prod_muons(5000, be2, "exponential",
                          scaling_factors = 1)$muon_fast,
               0.039 * exp(-1))
})

test_that("arguments are validated", {
  be <- tcn_params("Be10", scaling = "St")
  expect_error(prod_muons(0, be), "model")
  expect_error(prod_muons(0, be, model = "balco2017_1b"), "v1.1")
  expect_error(prod_muons(0, be, model = "foo"))
  expect_error(prod_muons(0, be, model = "exponential"), "scaling")
  expect_error(prod_muons(0, be, model = "balco2017_1a"), "pressure")
  expect_error(prod_muons(0, be, model = "balco2017_1a", pressure = c(1, 2)),
               "pressure")
  expect_error(prod_muons(-1, be, model = "exponential",
                          scaling_factors = 1), ">= 0")
  expect_error(prod_muons(3e5, be, model = "balco2017_1a", pressure = 1000),
               "2e5")
  expect_error(prod_muons(0, list(), model = "exponential",
                          scaling_factors = 1),
               "tcn_params")
  expect_error(prod_muons(0, be, model = "exponential",
                          scaling_factors = -1), ">= 0")
  expect_error(prod_muons(0, be, model = "balco2017_1a", pressure = 80000),
               "hPa")
  bad <- tcn_params("Be10", scaling = "St", alpha_muon_fast = 0.9,
                    sigma0_muon_fast = 0.4)
  expect_error(prod_muons(0, bad, model = "balco2017_1a", pressure = 1000),
               "alpha")
})

test_that("36Cl exponential surface rates are those of model 1A at sea level", {
  cl <- tcn_params("Cl36", scaling = "St")
  ref <- prod_muons(0, cl, model = "balco2017_1a", pressure = 1013.25)
  ex <- prod_muons(0, cl, model = "exponential",
                   scaling_factors = 1)
  expect_equal(ex$muon_stop, ref$muon_stop, tolerance = 5e-4)
  expect_equal(ex$muon_fast, ref$muon_fast, tolerance = 5e-4)
  # muons are about 5% of surface production in calcite
  sp <- cl$production$value[cl$production$pathway == "spallation"]
  frac <- (ref$muon_stop + ref$muon_fast) / (sp + ref$muon_stop + ref$muon_fast)
  expect_gt(frac, 0.03)
  expect_lt(frac, 0.07)
})

test_that("36Cl in calcite matches CRONUScalc at sea level", {
  # At sea level and zero cutoff rigidity the Sato fluxes of CRONUScalc are
  # normalised to the same sea-level flux as model 1A: production agrees
  # with the same parameters, which checks f_c, f_d and the target atoms.
  ref <- utils::read.csv(test_path("fixtures", "cronuscalc_cl36_muons.csv"),
                         comment.char = "#")
  # Deeper than 2e4 g/cm2 the fast-muon rates differ because TCNtools adds the flux
  # at 2e5 g/cm2 that the reference code drops (+1.5% at 5e4 g/cm2).
  ref <- ref[ref$depth <= 2e4, ]
  cl <- tcn_params("Cl36", scaling = "St")
  out <- prod_muons(ref$depth, cl, model = "balco2017_1a", pressure = 1013.25)
  rel <- function(a, b) max(abs(a / b - 1))
  expect_lt(rel(out$muon_stop, ref$muon_stop), 1e-3)
  expect_lt(rel(out$muon_fast, ref$muon_fast), 2e-3)
})
