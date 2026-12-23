be <- tcn_params("Be10", scaling = "St")
site <- data.frame(spallation = 3.2, muons = 1.7)

test_that("exponential profile is the sum of prod_spallation and prod_muons", {
  prof <- prod_profile(be, site, muon_model = "exponential")
  expect_s3_class(prof, "tcn_production")
  expect_null(prof$table)
  expect_equal(nrow(prof$terms), 3)
  z <- c(0, 10, 160, 1000, 5000, 3e5)
  out <- predict(prof, depth = z)
  sp <- prod_spallation(z, be, scaling_factors = 3.2)
  mu <- prod_muons(z, be, model = "exponential", scaling_factors = 1.7)
  expect_equal(out$spallation, sp$spallation)
  expect_equal(out$muon_stop, mu$muon_stop)
  expect_equal(out$muon_fast, mu$muon_fast)
  expect_equal(out$total, out$spallation + out$muon_stop + out$muon_fast)
  expect_true(all(is.na(out$time)))
})

test_that("tabulated model 1A matches prod_muons at and between the nodes", {
  prof <- prod_profile(be, site, muon_model = "balco2017_1a", pressure = 800)
  expect_equal(prof$representation, "tabulated")
  expect_equal(nrow(prof$table), 250)
  nodes <- prof$table$depth
  at <- predict(prof, depth = nodes)
  expect_equal(at$muon_stop, prof$table$muon_stop)
  mid <- (nodes[-1] + nodes[-length(nodes)]) / 2
  exact <- prod_muons(mid, be, model = "balco2017_1a", pressure = 800)
  out <- predict(prof, depth = mid)
  expect_lt(max(abs(out$muon_stop / exact$muon_stop - 1)), 2e-3)
  expect_lt(max(abs(out$muon_fast / exact$muon_fast - 1)), 2e-3)
  # spallation keeps its exponential term and scaling
  expect_equal(out$spallation, prod_spallation(mid, be, 3.2)$spallation)
  # the muon scaling factor is not applied to model 1A
  prof2 <- prod_profile(be, transform(site, muons = 99),
                        muon_model = "balco2017_1a", pressure = 800)
  expect_equal(predict(prof2, 500)$muon_fast, predict(prof, 500)$muon_fast)
})

test_that("tabulated profile extends the last segment beyond the last node", {
  prof <- prod_profile(be, site, muon_model = "balco2017_1a", pressure = 800,
                       nodes = c(0, 100, 1000, 1e4))
  out <- predict(prof, depth = c(1e4, 2e4, 3e4))
  ratio <- out$muon_fast[2] / out$muon_fast[1]
  expect_equal(out$muon_fast[3] / out$muon_fast[2], ratio)
  expect_true(all(out$muon_fast > 0))
})

test_that("pathways absent for a nuclide stay zero in every representation", {
  c14 <- tcn_params("C14", scaling = "St")
  for (r in c("tabulated", "fit")) {
    prof <- suppressWarnings(prod_profile(c14, site,
                                          muon_model = "balco2017_1a",
                                          pressure = 900, representation = r))
    out <- predict(prof, depth = c(0, 500, 5000))
    expect_equal(out$muon_fast, c(0, 0, 0))
    expect_true(all(out$muon_stop > 0))
  }
})

test_that("fitted model 1A reports its errors and warns above tolerance", {
  prof <- prod_profile(be, site, muon_model = "balco2017_1a", pressure = 600,
                       representation = "fit", tolerance = 0.05)
  expect_null(prof$table)
  expect_equal(prof$fit$pathway, c("muon_stop", "muon_fast"))
  expect_true(all(prof$terms$amplitude > 0))
  z <- default_profile_nodes()
  z <- z[z <= 2e4]
  exact <- prod_muons(z, be, model = "balco2017_1a", pressure = 600)
  out <- predict(prof, depth = z)
  err <- max(abs(out$muon_fast / exact$muon_fast - 1))
  expect_equal(err, prof$fit$max_error[2], tolerance = 1e-6)
  # at sea level stopped muons are log-concave near the surface: the
  # positive-amplitude fit misses them by a few percent
  expect_warning(prod_profile(be, site, muon_model = "balco2017_1a",
                              pressure = 1013.25, representation = "fit"),
                 "muon_stop")
})

test_that("time-dependent scaling is piecewise constant", {
  sc <- data.frame(time = c(0, 1000, 5000), spallation = c(1, 2, 3),
                   muons = c(1, 1.5, 2))
  prof <- prod_profile(be, sc, muon_model = "exponential")
  out <- predict(prof, depth = 0, time = c(0, 999, 1000, 4000, 6000))
  expect_equal(out$spallation, 4.01 * c(1, 1, 2, 2, 3))
  expect_equal(out$muon_fast, 0.039 * c(1, 1, 1.5, 1.5, 2))
  expect_error(predict(prof, depth = 0), "time")
  expect_error(predict(prof, depth = 0, time = -1), ">= 0")
  # recycling of depth and time
  expect_equal(nrow(predict(prof, depth = c(0, 10, 20), time = 500)), 3)
  expect_error(predict(prof, depth = c(0, 10), time = c(1, 2, 3)), "length")
})

test_that("Lm scaling_factor output can be used directly", {
  lm <- tcn_params("Be10", scaling = "Lm")
  s <- scaling_factor(45, 6, 800, time = c(0, 10000), params = lm,
                      geomag_model = "lifton2014")
  prof <- prod_profile(lm, s, muon_model = "exponential")
  out <- predict(prof, depth = 0, time = c(0, 10000))
  expect_equal(out$spallation, 4.00 * s$spallation)
})

test_that("factors that do not match the scheme give a warning", {
  lm <- tcn_params("Be10", scaling = "Lm")
  s_st <- scaling_factor(20, 6, 800, params = be)
  s_lm <- scaling_factor(20, 6, 800, time = c(0, 1000), params = lm,
                         geomag_model = "lifton2014")
  profile <- function(params, scaling) {
    prod_profile(params, scaling, muon_model = "exponential")
  }
  expect_no_warning(profile(be, s_st))
  expect_no_warning(profile(lm, s_lm))
  expect_warning(profile(lm, s_st), "St")
  expect_warning(profile(be, s_lm), "Lm")
  # a table made by hand has no `rigidity`: nothing to compare
  expect_no_warning(profile(be, site))
  expect_no_warning(profile(lm, s_lm[c("time", "spallation", "muons")]))
  # Lm with the present-day factors only
  expect_warning(profile(lm, s_lm[1, ]), "single time")
  # the calculation goes on with the given factors
  for (scheme in c("Sf", "Sa")) {
    prm <- tcn_params("Be10", scaling = scheme)
    expect_warning(prof <- profile(prm, site), "v1.1")
    expect_equal(predict(prof, 0)$spallation,
                 3.2 * prm$production$value[1])
  }
})

test_that("nnls solves small known problems", {
  a <- diag(3)
  expect_equal(nnls(a, c(1, -2, 3)), c(1, 0, 3))
  a <- matrix(c(1, 1, 1, 1, 2, 3), ncol = 2)
  b <- a %*% c(2, 0.5)
  expect_equal(nnls(a, drop(b)), c(2, 0.5))
})

test_that("profile arguments are validated", {
  expect_error(prod_profile(be, site), "muon_model")
  expect_error(prod_profile(be, site, muon_model = "balco2017_1b"), "v1.1")
  expect_error(prod_profile(be, site, muon_model = "balco2017_1a"), "pressure")
  expect_error(prod_profile(be, data.frame(spallation = 1),
                            muon_model = "exponential"), "muons")
  expect_error(prod_profile(be, data.frame(spallation = c(1, 2),
                                           muons = c(1, 1)),
                            muon_model = "exponential"), "time")
  expect_error(prod_profile(be, site, muon_model = "balco2017_1a",
                            pressure = 900, nodes = c(10, 100)), "nodes")
  expect_error(prod_profile(be, site, muon_model = "balco2017_1a",
                            pressure = 900, nodes = 0), "two depths")
  expect_error(prod_profile(be, site, muon_model = "balco2017_1a",
                            pressure = 900, nodes = c(0, 1e5),
                            representation = "fit"), "2e4")
  expect_error(prod_profile(be, site, muon_model = "exponential",
                            representation = "foo"))
  prof <- prod_profile(be, site, muon_model = "exponential")
  expect_error(predict(prof, depth = -1), ">= 0")
  expect_output(print(prof), "Be10, scaling scheme St")
})
