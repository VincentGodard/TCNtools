be <- tcn_params("Be10", scaling = "St")
site <- data.frame(spallation = 3.2, muons = 1.7)
prof_exp <- prod_profile(be, site, muon_model = "exponential")
prof_1a <- prod_profile(be, site, muon_model = "balco2017_1a", pressure = 800)

# independent closed form for a sum of exponential terms, constant scaling
closed_form <- function(profile, depth, denudation) {
  f <- c(spallation = profile$scaling_factors$spallation,
         muons = profile$scaling_factors$muons, none = 1)
  tm <- profile$terms
  vapply(seq_along(depth), function(i) {
    sum(f[tm$scaled_by] * tm$amplitude * exp(-depth[i] / tm$length) /
          (profile$lambda + denudation[i] / tm$length))
  }, numeric(1))
}

# numerical reference: (1/e) integral from z to Inf of P(u) exp(-lambda (u - z)/e) du,
# integrated node by node so that integrate() never straddles a kink
numerical <- function(profile, z, e) {
  f <- function(u) {
    predict(profile, depth = u)$total * exp(-profile$lambda * (u - z) / e)
  }
  cuts <- sort(unique(c(z, profile$table$depth[profile$table$depth > z])))
  pieces <- vapply(seq_len(length(cuts) - 1L), function(i) {
    integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-12)$value
  }, numeric(1))
  tail <- integrate(f, max(cuts), Inf, rel.tol = 1e-12)$value
  (sum(pieces) + tail) / e
}

test_that("exponential profile matches the classical closed form", {
  z <- c(0, 50, 160, 1000, 5000)
  e <- c(0, 1e-5, 1e-4, 1e-3, 1e-2)
  out <- conc_steady_state(z, e, prof_exp)
  expect_equal(out$concentration, closed_form(prof_exp, z, e),
               tolerance = 1e-12)
  expect_equal(out$concentration,
               out$spallation + out$muon_stop + out$muon_fast)
  expect_named(out, c("depth", "denudation", "spallation", "muon_stop",
                      "muon_fast", "concentration"))
})

test_that("zero denudation gives saturation P / lambda", {
  for (prof in list(prof_exp, prof_1a)) {
    z <- c(0, 200, 3000)
    out <- conc_steady_state(z, 0, prof)
    expect_equal(out$concentration,
                 predict(prof, depth = z)$total / prof$lambda,
                 tolerance = 1e-12)
  }
})

test_that("tabulated muons match numerical integration", {
  for (z in c(0, 300, 5000)) {
    for (e in c(1e-5, 1e-3)) {
      out <- conc_steady_state(z, e, prof_1a)
      expect_equal(out$concentration, numerical(prof_1a, z, e),
                   tolerance = 1e-8)
    }
  }
})

test_that("a tabulated exact exponential equals the exponential closed form", {
  prof <- prof_1a
  len <- c(muon_stop = 1500, muon_fast = 4320)
  amp <- c(muon_stop = 0.02, muon_fast = 0.03)
  for (pw in names(len)) {
    prof$table[[pw]] <- amp[[pw]] * exp(-prof$table$depth / len[[pw]])
  }
  ref <- prof
  ref$table <- NULL
  ref$terms <- rbind(ref$terms,
                     data.frame(pathway = names(len), amplitude = amp,
                                length = len, scaled_by = "none"))
  z <- c(0, 37, 1000, 1e5, 3e5)
  for (e in c(0, 2e-5, 5e-3)) {
    expect_equal(conc_steady_state(z, e, prof)$concentration,
                 conc_steady_state(z, e, ref)$concentration,
                 tolerance = 1e-12)
  }
})

test_that("time-dependent scaling: constant table equals one row", {
  flat <- data.frame(time = c(0, 1e4, 5e4), spallation = 3.2, muons = 1.7)
  prof_t <- prod_profile(be, flat, muon_model = "exponential")
  z <- c(0, 400)
  e <- c(1e-4, 3e-3)
  expect_equal(conc_steady_state(z, e, prof_t)$concentration,
               conc_steady_state(z, e, prof_exp)$concentration,
               tolerance = 1e-12)
})

test_that("time-dependent scaling: step history matches integration in time", {
  steps <- data.frame(time = c(0, 2e3, 2e4), spallation = c(3, 4, 2),
                      muons = c(1.5, 1.8, 1.2))
  prof_t <- prod_profile(be, steps, muon_model = "exponential")
  e <- 2e-3
  for (z in c(0, 250)) {
    f <- function(r) {
      vapply(r, function(ri) {
        predict(prof_t, depth = z + e * ri, time = ri)$total
      }, numeric(1)) * exp(-prof_t$lambda * r)
    }
    # beyond 2e4 a the scaling is constant: closed form for the tail
    tm <- prof_t$terms
    fac <- c(spallation = 2, muons = 1.2)[tm$scaled_by]
    tail <- sum(fac * tm$amplitude * exp(-(z + e * 2e4) / tm$length) *
                  exp(-prof_t$lambda * 2e4) / (prof_t$lambda + e / tm$length))
    ref <- integrate(f, 0, 2e3, rel.tol = 1e-12)$value +
      integrate(f, 2e3, 2e4, rel.tol = 1e-12)$value + tail
    expect_equal(conc_steady_state(z, e, prof_t)$concentration, ref,
                 tolerance = 1e-10)
  }
})

test_that("time-dependent scaling leaves tabulated model 1A muons alone", {
  steps <- data.frame(time = c(0, 2e3, 2e4), spallation = c(3, 4, 2),
                      muons = c(1.5, 1.8, 1.2))
  prof_t <- prod_profile(be, steps, muon_model = "balco2017_1a",
                         pressure = 800)
  prof_t_exp <- prod_profile(be, steps, muon_model = "exponential")
  z <- c(0, 250)
  e <- 2e-3
  out <- conc_steady_state(z, e, prof_t)
  expect_equal(out$spallation, conc_steady_state(z, e, prof_t_exp)$spallation,
               tolerance = 1e-12)
  ref <- conc_steady_state(z, e, prof_1a)
  expect_equal(out$muon_stop, ref$muon_stop, tolerance = 1e-12)
  expect_equal(out$muon_fast, ref$muon_fast, tolerance = 1e-12)
})

test_that("stable nuclide: Inf with a warning without denudation", {
  ne <- tcn_params("Ne21", scaling = "St")
  prof <- prod_profile(ne, site, muon_model = "exponential")
  expect_warning(out <- conc_steady_state(c(0, 100), c(0, 1e-3), prof),
                 "stable nuclide")
  expect_equal(out$concentration[1], Inf)
  expect_equal(out$muon_stop[1], 0)
  # with denudation, P L / e summed over terms
  expect_equal(out$concentration[2], closed_form(prof, 100, 1e-3),
               tolerance = 1e-12)
  expect_true(is.finite(out$concentration[2]))
})

test_that("concentration decreases with denudation and depth", {
  e <- 10^seq(-6, -1, length.out = 20)
  out <- conc_steady_state(0, e, prof_1a)
  expect_true(all(diff(out$concentration) < 0))
  out <- conc_steady_state(seq(0, 1e4, by = 500), 1e-3, prof_1a)
  expect_true(all(diff(out$concentration) < 0))
})

test_that("arguments are validated", {
  expect_error(conc_steady_state(0, 1e-3, be), "prod_profile")
  expect_error(conc_steady_state(-1, 1e-3, prof_exp), "depth")
  expect_error(conc_steady_state(0, -1e-3, prof_exp), "denudation")
  expect_error(conc_steady_state(c(0, 1, 2), c(1, 2) * 1e-3, prof_exp),
               "length 1 or 3")
  expect_error(conc_steady_state(NA, 1e-3, prof_exp), "depth")
})

test_that("36Cl in calcite: zero denudation gives saturation, P / lambda", {
  cl <- tcn_params("Cl36", scaling = "St")
  site <- data.frame(spallation = 2.1, muons = 1.4)
  for (m in c("exponential", "balco2017_1a")) {
    prof <- prod_profile(cl, site, muon_model = m, pressure = 850)
    z <- c(0, 150, 2000)
    out <- conc_steady_state(z, denudation = 0, profile = prof)
    expect_equal(out$concentration, predict(prof, depth = z)$total / cl$nuclide$lambda[["value"]],
                 tolerance = 1e-8)
  }
})
