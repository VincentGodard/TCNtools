be <- tcn_params("Be10", scaling = "St")
ne <- tcn_params("Ne21", scaling = "St")
site <- data.frame(spallation = 3.2, muons = 1.7)
prof_exp <- prod_profile(be, site, muon_model = "exponential")
prof_1a <- prod_profile(be, site, muon_model = "balco2017_1a", pressure = 800)
steps <- data.frame(time = c(0, 3e3, 4e4, 3e5), spallation = c(3, 4, 2, 3.5),
                    muons = c(1.5, 1.8, 1.2, 1.6))
prof_lm_exp <- prod_profile(be, steps, muon_model = "exponential")
prof_lm_1a <- prod_profile(be, steps, muon_model = "balco2017_1a",
                           pressure = 800)
profiles <- list(exp = prof_exp, tab = prof_1a, lm_exp = prof_lm_exp,
                 lm_tab = prof_lm_1a)

history <- data.frame(duration = c(2e5, 5e4, 1e5),
                      denudation = c(5e-4, 5e-3, 0))

# history cut at model time t
truncate_history <- function(history, t) {
  end <- cumsum(history$duration)
  start <- end - history$duration
  keep <- start < t
  h <- history[keep, ]
  h$duration[nrow(h)] <- t - start[keep][nrow(h)]
  h
}

test_that("particle_path is piecewise linear and ends at depth", {
  h <- data.frame(duration = c(10, 20), denudation = c(2, 1))
  out <- particle_path(h, depth = 5)
  expect_equal(out$time, c(0, 10, 30))
  expect_equal(out$depth, c(45, 25, 5))
  expect_equal(particle_path(h, time = c(5, 20))$depth, c(30, 10))
  expect_error(particle_path(h, time = 31), "between 0")
  expect_error(particle_path(h, depth = c(0, 1)), "one value")
})

test_that("histories and initial values are validated", {
  expect_error(particle_path(data.frame(duration = 1)), "columns")
  expect_error(particle_path(data.frame(duration = 0, denudation = 1)),
               "duration")
  expect_error(particle_path(data.frame(duration = 1, denudation = -1)),
               "denudation")
  expect_error(conc_lagrangian(history, prof_exp, initial = -1), "initial")
  expect_error(conc_eulerian(history, prof_exp, initial = "zero"), "initial")
  expect_error(conc_eulerian(history, be), "prod_profile")
  expect_error(conc_eulerian(history, prof_exp, depth = -1), "depth")
})

test_that("constant denudation from steady state stays at steady state", {
  h <- data.frame(duration = c(3e4, 7e4), denudation = 2e-3)
  for (prof in profiles) {
    lag <- conc_lagrangian(h, prof, depth = 50,
                           time = seq(0, 1e5, by = 1e4))
    expect_equal(lag$inherited, rep(0, 11))
    if (nrow(prof$scaling_factors) == 1L) {
      expect_equal(lag$concentration,
                   conc_steady_state(lag$depth, 2e-3, prof)$concentration,
                   tolerance = 1e-10)
      eul <- conc_eulerian(h, prof, depth = c(0, 100, 1000),
                           time = c(0, 5e4, 1e5))
      expect_equal(eul$concentration,
                   conc_steady_state(eul$depth, 2e-3, prof)$concentration,
                   tolerance = 1e-10)
    }
  }
})

test_that("exposure without denudation follows P / lambda (1 - exp(-lambda t))", {
  h <- data.frame(duration = 2e6, denudation = 0)
  t <- c(0, 1e3, 1e5, 2e6)
  z <- c(0, 300)
  for (prof in profiles[c("exp", "tab")]) {
    p <- predict(prof, depth = z)$total
    eul <- conc_eulerian(h, prof, depth = z, initial = 0, time = t)
    expect_equal(eul$concentration,
                 rep(p, 4) / prof$lambda * -expm1(-prof$lambda * rep(t, each = 2)),
                 tolerance = 1e-12)
  }
  # stable nuclide: linear build-up
  prof_ne <- prod_profile(ne, site, muon_model = "exponential")
  eul <- conc_eulerian(h, prof_ne, initial = 0, time = t)
  expect_equal(eul$concentration, predict(prof_ne, depth = 0)$total * t)
  expect_error(conc_eulerian(h, prof_ne), "stable nuclide")
  expect_error(conc_lagrangian(h, prof_ne), "stable nuclide")
})

test_that("exposure with denudation and no inheritance matches the closed form", {
  e <- 1e-3
  h <- data.frame(duration = 5e5, denudation = e)
  t <- c(1e4, 1e5, 5e5)
  z <- c(0, 400)
  eul <- conc_eulerian(h, prof_exp, depth = z, initial = 0, time = t)
  tm <- prof_exp$terms
  f <- c(spallation = 3.2, muons = 1.7, none = 1)[tm$scaled_by]
  a <- prof_exp$lambda + e / tm$length
  ref <- unlist(lapply(t, function(ti) {
    vapply(z, function(zi) {
      sum(f * tm$amplitude * exp(-zi / tm$length) * -expm1(-a * ti) / a)
    }, numeric(1))
  }))
  expect_equal(eul$concentration, ref, tolerance = 1e-12)
})

test_that("numeric inheritance decays and is reported apart", {
  out <- conc_eulerian(history, prof_exp, initial = 1e5, time = c(0, 3.5e5))
  expect_equal(out$inherited, 1e5 * exp(-prof_exp$lambda * c(0, 3.5e5)))
  lag <- conc_lagrangian(history, prof_exp, initial = 1e5,
                         time = c(0, 3.5e5))
  expect_equal(lag$inherited, out$inherited)
})

test_that("Eulerian and Lagrangian frames agree", {
  for (nm in names(profiles)) {
    prof <- profiles[[nm]]
    for (init in list("steady_state", 2e4)) {
      # a truncated history ends at sampling (the year 2010): with
      # time-dependent scaling the two frames match at the end only
      times <- if (nrow(prof$scaling_factors) > 1L) 3.5e5 else c(1.5e5, 2.6e5, 3.5e5)
      for (t in times) {
        h <- truncate_history(history, t)
        for (z in c(0, 120, 2500)) {
          lag <- conc_lagrangian(h, prof, depth = z, initial = init)
          eul <- conc_eulerian(history, prof, depth = z, initial = init,
                               time = t)
          last <- lag[nrow(lag), ]
          for (col in c("spallation", "muon_stop", "muon_fast", "inherited",
                        "concentration")) {
            expect_equal(eul[[col]], last[[col]], tolerance = 1e-10,
                         label = paste(nm, col, t, z))
          }
        }
      }
    }
  }
})

test_that("Lagrangian path matches numerical integration in time", {
  # time-dependent scaling, tabulated muons, numeric inheritance
  for (prof in list(prof_lm_exp, prof_lm_1a)) {
    total <- sum(history$duration)
    path <- function(t) particle_path(history, depth = 30, time = t)$depth
    f <- function(t) {
      vapply(t, function(ti) {
        predict(prof, depth = path(ti), time = total - ti)$total
      }, numeric(1)) * exp(-prof$lambda * (total - t))
    }
    # cut at interval bounds, scaling breakpoints and node crossings
    pp <- particle_path(history, depth = 30)
    nodes <- if (is.null(prof$table)) numeric(0) else prof$table$depth
    crossings <- suppressWarnings(
      stats::approx(pp$depth, pp$time, xout = nodes, ties = mean)$y)
    cuts <- sort(unique(c(0, cumsum(history$duration),
                          total - steps$time[steps$time < total],
                          crossings[!is.na(crossings)])))
    ref <- sum(vapply(seq_len(length(cuts) - 1L), function(i) {
      integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-10,
                subdivisions = 1000L)$value
    }, numeric(1))) + 1e4 * exp(-prof$lambda * total)
    lag <- conc_lagrangian(history, prof, depth = 30, initial = 1e4)
    expect_equal(lag$concentration[nrow(lag)], ref, tolerance = 1e-7)
  }
})

test_that("concentration relaxes to the steady state of the new rate", {
  h <- data.frame(duration = c(1e6, 2e7), denudation = c(5e-4, 5e-3))
  for (prof in profiles[c("exp", "tab")]) {
    out <- conc_eulerian(h, prof, depth = c(0, 500), time = 2.1e7)
    expect_equal(out$concentration,
                 conc_steady_state(c(0, 500), 5e-3, prof)$concentration,
                 tolerance = 1e-6)
  }
})

test_that("the total duration is accepted whatever its rounding", {
  # the sum of these durations is 98939.1 minus a rounding error
  h <- data.frame(duration = c(21215, 65167.7, 12556.4), denudation = 1e-3)
  total <- cumsum(h$duration)[3]
  expect_true(98939.1 > total)
  expect_equal(particle_path(h, time = 98939.1)$depth, 0)
  eul <- conc_eulerian(h, prof_exp, time = c(0, 98939.1))
  lag <- conc_lagrangian(h, prof_exp, time = c(0, 98939.1))
  expect_equal(eul$time, c(0, total))
  expect_equal(eul$concentration[2], conc_eulerian(h, prof_exp)$concentration[4])
  expect_equal(lag$concentration[2], eul$concentration[2])
  expect_error(particle_path(h, time = 98939.2), "between 0")
  expect_error(particle_path(h, time = -1e-3), "between 0")
})

test_that("output times are sorted, without duplicates", {
  h <- data.frame(duration = 100, denudation = 1)
  expect_equal(particle_path(h, time = c(100, 0, 50, 0))$time, c(0, 50, 100))
})

test_that("output layout: depths vary fastest, default times are bounds", {
  out <- conc_eulerian(history, prof_exp, depth = c(0, 10))
  expect_equal(out$time, rep(c(0, 2e5, 2.5e5, 3.5e5), each = 2))
  expect_equal(out$depth, rep(c(0, 10), 4))
  expect_named(out, c("time", "depth", "spallation", "muon_stop",
                      "muon_fast", "inherited", "concentration"))
  lag <- conc_lagrangian(history, prof_exp)
  expect_equal(lag$time, c(0, 2e5, 2.5e5, 3.5e5))
  expect_equal(lag$depth, particle_path(history)$depth)
})
