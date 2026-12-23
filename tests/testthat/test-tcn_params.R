test_that("spallation rates are those of Borchers et al. (2016), Table 7", {
  table7 <- rbind(
    Be10 = c(St = 4.01, Lm = 4.00, Sf = 4.09, Sa = 3.92),
    Al26 = c(St = 27.93, Lm = 27.93, Sf = 28.61, Sa = 28.54),
    C14 = c(St = 12.24, Lm = 12.22, Sf = 12.72, Sa = 12.76)
  )
  for (n in rownames(table7)) {
    for (s in colnames(table7)) {
      p <- suppressWarnings(tcn_params(n, scaling = s))
      expect_equal(
        p$production$value[p$production$pathway == "spallation"],
        table7[n, s],
        label = paste(n, s)
      )
    }
  }
})

test_that("muon rates are those of Braucher et al. (2011) and Lupker et al. (2015)", {
  muons <- function(n) {
    p <- suppressWarnings(tcn_params(n, scaling = "St"))$production
    setNames(p$value, p$pathway)[c("muon_stop", "muon_fast")]
  }
  expect_equal(muons("Be10"), c(muon_stop = 0.012, muon_fast = 0.039))
  expect_equal(muons("Al26"), c(muon_stop = 0.84, muon_fast = 0.081))
  expect_equal(muons("C14"), c(muon_stop = 3.31, muon_fast = 0))
})

test_that("muon rates and attenuation lengths do not depend on the scheme", {
  st <- tcn_params("Be10", scaling = "St")
  sa <- tcn_params("Be10", scaling = "Sa")
  expect_equal(st$attenuation, sa$attenuation)
  expect_equal(st$production[-1, ], sa$production[-1, ], ignore_attr = TRUE)
  expect_equal(st$attenuation$value, c(160, 1500, 4320))
})

test_that("decay constant follows from the half-life", {
  be <- tcn_params("Be10", scaling = "St")
  expect_equal(be$nuclide$lambda[["value"]], log(2) / 1.387e6)
  expect_equal(be$nuclide$lambda[["sd"]], log(2) * 0.012e6 / 1.387e6^2)
  c14 <- tcn_params("C14", scaling = "St")
  expect_equal(c14$nuclide$lambda[["value"]], log(2) / 5700)
  al <- tcn_params("Al26", scaling = "St")
  expect_equal(al$nuclide$half_life[["value"]], 0.705e6)
  expect_equal(al$nuclide$lambda[["value"]], log(2) / 0.705e6)
})

test_that("a stable nuclide has a zero decay constant", {
  ne <- tcn_params("Ne21", scaling = "St")
  expect_identical(ne$nuclide$lambda[["value"]], 0)
  expect_identical(ne$nuclide$half_life[["value"]], Inf)
})

test_that("every supported nuclide and scheme has complete parameters", {
  for (n in c("Be10", "Al26", "C14", "Ne21", "Cl36")) {
    for (s in c("St", "Lm", "Sf", "Sa")) {
      expect_no_warning(tcn_params(n, scaling = s))
    }
  }
})

test_that("21Ne rates: CRONUScalc spallation, Balco et al. (2019) muons", {
  cronuscalc <- c(St = 16.63, Lm = 16.59, Sf = 16.96, Sa = 16.26)
  for (s in names(cronuscalc)) {
    p <- tcn_params("Ne21", scaling = s)$production
    expect_equal(p$value[p$pathway == "spallation"], cronuscalc[[s]],
                 label = paste("Ne21", s))
  }
  p <- tcn_params("Ne21", scaling = "St")$production
  expect_equal(setNames(p$value, p$pathway)[c("muon_stop", "muon_fast")],
               c(muon_stop = 0, muon_fast = 0.203))
})

test_that("21Ne St rate agrees with independent calibrations", {
  p <- tcn_params("Ne21", scaling = "St")$production
  st <- p$value[p$pathway == "spallation"]
  # SPICE (Fenton et al. 2019): 17.0 +/- 1.1 at/g/a, 2 sigma
  expect_lte(abs(st - 17.0), 1.1)
  # Balco v3 online calculator (make_consts_v3.m): 16.896 +/- 1.033
  expect_lte(abs(st - 16.896), 1.033)
})

test_that("overrides replace the value and record the source", {
  p <- tcn_params("Be10", scaling = "St", production_spallation = c(4.2, 0.2))
  expect_equal(p$production$value[1], 4.2)
  expect_equal(p$production$sd[1], 0.2)
  s <- as.data.frame(p)
  expect_identical(s$reference[s$parameter == "production_spallation"], "user")

  p <- tcn_params("Be10", scaling = "St", attenuation_spallation = 150)
  expect_equal(p$attenuation$value[1], 150)
  expect_true(is.na(p$attenuation$sd[1]))
})

test_that("invalid input is rejected with an informative error", {
  expect_error(tcn_params("Be10"), "scaling")
  expect_error(tcn_params("Be7", scaling = "St"), "nuclide")
  expect_error(tcn_params("Be10", scaling = "LSDn"), "scaling")
  expect_error(tcn_params(c("Be10", "Al26"), scaling = "St"), "nuclide")
  expect_error(tcn_params("Be10", scaling = "St", target = "olivine"), "target")
  expect_error(tcn_params("Be10", scaling = "St", target = "calcite"),
               "not available in target \"calcite\"")
  expect_error(tcn_params("Cl36", scaling = "St", target = "quartz"),
               "Available: \"calcite\"")
  expect_error(tcn_params("Be10", scaling = "St", 4.2), "named")
  expect_error(tcn_params("Be10", scaling = "St", foo = 1), "Unknown")
  expect_error(tcn_params("Be10", scaling = "St", half_life = -1), "non-negative")
  expect_error(tcn_params("Be10", scaling = "St", half_life = 1:3), "length")
})

test_that("overrides outside their physical range are rejected", {
  st <- function(...) tcn_params("Be10", scaling = "St", ...)
  expect_error(st(half_life = 0), "`half_life` must be > 0")
  expect_error(st(attenuation_spallation = 0),
               "`attenuation_spallation` must be > 0")
  expect_error(st(production_spallation = Inf), "finite")
  expect_error(st(half_life = c(1e6, Inf)), "finite")
  expect_error(st(production_spallation = 4, production_spallation = 5),
               "more than once")
  # a stable nuclide and a pathway without production are valid
  expect_equal(st(half_life = Inf)$nuclide$lambda[["value"]], 0)
  expect_equal(st(production_muon_stop = 0)$production$value[2], 0)
})

test_that("alpha and sigma0 are tied: changing alpha alone warns", {
  st <- function(...) tcn_params("Be10", scaling = "St", ...)
  expect_warning(st(alpha_muon_fast = 0.75), "sigma0_muon_fast")
  expect_no_warning(st(alpha_muon_fast = 0.75, sigma0_muon_fast = 0.739))
  expect_no_warning(st(alpha_muon_fast = 1))
  expect_no_warning(st(sigma0_muon_fast = 0.3))
  # sigma0 = 0 for 14C: alpha has no effect
  expect_no_warning(tcn_params("C14", scaling = "St", alpha_muon_fast = 0.75))
})

test_that("every value in the parameter table has a source", {
  p <- nuclide_parameters
  ok <- is.na(p$value) | !is.na(p$reference) | is.infinite(p$value)
  expect_true(all(ok))
})

test_that("print and as.data.frame methods work", {
  p <- tcn_params("Be10", scaling = "Sa")
  expect_output(print(p), "Be10 in quartz, scaling scheme Sa")
  # full citation keys, as in inst/REFERENCES.bib
  expect_output(print(p), "chmeleff2010determination, korschinek2010new")
  d <- as.data.frame(p)
  expect_s3_class(d, "data.frame")
  expect_true(all(c("parameter", "value", "reference") %in% names(d)))
})

test_that("10Be and 26Al spallation uncertainties are those of Phillips et al. (2016)", {
  sd <- rbind(
    Be10 = c(St = 0.33, Lm = 0.32, Sf = 0.35, Sa = 0.31),
    Al26 = c(St = 2.8, Lm = 2.7, Sf = 3.3, Sa = 3.1)
  )
  for (n in rownames(sd)) {
    for (s in colnames(sd)) {
      p <- tcn_params(n, scaling = s)$production
      expect_equal(p$sd[p$pathway == "spallation"], sd[n, s],
                   label = paste(n, s))
    }
  }
  p <- tcn_params("C14", scaling = "St")$production
  expect_true(is.na(p$sd[p$pathway == "spallation"]))
})

test_that("print shows uncertainties with three significant digits", {
  expect_output(print(tcn_params("Ne21", scaling = "Sa")), "1.96")
})

test_that("muon model 1A parameters match Balco (2017) and the other sources", {
  get <- function(n) {
    m <- tcn_params(n, scaling = "St")$muon_model1a
    setNames(m$value, m$parameter)
  }
  be <- get("Be10")
  al <- get("Al26")
  c14 <- get("C14")
  ne <- get("Ne21")
  # Balco (2017) Table 1, model 1A with alpha = 1
  expect_equal(be[c("f_star", "sigma0")], c(f_star = 0.00191, sigma0 = 0.280))
  expect_equal(al[c("f_star", "sigma0")], c(f_star = 0.0133, sigma0 = 3.89))
  # sigma190 = sigma0 * 190^alpha reproduces the published 53.2 and 739
  expect_equal(be[["sigma0"]] * 190^be[["alpha"]], 53.2, tolerance = 1e-3)
  expect_equal(al[["sigma0"]] * 190^al[["alpha"]], 739, tolerance = 2e-3)
  # Lupker et al. (2015): f* = f_tot / (f_C f_D) = 1.72e-2 / (0.704 * 0.1828)
  # = 0.1337, published rounded to 13.4 %
  expect_equal(c14[["f_star"]], 1.72e-2 / (0.704 * 0.1828), tolerance = 5e-3)
  expect_equal(c14[["sigma0"]], 0)
  # Balco et al. (2019): no capture, 0.79 mb at 190 GeV with alpha = 1
  expect_equal(ne[["f_star"]], 0)
  expect_equal(ne[["sigma0"]], 790 / 190, tolerance = 1e-4)
  # alpha = 1 everywhere (decision for v1)
  expect_true(all(c(be[["alpha"]], al[["alpha"]], c14[["alpha"]],
                    ne[["alpha"]]) == 1))
  # target atoms: O for Be10 and C14, Si for Al26 and Ne21
  expect_equal(2 * be[["target_atoms"]], 4 * al[["target_atoms"]],
               tolerance = 1e-3)
})

test_that("muon model 1A parameters can be overridden", {
  p <- tcn_params("Be10", scaling = "St", sigma0_muon_fast = 0.3,
                  target_atoms = 2e22)
  m <- p$muon_model1a
  expect_equal(m$value[m$parameter == "sigma0"], 0.3)
  expect_equal(m$value[m$parameter == "target_atoms"], 2e22)
  s <- as.data.frame(p)
  expect_equal(s$reference[s$parameter == "sigma0_muon_fast"], "user")
})

test_that("the default target is the mineral of the nuclide", {
  expect_identical(tcn_params("Be10", scaling = "St")$target, "quartz")
  expect_identical(tcn_params("Cl36", scaling = "St")$target, "calcite")
  expect_identical(tcn_params("Cl36", scaling = "St"),
                   tcn_params("Cl36", scaling = "St", target = "calcite"))
})

test_that("36Cl in calcite: CRONUScalc 2.1 Ca rates times the Ca mass fraction", {
  # PsCa0 and sigmaPsCa0 in CRONUScalc physpars.m (commit cdbc8f2), at/(g Ca)/a
  ps <- list(St = c(52.166086, 3.7), Lm = c(51.686106, 3.3),
             Sf = c(55.855669, 4.5), Sa = c(55.599237, 4.27))
  w_ca <- 40.078 / (40.078 + 12.011 + 3 * 15.999)
  for (s in names(ps)) {
    sp <- tcn_params("Cl36", scaling = s)$production
    sp <- sp[sp$pathway == "spallation", ]
    expect_equal(sp$value, ps[[s]][1] * w_ca, tolerance = 1e-5)
    expect_equal(sp$sd, ps[[s]][2] * w_ca, tolerance = 1e-4)
  }
  # published CRONUScalc 2.0 values (Marrero et al. 2016, Table 3) within 1%
  st <- tcn_params("Cl36", scaling = "St")$production$value[1]
  expect_equal(st / w_ca, 52.2, tolerance = 0.01)
})

test_that("36Cl half-life agrees with NUBASE2020 and CRONUScalc", {
  cl <- tcn_params("Cl36", scaling = "St")
  expect_equal(cl$nuclide$half_life[["value"]], 301.3e3, tolerance = 2e-3)
  expect_equal(cl$nuclide$lambda[["value"]], 2.3028e-6, tolerance = 1e-4)
})

test_that("36Cl muon model 1A parameters are those of the St calibration", {
  mu <- tcn_params("Cl36", scaling = "Sa")$muon_model1a
  v <- stats::setNames(mu$value, mu$parameter)
  expect_equal(v[["f_star"]], 0.01336541)
  expect_equal(v[["sigma0"]], 8.234008)
  expect_equal(v[["f_d"]], 0.8486)
  expect_equal(v[["alpha"]], 1)
  # compound factor of Ca in CaCO3 from the capture probabilities of
  # CRONUScalc (Ca 1.90, C 0.36, O 1.00), atoms per formula unit
  expect_equal(v[["f_c"]], 1.90 / (1.90 + 0.36 + 3), tolerance = 1e-4)
  expect_equal(v[["target_atoms"]], 6.02214076e23 / 100.086, tolerance = 1e-4)
  expect_true(all(mu$element[mu$parameter != "alpha"] == "Ca"))
  # one set for every scheme
  for (s in c("St", "Lm", "Sf")) {
    expect_identical(tcn_params("Cl36", scaling = s)$muon_model1a, mu)
  }
})
