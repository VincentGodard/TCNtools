# TCNtools 0.9.0.9000

* Complete rewrite started on branch `v1`. The previous version is frozen
  at tag `v0.1.0`.
* New package infrastructure: roxygen-managed NAMESPACE with explicit
  exports, testthat 3rd edition, Rdpack references, GitHub Actions CI.
* Added `CITATION.cff`, a pkgdown workflow (deploys to `gh-pages` from
  `main` only) and `data-raw/` conventions for building package data.
* pkgdown site: reference index grouped by topic, built locally with
  `pkgdown/build-site.sh`.
* Two vignettes: "Nuclide parameters and their sources" (`tcn_params()`,
  `tcn_params_list()`, `tcn_params_table()`) and "Atmospheric pressure at
  the sampling site" (`atm_pressure()`).
* New `tcn_params()`: parameters for one nuclide (<sup>10</sup>Be, <sup>26</sup>Al, <sup>14</sup>C, <sup>21</sup>Ne),
  target (quartz) and scaling scheme (St, Lm, Sf, Sa), with the source of
  every value. Spallation rates from Borchers et al. (2016), muon rates
  from Braucher et al. (2011) and Lupker et al. (2015). Half-lives: <sup>10</sup>Be
  1.387 Ma (Chmeleff et al. 2010, Korschinek et al. 2010), <sup>26</sup>Al 0.705 Ma
  (Nishiizumi 2004), <sup>14</sup>C 5700 a (Kutschera 2019). <sup>21</sup>Ne spallation rates
  from CRONUScalc (Marrero et al. 2016, ratio of Balco and Shuster 2009),
  <sup>21</sup>Ne fast-muon rate from Balco et al. (2019). Uncertainties of the <sup>10</sup>Be and <sup>26</sup>Al rates from
  Phillips et al. (2016).
* New `tcn_params_list()`: `tcn_params()` for several nuclides with one
  scaling scheme, as a named list. Overrides are limited to parameters
  shared by all nuclides (attenuation lengths).
* New `tcn_params_table()`: the full table of parameters with their sources,
  optionally filtered by nuclide, scaling scheme and target.
* <sup>36</sup>Cl in pure calcite (target `"calcite"`, Ca the only target
  element, no Cl): `tcn_params("Cl36", ...)`. Half-life 301 ka (NUBASE2020,
  Kondev et al. 2021, and the CRONUScalc calibration). Spallation rates from
  Ca of CRONUScalc 2.1 (Marrero et al. 2016) times the Ca mass fraction of
  calcite. Muon model 1A parameters f\* and sigma0 calibrated by Marrero et
  al. (2016) for the St scheme, used with every scheme. The exponential muon
  rates are the sea-level surface rates of model 1A with these parameters
  (no published value for Ca). Muon production matches CRONUScalc at sea
  level. `target` now defaults to `NULL`, the mineral of the nuclide, in
  `tcn_params()` and `tcn_params_list()`.
* `tcn_params()` gains the parameters of muon model 1A of Balco (2017)
  (Heisinger framework, energy exponent alpha = 1 for every nuclide), in
  the new element `muon_model1a`: capture probability f\*, compound and
  decay factors, fast-muon cross-section at 1 GeV and target atoms. Sources:
  Balco (2017) for <sup>10</sup>Be and <sup>26</sup>Al, Lupker et al. (2015) for <sup>14</sup>C (f\* = 0.134 with no
  fast-muon production), Balco et al. (2019) for <sup>21</sup>Ne (no capture,
  0.79 mb at 190 GeV). Unlike v0.1.0, alpha is stored with the
  cross-section it was fitted with, instead of being fixed at 0.75 in the
  code.
* New `prod_muons()`: production by stopped and fast muons at depth, with
  the exponential approximation (sea-level rates and attenuation lengths of
  `tcn_params()`, scaled by the muon factor of the site) or muon model 1A of
  Balco (2017). Model 1A is checked against the MATLAB code accompanying
  that paper (relative agreement 1e-4), with two differences from it: the
  muon flux at 2e5 g/cm2, which a loop variable practically sets to zero in
  that code, is added (as in v0.1.0), and the integrals are taken per depth
  segment. Model 1B arrives in v1.1.
* New `prod_spallation()`: spallation production at depth (one
  exponential, scaled by the spallation factor of the site).
* New `prod_profile()`: production profile of a site, object of class
  `tcn_production` evaluated with `predict()`, the input of the
  concentration models. Spallation and muons are exponential terms, except
  model 1A muons, which are tabulated on 250 depths and interpolated
  log-linearly (error below 0.2%) by default. A fit by a sum of exponentials
  with non-negative amplitudes is available, with its errors reported:
  near the surface at low elevation, model 1A stopped muons cannot be
  represented this way to better than a few percent. Scaling factors may
  vary with time (piecewise constant), as with the Lm scheme.
* New vignette "Production at depth": spallation and the two muon models,
  their differences with depth, the production profile object and the
  representation of model 1A.
* New `conc_steady_state()`: concentration at depth under a constant
  denudation rate (Lal 1991), with the contribution of each production
  pathway. Computed in closed form for every production profile, including
  tabulated model 1A muons (split at the depth nodes) and scaling factors
  that vary with time (integrated back in time from sampling, the Lm
  scheme). Replaces the `t = 4.55e9` trick of v0.1.0. A stable nuclide
  (<sup>21</sup>Ne) without denudation gives `Inf` with a warning instead of `NaN`.
* New `particle_path()`, `conc_lagrangian()` and `conc_eulerian()`:
  concentrations through a denudation history given as intervals of
  constant rate (model time, the end of the history being the sampling
  time), along the path of a rock particle (Lagrangian) or at fixed depths
  below the surface (Eulerian), from a steady-state or numeric initial
  concentration. Both are exact, with no time step, for every production
  profile, including tabulated model 1A muons and time-dependent scaling,
  and agree with each other. They replace `solv_conc_lag()` and
  `solv_conc_eul()` of v0.1.0, whose Lagrangian scheme needed small time
  steps and whose Eulerian history mode was wrong when the depth varied.
  The single-interval case covers simple exposure, so there is no
  separate transient function.
* New `conc_decay()`: decay of a concentration over a period without
  production (burial), replacing the `z = Inf` trick of v0.1.0.
* New vignette "Concentration below an eroding surface": steady state,
  denudation histories in the Eulerian and Lagrangian frames, exposure,
  time-dependent scaling and burial.
* New vignette "Scaling factors" (St and Lm schemes, `geomag_history()`,
  `cutoff_rigidity()`, `scaling_factor()`), placed before "Production at
  depth".
* Documentation revised after review of the vignettes and reference
  manual: nuclide colours of Balco (2018) in the figures, model time and
  scaling time (years before 2010) set side by side, local attenuation
  length and `representation = "fit"` explained, closed-form schemes of
  `conc_steady_state()` and `conc_eulerian()` described in more detail.
* Documentation revised after the review of 2026-12-09: time unit `a`
  everywhere (`ka`, `Ma`, units `at/g/a`, `g/cm2/a`, and `denudation_rate()`
  units `"cm/a"`, `"mm/a"`, `"g/cm2/a"`), vignette figures for the four
  nuclides in tabs, ERA-40 pressure for the example site, the spallation
  attenuation length and its variation with latitude explained, the
  accuracy of `representation = "fit"` against elevation, a step change of
  denudation rate in the examples of `conc_eulerian()`.
* `print()` of a `tcn_params` object shows the full citation keys (those of
  `inst/REFERENCES.bib`) instead of shortened ones.
* New `denudation_rate()`: conversion of denudation rates between m/Ma,
  mm/ka, cm/a, mm/a and mass fluxes in g/cm2/a (the unit of the
  concentration models), replacing the conversions scattered in v0.1.0.
* New `atm_pressure()`: mean atmospheric pressure from site elevation, with
  the standard atmosphere of Stone (2000) (`model = "stone2000"`) or the
  ERA-40 climatology used by CRONUS-Earth and CREp (`model = "era40"`,
  Uppala et al. 2005, Marrero et al. 2016), now vectorised over sites. The
  model has no default. Unlike v0.1.0, the ERA-40 grid is credited to its
  actual source rather than to Balco et al. (2008), which used NCEP-NCAR
  fields.
* New `geomag_history()`: dipole moment and geomagnetic pole position
  through time (years before 2010), from the record used by CRONUScalc for
  the Lm scaling scheme (Lifton et al. 2014 framework: DGRF, CALS3k.3,
  CALS7k.2, GLOPIS-75, PADM2M). `model` (`"lifton2014"`) has no default.
* New `cutoff_rigidity()`: effective vertical cutoff rigidity of a dipole
  field, with the geomagnetic latitude from the pole position. Two
  relations, chosen with `model` (no default): `"elsasser"` (Elsasser et
  al. 1956, in the form of Dunai 2001, equation 1, the relation of the Lm
  scheme, checked against `get_tdsf.m` of CRONUScalc) and `"lifton"` (the
  polynomial fit of Lifton et al. 2014, equation 2, negative values set to
  0 as in CRONUScalc). `scaling_factor()` uses `"elsasser"` for the Lm
  scheme. The CREp geomagnetic records and
  v0.1.0 `get_vdm()` / `vdm2rc()` are not part of v1.0.
* New `scaling_st()`: spallation and muon scaling factors of the St scheme
  (Lal 1991, Stone 2000 eqs. 2 and 3), vectorised over sites. Checked
  against `stone2000.m` of CRONUScalc.
* New `scaling_lm()`: spallation and muon scaling factors of the Lm scheme
  from pressure and cutoff rigidity, vectorised. Checked against
  `stone2000Rcsp.m` of CRONUScalc. Compared with v0.1.0, the log-log
  extension above 14.9 GV no longer mixes natural and decimal logarithms
  (which flattened it) and stops at 21 GV, as in CRONUScalc. The muon factor
  is that of Stone (2000) at the geographic latitude.
* New `scaling_factor()`: scaling factors of a site, possibly through time,
  for the scheme of a `tcn_params()` object (St or Lm, Sf and Sa in v1.1).
  The geomagnetic record of the Lm scheme (`geomag_model`, `"lifton2014"`
  only for now) has no default.
  The Lm factors through time are checked against `get_tdsf.m` of
  CRONUScalc.
* New `solve_denudation()`: steady-state denudation rate from a measured
  concentration, the inverse of `conc_steady_state()`. New
  `solve_exposure()`: exposure age, with optional denudation and
  inheritance, and the second possible age when there are two. Both work
  with every production profile, take one row per sample, account for the
  thickness and topographic shielding of the sample, and give internal and
  external uncertainties, to first order (default) or by Monte Carlo.
  Samples without solution get `NA` and a `status`. Compared with the online
  calculator v3 (Balco et al. 2008) on synthetic <sup>10</sup>Be samples.
  They replace `solv_ss_eros_eul()` of v0.1.0. Its MCMC mode is not part of
  v1.0.
* `prod_profile()` keeps the parameters of the nuclide in the new element
  `params`.
* New vignette "Denudation rates and exposure ages".
* Inputs that gave wrong or missing results without a message are now
  rejected: pressures above 1100 hPa (for instance given in Pa), negative
  scaling factors in `prod_muons()` and `prod_spallation()`, fewer than two
  `nodes` in `prod_profile()`, negative times in `predict()`, and zero,
  infinite or repeated parameters in `tcn_params()`. Changing
  `alpha_muon_fast` without `sigma0_muon_fast` gives a warning, since the two
  are fitted together.
* `prod_profile()` warns when the scaling factors do not match the scheme of
  the parameters, when Lm factors are given at a single time (the present
  field would then apply to the whole past), and for the Sf and Sa schemes.
  `solve_exposure()` warns when an age exceeds the last time of the scaling
  factors.
* `scaling` is always the name of a scaling scheme. The argument that takes
  scaling factors is `scaling_factors` in `prod_muons()`,
  `prod_spallation()` and `prod_profile()`, as is the element of
  `tcn_production` objects that holds them.
* `denudation_rate()` keeps `NA`, so that the rates of `solve_denudation()`
  can be converted when some samples have no solution.
* Monte Carlo uncertainties: warning when more than 5% of the draws of a
  sample have no solution.
* `particle_path()`, `conc_lagrangian()` and `conc_eulerian()` accept a
  `time` equal to the total duration of the history up to a rounding error.
* Documentation: choice of the times of the Lm scaling factors (steps of
  100 a over the last 50 ka, used in the examples and vignettes), effect of
  the muon model at high denudation rates (the vignette on production said
  low rates), size of the differences between the pressure models, and
  schemes for which scaling factors are available.
