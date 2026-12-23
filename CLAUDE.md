# TCNtools: v1 rewrite

R package for terrestrial cosmogenic nuclide (TCN) calculations.
Author: Vincent Godard (CEREGE, Aix-Marseille Université).
Repository: https://github.com/VincentGodard/TCNtools (staying on GitHub).

Working language for this package (code, documentation, commit messages,
issues, this file): English.

## Context and decisions

- Complete rewrite of the package: everything is rewritten and checked starting
  from the elementary building blocks, with full documentation, tests and
  examples for every function.
- The historical state is frozen at tag `v0.1.0`. TCNbook, the student lab and
  the Binder link must install that version
  (`remotes::install_github("VincentGodard/TCNtools@v0.1.0")`) until v1 is
  released.
- The rewrite happens on branch `v1`, started from an empty skeleton.
  The old code is browsed through a worktree at `../TCNtools-legacy`
  (`git worktree add ../TCNtools-legacy v0.1.0`) or with
  `git show v0.1.0:R/<file>.R`. Do not copy old code in bulk: each function is
  brought back, reviewed and tested individually.
- One branch per layer (`layer-NN-<name>`, e.g. `layer-04a-scaling-st-lm`),
  merged into `v1` through a pull request.
- Final switch: merge `v1` into `main`, tag `v1.0.0`, GitHub release (Zenodo
  DOI), then move GitHub Pages from `main /docs` to `gh-pages` (the pkgdown
  workflow already deploys to `gh-pages` from `main` only), and update TCNbook.

## Problems found in v0.1.0 (not to be repeated)

- No tests.
- `exportPattern("^[[:alpha:]]+")`: everything was exported, internal functions
  included (`likelihood1`, `prior1`, `proposal1`, `run_mcmc1`,
  `fun_solv_ss_eros_eul`, `LZ`, `E2R`, `Rv0`, `phi_v_slhl`, `d2r`, `r2d`...).
- Short and inconsistent argument names (`p`, `S`, `L`, `prm`, `Lambda`, `h`,
  `w`; `ero` vs `E`; `rho` vs `rhob`), implicit units.
- `docs/` (built pkgdown site) committed to the repository; `dev/`,
  `install.R`, `runtime.txt`, `index.md` missing from `.Rbuildignore`.
- `Depends: R (>= 2.10)`, outdated RoxygenNote.
- Dependencies: `akima` was in Imports but is only used in the
  `depth_profiles` vignette (drop it; if 2D interpolation is ever needed, use
  `interp`, since akima's ACM non-commercial licence is at odds with GPL-3).
  `pracma` only provides `trapz`, `interp2` and `flipud`, and `ellipse` is only
  used by `tnp_ellipse` (eigen-decomposition): both can be replaced by base R.
- Internal data (`sysdata.rda`) built from `.mat` files in `dev/data/`: migrate
  to `data-raw/` with documented sources (conventions in `data-raw/README.md`).
- Inherited TODOs (`dev/notes.md`): vectorisation of `solv_conc_eul`, E = 0 case
  in `conc_soil_mixing`, quartz enrichment factor.

## Conventions for v1

- Explicit exports via roxygen (`@export`); internal functions are marked
  `@noRd` or `@keywords internal`.
- Units fixed and restated in every `@param`: mass depth in g/cm², time in
  years written `a` (`ka`, `Ma`; never `yr`, decided 2026-12-11),
  concentrations in at/g, denudation rate in g/cm²/a (unit strings
  `"g/cm2/a"`, `"cm/a"`, `"mm/a"`, `"m/Ma"`, `"mm/ka"`).
- User documentation (vignettes, Rd) never refers to the rewrite, the
  layers, the internal structure or the tests. Physical concepts use the
  accepted vocabulary, checked in at least two sources.
- Naming: snake_case, prefixed families (`prod_*`, `scaling_*`, `conc_*`,
  `solve_*`, `tnp_*`), full argument names, same name for the same quantity
  everywhere.
- Parameters: a single validated constructor `tcn_params()` (design in
  "Layer 1 design" below) passed to all downstream functions, replacing the
  v0.1.0 `prm` / `Lambda` pair. Every value carries its provenance.
- Documented vectorisation contract for every function (recycled vs scalar
  arguments).
- Input validation in base R (`stopifnot` or explicit messages); minimal
  dependencies.
- References via Rdpack (`inst/REFERENCES.bib`, taken from `inst/TCNtools.bib`
  at tag v0.1.0) and `\insertRef{}`.
- Nuclide names in documentation prose: `\nuclide{10}{Be}` (Rd macro in
  `man/macros/nuclides.Rd`: superscript mass number in HTML and PDF, plain
  `10Be` in text help). Not inside code (examples, comments in examples),
  and not for argument values (`"Be10"`). In `NEWS.md`: `<sup>10</sup>Be`.
- Equations: `\eqn{}`/`\deqn{}` with a plain-text alternative; the site
  renders them with KaTeX (`math-rendering: katex` in `_pkgdown.yml`), so
  stick to KaTeX-supported LaTeX.

## Definition of done for a function

1. Complete roxygen documentation: description, units, `@references`,
   `@return`.
2. Runnable example.
3. testthat (3rd edition) tests: published reference values or values from
   independent calculators (CRONUS-Earth / Balco's calculator, CREp),
   analytical limits, round-trip tests for inversions.
4. `devtools::check()` with no errors or warnings.
5. Entry in `NEWS.md`.

## Roadmap (layers, in order)

| Layer | Content | Validation |
|---|---|---|
| 0. Infrastructure | DESCRIPTION, roxygen NAMESPACE, testthat 3, Rdpack, `data-raw/`, `.Rbuildignore`, `NEWS.md`, `CITATION.cff`, GitHub Actions (`check-standard`, `test-coverage`, pkgdown → gh-pages) | check passes on an empty package |
| 1. Constants and data | decay constants, attenuation lengths, SLHL production rates; `data-raw/` scripts from the `.mat` files | values from the cited papers |
| 2. Atmosphere / geometry | `atm_pressure` (ERA40 / Stone 2000), angle utilities (internal) | published reference values |
| 3. Geomagnetism | Geomagnetic history (moment ratio, paleopoles before 7 ka) and Rc for Lm; the LSD-specific Rc and solar modulation move to 4b | point values vs CRONUS-Earth / CREp |
| 4a. Scaling: St, Lm | `scaling_st`, `scaling_lm` | site grid vs online calculator / CREp |
| 4b. Scaling: Sf, Sa (LSD), **v1.1, after layer 8** | `scaling_lsd` (flux-based Sf and nuclide-specific Sa), with the Sato et al. neutron, proton and muon fluxes and the Reedy cross-sections as internal building blocks | site grid vs online calculator / CREp; reference fluxes (`Ref_LSD`) |
| 5. Production at depth | exponential spallation; muons (Balco 2017, models 1a/1b) | Balco 2017 tables; integral identities |
| 6. Forward concentration models | analytical (steady state and transient), then numerical Eulerian / Lagrangian | limits: E = 0 → saturation, t → ∞, pure decay; numerical vs analytical |
| 7. Inversion | steady-state denudation rate and exposure age with uncertainties (root finding) | round trip forward → inverse |
| 8. Two nuclides | `tnp_curves`, `tnp_ellipse`, burial | consistency with layer 6 |

**Strategy (decided 2026-11-19): layer 4b (LSD) is deferred.** The package
is first built with St and Lm only, through layer 8, and released as
v1.0.0. LSD (Sf, Sa) arrives in v1.1. Constraints so that 4b slots in later
without reworking layers 5 to 8:

- Layers 5 to 8 only see a scaling factor (possibly time-dependent, as Lm
  already requires), never how it was computed.
- Scaling functions and the interfaces of layers 5 and 6 take the nuclide
  (or a `tcn_params` object) from the start, even though St and Lm ignore
  it: Sa is nuclide-specific.
- Muon handling in layer 5 is a choice separate from the spallation
  scheme (LSD can scale muons from the Sato muon fluxes).
- Layer 1 keeps the Sf and Sa rates (done and checked). Until 4b exists,
  `scaling_factor()` stops for these schemes ("Sf/Sa scaling not available
  before v1.1"), and `prod_profile()` warns but uses the factors it is given
  (decided 2026-12-22).
- v0.1.0 has `scaling_lsd`: TCNbook and the student lab lose it in v1.0
  until v1.1 (they stay on v0.1.0 until then anyway).

Deferred to v1.x (one GitHub issue each, label `v1.x`): layer 4b (LSD,
target v1.1), MCMC solver,
`depth_profile_mc`, soil mixing family, chemistry-dependent nuclides
(`tcn_composition()`, `prod_cl36_*`; see "Layer 1 design").

The `dev/test_*.R` scripts at tag v0.1.0 can serve as a starting point for
tests.

### Notes per layer

- **Layer 1:** see "Layer 1 design" below. Reference production rates depend
  on the scaling scheme they were calibrated with (v0.1.0 `prm` has a single
  set, e.g. Be10 Pspal = 4.01 at/g/yr, presumably for St). v0.1.0 `Lambda`
  holds Lspal = 160, Lstop = 1500, Lfast = 4320 g/cm² (exponential muon
  approximation, distinct from the Balco 2017 models of layer 5).
- **Layer 2** (2026-11-25): `atm_pressure(elevation, latitude, longitude,
  model)`, `model` without default (`"era40"` or `"stone2000"`), vectorised
  over sites. The ERA-40 grid is `common/production/ERA40.mat` of the
  CRONUScalc repository (bitbucket.org/cronusearth/cronus-calc, commit
  cdbc8f2), byte-identical to the v0.1.0 file, stored as
  `data-raw/era40/era40_grid.csv`. `atm_pressure("era40")` reproduces
  `ERA40atm.m` (Balco 2007, adapted to ERA-40 by Lifton in March 2011).
  Balco et al. (2008) used NCEP-NCAR fields, not ERA-40. The CIRA-86
  lapse-rate polynomial is only published in that code. Rebuilding the
  grid from the NCAR monthly means (d120000, d120001) was judged too heavy.
  `angdist` dropped (wrongly, it came back in layer 3), `d2r`/`r2d`
  became internal `deg2rad`/`rad2deg`.
- **Layer 3** (2026-11-26): follows the Lm part of CRONUScalc `get_tdsf.m`
  (used for Borchers 2016). Data: `pmag_consts.mat` (commit cdbc8f2)
  converted by `data-raw/geomagnetic/geomag_from_mat.py`, internal `geomag`
  (2459 nodes, 0 to 10 Ma, pole set to 90/0 from 7060 yr). Time origin of
  the whole package: years before 2010 (M0 = 2010 DGRF).
  `geomag_history(time, model, scaling)`: `model` without default
  (`"lifton2014"` only), moment ratio interpolated linearly, pole along the
  great circle, constant beyond 10 Ma; the 0.7048 used beyond 2 Ma has no
  documented origin. `cutoff_rigidity(latitude, longitude, moment_ratio,
  pole_latitude = 90, pole_longitude = 0, scaling)`: Dunai (2001) eq. 1,
  geomagnetic latitude from internal `angdist`. `scaling` without default
  in both: `"Lm"` only, `"St"` rejected, `"Sf"`/`"Sa"` give the v1.1
  message. **Revised 2026-12-11 (review of 2026-12-09):** `scaling` dropped
  from both; `geomag_history(time, model)`, `cutoff_rigidity(..., model)`
  with `model` `"elsasser"` (Elsasser et al. 1956 via Dunai 2001 eq. 1) or
  `"lifton"` (Lifton et al. 2014 eq. 2, negative values clamped to 0 as in
  CRONUScalc `get_tdsf.m`), no default; `scaling_factor()` Lm always uses
  `"elsasser"`. Tests compare with `get_tdsf.m` `Rc_Lm` run under Octave
  (fixture and script in `tests/testthat/fixtures/`). CREp records (GMDB),
  `vdm2rc` and `get_vdm`: issue #4 (v1.x); `rc_ndp` goes to 4b.
- **Layer 4a** (2026-12-01): follows CRONUScalc `stone2000.m` (St, used
  with `Fsp = 1` for Borchers 2016) and `stone2000Rcsp.m` (Lm), commit
  cdbc8f2. Low level `scaling_st(latitude, pressure)` and
  `scaling_lm(pressure, rigidity, latitude)`, plus the dispatcher
  `scaling_factor(latitude, longitude, pressure, time = 0, params,
  geomag_model)`, the only one layers 5 to 8 call (4b adds Sf/Sa there).
  `geomag_model` has no default, required for Lm, ignored for St. All
  return spallation and muon columns: muons = Stone 2000 eq. 3 at the
  geographic latitude (time-independent, also for Lm, where neither Stone
  nor CRONUScalc define one), for the exponential muon approximation. Lm
  extension above 14.9 GV: log-log line to 21 GV, error above (Rc reaches
  19.7 GV at most with lifton2014). v0.1.0 `scaling_lm` mixed ln and log10
  in that extension (+2.4% at 16 GV, +9.8% at 19.7 GV) and went to 30 GV.
  Tests against the three .m files under Octave (fixtures and script in
  `tests/testthat/fixtures/`), agreement 1e-10.
- **Layer 4b:** the Sato fluxes (about 1250 lines in v0.1.0:
  `sato_neutrons`, `sato_neutrons_low`, `sato_protons`, `sato_muons`) are
  required by Sf and Sa, so they belong here as internal functions rather than in
  v1.x. Needs `Ref_LSD` and `XSectsReedyAll` from `data-raw/`.
- **Layer 5** (decided 2026-12-03, branch `layer-05-production`): returns a
  production profile object (class `tcn_production`), the only input of
  layers 6 to 8. Spallation: one exact exponential, Λ = 160 g/cm².
  Muons, `model` without default: `"exponential"` (P and L per pathway,
  existing table rows, scaled by the muon column of `scaling_factor()`) or
  `"balco2017_1a"` (Heisinger framework, Balco et al. 2008 code, depends
  on site pressure only, so time-independent). Model 1B needs the Sato
  muon fluxes and moves to v1.1 with 4b (explicit error until then).
  Decisions:
  - **α = 1** for every nuclide (Borchers 2016, Balco 2017, Balco 2019,
    Balco v3 calculator). α is stored with σ0 and f* as one fitted set,
    never used to convert σ190 on the fly. v0.1.0 `mu_model1a` hardcodes
    α = 0.75 while converting σ190 to σ0: wrong with the α = 1 values.
  - **Model 1A parameters** (new table rows, see "Done" below):
    Be10 f* 0.00191, σ0 0.280, Al26 f* 0.0133, σ0 3.89 (Balco 2017
    Table 1, model 1A α = 1). C14: Lupker et al. 2015 as a pair, f* = 0.134
    with σ0 = 0 (α irrelevant), never mixed with Heisinger's σ0 (Balco 2017
    refit f* = 0.116 is the alternative). Ne21: f* = 0, σ0 = 0.79 mb / 190 =
    0.0042 mb (Balco 2019, Fernandez-Mosquera 2008). Done 2026-12-03:
    rows `f_star`, `f_c`, `f_d`, `sigma0` (microbarn, checked on the PDF
    tables of Balco 2017 and Lupker 2015), `alpha`, `target_atoms` in
    `nuclide_parameters.csv`, exposed as `tcn_params()$muon_model1a`.
    f_C, f_D and N come from Balco's code (Heisinger 2002a not checked,
    PDFs not synced from WebDAV). Model 1B values (v1.1) differ from 1A
    (Balco 2017 Table 1): they will need a model column in the table.
  - **Revised 2026-12-03 (user decision, after testing): `"tabulated"` is
    the default for model 1A, `"fit"` an option.** The 1A stopped-muon
    profile is log-concave over 0 to 650 g/cm² at sea level (local L
    1590 → 1260 g/cm², then increasing) and has a kink at 1 g/cm² at high
    elevation (Balco clamps z < 1 to 1 in LZ): a positive sum of
    exponentials misses it by up to 4% (10 terms, 100 to 1e5 g/cm²), signed
    amplitudes give negative production somewhere on [0, 2e5]. Tabulated:
    250 nodes (200 log-spaced 1 to 1.999e5, 50 linear 0 to 2e4), error
    < 0.2%, last segment extended beyond the last node. Fast muons fit
    to < 1%. Implemented in `prod_profile()` (class `tcn_production`,
    `predict()` method, elements `terms` with `scaled_by`, `table`,
    `scaling_factors` piecewise constant in time, `fit` diagnostics). Original
    decision, kept for the record:
  - **Representation of the 1A profile (first decision):** `"fit"` by default, a sum of
    exponentials fitted per site and per pathway (capture, fast) on the
    tabulated 1A profile (about 200 depths, 0 to 2e4 g/cm², denser near the
    surface). Attenuation lengths fixed on a log grid (about 5 values,
    500 to 20000 g/cm²), non-negative amplitudes by linear least squares on
    relative error (Lawson-Hanson in base R, no new dependency). Stored
    diagnostics: max relative error vs the table (default threshold 1%,
    warning above) and conservation of ∫P dz. Free-L nonlinear fitting
    rejected (ill-conditioned, unstable parameters). Option
    `"tabulated"`: log-linear interpolation on the grid (piecewise
    exponential, semi-analytic in layer 6), also the test reference for the
    fit. Number of terms and threshold are user arguments.
  - Synthesis on α with all values and sources: Obsidian vault,
    `1-projects/declic/tcntools/muons-alpha-synthesis.md`. Layer 6 design
    (profile types, exponential integrator):
    `1-projects/declic/tcntools/layer6_solvers_report.md`.
  - Reference for tests: Balco's MATLAB code accompanying the 2017 paper,
    `muons_code_20170106.zip` from
    hess.ess.washington.edu/repository/muons2016/ (`common/P_mu_total_alpha1.m`,
    no licence file: download it in the fixture script, never commit it),
    run under Octave, fixture in `tests/testthat/fixtures/`. The same
    archive has Balco's own exponential fit (`Figure_14/fit_Pmu_with_exp_1A.m`:
    at most 3 terms, free L, `fminsearch` on absolute error, 50 depths
    linearly spaced): a comparison point for our fixed-L fit.
  - Done 2026-12-03: `prod_muons(depth, params, model, pressure, scaling)`
    (exponential or balco2017_1a, α = 1 or 0.75 with Heisinger β),
    fixtures `balco2017_model1a*.csv` from `balco2017_model1a.m` (+
    `interp1q.m` shim for Octave 11), agreement 1e-4. Balco's code is
    GPL-2 only: TCNtools reimplements from the published equations, never
    translates it line by line. Bug in Balco's `P_mu_total*.m`: the loop
    index `a` overwrites the flux coefficient, so the flux at 2e5 g/cm²
    (`phi_200k`) is practically zero. TCNtools adds it (v0.1.0 did too):
    +1e-5 at the surface, +4e-4 at 1e4, +1.5% at 5e4 g/cm². Tests use the
    internal switch `bottom_flux = FALSE` to compare with the reference.
    Groom et al. (2001): key `groom2001muon` (item SE7KJ3ZA, created in
    the TCNtools collection).
- **Layer 6:** v0.1.0 has no closed-form concentration functions (only the
  numerical `solv_conc_eul` and `solv_conc_lag`), so the analytical `conc_*`
  functions are new code. They take a production profile from layer 5 (see
  "Layer 1 design"), not hard-coded spallation and muon terms.
  Decisions (2026-12-04, branch `layer-06-forward`; design in the Obsidian
  note `1-projects/declic/tcntools/layer6_solvers_report.md`):
  - **Time:** `history` uses forward model time (durations of intervals of
    constant denudation), not ages before present. The conversion to the
    years before 2010 of `scaling_factor()` / `profile$scaling_factors` is done
    once, internally, and tested.
  - **Return shape:** long data frame (`time, z, C`, extensible with
    columns such as nuclide or scenario), for every `conc_*` function, not
    a depth × time matrix.
  - **No `conc_transient`:** merged into `conc_eulerian` (a transient is a
    one-interval history). Exported solvers: `conc_steady_state`,
    `conc_eulerian`, `conc_lagrangian`.
  - **Tabulated profiles (default 1A muons):** exact closed forms on the
    piecewise exponential segments. `conc_eulerian` keeps the amplitude
    recursion for purely exponential profiles and computes each (z, t)
    through the Lagrangian closed form on the particle path otherwise.
    Never substitute the exponential fit (up to 4% error on stopped
    muons). Frame consistency test (Eulerian vs Lagrangian, 1e-10) holds
    for both profile types.
  - **Ne21 with zero denudation at steady state:** `conc_steady_state`
    returns `Inf` with a warning (no saturation without decay), not an
    error.
  - **Time-dependent scaling in `conc_eulerian`** (Lm, later Sf/Sa): yes.
    `profile$scaling_factors` drives both solvers: the intervals of `history` are
    split at the scaling breakpoints, each step stays exact. Convention:
    the end of `history` is the sampling time, i.e. t = 0 in years before
    2010. Scaling constant beyond the last row (as `geomag_history()`
    beyond 10 Ma).
- **36Cl in pure calcite** (issue #11, branch `cl36-calcite`, decided
  2026-12-11): target `"calcite"`, Ca only (no Cl, K, Ti, Fe), so it fits
  `tcn_params()` / `prod_profile()` / `conc_*` unchanged. `target` defaults
  to `NULL` (mineral of the nuclide). Half-life 301 +/- 2 ka (CRONUScalc
  calibration value, NUBASE2020 301.3 +/- 1.5 ka). Spallation: CRONUScalc
  2.1 PsCa0 per scheme (`<scheme>/production/physpars.m`, commit cdbc8f2)
  times the Ca mass fraction 0.40044. Muon model 1A: f* 0.01336541 and
  sigma0 8.234008 microbarn of the **St set used for every scheme** (user
  decision), f_D 0.8486 (k_negpartial36Ca), f_C 0.3612 (CRONUScalc
  capture-probability table), N = Avogadro/100.086. Exponential rates are
  **derived** from model 1A at sea level (0.7788 and 0.2454 at/g/a, user
  decision "option 1"), kept in step by a test. Heisinger laboratory values
  (Schimmelpfennig 2009, f* = 0.045) overestimate production at depth by
  more than 3x (Marrero 2016); Braucher 2011 Table 6 (1.437, 0.982) and
  CREp 36Cl dev (Schimmelpfennig 2022, no exponential) are cited as
  context. Model 1A matches CRONUScalc (Sato fluxes) at sea level to 5e-4
  (fixture `cronuscalc_cl36_muons.csv`), but Sato gives about 23% more
  stopped muons at 800 hPa: the 1A/1B difference.
- **Layer 7** (decided 2026-12-22, branch `layer-07-inversion`, design in
  the Obsidian note `1-projects/declic/tcntools/layers/layer-7-inversion.md`):
  `solve_denudation()` and `solve_exposure()` (then `solve_burial()` in
  layer 8), one row per sample, `status` instead of errors when there is no
  solution. Uncertainties: linear by default, Monte Carlo as an option,
  internal and external. With inheritance and denudation two ages may exist:
  `age` (youngest) and `age_2`. The maximum is where P(depth + eps t, t) =
  lambda C0 (`exposure_peak()`), no numerical maximisation.
  `prod_profile()` keeps the `tcn_params` object (`$params`) for the
  standard deviations. `thickness` and `shielding` are arguments, applied to
  the production profile by the internal `sample_profile()`: muons at
  mid-thickness when tabulated. **Open point, to settle before
  v1.0.0: shielding** multiplies spallation only for now (Balco et al. 2008). CRONUScalc multiplies muons too (`prodz1026.m`): the
  rate differs by 0.6% at 0.95 and 2.7% at 0.8 (10Be, 1000 m, 2e5 at/g).
  Validation: online calculator v3 on five synthetic 10Be samples (fixture
  `cronus_v3_be10.csv`), spallation rate adjusted on one age: St ages within
  0.04% and rates within 0.3%, Lm within 1.2% and 0.9% (different
  geomagnetic history, not investigated further).
- **Review of layers 1 to 7** (2026-12-22, branch `layer-07-inversion`):
  `scaling` is always a scheme name, factors are `scaling_factors`
  (argument of `prod_muons()`, `prod_spallation()`, `prod_profile()`, and
  element of `tcn_production`). `pressure` is limited to 1100 hPa (catches
  Pa). `prod_profile()` warns for factors of another scheme (`rigidity`
  column) and for Lm factors at a single time, `solve_exposure()` for ages
  beyond the table, Monte Carlo for more than 5% of draws without solution
  (quantiles unchanged). Recommended Lm times:
  `c(seq(0, 5e4, by = 100), seq(51000, 2e6, by = 1000))`, ages within 1%
  beyond 1 ka, against 10% with 1000 a steps.
- **Example data:** the v0.1.0 exported dataset `tcn_depth_profiles` (from
  `dev/data/data_external/profiles.ods`) can serve as example data for
  layer 7, even with `depth_profile_mc` deferred.

### Layer 1 design: `tcn_params()`

Decided 2026-10-15. The parameter object describes a nuclide × target ×
scaling scheme system, not a nuclide alone (hence not `tcn_nuclide`):
attenuation lengths depend on the material, production rates on the target
and the calibration.

```r
tcn_params(nuclide = "Be10", scaling = "Sa", ..., target = "quartz")
```

- One nuclide per call (scalar contract); a helper
  `tcn_params_list(c("Be10", "Al26"), ...)` returns a named list (done
  2026-11-19; `...` only accepts parameters shared by all nuclides,
  i.e. attenuation lengths, and errors on nuclide-specific ones, showing
  the replacement code). `...` takes named overrides; an overridden value
  gets source `"user"`.
- Returned S3 object, class `tcn_params`, one sub-list per dependency:

  | Element | Content | Depends on |
  |---|---|---|
  | `$nuclide` | half-life (value, sd), lambda (derived) | nuclide only |
  | `$target` | `"quartz"` or a `tcn_composition` object | |
  | `$scaling` | `"St"`, `"Lm"`, `"Sf"` or `"Sa"` (Borchers et al. 2016 notation) | |
  | `$production` | table of production pathways (below) | nuclide × target × scaling |
  | `$attenuation` | shared defaults (spallation 160 g/cm², ...), overridable | material, particle type |
  | `$source` | provenance of every value (Rdpack key or `"user"`) | |

- `$production` is a table of pathways, not a single number: one row per
  pathway (spallation, stopped muons, fast muons, neutron capture) and target
  element, with reference rate, sd, unit, source. Be10 in quartz is the
  degenerate case (one spallation row on O + Si, plus muon rows); 36Cl adds
  spallation rows on Ca, K, Ti, Fe and a low-energy neutron capture row, so
  it fits without an API change.
- Muon parameters for both representations: exponential approximation
  (P, L for stopped and fast muons) and Balco 2017 parameters (layer 5).
  Both are kept (decision 5 below).
- Methods: `print()` (compact table with references), `validate_tcn_params()`
  (positivity, units, known scheme and target), `as.data.frame()`.
- Storage: one table `data-raw/nuclide_parameters.csv` with columns
  `nuclide, target, parameter, pathway, element, scaling, value, sd, unit,
  reference, checked, note` (`scaling = NA` for scheme-independent
  constants; `checked` = value verified against its source during the
  rewrite), built into
  an internal object read by the constructor.

Chemistry-dependent nuclides (36Cl; also 3He and 21Ne outside quartz),
deferred to v1.x but anticipated now:

- `target` accepts either a mineral name (fixed stoichiometry) or a
  `tcn_composition()` object (target elements Ca, K, Ti, Fe, Cl; bulk rock
  water, B, Gd, Sm, ...). Same parameter class for all downstream functions.
- The constructor only stores and validates numbers. Turning a composition
  and elemental rates into an effective production rate is done by
  dedicated `prod_cl36_*` functions.

Interface between layers 5 and 6: 36Cl neutron-capture production is not
exponential with depth near the surface. Layer 5 therefore returns a
**production profile** (sum of exponential terms, or a function of depth),
and layer 6 models take that profile as input. Quartz nuclides use the
analytical shortcuts (sums of exponentials); other profiles fall back to the
numerical solvers.

Decisions for layer 1 (2026-10-15):

1. **All production rates enter in layer 1**, for every supported scheme
   (they are calibrated literature values). Layers 4a/4b add the
   consistency test against calibration sites.
2. **Nuclides in v1:** Be10, Al26, C14 and Ne21, all in quartz. Ne21 is
   stable: no decay (`lambda = 0`, half-life `Inf`), which downstream
   formulas must handle without dividing by lambda.
3. **Calibration:** Borchers et al. (2016), and only the schemes St, Lm, Sf
   and Sa. Scaling scheme names follow that paper.
4. **Half-lives** (settled 2026-11-19, from the literature check of
   2026-11-14 recorded in the M2 course, `2_cosmogenic_nuclides_systematics.tex`):
   Be10 1.387 ± 0.012 Ma (Chmeleff 2010, Korschinek 2010), Al26
   0.705 ± 0.017 Ma (Nishiizumi 2004, CRONUS value; nuclear compilations give
   0.717 Ma), C14 5700 ± 30 yr (Kutschera 2019, replacing v0.1.0's 5730).
5. **Muons:** the simple exponential approximation (P and L for stopped and
   fast muons) is kept alongside Balco 2017.
6. **Ne21 production rate** (settled 2026-11-19): CRONUScalc values from
   `physpars.m` (Marrero et al. 2016, 21Ne/10Be ratio of Balco and Shuster
   2009 applied to the Borchers 10Be): St 16.63, Lm 16.59, Sf 16.96,
   Sa 16.26 at/g/yr. Muons (decided 2026-11-19, needed for long
   exhumation histories): fast 0.203 at/g/yr, stopped 0 (Balco et al. 2019),
   shared L_fast = 4320 g/cm2. Added on top of the CRONUScalc rate, which
   already includes muons: accepted surface overestimate of about 1.2%,
   documented (option 1, rather than subtracting it from the rates).
   Comparison of the four candidate sources
   (Fenton 2019 SPICE, CRONUScalc, ratio, Balco v3 calculator) in the
   Obsidian vault, `1-projects/declic/tcntools/ne21/ne21-parameters-synthesis.md`.

Still open:

- Check in Borchers et al. (2016) that the Sf / Sa definitions match the
  layer 4b implementation (Sa nuclide-specific, Sf flux-based) before
  coding it.

### Where v0.1.0 functions go

| Layer | v0.1.0 material |
|---|---|
| 1 | `prm`, `Lambda`; `dev/data/packaging_data_internal.R` |
| 2 | `atm_pressure` (ERA40), `angdist`, `d2r`, `r2d` |
| 3 | `get_vdm`, `vdm2rc`, `rc_ndp`; `GMDB` |
| 4a | `scaling_st`, `scaling_lm` |
| 4b (v1.1) | `scaling_lsd`, `sato_*`, `lsdrc`, `solar_modulation`; `Ref_LSD`, `XSectsReedyAll`, `Pal_LSD` |
| 5 | `mu_model1a`, `mu_model1b`, `LZ`, `Rv0`, `E2R`, `phi_v_slhl` |
| 6 | `solv_conc_eul`, `solv_conc_lag` |
| 7 | `solv_ss_eros_eul` |
| 8 | `tnp_curves`, `tnp_ellipse`, `tnp_burial` |
| v1.x | `likelihood1`, `prior1`, `posterior1`, `proposal1`, `run_mcmc1`, `depth_profile_mc`, `soil_mixing.R` |

## Work cycle per layer

```bash
git switch v1 && git switch -c layer-NN-<name>
# write R/, tests/testthat/, examples, vignette if relevant
# devtools::document(); devtools::test(); devtools::check()
# add the new exported functions to the reference index in _pkgdown.yml,
# then pkgdown/build-site.sh (builds docs/, ignored by git)
git push -u origin layer-NN-<name>   # then PR into v1
```

## Progress

- [x] Tag `v0.1.0` set and pushed; README and Binder point to it
- [ ] TCNbook and student lab point to `v0.1.0` (not verifiable from this repo)
- [x] Branch `v1` created, empty skeleton, legacy worktree
- [x] Layer 0: infrastructure
- [x] Layer 1: constants and data
- [x] Layer 2: atmosphere / geometry
- [x] Layer 3: geomagnetism
- [x] Layer 4a: scaling St, Lm
- [x] Layer 5: production at depth
- [x] Layer 6: forward models (PR #10 merged 2026-12-11)
- [x] Layer 7: inversion (PR #13 merged 2026-12-23)
- [ ] Layer 8: two nuclides
- [ ] Switch `v1` → `main`, `v1.0.0`, Zenodo DOI, GitHub Pages, TCNbook
- [ ] v1.1: layer 4b, scaling Sf, Sa (LSD)
- [x] Remote branch `test_holepunch` deleted (2026-12-01);
      `variable_erosion` is fully contained in `v0.1.0`
