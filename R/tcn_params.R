#' Parameters for a nuclide, target and scaling scheme
#'
#' Builds the set of physical parameters needed by the production and
#' concentration functions of the package, for one nuclide in one target
#' and one scaling scheme: half-life and decay constant, sea level high
#' latitude (SLHL) reference production rates, and attenuation lengths.
#' Every value carries its source.
#'
#' Spallation production rates are the calibrated values of
#' \insertCite{borchers2016geological;textual}{TCNtools} (Table 7) for the
#' chosen scaling scheme. They depend on the scheme, so a rate must only be
#' used with the scaling factors of the same scheme. Their uncertainties for
#' \nuclide{10}{Be} and \nuclide{26}{Al} are those of
#' \insertCite{phillips2016cronusearth;textual}{TCNtools}
#' (Tables 3 and 6). No uncertainty is given for \nuclide{14}{C}.
#'
#' Muon production rates are for a simple exponential approximation of
#' production at depth, with one term for stopped (negative) muons and one
#' for fast muons. They do not depend on the spallation scaling scheme.
#' \nuclide{10}{Be} and \nuclide{26}{Al} values are from
#' \insertCite{braucher2011production;textual}{TCNtools}
#' (Table 6, sea level), \nuclide{14}{C} values from
#' \insertCite{lupker2015depthdependence;textual}{TCNtools} (SLHL).
#'
#' Attenuation lengths are not nuclide specific: 160, 1500 and 4320 g/cm2
#' for spallation, stopped muons and fast muons, as used by
#' \insertCite{braucher2011production;textual}{TCNtools}.
#'
#' \nuclide{21}{Ne} is not calibrated by Borchers et al. (2016). Its
#' spallation rates are those of the CRONUScalc program
#' \insertCite{marrero2016cosmogenic}{TCNtools}, which applies the
#' \nuclide{21}{Ne}/\nuclide{10}{Be} production ratio of
#' \insertCite{balco200926al10be21ne;textual}{TCNtools}
#' to the Borchers et al. (2016) \nuclide{10}{Be} rates. Independent
#' estimates agree within a few percent (e.g. 17.0 +/- 1.1 at/g/a for St, 2
#' sigma, from the SPICE calibration). The \nuclide{21}{Ne} fast-muon rate
#' (0.203 at/g/a at sea level, no stopped-muon production) is that of
#' \insertCite{balco2019cosmogenic;textual}{TCNtools}, needed for long
#' exposure or exhumation histories where production at depth matters.
#'
#' \nuclide{36}{Cl} is available in pure calcite (CaCO3, target
#' `"calcite"`), where the only target element is Ca: with no Cl there is
#' no production by low-energy neutron capture, and with no K, Ti or Fe
#' all spallation and muon production is on Ca. Its spallation rates are
#' the Ca rates of the CRONUScalc program (version 2.1 of the calibration
#' of \insertCite{marrero2016cronusearth;textual}{TCNtools}), multiplied
#' by the Ca mass fraction of calcite (0.400). Its muon model 1A
#' parameters \eqn{f^*}{f*} and \eqn{\sigma_0}{sigma0} were fitted by
#' Marrero et al. (2016) to a \nuclide{36}{Cl} profile in nearly pure
#' carbonate, as the laboratory values of Heisinger et al. (2002a, b)
#' overestimate production at depth by a factor of more than three. They
#' were fitted with the spallation rate of the St scheme and are used with
#' every scheme. The exponential muon rates of \nuclide{36}{Cl} are not
#' published values: they are the sea level surface rates of model 1A with
#' these parameters, so that both muon models agree at the surface.
#' Published alternatives (\insertCite{braucher2011production;textual}{TCNtools},
#' \insertCite{schimmelpfennig2009sources;textual}{TCNtools}) are listed
#' in the notes of [tcn_params_table()]. The \nuclide{36}{Cl} calculator of
#' \insertCite{schimmelpfennig2022crep;textual}{TCNtools} also computes
#' muon production with the Heisinger framework rather than an exponential
#' approximation.
#'
#' If a value is missing (`NA`), the function warns. Values can be
#' supplied or replaced through `...`.
#'
#' @param nuclide Character scalar. One of `"Be10"`, `"Al26"`, `"C14"`,
#'   `"Ne21"` (in quartz), `"Cl36"` (in calcite).
#' @param scaling Character scalar. Scaling scheme of the spallation
#'   production rate, following the notation of
#'   \insertCite{borchers2016geological;textual}{TCNtools}: `"St"` (Lal 1991,
#'   Stone 2000), `"Lm"` (time-dependent Lal/Stone), `"Sf"` (Lifton-Sato,
#'   total flux) or `"Sa"` (Lifton-Sato, nuclide specific). No default: the
#'   scheme must be chosen explicitly. The production rates of the four
#'   schemes are available, but TCNtools computes the scaling factors of
#'   `"St"` and `"Lm"` only until version 1.1.
#' @param target Character scalar. Target mineral, `"quartz"` or
#'   `"calcite"`, or `NULL` (default) for the mineral available for the
#'   nuclide: quartz for \nuclide{10}{Be}, \nuclide{26}{Al},
#'   \nuclide{14}{C} and \nuclide{21}{Ne}, calcite for \nuclide{36}{Cl}.
#' @param ... Named overrides of individual parameters. Names are those
#'   listed in the `parameter` column of `as.data.frame()` on the result
#'   (e.g. `half_life`, `production_spallation`, `production_muon_stop`,
#'   `attenuation_spallation`, `sigma0_muon_fast`, `target_atoms`). Each
#'   value is a numeric of length 1 (value) or 2 (value and standard
#'   deviation), in the units of that parameter. Half-life and attenuation
#'   lengths must be strictly positive. An overridden parameter gets the
#'   reference `"user"`. `alpha_muon_fast` and `sigma0_muon_fast` are fitted
#'   together: changing the first one alone gives a warning.
#'
#' @return An object of class `tcn_params`, a list with elements
#' \describe{
#'   \item{`nuclide`}{list with `name`, `half_life` (a) and `lambda`
#'     (decay constant, 1/a), the last two as `c(value, sd)`. `lambda` is
#'     0 for a stable nuclide.}
#'   \item{`target`}{target mineral.}
#'   \item{`scaling`}{scaling scheme.}
#'   \item{`production`}{data frame of SLHL production rates (at/g/a), one
#'     row per pathway (`spallation`, `muon_stop`, `muon_fast`).}
#'   \item{`attenuation`}{data frame of attenuation lengths (g/cm2), one row
#'     per pathway.}
#'   \item{`muon_model1a`}{data frame of the parameters of muon model 1A of
#'     \insertCite{balco2017production;textual}{TCNtools} (Heisinger
#'     framework, \eqn{\alpha = 1}{alpha = 1}): `f_star` (probability of
#'     producing the nuclide by negative muon capture), `f_c` (chemical
#'     compound factor), `f_d` (probability that the muon does not decay
#'     first), `sigma0` (fast-muon cross-section at 1 GeV, microbarn),
#'     `alpha` (energy exponent of that cross-section, tied to `sigma0`) and
#'     `target_atoms` (target atoms per gram, atoms/g), with the target
#'     element.}
#'   \item{`source`}{data frame with one row per parameter: value, standard
#'     deviation, unit, reference key, whether the value was checked against
#'     its source, and notes.}
#' }
#'
#' @section Vectorisation:
#' All arguments are scalars: one call describes one nuclide.
#'
#' @seealso [tcn_params_list()] for several nuclides with one scheme,
#'   [tcn_params_table()] for the table of all values and their sources.
#'
#' @references
#' \insertAllCited{}
#'
#' Half-lives: \insertRef{chmeleff2010determination}{TCNtools},
#' \insertRef{korschinek2010new}{TCNtools},
#' \insertRef{nishiizumi2004preparation}{TCNtools},
#' \insertRef{kutschera2019halflife}{TCNtools},
#' \insertRef{kondev2021nubase2020}{TCNtools}.
#'
#' Muon model 1A parameters: \insertRef{lupker2015depthdependence}{TCNtools},
#' \insertRef{balco2019cosmogenic}{TCNtools},
#' \insertRef{marrero2016cosmogenic}{TCNtools}.
#'
#' @examples
#' be <- tcn_params("Be10", scaling = "St")
#' be
#' be$production
#' be$nuclide$lambda
#'
#' # override a value, e.g. a local production rate calibration
#' tcn_params("Be10", scaling = "St", production_spallation = c(4.2, 0.2))
#'
#' # all parameters with their sources
#' as.data.frame(tcn_params("C14", scaling = "Sa"))
#'
#' # 36Cl in pure calcite (target chosen automatically)
#' cl <- tcn_params("Cl36", scaling = "St")
#' cl$target
#' cl$production
#' @export
tcn_params <- function(nuclide, scaling, ..., target = NULL) {
  tab <- nuclide_parameters
  check_choice(nuclide, sort(unique(stats::na.omit(tab$nuclide))))
  check_choice(scaling, scaling_schemes)
  available <- sort(unique(tab$target[tab$nuclide %in% nuclide]))
  if (is.null(target)) {
    target <- available[1]
  }
  check_choice(target, sort(unique(stats::na.omit(tab$target))))
  if (!target %in% available) {
    stop(sprintf("%s is not available in target \"%s\". Available: %s.",
                 nuclide, target,
                 paste0("\"", available, "\"", collapse = ", ")),
         call. = FALSE)
  }

  keep <- ((tab$nuclide %in% nuclide & tab$target %in% target) |
             is.na(tab$nuclide)) &
    (is.na(tab$scaling) | tab$scaling %in% scaling)
  rows <- tab[keep, ]
  rows$key <- ifelse(is.na(rows$pathway), rows$parameter,
                     paste(rows$parameter, rows$pathway, sep = "_"))
  rows <- apply_overrides(rows, list(...))

  missing <- rows$key[is.na(rows$value)]
  if (length(missing) > 0) {
    warning(sprintf(
      "No value available yet for %s %s: %s. Supply them through `...`.",
      nuclide, target, paste(missing, collapse = ", ")
    ), call. = FALSE)
  }

  hl <- rows[rows$parameter == "half_life", ]
  prod <- rows[rows$parameter == "production", ]
  att <- rows[rows$parameter == "attenuation", ]
  mu <- rows[rows$parameter %in% muon_model1a_parameters, ]

  x <- structure(
    list(
      nuclide = list(
        name = nuclide,
        half_life = c(value = hl$value, sd = hl$sd),
        lambda = c(value = log(2) / hl$value,
                   sd = log(2) * hl$sd / hl$value^2)
      ),
      target = target,
      scaling = scaling,
      production = data.frame(pathway = prod$pathway, value = prod$value,
                              sd = prod$sd, unit = prod$unit),
      attenuation = data.frame(pathway = att$pathway, value = att$value,
                               sd = att$sd, unit = att$unit),
      muon_model1a = data.frame(parameter = mu$parameter,
                                pathway = mu$pathway, element = mu$element,
                                value = mu$value, sd = mu$sd, unit = mu$unit),
      source = data.frame(parameter = rows$key, value = rows$value,
                          sd = rows$sd, unit = rows$unit,
                          reference = rows$reference, checked = rows$checked,
                          note = rows$note)
    ),
    class = "tcn_params"
  )
  validate_tcn_params(x)
}

#' Parameters for several nuclides
#'
#' Calls [tcn_params()] once per nuclide, with the same scaling scheme and
#' target, and returns the results as a named list. Use it for multi-nuclide
#' calculations (e.g. \nuclide{26}{Al}/\nuclide{10}{Be}), so that every
#' nuclide uses the same scheme.
#'
#' @param nuclides Character vector of distinct nuclide names, each one of
#'   the values accepted by [tcn_params()].
#' @param scaling Character scalar. Scaling scheme, as in [tcn_params()].
#' @param target Character scalar or `NULL` (default). Target mineral, as
#'   in [tcn_params()]. With `NULL`, each nuclide gets its own mineral
#'   (e.g. quartz for \nuclide{10}{Be}, calcite for \nuclide{36}{Cl}).
#' @param ... Named overrides passed to [tcn_params()] for every nuclide.
#'   Only parameters shared by all nuclides are accepted (the attenuation
#'   lengths `attenuation_spallation`, `attenuation_muon_stop`,
#'   `attenuation_muon_fast`): a nuclide-specific value such as
#'   `production_spallation` or `half_life` would otherwise be applied to
#'   every nuclide. For a nuclide-specific override, call [tcn_params()] for
#'   that nuclide and replace the list element (see examples).
#'
#' @return A named list of `tcn_params` objects, one per nuclide, in the
#'   order of `nuclides`.
#'
#' @section Vectorisation:
#' `nuclides` is a vector, `scaling` and `target` are scalars.
#'
#' @seealso [tcn_params()] for one nuclide, [tcn_params_table()] for the
#'   table of all values and their sources.
#'
#' @examples
#' p <- tcn_params_list(c("Be10", "Al26"), scaling = "St")
#' names(p)
#' p$Al26$production
#'
#' # shared override: a different spallation attenuation length for all
#' p <- tcn_params_list(c("Be10", "Al26"), scaling = "St",
#'                      attenuation_spallation = 150)
#' p$Be10$attenuation
#'
#' # nuclide-specific override (e.g. a local 10Be production rate):
#' # `...` does not accept it, since it would apply to every nuclide.
#' # Build the list, then rebuild that nuclide and replace it in the list.
#' p <- tcn_params_list(c("Be10", "Al26"), scaling = "St")
#' p$Be10 <- tcn_params("Be10", scaling = "St",
#'                      production_spallation = c(4.2, 0.2))
#' p$Be10$production   # 4.2, reference "user"
#' p$Al26$production   # unchanged
#' @export
tcn_params_list <- function(nuclides, scaling, ..., target = NULL) {
  if (!is.character(nuclides) || length(nuclides) == 0 || anyNA(nuclides)) {
    stop("`nuclides` must be a non-empty character vector without NA.",
         call. = FALSE)
  }
  if (anyDuplicated(nuclides)) {
    stop(sprintf("`nuclides` must not contain duplicates: %s.",
                 paste(unique(nuclides[duplicated(nuclides)]),
                       collapse = ", ")), call. = FALSE)
  }
  overrides <- names(list(...))
  tab <- nuclide_parameters
  key <- paste(tab$parameter, tab$pathway, sep = "_")
  shared <- unique(key[is.na(tab$nuclide)])
  specific <- setdiff(overrides[nzchar(overrides)], shared)
  if (length(specific) > 0) {
    stop(sprintf(paste0(
      "`...` only accepts parameters shared by all nuclides (%s), not: %s.\n",
      "To change it for one nuclide, rebuild that nuclide and replace it ",
      "in the list, e.g.\n",
      "  p <- tcn_params_list(%s, scaling = \"%s\")\n",
      "  p$%s <- tcn_params(\"%s\", scaling = \"%s\", %s = ...)"),
      paste(shared, collapse = ", "), paste(specific, collapse = ", "),
      deparse(nuclides), scaling,
      nuclides[1], nuclides[1], scaling, specific[1]),
      call. = FALSE)
  }
  out <- lapply(nuclides, function(n) {
    tcn_params(n, scaling = scaling, ..., target = target)
  })
  names(out) <- nuclides
  out
}

#' @export
print.tcn_params <- function(x, ...) {
  cat(sprintf("<tcn_params> %s in %s, scaling scheme %s\n",
              x$nuclide$name, x$target, x$scaling))
  s <- x$source
  out <- data.frame(
    parameter = s$parameter,
    value = formatC(s$value, digits = 4, format = "g"),
    sd = ifelse(is.na(s$sd), "", formatC(s$sd, digits = 3, format = "g")),
    unit = s$unit,
    reference = format_reference(s$reference)
  )
  print(out, row.names = FALSE, right = FALSE)
  cat(sprintf("decay constant: %s 1/a\n",
              formatC(x$nuclide$lambda[["value"]], digits = 4, format = "g")))
  invisible(x)
}

# Full citation keys (those of inst/REFERENCES.bib, i.e. the Better BibTeX
# keys of the Zotero library), ";" -> ", ", NA -> "".
# "chmeleff2010determination;korschinek2010new" ->
# "chmeleff2010determination, korschinek2010new"
format_reference <- function(reference) {
  ifelse(is.na(reference), "", gsub(";", ", ", reference, fixed = TRUE))
}

#' @export
as.data.frame.tcn_params <- function(x, ...) {
  cbind(nuclide = x$nuclide$name, target = x$target, scaling = x$scaling,
        x$source)
}

# Scaling schemes, notation of Borchers et al. (2016)
scaling_schemes <- c("St", "Lm", "Sf", "Sa")

check_choice <- function(x, choices) {
  arg <- deparse(substitute(x))
  if (!is.character(x) || length(x) != 1 || is.na(x) || !x %in% choices) {
    stop(sprintf("`%s` must be one of %s.", arg,
                 paste0("\"", choices, "\"", collapse = ", ")),
         call. = FALSE)
  }
  invisible(x)
}

apply_overrides <- function(rows, overrides) {
  if (length(overrides) == 0) {
    return(rows)
  }
  nm <- names(overrides)
  if (is.null(nm) || any(nm == "")) {
    stop("All parameters in `...` must be named.", call. = FALSE)
  }
  unknown <- setdiff(nm, rows$key)
  if (length(unknown) > 0) {
    stop(sprintf("Unknown parameter(s) in `...`: %s. Valid names: %s.",
                 paste(unknown, collapse = ", "),
                 paste(rows$key, collapse = ", ")),
         call. = FALSE)
  }
  if (anyDuplicated(nm)) {
    stop(sprintf("Parameter(s) given more than once in `...`: %s.",
                 paste(unique(nm[duplicated(nm)]), collapse = ", ")),
         call. = FALSE)
  }
  alpha <- rows$value[rows$parameter == "alpha"]
  for (k in nm) {
    v <- overrides[[k]]
    if (!is.numeric(v) || !length(v) %in% 1:2 || anyNA(v) || any(v < 0)) {
      stop(sprintf(paste("`%s` must be a non-negative numeric of length 1",
                         "(value) or 2 (value, sd)."), k),
           call. = FALSE)
    }
    # an infinite half-life is that of a stable nuclide
    if (any(is.infinite(if (k == "half_life") v[-1L] else v))) {
      stop(sprintf("`%s` must be finite.", k), call. = FALSE)
    }
    i <- match(k, rows$key)
    if (rows$parameter[i] %in% c("half_life", "attenuation") && v[1] == 0) {
      stop(sprintf("`%s` must be > 0 (%s).", k, rows$unit[i]), call. = FALSE)
    }
    rows$value[i] <- v[1]
    rows$sd[i] <- if (length(v) == 2) v[2] else NA_real_
    rows$reference[i] <- "user"
    rows$checked[i] <- NA
    rows$note[i] <- "User-supplied value"
  }
  # alpha and sigma0 are fitted together
  if (rows$value[rows$parameter == "alpha"] != alpha &&
      !"sigma0_muon_fast" %in% nm &&
      rows$value[rows$parameter == "sigma0"] > 0) {
    warning("`alpha_muon_fast` is changed without `sigma0_muon_fast`: the ",
            "cross-section at 1 GeV is only valid with the alpha it was ",
            "fitted with. Give both.", call. = FALSE)
  }
  rows
}

validate_tcn_params <- function(x) {
  stopifnot(
    inherits(x, "tcn_params"),
    x$scaling %in% scaling_schemes,
    is.na(x$nuclide$half_life[["value"]]) || x$nuclide$half_life[["value"]] > 0,
    all(is.na(x$production$value) | x$production$value >= 0),
    all(is.na(x$attenuation$value) | x$attenuation$value > 0),
    setequal(x$production$pathway, c("spallation", "muon_stop", "muon_fast")),
    setequal(x$attenuation$pathway, c("spallation", "muon_stop", "muon_fast")),
    setequal(x$muon_model1a$parameter, muon_model1a_parameters),
    all(is.na(x$muon_model1a$value) | x$muon_model1a$value >= 0)
  )
  x
}

# Parameters of the Heisinger muon framework (Balco 2017 model 1A)
muon_model1a_parameters <- c("f_star", "f_c", "f_d", "sigma0", "alpha",
                             "target_atoms")
