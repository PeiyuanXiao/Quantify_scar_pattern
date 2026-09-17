# R/null_model/scar_baseline.R
# -----------------------------------------------------------------------------
# scar_baseline() -- look up what a scar-pattern value would be on a core with
# NO directional organisation, and say whether the observed value clears it.
#
# WHY IT LIVES HERE. This function is a reader for results/baseline/, and
# results/baseline/ is produced by this project's simulation (10a -> 10 -> 10b).
# It was briefly shipped inside the spharmlithic package with its own copies of
# the three CSVs; that split the lookup from the simulation that defines it, so
# the two could drift apart silently and every change meant reinstalling a
# package. The function now sits beside the simulation, reads the simulation's
# own output, and is sourced by null_common.R, so every stage of this module --
# and any reader with a clone of this repository -- gets exactly the numbers
# the simulation last wrote. Nothing is copied anywhere.
#
# THE THREE INPUTS, all under results/baseline/ and all written by
# 10b_baseline_final.R:
#
#   baseline_quantiles_fine.csv  19 probability levels per (null, parameter, n).
#                                THE SOURCE OF TRUTH. Everything the lookup
#                                table carries is five of these nineteen levels,
#                                and the percentile in the return value is
#                                interpolated from all nineteen.
#   baseline_fits.csv            asymptote + s * a * n^(-b), one row per
#                                probability level, for n past the tabulated
#                                range.
#   baseline_table.csv           the reader-facing table. NOT a second source:
#                                it carries only the four isotropic ratio
#                                parameters, and it is read here purely as a
#                                CHECK that the table a reader sees and the
#                                grid this function interpolates agree exactly.
#                                A mismatch means results/baseline/ is half
#                                stale -- 10b rewrote one file and not the
#                                other -- which is precisely the drift that
#                                shipping copies into a package used to hide.
#
# WHAT IT RETURNS. The null median at that n, the relevant one-sided bound, the
# 95% band, where the value sits inside the null as a percentile, and a verdict
# string. Values inside the tabulated range are interpolated in log n; past it
# the fitted formula takes over and the call warns, because an extrapolation
# should never be silent.
#
# THE TWO NULLS. constrained = FALSE is the isotropic null: directions uniform
# on the sphere. constrained = TRUE is the inward null, in which a removal
# cannot point off the core; it exists only for CPI and PRA, which are the only
# two parameters that take a basis at all.
#
# Reads nothing but results/baseline/. Writes nothing. Sourced by null_common.R.
# -----------------------------------------------------------------------------

.BASELINE_PARAMS <- c("SPI", "Elong", "Iso", "P_gird", "CPI", "PRA")

# Which way a real specimen has to depart to be non-random. PRA is the one
# parameter with no organised end -- a removal can be too steep or too flat and
# neither is "more knapped" -- so it is judged two-sided.
.BASELINE_SIGNAL_SIDE <- c(SPI = "above", Elong = "above", Iso = "below",
                           P_gird = "above", CPI = "above", PRA = "either")

# marker the null_common.R assertion checks, so a stale installed copy of this
# function cannot quietly stand in for it
.SCAR_BASELINE_IMPL <- "Core_reduction_framework:R/null_model/scar_baseline.R"

# --- input files ---------------------------------------------------------------

.BASELINE_FILES <- c(quantiles = "baseline_quantiles_fine.csv",
                     fits      = "baseline_fits.csv",
                     table     = "baseline_table.csv")

.baseline_path <- function(file) here::here("results", "baseline", file)

# The CSVs are parsed with utils::read.csv rather than readr::read_csv on
# purpose: base R's parser is correctly rounded, readr's fast float parser is
# off by one unit in the last place on a few percent of these values, and the
# whole point of this file is that the lookup and the published table agree to
# the bit.
.baseline_read <- function(file, ...) {
  p <- .baseline_path(file)
  if (!file.exists(p)) {
    stop("the baseline reference has not been generated yet: '", p,
         "' is missing.\n  Run R/null_model/10b_baseline_final.R (which needs ",
         "10a_iso_extension.R and 10_baseline_table.R before it), or the whole ",
         "module with R/null_model/run_all.R.", call. = FALSE)
  }
  utils::read.csv(p, stringsAsFactors = FALSE, ...)
}

# --- the cache -----------------------------------------------------------------
# One environment, filled on first use. Every stage of this module calls
# scar_baseline() once per specimen x parameter -- several hundred times in
# 14_verdicts.R alone -- and re-reading three CSVs each time would dominate the
# runtime of the stage.

.baseline_cache <- new.env(parent = emptyenv())

.baseline_data <- function(which) {
  if (!is.null(.baseline_cache[[which]])) return(.baseline_cache[[which]])
  d <- switch(which,
              quantiles = .baseline_read(.BASELINE_FILES[["quantiles"]]),
              fits      = .baseline_read(.BASELINE_FILES[["fits"]]),
              table     = .baseline_table(),
              stop("unknown baseline table '", which, "'", call. = FALSE))
  .baseline_cache[[which]] <- d
  d
}

# Drop everything the cache holds. Only needed if results/baseline/ is
# regenerated inside a live session, which is what run_all.R does.
scar_baseline_reset <- function() {
  rm(list = ls(.baseline_cache, all.names = TRUE), envir = .baseline_cache)
  invisible(NULL)
}

# --- the lookup table ----------------------------------------------------------
# Five of the nineteen probability levels, one row per (null, parameter, n).
# The one-sided 5% points come along with the 95% band edges, so a reader who
# wants the exact 5% test rather than the conservative 2.5% one has it.

.baseline_table <- function() {
  fine <- .baseline_data("quantiles")
  col_of <- function(p) {
    ifelse(abs(p - 0.025) < 1e-9, "null_lower05",
    ifelse(abs(p - 0.05)  < 1e-9, "null_p05",
    ifelse(abs(p - 0.5)   < 1e-9, "null_median",
    ifelse(abs(p - 0.95)  < 1e-9, "null_p95",
    ifelse(abs(p - 0.975) < 1e-9, "null_upper95", NA_character_)))))
  }
  f <- fine[!is.na(col_of(fine$prob)), ]
  f$col <- col_of(f$prob)
  key <- paste(f$null, f$parameter, f$n, sep = "\r")
  ukey <- unique(key)
  i <- match(ukey, key)
  tab <- data.frame(null = f$null[i], parameter = f$parameter[i], n = f$n[i],
                    stringsAsFactors = FALSE)
  for (cc in c("null_median", "null_lower05", "null_upper95",
               "null_p05", "null_p95")) {
    g <- f[f$col == cc, ]
    tab[[cc]] <- g$q[match(ukey, paste(g$null, g$parameter, g$n, sep = "\r"))]
  }
  tab$signal_side <- unname(.BASELINE_SIGNAL_SIDE[tab$parameter])
  # SPI's rows are the exact finite-n random-flight law, not a simulation; the
  # distinction is reported so a reader is never told a closed form was sampled.
  tab$baseline_source <- ifelse(tab$null == "isotropic" & tab$parameter == "SPI",
                                "analytic", "simulated")
  tab <- tab[order(match(tab$null, c("inward", "isotropic")),
                   match(tab$parameter, .BASELINE_PARAMS), tab$n), ]
  rownames(tab) <- NULL

  if (anyNA(tab$null_median) || anyNA(tab$null_lower05) ||
      anyNA(tab$null_upper95) || anyNA(tab$null_p05) || anyNA(tab$null_p95)) {
    stop("baseline_quantiles_fine.csv is missing one of the five headline ",
         "probability levels for at least one (null, parameter, n). Rerun ",
         "R/null_model/10b_baseline_final.R.", call. = FALSE)
  }
  if (anyNA(tab$signal_side)) {
    stop("baseline_quantiles_fine.csv carries a parameter this lookup does not ",
         "know: ", paste(unique(tab$parameter[is.na(tab$signal_side)]),
                         collapse = ", "), call. = FALSE)
  }
  .baseline_check_against_published(tab)
  tab
}

# The check that results/baseline/ is internally consistent: every row of the
# reader-facing baseline_table.csv must appear in the grid-derived table with
# the same numbers. baseline_table.csv carries only the four isotropic ratio
# parameters, so this checks that subset and no more -- but it is the subset a
# reader actually reads off the page, so it is the one that matters.
.baseline_check_against_published <- function(tab) {
  pub <- .baseline_read(.BASELINE_FILES[["table"]], comment.char = "#")
  key <- function(d, null) paste(null, d$parameter, d$n, sep = "\r")
  m <- match(key(pub, "isotropic"), key(tab, tab$null))
  if (anyNA(m)) {
    stop("baseline_table.csv has ", sum(is.na(m)), " row(s) with no match in ",
         "baseline_quantiles_fine.csv -- results/baseline/ is inconsistent. ",
         "Rerun R/null_model/10b_baseline_final.R.", call. = FALSE)
  }
  for (cc in c("null_median", "null_lower05", "null_upper95",
               "null_p05", "null_p95", "signal_side", "baseline_source")) {
    if (!identical(tab[[cc]][m], pub[[cc]])) {
      bad <- which(tab[[cc]][m] != pub[[cc]])[1]
      stop("baseline_table.csv and baseline_quantiles_fine.csv disagree on ",
           cc, " (e.g. ", pub$parameter[bad], " at n = ", pub$n[bad],
           "): results/baseline/ is half stale. Rerun ",
           "R/null_model/10b_baseline_final.R.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# --- interpolation and extrapolation -------------------------------------------

# Inside the table, linear in log n. The bands narrow roughly as a power of n,
# so log n is the scale on which they are closest to straight, and every
# tabulated n from 3 to 60 is an integer step anyway -- the interpolation only
# ever bridges the gaps above 60 in Iso's five-step region.
.interp_logn <- function(nn, yy, n) stats::approx(log(nn), yy, xout = log(n))$y

# Past the table: asymptote + s * a * n^(-b), the form fitted in 10b.
.from_fit <- function(fits, null, parameter, prob, n) {
  r <- fits[fits$null == null & fits$parameter == parameter &
              abs(fits$prob - prob) < 1e-12, ]
  if (!nrow(r)) return(NA_real_)
  r$asymptote[1] + r$s[1] * r$a[1] * n^(-r$b[1])
}

# Where the observed value sits inside the null, as a percentile. The whole
# quantile function is moved to the requested n first -- all nineteen levels --
# so a percentile quoted past the table is the percentile at that n and not
# the percentile at the last tabulated one.
.null_percentile <- function(null, parameter, value, n, fits) {
  fq <- .baseline_data("quantiles")
  f <- fq[fq$null == null & fq$parameter == parameter, ]
  if (!nrow(f)) return(NA_real_)
  probs <- sort(unique(f$prob))
  n_grid <- sort(unique(f$n))
  qn <- if (n > max(n_grid)) {
    vapply(probs, function(p) .from_fit(fits, null, parameter, p, n), numeric(1))
  } else {
    nq <- max(n, min(n_grid))
    vapply(probs, function(p) {
      g <- f[f$prob == p, ]
      g <- g[order(g$n), ]
      stats::approx(log(g$n), g$q, xout = log(nq))$y
    }, numeric(1))
  }
  if (anyNA(qn)) return(NA_real_)
  # a fitted quantile function can cross itself by a hair at adjacent levels;
  # cummax makes it monotone before it is inverted
  qn <- cummax(qn[order(probs)])
  pct <- stats::approx(qn, probs, xout = value, rule = 2, ties = "ordered")$y
  round(100 * pct, 2)
}

# --- the function itself -------------------------------------------------------

#' Baseline for a scar-pattern value
#'
#' @param parameter  one of SPI, Elong, Iso, P_gird, CPI, PRA (case-insensitive)
#' @param value      the observed value, one number
#' @param n          the number of vectors that entered the computation, >= 3
#' @param constrained TRUE for the inward-constrained null (CPI and PRA only)
#' @return a list: null_median, bound, bound_type, bound_1sided5pct, band95,
#'   signal_side, percentile, verdict, source, baseline_source, note
scar_baseline <- function(parameter, value, n, constrained = FALSE) {
  if (length(parameter) != 1L || !is.character(parameter)) {
    stop("`parameter` must be a single parameter name, one of: ",
         paste(.BASELINE_PARAMS, collapse = ", "), call. = FALSE)
  }
  i <- match(tolower(parameter), tolower(.BASELINE_PARAMS))
  if (is.na(i)) {
    stop("unknown parameter '", parameter, "'. Use one of: ",
         paste(.BASELINE_PARAMS, collapse = ", "), call. = FALSE)
  }
  parameter <- .BASELINE_PARAMS[i]

  if (length(value) != 1L || !is.numeric(value) || is.na(value)) {
    stop("`value` must be a single non-missing number. For many specimens, ",
         "call scar_baseline() once each (e.g. with Map()).", call. = FALSE)
  }
  if (length(n) != 1L || !is.numeric(n) || is.na(n) || n < 3) {
    stop("`n` must be a single number and at least 3; the baseline is not ",
         "defined below three vectors.", call. = FALSE)
  }
  if (!isTRUE(constrained) && !isFALSE(constrained)) {
    stop("`constrained` must be TRUE or FALSE", call. = FALSE)
  }
  if (constrained && !parameter %in% c("CPI", "PRA")) {
    warning("`constrained` applies only to CPI and PRA; ignoring it for ",
            parameter, call. = FALSE)
    constrained <- FALSE
  }
  null <- if (constrained) "inward" else "isotropic"

  tab  <- .baseline_data("table")
  fits <- .baseline_data("fits")

  d <- tab[tab$null == null & tab$parameter == parameter, ]
  d <- d[order(d$n), ]
  if (!nrow(d)) {
    stop("no baseline stored for ", parameter, " under the ", null, " null",
         call. = FALSE)
  }
  signal_side <- d$signal_side[1]

  n_max <- max(d$n)
  if (n > n_max) {
    warning("n = ", n, " is past the simulated table (max ", n_max,
            "); values come from the fitted formula ",
            "asymptote + s * a * n^(-b). Its accuracy out of range is reported ",
            "in results/baseline/baseline_fit_check.csv and ",
            "iso_extension_check.csv.", call. = FALSE)
    src <- "formula"
    null_median <- .from_fit(fits, null, parameter, 0.5,   n)
    lo  <- .from_fit(fits, null, parameter, 0.025, n)
    hi  <- .from_fit(fits, null, parameter, 0.975, n)
    lo1 <- .from_fit(fits, null, parameter, 0.05,  n)
    hi1 <- .from_fit(fits, null, parameter, 0.95,  n)
  } else {
    src <- if (any(abs(d$n - n) < 1e-9)) "table" else "interpolated"
    null_median <- .interp_logn(d$n, d$null_median,  n)
    lo  <- .interp_logn(d$n, d$null_lower05, n)
    hi  <- .interp_logn(d$n, d$null_upper95, n)
    lo1 <- .interp_logn(d$n, d$null_p05,     n)
    hi1 <- .interp_logn(d$n, d$null_p95,     n)
  }

  basis <- if (src == "formula") {
    if (parameter == "SPI") "analytic (chi-square limit)" else "fitted formula"
  } else if ("baseline_source" %in% names(d)) {
    d$baseline_source[1]
  } else {
    "simulated"
  }

  bound <- switch(signal_side,
                  above  = c(upper95 = hi),
                  below  = c(lower05 = lo),
                  either = c(lower05 = lo, upper95 = hi))
  bound_type <- switch(signal_side, above = "upper95", below = "lower05",
                       either = "both")
  bound_1sided <- switch(signal_side,
                         above  = c(p95 = hi1),
                         below  = c(p05 = lo1),
                         either = c(p05 = lo1, p95 = hi1))
  non_random <- switch(signal_side,
                       above  = value > hi,
                       below  = value < lo,
                       either = value < lo || value > hi)

  list(parameter = parameter, value = value, n = n, constrained = constrained,
       null_median = unname(null_median),
       bound = bound, bound_type = bound_type, bound_1sided5pct = bound_1sided,
       band95 = c(lower05 = unname(lo), upper95 = unname(hi)),
       signal_side = signal_side,
       percentile = .null_percentile(null, parameter, value, n, fits),
       verdict = if (non_random) "non-random" else
         "indistinguishable from random",
       source = src, baseline_source = basis,
       note = paste("The isotropic null is an absolute floor:",
                    "'non-random' means more organised than no organisation",
                    "at all, not more organised than this core's geometry",
                    "alone would produce."))
}

attr(scar_baseline, "scar_baseline_impl") <- .SCAR_BASELINE_IMPL
