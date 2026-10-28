# scar_baseline.R -- look up the random interval of SPI, ER or IR at a scar
# count, and say whether an observed value clears it.
#
# Reads the baseline unit's output (results/baseline/): baseline_quantiles_fine.csv
# (19 probability levels per parameter and n = 3..200, the source of every
# number returned) and baseline_table.csv (the reader-facing table, read only
# to check that it agrees with the grid). Values between tabulated n are
# interpolated in log n; n above the table is an error. The null is isotropic:
# directions uniform on the sphere.

.BASELINE_PARAMS <- c("SPI", "ER", "IR")

# which way a real specimen has to depart to be non-random
.BASELINE_SIGNAL_SIDE <- c(SPI = "above", ER = "above", IR = "below")

.BASELINE_FILES <- c(quantiles = "baseline_quantiles_fine.csv",
                     table     = "baseline_table.csv")

.baseline_path <- function(file) here::here("results", "baseline", file)

# base R's parser is correctly rounded (readr's fast parser is off by one unit
# in the last place on a few of these values), so the lookup and the published
# table agree to the bit
.baseline_read <- function(file, ...) {
  p <- .baseline_path(file)
  if (!file.exists(p)) {
    stop("the baseline has not been generated yet: ", p, " is missing. ",
         "Run analysis/scripts/baseline.R.", call. = FALSE)
  }
  utils::read.csv(p, stringsAsFactors = FALSE, ...)
}

# filled on first use
.baseline_cache <- new.env(parent = emptyenv())

.baseline_quantiles <- function() {
  if (!is.null(.baseline_cache[["quantiles"]])) return(.baseline_cache[["quantiles"]])
  d <- .baseline_read(.BASELINE_FILES[["quantiles"]])
  .baseline_cache[["quantiles"]] <- d
  d
}

.baseline_data <- function(which) {
  if (!is.null(.baseline_cache[[which]])) return(.baseline_cache[[which]])
  d <- switch(which,
              quantiles = .baseline_quantiles(),
              table     = .baseline_table(),
              stop("unknown baseline table ", which, call. = FALSE))
  .baseline_cache[[which]] <- d
  d
}

# drop the cache (needed only if results/baseline/ is rewritten in a session)
scar_baseline_reset <- function() {
  rm(list = ls(.baseline_cache, all.names = TRUE), envir = .baseline_cache)
  invisible(NULL)
}

# Five of the nineteen probability levels, one row per (null, parameter, n).
.baseline_table <- function() {
  fine <- .baseline_quantiles()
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
  tab$baseline_source <- ifelse(tab$null == "isotropic" & tab$parameter == "SPI",
                                "analytic", "simulated")
  tab <- tab[order(match(tab$null, c("inward", "isotropic")),
                   match(tab$parameter, .BASELINE_PARAMS), tab$n), ]
  rownames(tab) <- NULL

  if (anyNA(tab$null_median) || anyNA(tab$null_lower05) ||
      anyNA(tab$null_upper95) || anyNA(tab$null_p05) || anyNA(tab$null_p95)) {
    stop("baseline_quantiles_fine.csv is missing one of the five headline ",
         "probability levels for at least one (null, parameter, n).", call. = FALSE)
  }
  if (anyNA(tab$signal_side)) {
    stop("baseline_quantiles_fine.csv carries a parameter this lookup does not ",
         "know: ", paste(unique(tab$parameter[is.na(tab$signal_side)]),
                         collapse = ", "), call. = FALSE)
  }
  .baseline_check_against_published(tab)
  tab
}

# Every row of baseline_table.csv must appear in the grid-derived table with
# the same numbers; a mismatch means results/baseline/ is half stale.
.baseline_check_against_published <- function(tab) {
  pub <- .baseline_read(.BASELINE_FILES[["table"]], comment.char = "#")
  key <- function(d, null) paste(null, d$parameter, d$n, sep = "\r")
  m <- match(key(pub, "isotropic"), key(tab, tab$null))
  if (anyNA(m)) {
    stop("baseline_table.csv has ", sum(is.na(m)), " row(s) with no match in ",
         "baseline_quantiles_fine.csv: results/baseline/ is inconsistent.",
         call. = FALSE)
  }
  for (cc in c("null_median", "null_lower05", "null_upper95",
               "null_p05", "null_p95", "signal_side", "baseline_source")) {
    if (!identical(tab[[cc]][m], pub[[cc]])) {
      bad <- which(tab[[cc]][m] != pub[[cc]])[1]
      stop("baseline_table.csv and baseline_quantiles_fine.csv disagree on ",
           cc, " (e.g. ", pub$parameter[bad], " at n = ", pub$n[bad],
           "): results/baseline/ is half stale.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# linear in log n between tabulated counts
.interp_logn <- function(nn, yy, n) stats::approx(log(nn), yy, xout = log(n))$y

# Where the observed value sits inside the null, as a percentile: all nineteen
# levels are moved to n first, then inverted.
.null_percentile <- function(null, parameter, value, n) {
  fq <- .baseline_data("quantiles")
  f <- fq[fq$null == null & fq$parameter == parameter, ]
  if (!nrow(f)) return(NA_real_)
  probs <- sort(unique(f$prob))
  n_grid <- sort(unique(f$n))
  nq <- max(n, min(n_grid))
  qn <- vapply(probs, function(p) {
    g <- f[f$prob == p, ]
    g <- g[order(g$n), ]
    stats::approx(log(g$n), g$q, xout = log(nq))$y
  }, numeric(1))
  if (anyNA(qn)) return(NA_real_)
  # adjacent levels can cross by a hair; cummax makes the function monotone
  qn <- cummax(qn[order(probs)])
  pct <- stats::approx(qn, probs, xout = value, rule = 2, ties = "ordered")$y
  round(100 * pct, 2)
}

#' Baseline for a scar-pattern value
#'
#' @param parameter  one of SPI, ER, IR (case-insensitive)
#' @param value      the observed value, one number
#' @param n          the number of vectors that entered the computation, 3..200
#' @return a list: null_median, bound, bound_type, bound_1sided5pct, band95,
#'   signal_side, percentile, verdict, source, baseline_source, note
scar_baseline <- function(parameter, value, n) {
  if (length(parameter) != 1L || !is.character(parameter)) {
    stop("`parameter` must be a single parameter name, one of: ",
         paste(.BASELINE_PARAMS, collapse = ", "), call. = FALSE)
  }
  i <- match(tolower(parameter), tolower(.BASELINE_PARAMS))
  if (is.na(i)) {
    stop("unknown parameter ", parameter, ". Use one of: ",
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
  null <- "isotropic"

  tab <- .baseline_data("table")
  d <- tab[tab$null == null & tab$parameter == parameter, ]
  d <- d[order(d$n), ]
  if (!nrow(d)) {
    stop("no baseline stored for ", parameter, " under the ", null, " null",
         call. = FALSE)
  }
  if (n > max(d$n)) {
    stop("n = ", n, " is above the simulated table (n = 3..", max(d$n),
         "); no random interval is given there.", call. = FALSE)
  }
  signal_side <- d$signal_side[1]

  src <- if (any(abs(d$n - n) < 1e-9)) "table" else "interpolated"
  null_median <- .interp_logn(d$n, d$null_median,  n)
  lo  <- .interp_logn(d$n, d$null_lower05, n)
  hi  <- .interp_logn(d$n, d$null_upper95, n)
  lo1 <- .interp_logn(d$n, d$null_p05,     n)
  hi1 <- .interp_logn(d$n, d$null_p95,     n)
  basis <- if ("baseline_source" %in% names(d)) d$baseline_source[1] else "simulated"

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

  list(parameter = parameter, value = value, n = n,
       null_median = unname(null_median),
       bound = bound, bound_type = bound_type, bound_1sided5pct = bound_1sided,
       band95 = c(lower05 = unname(lo), upper95 = unname(hi)),
       signal_side = signal_side,
       percentile = .null_percentile(null, parameter, value, n),
       verdict = if (non_random) "non-random" else
         "indistinguishable from random",
       source = src, baseline_source = basis,
       note = paste("The isotropic null is an absolute floor:",
                    "non-random means more organised than no organisation",
                    "at all, not more organised than the geometry of this",
                    "core alone would produce."))
}

# The random level of the rarefied indices (m = 3): the mean of each index over
# random cores of 3 scars, read from results/baseline/null_quantiles.csv.
rarefied_random_level <- function() {
  q <- .baseline_read("null_quantiles.csv")
  q <- q[q$null == "isotropic" & q$n == 3L & q$parameter %in% .BASELINE_PARAMS, ]
  if (nrow(q) != length(.BASELINE_PARAMS))
    stop("null_quantiles.csv has no single n = 3 row for each of ",
         paste(.BASELINE_PARAMS, collapse = ", "), call. = FALSE)
  stats::setNames(q$mean[match(.BASELINE_PARAMS, q$parameter)], .BASELINE_PARAMS)
}
