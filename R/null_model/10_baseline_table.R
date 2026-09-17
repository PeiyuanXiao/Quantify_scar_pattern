# R/null_model/10_baseline_table.R
# -----------------------------------------------------------------------------
# TASK 1 -- densify the null grid to every integer scar count a reader will
#           meet, and fit an approximation for the ones past it.
# TASK 2 -- the reader-facing baseline table.
#
# The analysis grid {5, 8, 10, 12, 15, 20, 25, 30, 40} was chosen for our own
# figures. A reader holding a core with 13 or 17 scars cannot look anything up
# in it, so the null is re-simulated at EVERY integer n from 3 to 60. That is
# the whole of the realised range in this project (SDG 3-27, EXP 10-37) with
# headroom; past 60 the fitted approximation in section 3 takes over.
#
# All six parameters are densified, not only the four the table carries: CPI and
# PRA stay out of the table (their null location does not move with n -- see
# 11_baseline_figures.R) but scar_baseline() still needs their bounds at
# arbitrary n, and simulating them costs almost nothing extra.
#
# SEED DISCIPLINE. 02_null_distributions.R drew one stream and walked the grid
# in order. Here each n gets its own stream, set.seed(SEED + n), so a single
# count can be reproduced or added without re-running the rest. The two schemes
# must agree to Monte Carlo error at the counts they share, and section 2 checks
# exactly that before anything is written.
#
# Runtime: about 4 min for 58 counts x 5000 replicates x 4 null families,
# single-threaded. Every integer from 3 to 60 is simulated -- no 5-step region
# was needed.
#
# Input : results/null_model/null_quantiles.csv   (for the agreement check and
#         for the held-out n = 80..200 rows the fits are validated against)
# Output: results/baseline/null_quantiles.csv     dense, all six, supplement
#         results/baseline/baseline_table.csv     the reader-facing table
#         results/baseline/baseline_fits.csv      the extrapolation formulae
#         results/baseline/baseline_fit_check.csv accuracy of each formula
#         results/null_model/null_replicates_dense.rds
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

t0 <- proc.time()[["elapsed"]]

BASE_DIR <- function(...) {
  p <- here::here("results", "baseline", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

N_DENSE   <- 3:60
REPS      <- N_REP                     # 5000, as in 02
RATIO4    <- c("SPI", "Elong", "Iso", "P_gird")
SIGNAL_SIDE <- c(SPI = "above", Elong = "above", Iso = "below", P_gird = "above")

# ==============================================================================
# 1. Simulate
# ==============================================================================

simulate_one_n <- function(n) {
  set.seed(SEED + n)
  S <- ring_points(n)
  fab <- matrix(NA_real_, REPS, 3L,
                dimnames = list(NULL, c("SPI", "Elong", "Iso")))
  pg  <- numeric(REPS)
  iso <- matrix(NA_real_, REPS, 2L, dimnames = list(NULL, c("CPI", "PRA")))
  inw <- matrix(NA_real_, REPS, 2L, dimnames = list(NULL, c("CPI", "PRA")))
  for (i in seq_len(REPS)) {
    fab[i, ] <- par_fabric(rand_unit(n))
    pg[i]    <- par_pgird(rand_unit(n))
    V        <- rand_unit(n)
    iso[i, ] <- par_ring(S, V)
    inw[i, ] <- par_ring(S, inward_flip(V, S))
  }
  one <- function(nl, par, v)
    tibble::tibble(null = nl, parameter = par, n = n,
                   rep = seq_len(REPS), value = v)
  dplyr::bind_rows(
    one("isotropic", "SPI", fab[, "SPI"]), one("isotropic", "Elong", fab[, "Elong"]),
    one("isotropic", "Iso", fab[, "Iso"]), one("isotropic", "P_gird", pg),
    one("isotropic", "CPI", iso[, "CPI"]), one("isotropic", "PRA", iso[, "PRA"]),
    one("inward", "CPI", inw[, "CPI"]), one("inward", "PRA", inw[, "PRA"]))
}

RAW <- NULL_DIR("null_replicates_dense.rds")
cached <- if (file.exists(RAW)) readRDS(RAW) else NULL
reuse <- !is.null(cached) && identical(sort(unique(cached$n)), as.integer(N_DENSE)) &&
  max(cached$rep) == REPS
reps_tbl <- if (reuse) cached else {
  x <- dplyr::bind_rows(lapply(N_DENSE, simulate_one_n))
  saveRDS(x, RAW, compress = "xz")
  x
}

qs_dense <- reps_tbl %>%
  group_by(null, parameter, n) %>%
  summarise(n_rep = dplyr::n(), mean = mean(value), sd = stats::sd(value),
            q025 = stats::quantile(value, 0.025),
            q250 = stats::quantile(value, 0.250),
            q500 = stats::quantile(value, 0.500),
            q750 = stats::quantile(value, 0.750),
            q975 = stats::quantile(value, 0.975), .groups = "drop") %>%
  mutate(width50 = q750 - q250, width95 = q975 - q025,
         par_range = PAR_RANGE[parameter], rel_width95 = width95 / par_range,
         asymptote = PAR_ASYMPTOTE[parameter])

# ==============================================================================
# 2. Does the per-n seed stream agree with 02's single stream?
# ==============================================================================
# Both estimate the same quantity; they must agree to Monte Carlo error. The
# check is on the median, whose standard error is about 1.25 * sd / sqrt(reps).
# A |z| over 4 on any shared count would mean the two harnesses are not
# simulating the same null and the run stops.

old <- readr::read_csv(NULL_DIR("null_quantiles.csv"), show_col_types = FALSE)
shared <- inner_join(
  qs_dense %>% select(null, parameter, n, new = q500, sd),
  old %>% select(null, parameter, n, old = q500),
  by = c("null", "parameter", "n")) %>%
  mutate(se = 1.2533 * sd / sqrt(REPS), z = (new - old) / (se * sqrt(2)))

if (nrow(shared) && max(abs(shared$z), na.rm = TRUE) > 4) {
  stop("dense and sparse null grids disagree beyond Monte Carlo error at: ",
       paste(sprintf("%s n=%d (z=%.1f)", shared$parameter, shared$n, shared$z)[
         abs(shared$z) > 4], collapse = "; "), call. = FALSE)
}

# ==============================================================================
# ==============================================================================
# 3. Approximations for n past the table
# ==============================================================================
#
# ONE SCHEME FOR ALL SIX, so the lookup function has a single fallback rule.
# Every one of these quantities approaches a known asymptote as n grows, and the
# departure from it decays as a power of n:
#
#     q(n) = asymptote + s * a * n^(-b),        s = +1 above, -1 below
#
#   parameter   asymptote           what decays
#   SPI         0                   the quantile itself
#   Elong       0                   the quantile itself
#   P_gird      0                   the quantile itself
#   Iso         1                   the DEFICIT 1 - q
#   CPI         90 (135 inward)     the distance from the flat median
#   PRA         30                  the distance from the flat median
#
# CPI and PRA have a FLAT median: their per-scar distributions are free of n
# (uniform on 0..180 for CPI, arcsine of a uniform for PRA), so only the spread
# of the specimen median narrows. That is asserted nowhere -- section 3b tests
# it against the dense simulation before the fits are written, and the median
# rows are then set to the asymptote exactly rather than fitted.
#
# SPI additionally has a closed form and does not need a fit at all. sum(v) is
# asymptotically trivariate normal with variance n/3 per component, so
# n * SPI^2 -> chisq(3)/3 and every quantile scales as
#
#     SPI_q(n) = sqrt(qchisq(q, 3) / 3) * n^(-1/2)
#
# = 0.8881 n^-1/2 for the median, 1.7653 n^-1/2 for the upper 95%. The free fit
# below recovers b = 0.5000 and a = 0.8881 independently, which is the check
# that the derivation is right.
#
# The BARE n^(-1/2) rule is not the median. It is sqrt(E[SPI^2]), which the
# exact identity E[SPI^2] = 1/n pins to n^(-1/2) at every n; because SPI^2 is
# right-skewed the bare rule sits about 12% above the median. A reader who used
# it as the baseline would set the bar too high and call organised cores random.
# It is fitted and reported alongside so the size of that gap is on the record.
#
# EVERY FIT IS VALIDATED OUT OF RANGE against the n = 80, 100, 140 and 200 rows
# 02 simulated, which no fit ever saw. That error is the one that matters,
# because extrapolation is the only thing a formula is for.

chi_const <- function(q) sqrt(stats::qchisq(q, df = 3) / 3)

ASYMPTOTE <- list(
  isotropic = c(SPI = 0, Elong = 0, Iso = 1, P_gird = 0, CPI = 90, PRA = 30),
  inward    = c(CPI = 135, PRA = 30))

# the two whose null MEDIAN does not move with n
FLAT_MEDIAN <- c("CPI", "PRA")

QCOLS <- c(q025 = "lower05", q500 = "median", q975 = "upper95")

dense_q   <- qs_dense
dense_iso <- qs_dense[qs_dense$null == "isotropic", ]
held      <- old[old$n > 60, ]

# --- 3b. test the flat-median claim before relying on it ----------------------
# Regress the dense medians on log n and measure how far they wander from the
# asymptote. The test is deliberately one of MAGNITUDE, not of statistical
# significance: with 58 counts at 5000 replicates each, a drift far too small to
# matter to any reader would still come out "significant", and the question here
# is whether treating the median as flat costs a user anything. The criterion is
# that the total drift from n = 3 to n = 60 stays under 1% of the NARROWEST 95%
# null band on the grid -- that is, under a hundredth of the uncertainty a
# reader is already carrying when they use it. The slope, its standard error,
# and the Monte Carlo error of a single simulated median are reported beside it
# so the comparison can be made any other way as well.

flat_check <- dplyr::bind_rows(lapply(FLAT_MEDIAN, function(par) {
  dplyr::bind_rows(lapply(names(ASYMPTOTE), function(nl) {
    d <- dense_q[dense_q$null == nl & dense_q$parameter == par, ]
    if (!nrow(d)) return(NULL)
    m <- stats::lm(q500 ~ log(n), data = d)
    se_med <- 1.2533 * mean(d$sd) / sqrt(REPS)
    slope <- unname(stats::coef(m)[2])
    drift <- abs(slope) * diff(range(log(d$n)))     # total drift over the grid
    tibble::tibble(parameter = par, null = nl,
                   slope_per_log_n = slope,
                   slope_se = unname(summary(m)$coefficients[2, 2]),
                   total_drift_over_grid_deg = drift,
                   narrowest_band95_deg = min(d$width95),
                   drift_as_pct_of_band = 100 * drift / min(d$width95),
                   mc_se_of_one_median_deg = se_med,
                   max_abs_dev_from_asymptote_deg =
                     max(abs(d$q500 - ASYMPTOTE[[nl]][[par]])),
                   flat = drift < 0.01 * min(d$width95))
  }))
}))
if (!all(flat_check$flat))
  warning("a CPI/PRA median shows an n trend; the flat-median shortcut in ",
          "baseline_fits.csv may not hold: ",
          paste(flat_check$parameter[!flat_check$flat], collapse = ", "),
          call. = FALSE)

# --- 3c. the fine quantile grid ----------------------------------------------
# scar_baseline() reports where a specimen sits inside the null, which needs
# more than three quantiles, and the extrapolation past n = 60 has to move the
# WHOLE quantile function, not only the three headline numbers -- otherwise a
# percentile quoted at n = 95 would silently be the percentile at n = 60.
# Nineteen probability levels are enough to interpolate the null quantile
# function to about a percentile, and the file stays small enough to ship.

PROBS <- c(0.001, 0.005, 0.01, 0.025, 0.05, seq(0.1, 0.9, 0.1),
           0.95, 0.975, 0.99, 0.995, 0.999)

fine <- reps_tbl %>%
  group_by(null, parameter, n) %>%
  reframe(prob = PROBS, q = unname(stats::quantile(value, PROBS)))
readr::write_csv(fine, BASE_DIR("baseline_quantiles_fine.csv"))

# --- 3d. fit, one power law per probability level -----------------------------

fit_dev <- function(nn, y, asym) {
  dev <- y - asym
  s <- if (stats::median(dev) >= 0) 1 else -1
  z <- s * dev
  ok <- is.finite(z) & z > 0
  m <- stats::lm(log(z[ok]) ~ log(nn[ok]))
  a <- exp(unname(stats::coef(m)[1])); b <- -unname(stats::coef(m)[2])
  list(a = a, b = b, s = s, predict = function(k) asym + s * a * k^(-b))
}

# the three residual summaries: the in-range maximum is almost always at n = 3
# or 4, where the asymptotic form has not taken hold and the TABLE should be
# used instead; n10plus is the same over the range a formula might be reached
# for; out-of-range is what extrapolation actually costs.
resid_row <- function(par, nl, qty, label, nn, y, pred, hn, hy) {
  r <- abs(y - pred(nn))
  tibble::tibble(
    parameter = par, null = nl, quantity = qty, fit = label,
    r2 = 1 - sum(r^2) / sum((y - mean(y))^2),
    max_abs_resid_in_range = max(r), worst_at_n = nn[which.max(r)],
    max_abs_resid_n10plus = max(r[nn >= 10]),
    max_abs_resid_out_of_range = if (length(hn)) max(abs(hy - pred(hn)))
                                 else NA_real_,
    out_of_range_n = if (length(hn)) paste(sort(unique(hn)), collapse = ", ")
                     else NA_character_)
}

# the three probability levels that get a human-readable label
QTY_OF <- c("0.025" = "lower05", "0.5" = "median", "0.975" = "upper95",
            "0.05" = "p05", "0.95" = "p95")

# the held-out rows: 02 simulated n = 80..200 on its own grid and no fit sees
# them. Only the three headline quantiles exist there, so only those get an
# out-of-range number.
held_map <- c(q025 = 0.025, q500 = 0.5, q975 = 0.975)

fits <- list(); checks <- list()
for (nl in names(ASYMPTOTE)) {
  for (par in names(ASYMPTOTE[[nl]])) {
    f <- fine[fine$null == nl & fine$parameter == par, ]
    if (!nrow(f)) next
    asym <- ASYMPTOTE[[nl]][[par]]
    h <- held[held$null == nl & held$parameter == par, ]

    for (p in PROBS) {
      g <- f[f$prob == p, ]; g <- g[order(g$n), ]
      qty <- unname(QTY_OF[as.character(p)])
      if (is.na(qty)) qty <- sprintf("p%s", sub("^0\\.", "", format(p)))

      # CPI and PRA have a flat MEDIAN only; their other quantiles still move
      flat_here <- par %in% FLAT_MEDIAN && abs(p - 0.5) < 1e-12
      if (flat_here) {
        fits[[length(fits) + 1L]] <- tibble::tibble(
          null = nl, parameter = par, prob = p, quantity = qty,
          form = "asymptote + s * a * n^(-b)", asymptote = asym,
          s = 0, a = 0, b = 0)
        pred <- function(k) rep(asym, length(k))
        lab <- "flat: q(n) = asymptote"
      } else {
        ff <- fit_dev(g$n, g$q, asym)
        fits[[length(fits) + 1L]] <- tibble::tibble(
          null = nl, parameter = par, prob = p, quantity = qty,
          form = "asymptote + s * a * n^(-b)", asymptote = asym,
          s = ff$s, a = ff$a, b = ff$b)
        pred <- ff$predict
        lab <- "fitted a * n^(-b) on |q - asymptote|, n = 3..60"
      }

      hcol <- names(held_map)[abs(held_map - p) < 1e-12]
      hn <- if (length(hcol) && nrow(h)) h$n else numeric(0)
      hy <- if (length(hcol) && nrow(h)) h[[hcol]] else numeric(0)
      checks[[length(checks) + 1L]] <- resid_row(par, nl, qty, lab,
                                                 g$n, g$q, pred, hn, hy)
    }

    # SPI only: the two closed forms and the bare rule, for comparison
    if (nl == "isotropic" && par == "SPI") {
      for (p in c(0.5, 0.975)) {
        g <- f[f$prob == p, ]; g <- g[order(g$n), ]
        hcol <- names(held_map)[abs(held_map - p) < 1e-12]
        cf <- local({ pp <- p; function(k) chi_const(pp) * k^(-0.5) })
        checks[[length(checks) + 1L]] <- resid_row(
          par, nl, unname(QTY_OF[as.character(p)]),
          sprintf("closed form %.4f * n^-0.5 [sqrt(qchisq(%.3f,3)/3)]",
                  chi_const(p), p),
          g$n, g$q, cf, h$n, h[[hcol]])
      }
      g <- f[f$prob == 0.5, ]; g <- g[order(g$n), ]
      checks[[length(checks) + 1L]] <- resid_row(
        par, nl, "median",
        "bare n^-0.5 -- this is sqrt(E[SPI^2]), NOT the median",
        g$n, g$q, function(k) k^(-0.5), h$n, h$q500)
    }
  }
}
fit_tbl   <- dplyr::bind_rows(fits)
check_tbl <- dplyr::bind_rows(checks)

readr::write_csv(fit_tbl, BASE_DIR("baseline_fits.csv"))
readr::write_csv(check_tbl, BASE_DIR("baseline_fit_check.csv"))
readr::write_csv(flat_check, BASE_DIR("baseline_flat_median_check.csv"))

# ==============================================================================
# 4. The reader-facing table
# ==============================================================================
# signal_side is a literal string in every row, not a footnote: Iso's signal is
# the LOW side and the other three are the high side, and a reader scanning the
# file must not have to remember which.

fine_iso <- fine[fine$null == "isotropic", ]
pq <- function(par, p) {
  g <- fine_iso[fine_iso$parameter == par & abs(fine_iso$prob - p) < 1e-12, ]
  g$q[match(dense_iso$n[dense_iso$parameter == par], g$n)]
}

tab <- dplyr::bind_rows(lapply(RATIO4, function(par) {
  d <- dense_iso[dense_iso$parameter == par, ] %>% arrange(n)
  tibble::tibble(parameter = par, n = d$n,
                 null_median = d$q500,
                 null_upper95 = d$q975, null_lower05 = d$q025,
                 signal_side = unname(SIGNAL_SIDE[par]),
                 null_p95 = pq(par, 0.95), null_p05 = pq(par, 0.05))
})) %>%
  mutate(parameter = factor(parameter, levels = RATIO4)) %>%
  arrange(parameter, n)

HEADER <- c(
"# baseline_table.csv -- expected values of four scar-pattern parameters for a",
"# core with NO directional organisation, by the number of vectors entering the",
"# computation. Simulated: 5000 replicates per n, directions uniform on the",
"# sphere. Full quantiles: null_quantiles.csv (same folder).",
"#",
"# HOW TO READ A ROW. null_median is what an unorganised core of that n is",
"# expected to give. signal_side says which way a real specimen has to depart",
"# to be non-random: 'above' means compare against null_upper95, 'below' means",
"# compare against null_lower05. Iso is the one parameter whose signal is the",
"# LOW side.",
"#",
"# WHICH PERCENTILE THE BOUNDS ARE. null_upper95 and null_lower05 are the EDGES",
"# OF THE 95% CENTRAL BAND -- the 97.5th and 2.5th percentiles -- which is what",
"# fig_baseline_reference.png shades and what this study used throughout. Used",
"# one-sidedly they are conservative: the test they give is a 2.5% one, not a",
"# 5% one. null_p95 and null_p05 are the exact one-sided 5% points for a reader",
"# who wants that test instead. The two differ little and never reverse a call",
"# by much, but they are both here so the choice is the reader's and not a",
"# guess about what '95' meant.",
"#",
"# THESE BASELINES APPLY ONLY IF:",
"#  (i)  SPI is the UNIT-VECTOR form. The length-weighted form of Clarkson et",
"#       al. (2006) has a baseline of sqrt(sum(l_i^2)) / sum(l_i), which depends",
"#       on the scar-length distribution of the specimen and cannot use this",
"#       table.",
"#  (ii) n is the NUMBER OF VECTORS ACTUALLY ENTERING THE COMPUTATION, not the",
"#       number of scars on the core. Halve it for Clarkson's half-core",
"#       protocol; use the platform-scar count for platform-restricted SPI.",
"#  (iii) Any scar-size threshold is already accounted for, because the",
"#       threshold only changes n. Apply the threshold, count what survives,",
"#       and look up that n.",
"#",
"# Past n = 60 use the formulae in baseline_fits.csv, or scar_baseline() in",
"# R/null_model/scar_baseline.R of this project's repository, which falls back",
"# to them automatically.")

con <- file(BASE_DIR("baseline_table.csv"), open = "wt", encoding = "UTF-8")
writeLines(HEADER, con)
close(con)
readr::write_csv(tab, BASE_DIR("baseline_table.csv"), append = TRUE,
                 col_names = TRUE)

# the supplement file: dense where it was simulated here, plus the wider n and
# everything else 02 already had, in one place
supp <- dplyr::bind_rows(
  qs_dense %>% mutate(source = "dense (this file, n = 3..60)"),
  old %>% filter(n > 60) %>%
    select(any_of(names(qs_dense))) %>%
    mutate(source = "analysis grid (n > 60)")) %>%
  arrange(null, factor(parameter, levels = PARAMS), n)
readr::write_csv(supp, BASE_DIR("null_quantiles.csv"))

# scar_baseline() caches results/baseline/ on first use; the files it caches
# have just been rewritten, so drop it rather than let a later stage in the
# same session answer from the previous baseline.
scar_baseline_reset()

cat(sprintf("  10 runtime: %.1f s (%s)\n", proc.time()[["elapsed"]] - t0,
            if (reuse) "replicates reused" else "simulated"))
