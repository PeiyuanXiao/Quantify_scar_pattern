# R/null_model/10b_baseline_final.R
# -----------------------------------------------------------------------------
# TASK 3, and the SPI provenance note -- finalise the reader-facing baseline.
#
# Runs after 10_baseline_table.R and SUPERSEDES three of its files:
#   results/baseline/baseline_table.csv
#   results/baseline/baseline_fits.csv
#   results/baseline/baseline_quantiles_fine.csv
# Stage 10 builds them from the simulation alone; this stage makes two changes
# to them, and nothing else downstream needs to know which stage last wrote them.
#
# CHANGE 1 -- ISO IS TABULATED TO n = 200.
# Iso's signal is its lower bound, and that bound was the weakest extrapolation
# in the set (0.066 out of range). The table now carries Iso at every integer to
# 60 and every 5 from 65 to 200 (10a_iso_extension.R), so readers are never
# given the formula below 200. The formula is refitted and chosen by its error
# at FOUR HELD-OUT COUNTS -- 250, 300, 400, 500 -- that no fit and no table row
# ever saw; that is the only way to check an extrapolation past a table that now
# ends at 200. Several fitting ranges are compared, and the choice is recorded.
#
# CHANGE 2 -- SPI'S PRIMARY BASELINE IS ANALYTIC.
# The brief asks for SPI's closed form to be primary and the simulation to be
# its finite-n validation, because the result is a property of the estimator.
# That is right, with one correction to WHICH closed form. chisq(3)/3 is the
# LARGE-n limit: at n = 3 it puts the upper 95% bound at 1.019, above SPI's
# maximum of 1, and it is still 0.058 high at n = 4. Writing it into the rows
# readers use at small n would publish an impossible value. The exact finite-n
# law of the resultant of n unit vectors -- Rayleigh's random flight in three
# dimensions (spi_exact.R) -- is equally a property of the estimator, is exact
# at every n, and has chisq(3)/3 as its limit. So:
#   n = 3..60  table and quantile grid     exact random-flight law  "analytic"
#   n > 60     fitted fallback             chisq(3)/3 limit         "analytic"
#   everywhere simulation                  validation only
# The validation is reported per row: the simulated quantile against the exact
# one in units of its own Monte Carlo standard error.
#
# Input : results/null_model/null_replicates_dense.rds       (3..60)
#         results/null_model/null_replicates_fabric_ext.rds  (65..200, 250..500)
#         results/baseline/{baseline_quantiles_fine,baseline_fits,null_quantiles}.csv
# Output: results/baseline/baseline_table.csv            (with baseline_source)
#         results/baseline/baseline_fits.csv
#         results/baseline/baseline_quantiles_fine.csv
#         results/baseline/null_quantiles.csv            (Iso 65..200 added)
#         results/baseline/iso_extension_check.csv
#         results/baseline/spi_analytic_validation.csv
#         results/null_model/spi_exact_quantiles.rds     (cache)
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))
source(here::here("R", "null_model", "spi_exact.R"))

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

RATIO4 <- c("SPI", "Elong", "Iso", "P_gird")
SIGNAL_SIDE <- c(SPI = "above", Elong = "above", Iso = "below", P_gird = "above")
PROBS <- c(0.001, 0.005, 0.01, 0.025, 0.05, seq(0.1, 0.9, 0.1),
           0.95, 0.975, 0.99, 0.995, 0.999)
HEADLINE <- c(lower05 = 0.025, median = 0.5, upper95 = 0.975)
# the worst out-of-range error any OTHER parameter's formula shows (Elong upper
# bound, 0.024): the bar Iso's refitted formula is held to
ACCEPT <- 0.024

dense <- readRDS(NULL_DIR("null_replicates_dense.rds"))
ext   <- readRDS(NULL_DIR("null_replicates_fabric_ext.rds"))
fine0 <- readr::read_csv(BASE_DIR("baseline_quantiles_fine.csv"), show_col_types = FALSE)
fits0 <- readr::read_csv(BASE_DIR("baseline_fits.csv"), show_col_types = FALSE)
supp0 <- readr::read_csv(BASE_DIR("null_quantiles.csv"), show_col_types = FALSE)

qgrid <- function(reps) reps %>% group_by(n) %>%
  reframe(prob = PROBS, q = unname(stats::quantile(value, PROBS)))

fit_dev <- function(nn, y, asym) {
  dev <- y - asym
  s <- if (stats::median(dev) >= 0) 1 else -1
  z <- s * dev
  ok <- is.finite(z) & z > 0
  m <- stats::lm(log(z[ok]) ~ log(nn[ok]))
  list(a = exp(unname(stats::coef(m)[1])), b = -unname(stats::coef(m)[2]), s = s)
}
pred_dev <- function(f, asym, nn) asym + f$s * f$a * nn^(-f$b)
chi_const <- function(p) sqrt(stats::qchisq(p, df = 3) / 3)

# ==============================================================================
# 1. SPI -- exact quantiles at n = 3..60, cached
# ==============================================================================

SPI_CACHE <- NULL_DIR("spi_exact_quantiles.rds")
spi_ex <- if (file.exists(SPI_CACHE)) readRDS(SPI_CACHE) else NULL
if (is.null(spi_ex) || !identical(sort(unique(spi_ex$n)), 3:60) ||
    !isTRUE(all.equal(sort(unique(spi_ex$prob)), sort(PROBS)))) {
  spi_ex <- dplyr::bind_rows(lapply(3:60, function(n)
    tibble::tibble(n = n, prob = PROBS, q = spi_quantiles(PROBS, n))))
  saveRDS(spi_ex, SPI_CACHE)
}

# validation: simulated quantile minus exact, in units of the simulated
# quantile's own standard error, sqrt(p(1-p)/N) / density
N_SIM <- N_REP
spi_sim <- qgrid(dense %>% filter(null == "isotropic", parameter == "SPI") %>%
                   select(n, value))
spi_sim_ext <- qgrid(ext %>% transmute(n, value = SPI))

val_rows <- list()
for (p in HEADLINE) {
  for (n in c(3:60, sort(unique(ext$n)))) {
    sim <- if (n <= 60) spi_sim$q[spi_sim$n == n & abs(spi_sim$prob - p) < 1e-12]
           else spi_sim_ext$q[spi_sim_ext$n == n & abs(spi_sim_ext$prob - p) < 1e-12]
    ex <- if (n <= 60) spi_ex$q[spi_ex$n == n & abs(spi_ex$prob - p) < 1e-12]
          else spi_quantile(p, n)
    se <- sqrt(p * (1 - p) / N_SIM) / spi_density(ex, n)
    val_rows[[length(val_rows) + 1L]] <- tibble::tibble(
      n = n, prob = p, exact = ex, simulated = sim, z = (sim - ex) / se,
      chisq_limit = chi_const(p) * n^-0.5,
      chisq_limit_minus_exact = chi_const(p) * n^-0.5 - ex,
      role = if (n <= 60) "table" else if (n <= 200) "beyond table" else "held out")
  }
}
spi_val <- dplyr::bind_rows(val_rows)
readr::write_csv(spi_val, BASE_DIR("spi_analytic_validation.csv"))

# ==============================================================================
# 2. Iso -- table to 200, refit, validate at 250..500
# ==============================================================================

iso_reps <- dplyr::bind_rows(
  dense %>% filter(null == "isotropic", parameter == "Iso") %>% select(n, value),
  ext %>% filter(role == "table") %>% transmute(n, value = Iso))
iso_q  <- qgrid(iso_reps)
iso_vq <- qgrid(ext %>% filter(role == "validation") %>% transmute(n, value = Iso))

SCHEMES <- list("n = 3..60 (the previous fit)" = c(3, 60),
                "n = 3..200"  = c(3, 200),
                "n = 20..200" = c(20, 200),
                "n = 60..200" = c(60, 200))

iso_check <- dplyr::bind_rows(lapply(names(SCHEMES), function(sc) {
  rg <- SCHEMES[[sc]]
  dplyr::bind_rows(lapply(names(HEADLINE), function(qty) {
    p <- HEADLINE[[qty]]
    g <- iso_q[abs(iso_q$prob - p) < 1e-12, ]
    fit_on <- g[g$n >= rg[1] & g$n <= rg[2], ]
    f <- fit_dev(fit_on$n, fit_on$q, 1)
    bt <- g[g$n > 60, ]
    v  <- iso_vq[abs(iso_vq$prob - p) < 1e-12, ]
    tibble::tibble(scheme = sc, quantity = qty, a = f$a, b = f$b,
                   max_abs_err_65_200 = max(abs(bt$q - pred_dev(f, 1, bt$n))),
                   max_abs_err_heldout_250_500 = max(abs(v$q - pred_dev(f, 1, v$n))),
                   err_at_250 = abs(v$q[v$n == 250] - pred_dev(f, 1, 250)),
                   err_at_500 = abs(v$q[v$n == 500] - pred_dev(f, 1, 500)))
  }))
}))

# chosen on the SIGNAL side -- Iso's lower bound -- held out
score <- iso_check %>% filter(quantity == "lower05") %>%
  arrange(max_abs_err_heldout_250_500)
CHOSEN <- score$scheme[1]
iso_check <- iso_check %>%
  mutate(chosen = scheme == CHOSEN,
         acceptance_bar = ACCEPT,
         passes = max_abs_err_heldout_250_500 <= ACCEPT)
readr::write_csv(iso_check, BASE_DIR("iso_extension_check.csv"))

# ==============================================================================
# 3. Assemble the final files
# ==============================================================================

# --- quantile grid ------------------------------------------------------------
fine <- dplyr::bind_rows(
  fine0 %>% filter(!(null == "isotropic" & parameter %in% c("SPI", "Iso"))),
  spi_ex %>% mutate(null = "isotropic", parameter = "SPI"),
  iso_q  %>% mutate(null = "isotropic", parameter = "Iso")) %>%
  select(null, parameter, n, prob, q) %>%
  arrange(null, factor(parameter, levels = PARAMS), n, prob)
readr::write_csv(fine, BASE_DIR("baseline_quantiles_fine.csv"))

# --- fits ---------------------------------------------------------------------
rg <- SCHEMES[[CHOSEN]]
iso_fits <- dplyr::bind_rows(lapply(PROBS, function(p) {
  g <- iso_q[abs(iso_q$prob - p) < 1e-12 & iso_q$n >= rg[1] & iso_q$n <= rg[2], ]
  f <- fit_dev(g$n, g$q, 1)
  tibble::tibble(null = "isotropic", parameter = "Iso", prob = p,
                 form = "asymptote + s * a * n^(-b)", asymptote = 1,
                 s = f$s, a = f$a, b = f$b,
                 basis = sprintf("simulated, fitted on %s", CHOSEN))
}))
spi_fits <- tibble::tibble(null = "isotropic", parameter = "SPI", prob = PROBS,
                           form = "asymptote + s * a * n^(-b)", asymptote = 0,
                           s = 1, a = chi_const(PROBS), b = 0.5,
                           basis = "analytic: chisq(3)/3 limit of the exact random-flight law")
qty_of <- function(p) dplyr::case_when(
  abs(p - 0.025) < 1e-12 ~ "lower05", abs(p - 0.5) < 1e-12 ~ "median",
  abs(p - 0.975) < 1e-12 ~ "upper95", abs(p - 0.05) < 1e-12 ~ "p05",
  abs(p - 0.95) < 1e-12 ~ "p95", TRUE ~ sprintf("p%g", 100 * p))
fits <- dplyr::bind_rows(
  fits0 %>% filter(!(null == "isotropic" & parameter %in% c("SPI", "Iso"))) %>%
    mutate(basis = "simulated, fitted on n = 3..60"),
  spi_fits, iso_fits) %>%
  mutate(quantity = qty_of(prob)) %>%
  select(null, parameter, prob, quantity, form, asymptote, s, a, b, basis) %>%
  arrange(null, factor(parameter, levels = PARAMS), prob)
readr::write_csv(fits, BASE_DIR("baseline_fits.csv"))

# --- reader-facing table ------------------------------------------------------
pick <- function(par, p) {
  g <- fine[fine$null == "isotropic" & fine$parameter == par & abs(fine$prob - p) < 1e-12, ]
  g[order(g$n), c("n", "q")]
}
tab <- dplyr::bind_rows(lapply(RATIO4, function(par) {
  med <- pick(par, 0.5)
  tibble::tibble(parameter = par, n = med$n,
                 null_median  = med$q,
                 null_upper95 = pick(par, 0.975)$q,
                 null_lower05 = pick(par, 0.025)$q,
                 signal_side  = unname(SIGNAL_SIDE[par]),
                 null_p95 = pick(par, 0.95)$q,
                 null_p05 = pick(par, 0.05)$q,
                 baseline_source = if (par == "SPI") "analytic" else "simulated")
})) %>% arrange(factor(parameter, levels = RATIO4), n)

iso_best <- iso_check[iso_check$chosen & iso_check$quantity == "lower05", ]
HEADER <- c(
"# baseline_table.csv -- expected values of four scar-pattern parameters for a",
"# core with NO directional organisation, by the number of vectors entering the",
"# computation. Full quantiles: null_quantiles.csv (same folder).",
"#",
"# HOW TO READ A ROW. null_median is what an unorganised core of that n is",
"# expected to give. signal_side says which way a real specimen has to depart",
"# to be non-random: 'above' means compare against null_upper95, 'below' means",
"# compare against null_lower05. Iso is the one parameter whose signal is the",
"# LOW side.",
"#",
"# WHERE EACH ROW COMES FROM (baseline_source).",
"#   analytic   SPI. The exact finite-n distribution of the resultant length of",
"#              n unit vectors uniform on the sphere (Rayleigh's random flight in",
"#              3-D). A property of the estimator, not a simulation; 5000-",
"#              replicate simulation at every n is kept as its validation",
"#              (spi_analytic_validation.csv). Its large-n limit is",
"#              n * SPI^2 -> chisq(3)/3, which is what applies past n = 60.",
"#   simulated  Elong, Iso, P_gird. 5000 replicates per n, directions uniform",
"#              on the sphere. No closed form exists for their eigenvalue ratios.",
"#",
"# WHICH n ARE LISTED. Every integer n = 3..60 for all four parameters. Iso",
"# ALSO every 5 from 65 to 200, because its signal-side bound is the one whose",
sprintf("# fitted formula extrapolates worst; past 200 its formula is off by at most %.3f", iso_best$max_abs_err_heldout_250_500),
"# at the held-out counts 250-500 (iso_extension_check.csv).",
"#",
"# WHICH PERCENTILE THE BOUNDS ARE. null_upper95 and null_lower05 are the EDGES",
"# OF THE 95% CENTRAL BAND -- the 97.5th and 2.5th percentiles. Used",
"# one-sidedly they are conservative: a 2.5% test, not a 5% one. null_p95 and",
"# null_p05 are the exact one-sided 5% points for a reader who wants that test.",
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
"# Past the listed n use the formulae in baseline_fits.csv, or scar_baseline()",
"# in R/null_model/scar_baseline.R of this project's repository, which falls",
"# back to them automatically and warns.")

con <- file(BASE_DIR("baseline_table.csv"), open = "wt", encoding = "UTF-8")
writeLines(HEADER, con)
close(con)
readr::write_csv(tab, BASE_DIR("baseline_table.csv"), append = TRUE, col_names = TRUE)

# --- supplement: add the simulated Iso rows past 60 ---------------------------
iso_supp <- iso_reps %>% filter(n > 60) %>%
  group_by(n) %>%
  summarise(n_rep = dplyr::n(), mean = mean(value), sd = stats::sd(value),
            q025 = stats::quantile(value, 0.025), q250 = stats::quantile(value, 0.25),
            q500 = stats::quantile(value, 0.5), q750 = stats::quantile(value, 0.75),
            q975 = stats::quantile(value, 0.975), .groups = "drop") %>%
  mutate(null = "isotropic", parameter = "Iso", width50 = q750 - q250,
         width95 = q975 - q025, par_range = 1, rel_width95 = width95,
         asymptote = 1, source = "Iso extension (n = 65..200, every 5)")
supp <- dplyr::bind_rows(
  supp0 %>% filter(!(null == "isotropic" & parameter == "Iso" & n > 60)),
  iso_supp) %>%
  arrange(null, factor(parameter, levels = PARAMS), n)
readr::write_csv(supp, BASE_DIR("null_quantiles.csv"))

# the three files scar_baseline() reads have just been superseded; drop its
# cache so 13 and 14 cannot answer from the pre-10b baseline
scar_baseline_reset()

cat(sprintf("  10b runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
