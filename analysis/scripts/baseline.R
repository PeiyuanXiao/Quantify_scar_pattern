# baseline.R -- the random intervals of SPI, ER and IR for every integer scar
# count n = 3..200: 5000 random cores per n (n unit directions uniform on the
# sphere, through par_fabric()). SPI is read from its exact distribution
# (spi_exact.R); its simulated quantiles are kept as a check, in units of
# their Monte Carlo standard error.
#
# Input : none
# Output: results/baseline/baseline_table.csv (the reader-facing table, n = 3..60),
#         baseline_quantiles_fine.csv (19 probability levels; read by
#         scar_baseline()), null_quantiles.csv (mean, SD and quantiles per n),
#         spi_analytic_validation.csv
# Seed  : SEED + n, one stream per scar count

source("analysis/scripts/setup.R")
OUT <- "baseline"

N_TAB       <- 3:200                     # simulated and in the quantile grid
N_PUB       <- 60L                       # rows of baseline_table.csv (n = 3..60)
RATIO3      <- c("SPI", "ER", "IR")
SIGNAL_SIDE <- c(SPI = "above", ER = "above", IR = "below")
PROBS <- c(0.001, 0.005, 0.01, 0.025, 0.05, seq(0.1, 0.9, 0.1),
           0.95, 0.975, 0.99, 0.995, 0.999)
HEADLINE <- c(lower05 = 0.025, median = 0.5, upper95 = 0.975)

# ---- simulate ---------------------------------------------------------------------
simulate_one_n <- function(n) {
  set.seed(SEED + n)
  fab <- matrix(NA_real_, N_REP, 3L, dimnames = list(NULL, RATIO3))
  for (i in seq_len(N_REP)) {
    fab[i, ] <- par_fabric(rand_unit(n))
  }
  one <- function(par, v)
    tibble::tibble(null = "isotropic", parameter = par, n = n,
                   rep = seq_len(N_REP), value = v)
  dplyr::bind_rows(one("SPI", fab[, "SPI"]), one("ER", fab[, "ER"]),
                   one("IR", fab[, "IR"]))
}
reps_tbl <- dplyr::bind_rows(par_lapply(N_TAB, simulate_one_n))

qs <- reps_tbl %>%
  group_by(null, parameter, n) %>%
  summarise(n_rep = dplyr::n(), mean = mean(value), sd = stats::sd(value),
            q025 = stats::quantile(value, 0.025),
            q250 = stats::quantile(value, 0.250),
            q500 = stats::quantile(value, 0.500),
            q750 = stats::quantile(value, 0.750),
            q975 = stats::quantile(value, 0.975), .groups = "drop") %>%
  mutate(width50 = q750 - q250, width95 = q975 - q025,
         par_range = PAR_RANGE[parameter], rel_width95 = width95 / par_range,
         asymptote = PAR_ASYMPTOTE[parameter],
         source = "simulated, seed SEED + n") %>%
  arrange(null, factor(parameter, levels = NULL_PARAMS), n)
save_result(qs, "null_quantiles.csv", OUT)

# ---- the quantile grid: ER and IR simulated, SPI exact ------------------------------
qgrid <- function(reps) reps %>% group_by(n) %>%
  reframe(prob = PROBS, q = unname(stats::quantile(value, PROBS)))

spi_ex <- dplyr::bind_rows(par_lapply(N_TAB, function(n) {
  q <- spi_quantiles(PROBS, n)
  tibble::tibble(n = n, prob = PROBS, q = q)
}))

fine <- dplyr::bind_rows(
  qgrid(reps_tbl %>% filter(parameter == "ER") %>% select(n, value)) %>%
    mutate(null = "isotropic", parameter = "ER"),
  qgrid(reps_tbl %>% filter(parameter == "IR") %>% select(n, value)) %>%
    mutate(null = "isotropic", parameter = "IR"),
  spi_ex %>% mutate(null = "isotropic", parameter = "SPI")) %>%
  select(null, parameter, n, prob, q) %>%
  arrange(null, factor(parameter, levels = NULL_PARAMS), n, prob)
save_result(fine, "baseline_quantiles_fine.csv", OUT)

# ---- the reader-facing table --------------------------------------------------------
pick <- function(par, p) {
  g <- fine[fine$null == "isotropic" & fine$parameter == par & abs(fine$prob - p) < 1e-12, ]
  g[order(g$n), c("n", "q")]
}
tab <- dplyr::bind_rows(lapply(RATIO3, function(par) {
  med <- pick(par, 0.5)
  tibble::tibble(parameter = par, n = med$n,
                 null_median  = med$q,
                 null_upper95 = pick(par, 0.975)$q,
                 null_lower05 = pick(par, 0.025)$q,
                 signal_side  = unname(SIGNAL_SIDE[par]),
                 null_p95 = pick(par, 0.95)$q,
                 null_p05 = pick(par, 0.05)$q,
                 baseline_source = if (par == "SPI") "analytic" else "simulated")
})) %>% filter(n <= N_PUB) %>% arrange(factor(parameter, levels = RATIO3), n)

HEADER <- c(
"# baseline_table.csv -- the random interval of SPI, ER and IR for a core with no",
"# directional organisation, for every number of vectors n = 3..60 entering the",
"# computation; n = 61..200 are in baseline_quantiles_fine.csv and",
"# null_quantiles.csv of this folder, and scar_baseline() reads them. SPI: the",
"# exact distribution of the resultant length of n unit vectors uniform on the",
"# sphere (baseline_source = analytic). ER, IR: 5000 simulated cores per n,",
"# directions uniform on the sphere (simulated).",
"#",
"# null_median is what an unorganised core of that n gives. signal_side says which",
"# way a real specimen has to depart to be non-random: above = compare against",
"# null_upper95, below = compare against null_lower05 (IR). The bounds are the",
"# edges of the 95% central band (2.5th and 97.5th percentiles); null_p05 and",
"# null_p95 are the one-sided 5% points. SPI is the unit-vector form, and n is the",
"# number of vectors actually entering the computation.")
tab_path <- file.path(results_dir(OUT), "baseline_table.csv")
con <- file(tab_path, open = "wt", encoding = "UTF-8")
writeLines(HEADER, con)
close(con)
readr::write_csv(tab, tab_path, append = TRUE, col_names = TRUE)
cat(sprintf("  wrote %s\n", fs_rel(tab_path)))

# ---- SPI: simulated against exact -------------------------------------------------
spi_sim <- qgrid(reps_tbl %>% filter(parameter == "SPI") %>% select(n, value))
val_rows <- list()
for (p in HEADLINE) {
  for (n in N_TAB) {
    sim <- spi_sim$q[spi_sim$n == n & abs(spi_sim$prob - p) < 1e-12]
    ex  <- spi_ex$q[spi_ex$n == n & abs(spi_ex$prob - p) < 1e-12]
    se  <- sqrt(p * (1 - p) / N_REP) / spi_density(ex, n)
    val_rows[[length(val_rows) + 1L]] <- tibble::tibble(
      n = n, prob = p, exact = ex, simulated = sim, z = (sim - ex) / se,
      role = if (n <= N_PUB) "table" else "beyond table")
  }
}
spi_val <- dplyr::bind_rows(val_rows)
save_result(spi_val, "spi_analytic_validation.csv", OUT)
cat(sprintf("  SPI, simulated against exact quantiles: max |z| = %.2f over %d rows\n",
            max(abs(spi_val$z)), nrow(spi_val)))
