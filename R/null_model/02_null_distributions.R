# R/null_model/02_null_distributions.R
# -----------------------------------------------------------------------------
# TASK B -- the null distribution of each parameter as a function of scar count.
#
# One replicate is one synthetic specimen with n scars and NO directional
# organisation, pushed through the project's own parameter code (see
# null_common.R for the single substitution this requires).
#
# NULL DEFINITIONS, one per parameter block
#   SPI / Elong / Iso   n unit removal directions uniform on S^2
#   P_gird              n unit START RADII uniform on S^2 -- same tensor code,
#                       a different vector set
#   PRA                 uniform directions, plane normal fixed at (0,0,1)
#   CPI                 uniform directions, start points held at a FIXED,
#                       equally spaced ring. Positions are not randomised, so
#                       the only thing the null destroys is the alignment
#                       between direction and position, which is what CPI
#                       measures.
#
# and, alongside them, the CONSTRAINED null for CPI and PRA: the same ring, but
# each direction reflected into the inward-pointing hemisphere relative to its
# own start point. A real scar cannot point off the core, so this, not
# isotropy, is the honest floor for a centripetality statistic. It is three
# lines of code, so it is reported rather than skipped.
#
# The minimum-scar-count criterion that used to follow here was dropped from
# the paper and deleted with its output (2026-09-15).
#
# Output: results/null_model/null_replicates.rds     every replicate, raw
#         results/null_model/null_quantiles.csv      tidy long
#         results/null_model/null_bias.csv           small-n bias direction
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages(library(tidyr))

t0 <- proc.time()[["elapsed"]]
set.seed(SEED)

N_ALL <- sort(unique(c(N_GRID, N_GRID_EXT)))

# one n -> a data frame of N_REP replicates for every parameter and both nulls
simulate_n <- function(n, reps = N_REP) {
  S <- ring_points(n)                       # fixed, shared by every replicate
  fab <- matrix(NA_real_, reps, 3L,
                dimnames = list(NULL, c("SPI", "Elong", "Iso")))
  pg  <- numeric(reps)
  iso <- matrix(NA_real_, reps, 2L, dimnames = list(NULL, c("CPI", "PRA")))
  inw <- matrix(NA_real_, reps, 2L, dimnames = list(NULL, c("CPI", "PRA")))
  for (i in seq_len(reps)) {
    fab[i, ] <- par_fabric(rand_unit(n))    # removal directions
    pg[i]    <- par_pgird(rand_unit(n))     # start radii
    V        <- rand_unit(n)
    iso[i, ] <- par_ring(S, V)
    inw[i, ] <- par_ring(S, inward_flip(V, S))
  }
  one <- function(nl, par, v)
    tibble::tibble(null = nl, parameter = par, n = n,
                   rep = seq_len(reps), value = v)
  dplyr::bind_rows(
    one("isotropic", "SPI",    fab[, "SPI"]),
    one("isotropic", "Elong",  fab[, "Elong"]),
    one("isotropic", "Iso",    fab[, "Iso"]),
    one("isotropic", "P_gird", pg),
    one("isotropic", "CPI",    iso[, "CPI"]),
    one("isotropic", "PRA",    iso[, "PRA"]),
    one("inward",    "CPI",    inw[, "CPI"]),
    one("inward",    "PRA",    inw[, "PRA"]))
}

# The seed is fixed, so the stored replicate file IS what a fresh run produces.
# It is reused when it matches the requested grid and replicate count, which
# keeps the downstream summaries cheap to re-derive; delete the .rds (or change
# the grid or N_REP) to force the ~100 s simulation again.
RAW <- NULL_DIR("null_replicates.rds")
cached <- if (file.exists(RAW)) readRDS(RAW) else NULL
reuse <- !is.null(cached) &&
  identical(sort(unique(cached$n)), as.integer(N_ALL)) &&
  max(cached$rep) == N_REP

if (reuse) {
  reps_tbl <- cached
  cat(sprintf("  reused %s  (%d rows, seed %d)\n",
              fs_rel(RAW), nrow(reps_tbl), SEED))
} else {
  reps_tbl <- dplyr::bind_rows(lapply(N_ALL, simulate_n))
  reps_tbl$in_main_grid <- reps_tbl$n %in% N_GRID
  saveRDS(reps_tbl, RAW, compress = "xz")
  cat(sprintf("  wrote %s  (%d rows)\n", fs_rel(RAW), nrow(reps_tbl)))
}

# --- quantiles ----------------------------------------------------------------

qs <- reps_tbl %>%
  group_by(null, parameter, n, in_main_grid) %>%
  summarise(n_rep = dplyr::n(),
            mean = mean(value), sd = stats::sd(value),
            q025 = stats::quantile(value, 0.025),
            q250 = stats::quantile(value, 0.250),
            q500 = stats::quantile(value, 0.500),
            q750 = stats::quantile(value, 0.750),
            q975 = stats::quantile(value, 0.975),
            .groups = "drop") %>%
  mutate(width50 = q750 - q250,
         width95 = q975 - q025,
         par_range = PAR_RANGE[parameter],
         rel_width95 = width95 / par_range,
         asymptote = PAR_ASYMPTOTE[parameter]) %>%
  arrange(null, factor(parameter, levels = PARAMS), n)

readr::write_csv(qs, NULL_DIR("null_quantiles.csv"))
cat(sprintf("  wrote %s\n", fs_rel(NULL_DIR("null_quantiles.csv"))))

# --- small-n bias -------------------------------------------------------------
# The bias is the null median at small n minus the value the parameter takes as
# n -> Inf. Its SIGN is the interpretive result. Iso is the only one of the six
# whose ORGANISED end is the low end, so an upward bias means something
# different there than it does for SPI; both readings are printed.
ORGANISED_IS_HIGH <- c(SPI = TRUE, Elong = TRUE, Iso = FALSE, P_gird = TRUE,
                       CPI = TRUE, PRA = NA)   # PRA has no organised end

bias <- qs %>%
  filter(null == "isotropic", n %in% c(5, 10, 30, 40)) %>%
  select(parameter, n, q500, asymptote) %>%
  mutate(bias = q500 - asymptote) %>%
  pivot_wider(names_from = n, values_from = c(q500, bias), names_prefix = "n") %>%
  mutate(direction = ifelse(bias_n10 > 0, "upward", "downward"),
         towards = ifelse(is.na(ORGANISED_IS_HIGH[parameter]), "n/a",
                   ifelse((bias_n10 > 0) == ORGANISED_IS_HIGH[parameter],
                          "LOOKS ORGANISED", "looks random")))

cat("\n=== Task B: small-n bias, isotropic null (median minus the n -> Inf value) ===\n")
print(as.data.frame(bias[match(PARAMS, bias$parameter),
                         c("parameter", "asymptote", "q500_n5", "q500_n10",
                           "q500_n30", "bias_n10", "bias_n30", "direction",
                           "towards")]),
      row.names = FALSE, digits = 4)
readr::write_csv(bias, NULL_DIR("null_bias.csv"))
cat(sprintf("  wrote %s\n", fs_rel(NULL_DIR("null_bias.csv"))))

cat(sprintf("\n  Task B runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
