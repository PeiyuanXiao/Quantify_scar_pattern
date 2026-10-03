# R/null_model/31_bispec_null_simulate.R
# -----------------------------------------------------------------------------
# STEP 2 of the bispectrum baseline -- simulate random cores and compute their
# 28 bispectrum features.
#
# Scar counts n = 3..60, every integer; 5000 replicates at each, as for SPI,
# ER and IR. Directions are uniform on the sphere, drawn exactly as the
# SPI / ER / IR baseline draws them (normal vectors, normalised). Every
# replicate goes through the chain stage 30 validated against the production
# coefficients:
#
#   closed-form coefficients to l = 20 (vMF kernel x resampling factor),
#   unit mass (a_00 = 1/sqrt(4 pi)), NOT normalised to unit power
#   -> the 28 triples to l = 6
#
# A second, INDEPENDENT batch of 1000 replicates per n is drawn from different
# seeds for the false-positive check in stage 32. It never enters a fit.
#
# STEP 4a -- the known result. A uniform direction has
#   E[ power at degree l ] * n = w_l^2 (2l + 1) / (4 pi)
# for orthonormal harmonics, with w_l the per-degree weight actually used
# (vMF x resampling). Checked at every n and every l = 1..20 against the
# simulated mean, in units of its Monte Carlo standard error. This catches an
# error in the sampler or in the coefficient computation.
#
# Seeds: SEED + 3100 + n for the main batch, SEED + 3200 + n for the check
# batch, so any single n can be regenerated on its own.
#
# Output: results/null_model/bispec_null_sims.rds     all simulated features
#         results/null_model/bispec_power_check.csv   step 4a, per n and l
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "bispec_common.R"))

t0 <- proc.time()[["elapsed"]]

N_BIS  <- 3:60
R_MAIN <- N_REP            # 5000, as the SPI / ER / IR baseline
R_FP   <- 1000L
WEIGHT <- W_L * DEGREE_FACTOR

deg_cols <- lapply(1:SH_LMAX, function(l)
  c(vapply(0:l, function(m) cf_c0(l, m), 1L),
    vapply(seq_len(l), function(m) cf_c1(l, m), 1L)))

sim_one <- function(n, R, seed, check = FALSE) {
  set.seed(seed)
  CF <- analytic_cilm(rand_units(n, R), n, WEIGHT)
  if (any(CF[, cf_c0(0, 0)] != A00)) stop("a random core has a_00 != 1/sqrt(4 pi)")
  out <- list(X = bispec_rows(CF), seed = seed)
  if (check) {
    P <- vapply(deg_cols, function(ix) rowSums(CF[, ix, drop = FALSE]^2),
                numeric(R))
    out$power <- tibble::tibble(
      n = n, l = 1:SH_LMAX,
      expected = WEIGHT[2:(SH_LMAX + 1)]^2 * (2 * (1:SH_LMAX) + 1) / (4 * pi),
      simulated = colMeans(P) * n,
      mc_se = apply(P, 2, stats::sd) / sqrt(R) * n)
  }
  out
}

main <- vector("list", length(N_BIS)); names(main) <- N_BIS
fp   <- main
pow  <- list()
for (i in seq_along(N_BIS)) {
  n <- N_BIS[i]
  main[[i]] <- sim_one(n, R_MAIN, SEED + 3100L + n, check = TRUE)
  fp[[i]]   <- sim_one(n, R_FP,   SEED + 3200L + n)
  pow[[i]]  <- main[[i]]$power; main[[i]]$power <- NULL
}

power_check <- dplyr::bind_rows(pow) %>%
  mutate(ratio = simulated / expected, z = (simulated - expected) / mc_se)
readr::write_csv(power_check, NULL_DIR("bispec_power_check.csv"))

saveRDS(list(n = N_BIS, features = FEATURES, weight = WEIGHT,
             kappa = KAPPA, resample_kappa = RESAMPLE_KAPPA,
             r_main = R_MAIN, r_fp = R_FP,
             seed_rule = "main: SEED + 3100 + n; check batch: SEED + 3200 + n",
             main = main, fp = fp),
        NULL_DIR("bispec_null_sims.rds"))

cat("=== STEP 2  bispectrum null, n = 3..60 ===\n")
cat(sprintf("  %d replicates per n (+ %d independent for step 4b), %d features, lmax = %d\n",
            R_MAIN, R_FP, length(FEATURES), BISPEC_LMAX))
cat("\n=== STEP 4a  E[power_l] * n = w_l^2 (2l+1) / 4pi ===\n")
cat(sprintf("  %d cells (n x l); |z| max %.2f, share |z| > 3: %.3f (%.3f expected)\n",
            nrow(power_check), max(abs(power_check$z)),
            mean(abs(power_check$z) > 3), 2 * stats::pnorm(-3)))
if (max(abs(power_check$z)) > 5)
  stop("simulated degree power departs from w_l^2 (2l+1)/4pi by more than 5 SE")
cat(sprintf("  wrote %s\n  wrote %s\n", fs_rel(NULL_DIR("bispec_null_sims.rds")),
            fs_rel(NULL_DIR("bispec_power_check.csv"))))
cat(sprintf("  31 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
