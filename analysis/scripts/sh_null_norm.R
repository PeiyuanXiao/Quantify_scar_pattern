# sh_null_norm.R -- the normalisation of the power spectrum: for every n = 3..60,
# the mean and SD of P_1..P_6 over 5000 random cores (n directions uniform on
# the sphere, closed-form coefficients with the resampling factor). A real
# core of n vectors is z-scored against the row of its n (slog_z()).
#
# Input : none
# Output: results/sh_null_norm/power_null_fits.rds (n, weight, MU, SD)
# Seed  : SEED + 3100 + n, one stream per scar count

source("analysis/scripts/setup.R")
OUT <- "sh_null_norm"

N_NORM <- 3:60

MU <- SD <- matrix(NA_real_, length(N_NORM), length(POWER_FEATURES),
                   dimnames = list(N_NORM, POWER_FEATURES))
for (i in seq_along(N_NORM)) {
  n <- N_NORM[i]
  set.seed(SEED + 3100L + n)
  P <- power_rows(sh_coef(rand_units(n, N_REP), n, SH_WEIGHT))
  MU[i, ] <- colMeans(P); SD[i, ] <- apply(P, 2, stats::sd)
}

fits_path <- file.path(results_dir(OUT), "power_null_fits.rds")
saveRDS(list(n = N_NORM, features = POWER_FEATURES, weight = SH_WEIGHT, MU = MU, SD = SD,
             r_main = N_REP, seed_rule = "SEED + 3100 + n"), fits_path)
cat(sprintf("  wrote %s\n", fs_rel(fits_path)))
