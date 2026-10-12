# pm_check.R -- checks of the pair-mean spectrum (R/pair_mean.R); the run stops
# if (a), (b) or (c) fails.
#   (a) identity with the power spectrum: on the 58 EXP cores, directions and
#       start vectors, P_l of sh_coef() with SH_WEIGHT equals
#       SH_WEIGHT[l + 1]^2 (2l + 1) / (4 pi) (1 / n + (n - 1) / n rho_l),
#       rho_l the unweighted pair mean; largest relative error below 1e-10
#   (b) direction degree 1 against SPI: dir_1 = sqrt(3 / 2) (n SPI^2 - 1) / (n - 1),
#       SPI of fabric.csv; largest absolute error below 1e-10
#   (c) random directions, n = 3, 5, 10, 20, 40, N_REP cores each: every degree
#       has mean 0 (|mean| < 4 SD / sqrt(N_REP)) and SD 1 / sqrt(n (n - 1))
#       (|SD sqrt(n (n - 1)) - 1| < 0.05)
#   (d) start degree 1: the unweighted pair mean of r_hat over -1 / (n - 1);
#       median, minimum and maximum over the 58 EXP cores (reported only)
#
# Input : data/raw/Scar_orientation_data.xlsx, results/fabric/fabric.csv
# Output: results/pm_check/pm_identity.csv, pm_random.csv, pm_start1.csv
# Seed  : SEED + 3150 + n, one stream per scar count of (c)

source("analysis/scripts/setup.R")
OUT <- "pm_check"

TOL_IDENTITY <- 1e-10
TOL_SPI      <- 1e-10
N_RANDOM     <- c(3L, 5L, 10L, 20L, 40L)
Z_MEAN       <- 4        # (c): |mean| below this many Monte Carlo SE
TOL_SD       <- 0.05     # (c): SD sqrt(n (n - 1)) within this of 1
stopifnot(PM_LMAX == POWER_LMAX)
L6 <- seq_len(PM_LMAX)

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)))

# ---- (a) identity with the power spectrum -------------------------------------------
VEC <- c(direction = "v_hat", start = "r_hat")
ident <- do.call(rbind, lapply(ids, function(i) do.call(rbind, lapply(names(VEC), function(s) {
  U <- specs[[i]][[VEC[[s]]]]
  n <- nrow(U)
  pw  <- unname(power_rows(sh_coef(U, n, SH_WEIGHT))[1, ])
  rho <- unname(pair_mean(U, weighted = FALSE))
  fpm <- SH_WEIGHT[L6 + 1L]^2 * (2 * L6 + 1) / (4 * pi) * (1 / n + (n - 1) / n * rho)
  data.frame(ID = i, vectors = s, n = n, l = L6, power = pw, from_pair_mean = fpm,
             rel_error = abs(pw - fpm) / abs(pw))
}))))
save_result(ident, "pm_identity.csv", OUT)
pass_a <- max(ident$rel_error) < TOL_IDENTITY

# ---- (b) direction degree 1 against SPI ------------------------------------------------
fab <- utils::read.csv(here::here("results", "fabric", "fabric.csv"))
ix  <- match(ids, fab$ID)
n_dir <- vapply(ids, function(i) nrow(specs[[i]]$v_hat), 1L)
stopifnot(!anyNA(ix), all(fab$n_used[ix] == n_dir))
spi  <- fab$SPI[ix]
dir1 <- vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")])[["dir_1"]], 1)
spi_error <- max(abs(dir1 - sqrt(3 / 2) * (n_dir * spi^2 - 1) / (n_dir - 1)))
pass_b <- spi_error < TOL_SPI

# ---- (c) random directions ------------------------------------------------------------
rand <- do.call(rbind, lapply(N_RANDOM, function(n) {
  set.seed(SEED + 3150L + n)
  U <- rand_units(n, N_REP)
  R <- t(vapply(seq_len(N_REP), function(r) pair_mean(U[(r - 1L) * n + seq_len(n), , drop = FALSE]),
                numeric(PM_LMAX)))
  mu <- unname(colMeans(R))
  sdv <- unname(apply(R, 2, stats::sd))
  data.frame(n = n, l = L6, cores = N_REP, mean = mu, sd = sdv, mc_se = sdv / sqrt(N_REP),
             sd_scaled = sdv * sqrt(n * (n - 1)),
             mean_ok = abs(mu) < Z_MEAN * sdv / sqrt(N_REP),
             sd_ok = abs(sdv * sqrt(n * (n - 1)) - 1) < TOL_SD)
}))
save_result(rand, "pm_random.csv", OUT)
pass_c <- all(rand$mean_ok) && all(rand$sd_ok)

# ---- (d) start degree 1 -----------------------------------------------------------------
ratio <- vapply(ids, function(i) {
  R <- specs[[i]]$r_hat
  pair_mean(R, weighted = FALSE)[[1]] / (-1 / (nrow(R) - 1))
}, 1)
start1 <- data.frame(cores = length(ids), median = stats::median(ratio), min = min(ratio),
                     max = max(ratio))
save_result(start1, "pm_start1.csv", OUT)

# ---- summary ------------------------------------------------------------------------------
cat(sprintf("\n  (a) power spectrum identity, %d cores x 2 vector sets x %d degrees: largest relative error %.2g (limit %g) -- %s\n",
            length(ids), PM_LMAX, max(ident$rel_error), TOL_IDENTITY, if (pass_a) "pass" else "FAIL"))
cat(sprintf("  (b) dir_1 against SPI, %d cores: largest absolute error %.2g (limit %g) -- %s\n",
            length(ids), spi_error, TOL_SPI, if (pass_b) "pass" else "FAIL"))
cat(sprintf("  (c) random directions, n = %s, %d cores each: largest |mean| / SE %.2f (limit %g), SD sqrt(n(n-1)) %.3f-%.3f (limit 1 +- %g) -- %s\n",
            paste(N_RANDOM, collapse = ", "), N_REP, max(abs(rand$mean) / rand$mc_se), Z_MEAN,
            min(rand$sd_scaled), max(rand$sd_scaled), TOL_SD, if (pass_c) "pass" else "FAIL"))
cat(sprintf("  (d) start degree 1 over -1/(n-1), %d cores: median %.3f, min %.3f, max %.3f (reported)\n",
            length(ids), start1$median, start1$min, start1$max))
if (!pass_a) stop("(a) failed: see results/pm_check/pm_identity.csv")
if (!pass_b) stop("(b) failed: dir_1 does not match SPI")
if (!pass_c) {
  print(rand[!(rand$mean_ok & rand$sd_ok), ], row.names = FALSE)
  stop("(c) failed: see the rows above")
}