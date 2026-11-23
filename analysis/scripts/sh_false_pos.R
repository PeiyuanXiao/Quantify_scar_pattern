# sh_false_pos.R -- false positives of the spherical-harmonic group tests when
# two groups are knapped identically but differ in scar count. One data set: a
# template drawn at random from the 58 EXP cores; m cores per group (m = 10,
# 20); one core: n drawn uniformly from 3..30 (group A) or 20..40 (group B), n
# scars drawn with replacement from the template. Directions: the template
# v_hat of the drawn scars. Starts: the start points of the drawn scars,
# measured from their own centroid and normalised (drawn again, and counted,
# when a start sits on the centroid, as when all drawn starts coincide). The
# direction and the start vector of a scar stay on the same row (the cross
# spectrum pairs them). Each vector gets its own vMF perturbation
# (kappa = KAPPA), the whole core one random rotation. W*d with Freedman-Lane,
# N_PERM (R/settings.R; 9999) permutations shared by every test of a data set;
# 1000 data sets per m.
#
#   PM         the 22 SP-SPHARM features of pair_mean_features() (dir_1..dir_6,
#              start_2..start_6, same_1..same_6, diff_2..diff_6), no covariate
#   PM.n       the same, covariate n
#   PM_dir     directions only, dir_1..dir_6, no covariate
#   PM_start1  the 22 features and start_1 (23), no covariate
#   PM_diff1   the 22 features and diff_1 (23; pair_mean_diff1()), no covariate
#   NP_dir     the published form (Xiao et al., 2026): direction power spectrum
#              P_1..P_6 as log-ratios, clr = log P - mean log P, no covariate.
#              The Euclidean distance on the clr equals that on the ilr; the
#              normalisation by the total power of l = 1..20 cancels in the
#              log-ratios.
#   NP_dir.n   the same, covariate n
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/sh_false_pos/pm_null_rates.csv (share of p <= 0.05 per m,
#         features and covariates), pm_null_redraws.csv (start redraws per m),
#         pm_null_pvalues.csv (every p of every data set, with its template)
# Seed  : PROJECT_SEED + 1500000 + 10000 x m index + data set; draws in the
#         order template, n, cores, permutations

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "sh_false_pos"

SEED_PF <- PROJECT_SEED + 1500000L
D_SETS <- 1000L; B <- N_PERM; MS <- c(10L, 20L); RANGES <- list(c(3L, 30L), c(20L, 40L))
# at most 14, and never more than the machine's cores less two: on a 2-core CI
# runner the 14 forks of par_lapply() starved it. Each data set seeds itself
# (one_dataset()), so the results do not depend on the number of workers.
# max_cores() (R/io.R) applies the cap QSP_MAX_CORES when it is set.
WORKERS <- max_cores(min(14L, parallel::detectCores() - 2L))
TESTS <- data.frame(
  key        = c("PM.none", "PM.n", "PM_dir.none", "PM_start1.none", "PM_diff1.none", "NP_dir.none", "NP_dir.n"),
  features   = c("PM", "PM", "PM_dir", "PM_start1", "PM_diff1", "NP_dir", "NP_dir"),
  covariates = c("none", "n", "none", "none", "none", "none", "n"))

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
TV <- lapply(meta$ID, function(i) specs[[i]]$v_hat)
TS <- lapply(meta$ID, function(i) specs[[i]]$S)
stopifnot(length(TV) == 58L, all(vapply(seq_along(TV), function(k) nrow(TS[[k]]) == nrow(TV[[k]]), TRUE)))

# one simulated core of n scars from a template (tv: unit directions, ts: start
# points, rows aligned). Order of draws: scar indices, direction vMF, start
# vMF, rotation.
gen_core <- function(tv, ts, n) {
  redraws <- 0L
  repeat {
    ix <- sample.int(nrow(tv), n, TRUE)
    S <- ts[ix, , drop = FALSE]
    r <- sweep(S, 2, colMeans(S))
    rn <- sqrt(rowSums(r^2))
    if (all(rn > SCAR_RADIUS_MIN)) break
    redraws <- redraws + 1L
  }
  v <- rvmf_about(tv[ix, , drop = FALSE], KAPPA)
  p <- rvmf_about(r / rn, KAPPA)
  R <- rand_rotation()
  list(v = v %*% t(R), p = p %*% t(R), redraws = redraws)
}

one_dataset <- function(im, d) {
  m <- MS[im]
  set.seed(SEED_PF + 10000L * im + d)
  t <- sample.int(length(TV), 1L)
  ns <- c(sample(seq(RANGES[[1]][1], RANGES[[1]][2]), m, TRUE), sample(seq(RANGES[[2]][1], RANGES[[2]][2]), m, TRUE))
  V <- vector("list", 2L * m); P <- V; rdw <- 0L
  for (k in seq_len(2L * m)) {
    cr <- gen_core(TV[[t]], TS[[t]], ns[k])
    V[[k]] <- cr$v; P[[k]] <- cr$p; rdw <- rdw + cr$redraws
  }
  perms <- replicate(B, sample.int(2L * m))
  PM <- t(vapply(seq_along(V), function(k) pair_mean_features(list(v_hat = V[[k]], r_hat = P[[k]])),
                 numeric(length(PM_FEATURES))))
  start_1 <- vapply(P, function(p) pair_mean(p)[[1]], 1)
  diff_1  <- vapply(seq_along(V), function(k) pair_mean_diff1(list(v_hat = V[[k]], r_hat = P[[k]])), 1)
  stopifnot(!anyNA(PM), !anyNA(start_1), !anyNA(diff_1))
  Pw <- power_rows(sh_coef_list(V, SH_WEIGHT))
  stopifnot(all(Pw > 0))
  NP <- log(Pw) - rowMeans(log(Pw))
  g1 <- rep(c(TRUE, FALSE), each = m)
  D0 <- matrix(1, 2L * m, 1); Dn <- cbind(1, ns)
  X <- list(PM.none        = list(PM, D0),
            PM.n           = list(PM, Dn),
            PM_dir.none    = list(PM[, PM_DIR], D0),
            PM_start1.none = list(cbind(PM, start_1), D0),
            PM_diff1.none  = list(cbind(PM, diff_1), D0),
            NP_dir.none    = list(NP, D0),
            NP_dir.n       = list(NP, Dn))
  stopifnot(identical(names(X), TESTS$key))
  c(m = m, d = d, template = t, redraws = rdw,
    vapply(X, function(x) fl_p(x[[1]], x[[2]], g1, perms)[["p"]], 1))
}

jobs <- expand.grid(d = seq_len(D_SETS), im = seq_along(MS))
res <- do.call(rbind, par_lapply(seq_len(nrow(jobs)), function(r) one_dataset(jobs$im[r], jobs$d[r]),
                                 cores = WORKERS))
res <- as.data.frame(res)

rates <- do.call(rbind, lapply(MS, function(m) do.call(rbind, lapply(seq_len(nrow(TESTS)), function(j) {
  p <- res[[TESTS$key[j]]][res$m == m]; r <- mean(p <= 0.05)
  data.frame(m = m, features = TESTS$features[j], covariates = TESTS$covariates[j], rate = r,
             mc_se = sqrt(r * (1 - r) / length(p)), datasets = length(p), permutations = B)
}))))
redraws <- data.frame(m = MS, cores = vapply(MS, function(m) 2L * m * sum(res$m == m), 1L),
                      redraws = vapply(MS, function(m) sum(res$redraws[res$m == m]), 1))
pvalues <- data.frame(res[c("m", "d", "template")], template_ID = meta$ID[res$template],
                      res[c("redraws", TESTS$key)], check.names = FALSE)
save_result(rates, "pm_null_rates.csv", OUT)
save_result(redraws, "pm_null_redraws.csv", OUT)
save_result(pvalues, "pm_null_pvalues.csv", OUT)
print(rates, digits = 3, row.names = FALSE)
print(redraws, row.names = FALSE)