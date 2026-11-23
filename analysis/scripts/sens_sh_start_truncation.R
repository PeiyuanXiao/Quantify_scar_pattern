# sens_sh_start_truncation.R -- sensitivity (supplementary S8.3): a truncated
# scar start and the SP-SPHARM type tests. Rerun of the first-round analysis of
# 2026-10-20 on the current 22 features, with N_PERM permutations.
#
# Sample and features: the 58 EXP cores of sh_type_test.R, pair_mean_features()
# (dir_1..dir_6, start_2..start_6, same_1..same_6, diff_2..diff_6).
# Truncation as (D): each scar affected with probability f, start moved
# S' = S + u L v_hat, u ~ U(0, 0.5); r_hat re-derived from the truncated starts
# by the rule of derive_scar_vectors(); v_hat kept. f = 0.1, 0.2, 0.3, 0.5, 200
# replicates each.
# Tests exactly as sh_type_test.R, N_PERM_S = N_PERM (9999) permutations (the
# first round and scratch/sensitivity_v2 used 999; a timing trial on 8 workers
# gave about 2 s per replicate, about 30 min for the 800 replicates):
#   overall W*d of the five types (WdStar::WdS.test), set.seed(SEED + 3500) before it
#   10 pairs, two-group W*d by fl_p() (intercept only), set.seed(SEED + 3600 + k)
#   before the permutations of pair k, Holm over the 10 pairs
# The permutation seeds are the same in every replicate. f = 0 must reproduce
# the 58 x 22 feature matrix of sh_type_test.R, its W*d statistic and, with
# N_PERM_S = N_PERM, every p value of pm_type_test.csv and pm_type_pairwise.csv.
#
# Input : data/raw/Scar_orientation_data.xlsx;
#         results/sh_type_test/pm_type_test.csv, pm_type_pairwise.csv
# Output: results/sens_sh_start_truncation/sh_trunc_f0.csv, sh_trunc_reps.csv,
#         sh_trunc_overall.csv, sh_trunc_nsig.csv, sh_trunc_pairs.csv
# Seed  : PROJECT_SEED + 1900000 + 1000 i + r before replicate r of setting i
#         (f = F_AFF[i]); then a U(0, 1) draw for every scar, then u for every
#         scar, scars in the order of the 58 cores and, within a core, of the
#         scar table. Then the permutation seeds of sh_type_test.R above.
# Parallel: PSOCK cluster of N_WORKERS (at most 8: each worker holds a
#         37 x 9999 x 22 permutation array per pair; QSP_MAX_CORES lowers the
#         cap, see max_cores() in R/io.R); every replicate sets its own seeds,
#         so the results do not depend on the number of workers.

source("analysis/scripts/setup.R")
OUT <- "sens_sh_start_truncation"

F_AFF    <- c(0.1, 0.2, 0.3, 0.5)
U_MAX    <- 0.5
N_REP_S  <- 200L
N_PERM_S <- N_PERM                     # 9999, as sh_type_test.R
SEED_TR  <- PROJECT_SEED + 1900000L
SEED_WD  <- SEED + 3500L
SEED_PW  <- SEED + 3600L
N_WORKERS <- max_cores(min(8L, parallel::detectCores() - 1L))   # QSP_MAX_CORES caps it (R/io.R)
LD <- "Levallois - Discoid"

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)))
X_main <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
                   numeric(length(PM_FEATURES))))
typ <- droplevels(meta$Typology)

n_sc <- vapply(ids, function(i) nrow(specs[[i]]$S), 1L)
N_SCARS <- sum(n_sc)
core_of <- rep(seq_along(ids), n_sc)
S_ALL <- do.call(rbind, lapply(ids, function(i) specs[[i]]$S))
V_ALL <- do.call(rbind, lapply(ids, function(i) specs[[i]]$v_hat))
L_ALL <- unlist(lapply(ids, function(i) specs[[i]]$L))
V_l <- split.data.frame(V_ALL, core_of)

features_of <- function(S_all) {
  Sl <- split.data.frame(S_all, core_of)
  t(vapply(seq_along(Sl), function(k) {
    S <- Sl[[k]]
    r <- sweep(S, 2, colMeans(S))
    rn <- sqrt(rowSums(r^2))
    good <- rn > SCAR_RADIUS_MIN
    R <- matrix(NA_real_, nrow(r), 3L)
    R[good, ] <- r[good, , drop = FALSE] / rn[good]
    pair_mean_features(list(v_hat = V_l[[k]], r_hat = R))
  }, numeric(length(PM_FEATURES))))
}

pairs <- utils::combn(levels(typ), 2)
N_PAIR <- ncol(pairs)
PAIR_NAME <- paste(pairs[1, ], "-", pairs[2, ])
SEL <- lapply(seq_len(N_PAIR), function(k) typ %in% pairs[, k])
G1 <- lapply(seq_len(N_PAIR), function(k) typ[SEL[[k]]] == pairs[1, k])
PERMS <- lapply(seq_len(N_PAIR), function(k) {
  set.seed(SEED_PW + k); replicate(N_PERM_S, sample.int(sum(SEL[[k]])))
})
run_tests <- function(X) {
  set.seed(SEED_WD); wd <- WdStar::WdS.test(stats::dist(X), typ, nrep = N_PERM_S)
  p <- vapply(seq_len(N_PAIR), function(k)
    fl_p(X[SEL[[k]], , drop = FALSE], matrix(1, sum(SEL[[k]]), 1), G1[[k]], PERMS[[k]])[["p"]], 0)
  list(wd_stat = as.numeric(wd$statistic), wd_p = as.numeric(wd$p.value), p = p,
       p_holm = stats::p.adjust(p, "holm"))
}

# ---- f = 0 -------------------------------------------------------------------------
X0 <- features_of(S_ALL)
sens_check(sens_near(as.vector(X0), as.vector(X_main)), "f = 0: 58 x 22 feature matrix = pair_mean_features() of sh_type_test.R")
t0 <- run_tests(X0)
pw_main <- sens_read("sh_type_test", "pm_type_pairwise.csv")
ov_main <- sens_read("sh_type_test", "pm_type_test.csv")
stopifnot(identical(pw_main$pair, PAIR_NAME))
sens_check(sens_near(t0$wd_stat, ov_main$value[ov_main$quantity == "W*d Typology alone, statistic"]),
      "f = 0: overall W*d statistic = pm_type_test.csv (7.957)")
f0 <- rbind(
  data.frame(test = "overall W*d", p = t0$wd_p, p_holm = NA_real_,
             p_main = ov_main$value[ov_main$quantity == "W*d Typology alone, p"], p_holm_main = NA_real_),
  data.frame(test = PAIR_NAME, p = t0$p, p_holm = t0$p_holm, p_main = pw_main$p, p_holm_main = pw_main$p_holm))
f0$n_perm <- N_PERM_S
if (N_PERM_S == N_PERM)
  sens_check(sens_near(f0$p, f0$p_main) && sens_near(f0$p_holm[-1], f0$p_holm_main[-1]),
             "f = 0: overall and 10 pairwise p (and Holm p) = pm_type_test.csv / pm_type_pairwise.csv")
save_result(f0, "sh_trunc_f0.csv", OUT)
print(f0, digits = 4, row.names = FALSE)

# ---- truncation ----------------------------------------------------------------------
one_rep <- function(i, r) {
  set.seed(SEED_TR + 1000L * i + r)
  hit <- stats::runif(N_SCARS) < F_AFF[i]
  u <- stats::runif(N_SCARS, 0, U_MAX)
  S1 <- S_ALL + (hit * u * L_ALL) * V_ALL
  X1 <- features_of(S1)
  tt <- run_tests(X1)
  list(i = i, r = r, dir_same = identical(X1[, PM_DIR], X0[, PM_DIR]),
       wd_stat = tt$wd_stat, wd_p = tt$wd_p, p = tt$p, p_holm = tt$p_holm)
}
grid <- expand.grid(r = seq_len(N_REP_S), i = seq_along(F_AFF))
cl <- parallel::makeCluster(N_WORKERS)
invisible(parallel::clusterCall(cl, function(wd) {
  setwd(wd); suppressMessages(source("analysis/scripts/setup.R")); NULL
}, getwd()))
parallel::clusterExport(cl, c("F_AFF", "U_MAX", "SEED_TR", "SEED_WD", "N_PERM_S", "N_SCARS", "S_ALL", "V_ALL",
                              "L_ALL", "core_of", "V_l", "typ", "SEL", "G1", "PERMS", "N_PAIR", "X0",
                              "features_of", "run_tests", "one_rep"),
                        envir = environment())   # the unit's own environment (targets runs it in one)
runs <- parallel::clusterMap(cl, one_rep, grid$i, grid$r, SIMPLIFY = FALSE, .scheduling = "dynamic")
parallel::stopCluster(cl)
stopifnot(all(vapply(runs, `[[`, TRUE, "dir_same")))
cat("  dir_1..dir_6 identical to f = 0 in every replicate\n")

# ---- tables ------------------------------------------------------------------------
f_of <- F_AFF[vapply(runs, `[[`, 1L, "i")]
PH <- t(vapply(runs, `[[`, numeric(N_PAIR), "p_holm"))
PR <- t(vapply(runs, `[[`, numeric(N_PAIR), "p"))
colnames(PH) <- colnames(PR) <- PAIR_NAME
reps <- data.frame(f = f_of, rep = vapply(runs, `[[`, 1L, "r"),
                   wd_stat = vapply(runs, `[[`, 0, "wd_stat"), wd_p = vapply(runs, `[[`, 0, "wd_p"),
                   n_sig = rowSums(PH <= 0.05), PH, check.names = FALSE)
save_result(reps, "sh_trunc_reps.csv", OUT)

overall <- rbind(
  data.frame(f = 0, wd_p_median = t0$wd_p, wd_p_min = t0$wd_p, wd_p_max = t0$wd_p,
             pct_wd_p_lt_05 = 100 * (t0$wd_p < 0.05), wd_stat_median = t0$wd_stat,
             n_sig_median = sum(t0$p_holm <= 0.05), pct_levdisc_holm_sig = 100 * (t0$p_holm[PAIR_NAME == LD] <= 0.05),
             levdisc_p_holm_median = t0$p_holm[PAIR_NAME == LD], replicates = 1L),
  do.call(rbind, lapply(F_AFF, function(f) {
    d <- reps[reps$f == f, ]
    data.frame(f = f, wd_p_median = stats::median(d$wd_p), wd_p_min = min(d$wd_p), wd_p_max = max(d$wd_p),
               pct_wd_p_lt_05 = 100 * mean(d$wd_p < 0.05), wd_stat_median = stats::median(d$wd_stat),
               n_sig_median = stats::median(d$n_sig), pct_levdisc_holm_sig = 100 * mean(d[[LD]] <= 0.05),
               levdisc_p_holm_median = stats::median(d[[LD]]), replicates = nrow(d))
  })))
save_result(overall, "sh_trunc_overall.csv", OUT)
print(overall, row.names = FALSE, digits = 4)

nsig <- do.call(rbind, lapply(F_AFF, function(f)
  data.frame(f = f, n_sig = 0:N_PAIR, replicates = tabulate(reps$n_sig[reps$f == f] + 1L, N_PAIR + 1L))))
nsig <- nsig[nsig$replicates > 0, ]
save_result(nsig, "sh_trunc_nsig.csv", OUT)
print(nsig, row.names = FALSE)

pair_tab <- do.call(rbind, lapply(F_AFF, function(f) {
  j <- f_of == f
  data.frame(f = f, pair = PAIR_NAME, pct_holm_le_05 = 100 * colMeans(PH[j, , drop = FALSE] <= 0.05),
             p_holm_median = apply(PH[j, , drop = FALSE], 2, stats::median),
             p_median = apply(PR[j, , drop = FALSE], 2, stats::median))
}))
rownames(pair_tab) <- NULL
save_result(pair_tab, "sh_trunc_pairs.csv", OUT)
print(pair_tab, row.names = FALSE, digits = 4)
