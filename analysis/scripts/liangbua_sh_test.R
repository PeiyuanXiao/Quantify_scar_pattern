# liangbua_sh_test.R -- H. floresiensis against H. sapiens on the SP-SPHARM
# features (22: dir_1..dir_6, start_2..start_6, same_1..same_6, diff_2..diff_6;
# R/pair_mean.R; starts from the centroid of the starts of the scars in the
# sample), the Lin et al. (2024) sample, no covariate: two-group W*d, N_PERM
# permutations.
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/liangbua_sh_test/pm_lb_tests.csv
# Seed  : SEED_LB + 10 before the permutation test

source("analysis/scripts/setup.R")
OUT <- "liangbua_sh_test"
SEED_T <- SEED_LB + 10L

scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)

sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
tabs <- lapply(cores$core, function(cc) as.data.frame(sel[sel$core == cc, ]))
dv <- lapply(tabs, derive_scar_vectors)
stopifnot(all(vapply(dv, function(x) all(x$good) && x$n_kept == x$n_scar, TRUE)))
X <- t(vapply(dv, function(x) pair_mean_features(x[c("v_hat", "r_hat")]), numeric(length(PM_FEATURES))))
# the scar-table form of pair_mean_features() gives the same features
stopifnot(!anyNA(X), max(abs(X - t(vapply(tabs, pair_mean_features, numeric(length(PM_FEATURES)))))) < 1e-12)
dat <- data.frame(group = group_factor(cores$group))

set.seed(SEED_T); wd <- WdStar::WdS.test(stats::dist(X), dat$group, nrep = N_PERM)

res <- data.frame(sample = "lin2024", n_cores = nrow(X),
                  groups = paste(levels(dat$group), table(dat$group), collapse = ", "),
                  features = sprintf("SP-SPHARM, %d (directions, starts and cross spectrum)", length(PM_FEATURES)),
                  test = "W*d, group",
                  statistic = as.numeric(wd$statistic),
                  p = as.numeric(wd$p.value),
                  permutations = N_PERM)
save_result(res, "pm_lb_tests.csv", OUT)
print(res, digits = 4, row.names = FALSE)