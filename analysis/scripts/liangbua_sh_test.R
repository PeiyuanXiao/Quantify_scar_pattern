# liangbua_sh_test.R -- H. floresiensis against H. sapiens on the pair-mean
# spectrum (11 features: dir_1..dir_6, start_2..start_6; R/pair_mean.R; starts
# from the centroid of the starts of the scars in the sample), the Lin et al.
# (2024) sample, no covariate: two-group W*d and dbRDA. N_PERM permutations.
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/liangbua_sh_test/pm_lb_tests.csv
# Seed  : SEED_LB + 10 before every permutation test

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(vegan))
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
m_rda <- dbrda(X ~ group, data = dat, distance = "euclidean")
set.seed(SEED_T); a_rda <- anova(m_rda, permutations = N_PERM)

res <- data.frame(sample = "lin2024", n_cores = nrow(X),
                  groups = paste(levels(dat$group), table(dat$group), collapse = ", "),
                  features = "pair mean, 11 (dir_1..dir_6, start_2..start_6)",
                  test = c("W*d, group", "dbRDA, group"),
                  statistic = c(as.numeric(wd$statistic), a_rda$F[1]),
                  p = c(as.numeric(wd$p.value), a_rda$`Pr(>F)`[1]),
                  share_of_inertia = c(NA, m_rda$CCA$tot.chi / m_rda$tot.chi),
                  permutations = N_PERM)
save_result(res, "pm_lb_tests.csv", OUT)
print(res, digits = 4, row.names = FALSE)