# liangbua_sh_test.R -- H. floresiensis against H. sapiens on F2 (direction and
# start-position power spectrum; starts from the centroid of the starts of the
# scars in the sample; each feature z against random cores of the same n,
# signed log), the Lin et al. sample, with the scar count n the only covariate:
# W*d with Freedman-Lane (design: intercept + n) and the partial dbRDA
# conditioned on n. N_PERM permutations.
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv,
#         results/sh_null_norm/power_null_fits.rds
# Output: results/liangbua_sh_test/f2_lb_tests_n_only.csv
# Seed  : SEED_LB + 10 before every permutation test

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(vegan))

pnul <- readRDS(here::here("results", "sh_null_norm", "power_null_fits.rds"))
WEIGHT <- pnul$weight
slogp <- function(U) slog_z(power_rows(sh_coef(U, nrow(U), WEIGHT)), nrow(U), pnul$MU, pnul$SD)[1, ]

scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)

n_tests <- function(X, nn, grp, sample_name, features) {
  dat <- data.frame(group = group_factor(grp), n_scar = nn)
  SEED_T <- SEED_LB + 10L
  R_res <- stats::lm.fit(cbind(1, dat$n_scar), X)$residuals
  HQ <- qr(cbind(1, dat$n_scar))
  wd_obs <- WdStar::WdS(stats::dist(R_res), dat$group)
  set.seed(SEED_T)
  wd_perm <- vapply(seq_len(N_PERM), function(i)
    WdStar::WdS(stats::dist(qr.resid(HQ, R_res[sample.int(nrow(R_res)), , drop = FALSE])), dat$group), 1)
  m_part <- dbrda(X ~ group + Condition(n_scar), data = dat, distance = "euclidean")
  set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
  tot <- m_part$tot.chi
  data.frame(sample = sample_name, features = features,
             test = c("W*d, group | n (Freedman-Lane)", "dbRDA, group | n"),
             statistic = c(wd_obs, a_part$F[1]),
             p = c((1 + sum(wd_perm >= wd_obs)) / (N_PERM + 1), a_part$`Pr(>F)`[1]),
             share_of_inertia = c(NA, m_part$CCA$tot.chi / tot),
             covariates_share = c(NA, m_part$pCCA$tot.chi / tot), permutations = N_PERM)
}

sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
dv <- lapply(cores$core, function(cc) derive_scar_vectors(as.data.frame(sel[sel$core == cc, ])))
stopifnot(all(vapply(dv, function(x) all(x$good) && x$n_kept == x$n_scar, TRUE)))
nn  <- vapply(dv, `[[`, 1L, "n_kept")
F1l <- do.call(rbind, lapply(dv, function(x) slogp(x$v_hat)))
Fpl <- do.call(rbind, lapply(dv, function(x) slogp(x$r_hat)))

res <- n_tests(cbind(F1l, Fpl), nn, cores$group, "lin2024", "F2")
rownames(res) <- NULL
utils::write.csv(res, file.path(results_dir("liangbua_sh_test"), "f2_lb_tests_n_only.csv"),
                 row.names = FALSE)
print(res, digits = 4, row.names = FALSE)
