# sens_sh_degree.R -- sensitivity (supplementary S8.6): the highest spherical
# harmonic degree L of the SP-SPHARM features. Rerun of the first-round
# analysis of 2026-10-11 for the current four blocks of features.
#
# L = 4, 5, 6 (main analysis), 7, 8. Features (4L - 2):
#   dir_1..dir_L      pair mean of the directions        pair_mean(v_hat, lmax = L)
#   start_2..start_L  pair mean of the start vectors     pair_mean(r_hat, lmax = L)[-1]
#   same_1..same_L    cross spectrum, same scar          pair_mean_cross(v_hat, r_hat, lmax = L)$same
#   diff_2..diff_L    cross spectrum, different scars    pair_mean_cross(...)$diff[-1]
# all with the weight sqrt((2l + 1) / 2) (the default of both functions);
# R/pair_mean.R is not changed. At L = 6 the matrix must be identical to
# pair_mean_features().
# Tests as sh_type_test.R: W*d of the five types (WdS.test), set.seed(SEED +
# 3500); 10 pairs (fl_p, intercept only), set.seed(SEED + 3600 + k), Holm;
# N_PERM = 9999 permutations. L = 6 must reproduce pm_type_test.csv and
# pm_type_pairwise.csv.
#
# Input : data/raw/Scar_orientation_data.xlsx; results/sh_type_test/
# Output: results/sens_sh_degree/sh_degree_overall.csv, sh_degree_pairwise.csv
# Seed  : SEED + 3500 before each overall test; SEED + 3600 + k before the
#         permutations of pair k (as sh_type_test.R, so that L = 6 reproduces it)

source("analysis/scripts/setup.R")
OUT <- "sens_sh_degree"

L_SET <- 4:8
SEED_T <- SEED + 3500L

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
typ <- droplevels(meta$Typology)
stopifnot(length(ids) == 58L)

features_L <- function(sp, L) {
  R <- sp$r_hat[stats::complete.cases(sp$r_hat), , drop = FALSE]
  cr <- pair_mean_cross(sp$v_hat, sp$r_hat, lmax = L)
  out <- c(pair_mean(sp$v_hat, lmax = L), pair_mean(R, lmax = L)[-1], cr$same, cr$diff[-1])
  names(out) <- c(paste0("dir_", 1:L), paste0("start_", 2:L), paste0("same_", 1:L), paste0("diff_", 2:L))
  out
}
X_of <- function(L) t(vapply(ids, function(i) features_L(specs[[i]], L), numeric(4L * L - 2L)))
X6 <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]), numeric(length(PM_FEATURES))))
sens_check(identical(unname(X_of(6L)), unname(X6)) && identical(colnames(X_of(6L)), PM_FEATURES),
      "L = 6: 58 x 22 feature matrix identical to pair_mean_features()")

type_tests <- function(X) {
  set.seed(SEED_T); wd <- WdStar::WdS.test(stats::dist(X), typ, nrep = N_PERM)
  pairs <- utils::combn(levels(typ), 2)
  pw <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    a <- pairs[1, k]; b <- pairs[2, k]
    sel <- typ %in% c(a, b); g1 <- typ[sel] == a
    set.seed(SEED + 3600L + k); perms <- replicate(N_PERM, sample.int(sum(sel)))
    r <- fl_p(X[sel, , drop = FALSE], matrix(1, sum(sel), 1), g1, perms)
    data.frame(pair = paste(a, "-", b), n_a = sum(g1), n_b = sum(!g1), stat = r[["stat"]], p = r[["p"]])
  }))
  pw$p_holm <- stats::p.adjust(pw$p, "holm")
  list(wd_stat = as.numeric(wd$statistic), wd_p = as.numeric(wd$p.value), pw = pw)
}
pm_main <- sens_read("sh_type_test", "pm_type_test.csv")
pw_main <- sens_read("sh_type_test", "pm_type_pairwise.csv")
ov <- list(); pwl <- list()
for (L in L_SET) {
  X <- X_of(L)
  stopifnot(!anyNA(X))
  r <- type_tests(X)
  if (L == 6L) {
    sens_check(sens_near(c(r$wd_stat, r$wd_p), c(pm_main$value[pm_main$quantity == "W*d Typology alone, statistic"],
                                       pm_main$value[pm_main$quantity == "W*d Typology alone, p"])),
          "L = 6: overall W*d statistic and p = pm_type_test.csv")
    sens_check(identical(r$pw$pair, pw_main$pair) && sens_near(r$pw$stat, pw_main$stat) && sens_near(r$pw$p, pw_main$p) &&
            sens_near(r$pw$p_holm, pw_main$p_holm), "L = 6: 10 pairs = pm_type_pairwise.csv")
  }
  ld <- r$pw[r$pw$pair == "Levallois - Discoid", ]
  ov[[length(ov) + 1L]] <- data.frame(L = L, features = ncol(X), wd_stat = r$wd_stat, wd_p = r$wd_p,
                                      pairs_holm_sig = sum(r$pw$p_holm <= 0.05), pairs = nrow(r$pw),
                                      levdisc_p = ld$p, levdisc_p_holm = ld$p_holm,
                                      max_p_holm = max(r$pw$p_holm))
  pwl[[length(pwl) + 1L]] <- cbind(L = L, r$pw)
}
ov <- do.call(rbind, ov); pwl <- do.call(rbind, pwl)
save_result(ov, "sh_degree_overall.csv", OUT)
save_result(pwl, "sh_degree_pairwise.csv", OUT)
print(ov, row.names = FALSE, digits = 4)
print(pwl, row.names = FALSE, digits = 4)
