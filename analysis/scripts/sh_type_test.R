# sh_type_test.R -- do the five EXP core types differ in the SP-SPHARM features
# (22: dir_1..dir_6, start_2..start_6, same_1..same_6, diff_2..diff_6;
# R/pair_mean.R)? On the 58 EXP cores, Euclidean distances, N_PERM
# permutations, no covariate (the expectation of every feature does not depend
# on the scar count).
#   overall: W*d of the types (WdStar::WdS.test)
#   pairwise: the 10 pairs of types, two-group W*d (Freedman-Lane with an
#     intercept-only design), Holm over the 10 pairs
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/sh_type_test/pm_type_test.csv, pm_type_pairwise.csv
# Seed  : SEED + 3500 before the overall test; SEED + 3600 + pair index for the
#         permutations of each pair

source("analysis/scripts/setup.R")
OUT <- "sh_type_test"
SEED_T <- SEED + 3500L

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)))
X <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
              numeric(length(PM_FEATURES))))
typ <- droplevels(meta$Typology)
stopifnot(!anyNA(X), !anyNA(typ))

# ---- overall -------------------------------------------------------------------------
set.seed(SEED_T); wd_type <- WdStar::WdS.test(stats::dist(X), typ, nrep = N_PERM)
tab <- data.frame(features = sprintf("all %d (%s..%s, %s..%s, %s..%s, %s..%s)", length(PM_FEATURES),
                                     PM_DIR[1], PM_DIR[6], PM_START[1], PM_START[5],
                                     PM_SAME[1], PM_SAME[6], PM_DIFF[1], PM_DIFF[5]),
                  quantity = c("W*d Typology alone, statistic", "W*d Typology alone, p"),
                  value = c(as.numeric(wd_type$statistic), as.numeric(wd_type$p.value)))
save_result(tab, "pm_type_test.csv", OUT)

# ---- pairwise ----------------------------------------------------------------------
pairs <- utils::combn(levels(typ), 2)
pw <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
  a <- pairs[1, k]; b <- pairs[2, k]
  sel <- typ %in% c(a, b); g1 <- typ[sel] == a
  set.seed(SEED + 3600L + k); perms <- replicate(N_PERM, sample.int(sum(sel)))
  r <- fl_p(X[sel, , drop = FALSE], matrix(1, sum(sel), 1), g1, perms)
  data.frame(pair = paste(a, "-", b), n_a = sum(g1), n_b = sum(!g1), stat = r[["stat"]], p = r[["p"]])
}))
pw$p_holm <- stats::p.adjust(pw$p, "holm")
stopifnot(nrow(pw) == 10L)
save_result(pw, "pm_type_pairwise.csv", OUT)

print(tab, digits = 4, row.names = FALSE)
print(pw, digits = 4, row.names = FALSE)
cat(sprintf("  pairs with Holm p <= 0.05: %d of %d\n", sum(pw$p_holm <= 0.05), nrow(pw)))