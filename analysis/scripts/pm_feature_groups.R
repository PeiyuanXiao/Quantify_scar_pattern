# pm_feature_groups.R -- the two versions of rarefied SP-SPHARM on the three data
# sets: the direction-only version (dir_1..dir_6, PM_DIR) against the full version
# (the 22 PM_FEATURES), and the 16 features the full version adds to the
# directions (c(PM_START, PM_SAME, PM_DIFF)). Samples and features as in the
# scripts named below, unchanged; no scaling, Euclidean distances, N_PERM
# permutations, no covariate.
#   a. experimental cores (sh_type_test.R: 58 cores, 5 types): the 10 pairs of
#      types, two-group W*d (Freedman-Lane with an intercept-only design) on the
#      direction-only version, with the permutations of sh_type_test.R; Holm
#      over the 10 pairs
#   b. Liang Bua (liangbua_sh_test.R: the Lin et al. (2024) sample, 21 cores,
#      2 groups): two-group W*d on the direction-only version
#   c. the three data sets (the experimental cores; Sandinggai, core_type, 48
#      cores, as in sdg_jamt_check.R; Liang Bua): R2 = between-group / total sum
#      of squares of the Euclidean distances (as vegan::adonis2) for the
#      direction-only version, the full version and the other 16 features, and
#      var_share_16 = sum of the column variances of the other 16 / the sum over
#      all 22. Squared Euclidean distances add over features, so
#      R2_full = (1 - var_share_16) R2_dir + var_share_16 R2_16 (checked).
# The p values and R2 are checked against the one-off check outside the
# pipeline (pm_block_check.R; its overall.csv and pairwise_exp.csv, values
# copied below as written there) and the Sandinggai R2 against
# results/sdg_jamt/sdg_jamt_tests.csv.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/SDG_core_metric.xlsx,
#         results/sandinggai_summary/sdg_cores.csv,
#         results/liangbua_vectors/lb_scars.csv, lb_cores.csv,
#         results/sdg_jamt/sdg_jamt_tests.csv (check only)
# Output: results/pm_feature_groups/pm_pairwise_dir.csv (the 10 pairs, direction-only),
#         pm_lb_dir.csv (Liang Bua W*d, direction-only), pm_r2.csv (R2 and variance shares)
# Seed  : SEED + 3600 + pair index for the permutations of each pair (as
#         sh_type_test.R); SEED_LB + 10 before the Liang Bua W*d (as
#         liangbua_sh_test.R). R2 and the variance shares use no random numbers.

source("analysis/scripts/setup.R")
OUT <- "pm_feature_groups"

FSETS <- list(dir = PM_DIR, full = PM_FEATURES, other16 = c(PM_START, PM_SAME, PM_DIFF))
stopifnot(length(FSETS$dir) == 6L, length(FSETS$full) == 22L, length(FSETS$other16) == 16L,
          setequal(c(FSETS$dir, FSETS$other16), FSETS$full), !any(FSETS$dir %in% FSETS$other16))

# R2 of a grouping from the Euclidean distances, as vegan::adonis2: SS of a set of
# cores = sum over its pairs of d^2 / number of cores; R2 = 1 - SS_within / SS_total
r2_dist <- function(X, g) {
  D2 <- as.matrix(stats::dist(X))^2
  ss <- function(idx) sum(D2[idx, idx]) / (2 * length(idx))
  sst <- ss(seq_len(nrow(X)))
  ssw <- sum(vapply(split(seq_len(nrow(X)), g), ss, 0))
  (sst - ssw) / sst
}
var_sum <- function(X) sum(apply(X, 2, stats::var))
groups_str <- function(g) paste(levels(g), table(g), collapse = ", ")

specs_all <- specimen_vectors(read_scar_orientation())

# ---- experimental cores (sample and features of sh_type_test.R) -----------------------
meta <- filter_exp(tibble::tibble(ID = names(specs_all),
                                  Typology = vapply(specs_all, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs_all[[i]]$good), TRUE)))
X_exp <- t(vapply(ids, function(i) pair_mean_features(specs_all[[i]][c("v_hat", "r_hat")]),
                  numeric(length(PM_FEATURES))))
typ <- droplevels(meta$Typology)
stopifnot(!anyNA(X_exp), !anyNA(typ), identical(colnames(X_exp), PM_FEATURES))

# a. the 10 pairs, direction-only version (the permutations of sh_type_test.R)
pairs <- utils::combn(levels(typ), 2)
pw <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
  a <- pairs[1, k]; b <- pairs[2, k]
  sel <- typ %in% c(a, b); g1 <- typ[sel] == a
  set.seed(SEED + 3600L + k); perms <- replicate(N_PERM, sample.int(sum(sel)))
  r <- fl_p(X_exp[sel, PM_DIR, drop = FALSE], matrix(1, sum(sel), 1), g1, perms)
  data.frame(pair = paste(a, "-", b), n_a = sum(g1), n_b = sum(!g1), stat = r[["stat"]], p = r[["p"]])
}))
pw$p_holm <- stats::p.adjust(pw$p, "holm")
stopifnot(nrow(pw) == 10L, !anyNA(pw))

# ---- Liang Bua, Lin et al. (2024) (sample and features of liangbua_sh_test.R) ---------
scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)
sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
tabs <- lapply(cores$core, function(cc) as.data.frame(sel[sel$core == cc, ]))
dv <- lapply(tabs, derive_scar_vectors)
stopifnot(all(vapply(dv, function(x) all(x$good) && x$n_kept == x$n_scar, TRUE)))
X_lb <- t(vapply(dv, function(x) pair_mean_features(x[c("v_hat", "r_hat")]), numeric(length(PM_FEATURES))))
stopifnot(!anyNA(X_lb), max(abs(X_lb - t(vapply(tabs, pair_mean_features, numeric(length(PM_FEATURES)))))) < 1e-12)
colnames(X_lb) <- PM_FEATURES
g_lb <- group_factor(cores$group)
stopifnot(nrow(X_lb) == 21L, nlevels(g_lb) == 2L, !anyNA(g_lb))

# b. W*d, direction-only version (the seed of liangbua_sh_test.R)
set.seed(SEED_LB + 10L); wd_lb <- WdStar::WdS.test(stats::dist(X_lb[, PM_DIR, drop = FALSE]), g_lb, nrep = N_PERM)
lb_dir <- data.frame(sample = "lin2024", n_cores = nrow(X_lb), groups = groups_str(g_lb),
                     features = sprintf("rarefied SP-SPHARM, direction-only (%d: %s..%s)",
                                        length(PM_DIR), PM_DIR[1], PM_DIR[length(PM_DIR)]),
                     test = "W*d, group",
                     statistic = as.numeric(wd_lb$statistic),
                     p = as.numeric(wd_lb$p.value),
                     permutations = N_PERM)

# ---- Sandinggai, core_type (sample and features of sdg_jamt_check.R) ------------------
MIN_N <- 3L                                   # JAMT: safe_filter_groups(min_n = 3)
cores_s <- readr::read_csv(here::here("results", "sandinggai_summary", "sdg_cores.csv"),
                           show_col_types = FALSE) %>%
  select(ID, layer, core_type, raw_material, n) %>%
  mutate(layer = as.character(layer))
s49 <- sdg_sample()
stopifnot(nrow(cores_s) == 49L, setequal(cores_s$ID, s49$ID),
          identical(cores_s$core_type, s49$core_type[match(cores_s$ID, s49$ID)]),
          identical(cores_s$raw_material, s49$raw_material[match(cores_s$ID, s49$ID)]),
          identical(cores_s$layer, as.character(s49$layer[match(cores_s$ID, s49$ID)])))
specs_s <- specs_all[cores_s$ID]
stopifnot(!any(vapply(specs_s, is.null, TRUE)),
          all(vapply(specs_s, function(s) s$n_kept == s$n_scar && all(s$good), TRUE)),
          all(vapply(specs_s, function(s) s$n_kept, 1) == cores_s$n))
g_all <- cores_s$core_type
tt <- table(g_all)
keep <- g_all %in% names(tt)[tt >= MIN_N]
g_sdg <- factor(g_all[keep], levels = intersect(SDG_TYPE_ORDER, g_all[keep]))
X_sdg <- t(vapply(specs_s, function(s) pair_mean_features(s[c("v_hat", "r_hat")]),
                  numeric(length(PM_FEATURES))))
rownames(X_sdg) <- cores_s$ID
X_sdg <- X_sdg[cores_s$ID[keep], , drop = FALSE]
stopifnot(nrow(X_sdg) == 48L, nlevels(g_sdg) == 6L, !anyNA(g_sdg), !anyNA(X_sdg),
          identical(colnames(X_sdg), PM_FEATURES),
          identical(unique(g_all[!keep]), "Bifacial_centripetal"))

# ---- c. R2 and variance shares on the three data sets ----------------------------------
r2_row <- function(dataset, grouping, X, g) {
  r2 <- vapply(FSETS, function(cols) r2_dist(X[, cols, drop = FALSE], g), 0)
  data.frame(dataset = dataset, grouping = grouping, n_groups = nlevels(g), n_cores = nrow(X),
             groups = groups_str(g),
             r2_dir = r2[["dir"]], r2_full = r2[["full"]], r2_other16 = r2[["other16"]],
             var_share_16 = var_sum(X[, FSETS$other16, drop = FALSE]) / var_sum(X))
}
r2 <- rbind(r2_row("experimental", "Typology", X_exp, typ),
            r2_row("sandinggai", "core_type", X_sdg, g_sdg),
            r2_row("liangbua", "group", X_lb, g_lb))
rownames(r2) <- NULL
stopifnot(!anyNA(r2), identical(r2$n_cores, c(58L, 48L, 21L)), identical(r2$n_groups, c(5L, 6L, 2L)),
          # the full version is the variance-weighted average of the two parts
          all(abs(r2$r2_full - ((1 - r2$var_share_16) * r2$r2_dir + r2$var_share_16 * r2$r2_other16)) < 1e-12))

# ---- checks ----------------------------------------------------------------------------
# the one-off check pm_block_check.R (outside the pipeline): p_holm_dir of pairwise_exp.csv,
# as written there, in the order of the pairs
ref_pw <- data.frame(
  pair = c("Unidirectional - Bidirectional", "Unidirectional - Levallois", "Unidirectional - Discoid",
           "Unidirectional - Multiplatform", "Bidirectional - Levallois", "Bidirectional - Discoid",
           "Bidirectional - Multiplatform", "Levallois - Discoid", "Levallois - Multiplatform",
           "Discoid - Multiplatform"),
  n_a = c(16L, 16L, 16L, 16L, 6L, 6L, 6L, 21L, 21L, 5L),
  n_b = c(6L, 21L, 5L, 10L, 21L, 5L, 10L, 5L, 10L, 10L),
  p_holm = c(0.038, 0.001, 0.001, 0.0063, 0.001, 0.0115, 0.0946, 0.0108, 0.0946, 0.048299999999999996))
stopifnot(identical(pw$pair, ref_pw$pair), identical(pw$n_a, ref_pw$n_a), identical(pw$n_b, ref_pw$n_b))
if (max(abs(pw$p_holm - ref_pw$p_holm)) > 1e-12)
  stop("pm_feature_groups.R: Holm p of the direction-only pairs differ from pm_block_check:\n",
       paste(capture.output(print(data.frame(pair = pw$pair, p_holm = pw$p_holm, ref = ref_pw$p_holm,
                                             diff = pw$p_holm - ref_pw$p_holm), digits = 17)),
             collapse = "\n"), call. = FALSE)
# overall.csv of pm_block_check.R: liangbua_lin2024, dir, wd_p
if (abs(lb_dir$p - 0.1647) > 1e-12)
  stop(sprintf("pm_feature_groups.R: Liang Bua W*d p (direction-only) %.17g, pm_block_check 0.1647", lb_dir$p),
       call. = FALSE)
# overall.csv of pm_block_check.R: permanova_R2 of dir / all / spatial and var_share of spatial,
# rows experimental, sandinggai_core_type, liangbua_lin2024
ref_r2 <- data.frame(
  dataset      = c("experimental", "sandinggai", "liangbua"),
  r2_dir       = c(0.500119599371211, 0.17371892556192925, 0.07536654135986168),
  r2_full      = c(0.4105961011187728, 0.13917521337734723, 0.04700927178132512),
  r2_other16   = c(0.31683223471725713, 0.12335693200846938, 0.03527257079932594),
  var_share_16 = c(0.48843245916846645, 0.6859083556315834, 0.7072701750933208))
stopifnot(identical(r2$dataset, ref_r2$dataset))
.vcols <- c("r2_dir", "r2_full", "r2_other16", "var_share_16")
.dev <- abs(as.matrix(r2[, .vcols]) - as.matrix(ref_r2[, .vcols]))
if (any(.dev > 1e-10))
  stop("pm_feature_groups.R: R2 or variance shares differ from pm_block_check by more than 1e-10:\n",
       paste(capture.output(print(cbind(r2[, c("dataset", .vcols)], max_dev = apply(.dev, 1, max)),
                                  digits = 17)), collapse = "\n"), call. = FALSE)
# Sandinggai, core_type: R2 of PM_dir and PM in sdg_jamt_check.R (adonis2)
sj <- readr::read_csv(here::here("results", "sdg_jamt", "sdg_jamt_tests.csv"), show_col_types = FALSE)
.sj_r2 <- function(fs) {
  v <- sj$permanova_R2[sj$features == fs & sj$factor == "core_type"]
  stopifnot(length(v) == 1L, !is.na(v))
  v
}
.sdg <- r2[r2$dataset == "sandinggai", ]
if (abs(.sdg$r2_dir - .sj_r2("PM_dir")) > 1e-10 || abs(.sdg$r2_full - .sj_r2("PM")) > 1e-10)
  stop(sprintf("pm_feature_groups.R: Sandinggai R2 %.17g / %.17g, sdg_jamt_tests.csv %.17g / %.17g",
               .sdg$r2_dir, .sdg$r2_full, .sj_r2("PM_dir"), .sj_r2("PM")), call. = FALSE)

save_result(pw, "pm_pairwise_dir.csv", OUT)
save_result(lb_dir, "pm_lb_dir.csv", OUT)
save_result(r2, "pm_r2.csv", OUT)

print(pw, digits = 4, row.names = FALSE)
cat(sprintf("  pairs with Holm p <= 0.05 (direction-only): %d of %d\n", sum(pw$p_holm <= 0.05), nrow(pw)))
print(lb_dir, digits = 4, row.names = FALSE)
print(r2, digits = 6, row.names = FALSE)
cat(sprintf(paste0("  checks passed: Holm p of the 10 pairs and Liang Bua p match pm_block_check within 1e-12 ",
                   "(max %.2g); R2 and shares within 1e-10 (max %.2g); Sandinggai R2 = sdg_jamt_tests.csv (max %.2g)\n"),
            max(abs(pw$p_holm - ref_pw$p_holm), abs(lb_dir$p - 0.1647)),
            max(.dev), max(abs(.sdg$r2_dir - .sj_r2("PM_dir")), abs(.sdg$r2_full - .sj_r2("PM")))))
