# sdg_jamt_check.R -- do the Sandinggai scar-pattern results of Xiao et al.
# (2027, JAMT; Table 2, scar-pattern block) hold with features that leave out
# the self-pairs? JAMT tested core type, raw material and layer, each in its own
# PERMANOVA model, on the ilr of the normalised power spectrum of the scar
# directions (degrees 1-6). The Sandinggai cores have 3-26 scars, so the
# self-pair share 1 / n of the power spectrum is large there.
#
# Cores: the 49 Sandinggai cores of results/sandinggai_summary/sdg_cores.csv
# with all their scars. Factors, each in its own model, with the grouping rule
# of JAMT (safe_filter_groups(min_n = 3) of its SDG_cores_statistics.R): a level
# with fewer than 3 cores is dropped, not merged.
#   core_type     Core_type_Li_merged; Bifacial_centripetal (one core) is
#                 dropped: 6 levels, 48 cores
#   raw_material  chert / sandstone, 49 cores
#   layer         3 / 4, 49 cores
# (JAMT's own samples also held the two Layer-2 cores: 50, 51 and 49 cores.)
#
# Feature sets:
#   NP_dir  the published form, as in sh_false_pos.R: the direction power
#           spectrum P_1..P_6 as log-ratios, clr = log P - mean log P (all
#           pairs of scars, self-pairs included). Its Euclidean distances equal
#           those of the ilr JAMT used.
#   PM_dir  directions only: dir_1..dir_6 of pair_mean_features(), pairs of
#           different scars
#   PM      the 22 SP-SPHARM features of pair_mean_features(), as in
#           sh_type_test.R (no preprocessing)
# Tests, Euclidean distances, N_PERM permutations, no covariate:
#   PERMANOVA  vegan::adonis2(dist(X) ~ group): R2, pseudo-F, df, p
#   W*d        WdStar::WdS.test(dist(X), group), as in sh_type_test.R
# Scar count n by core type (the 6 levels) and by layer: cores, median, range;
# Kruskal-Wallis and Welch ANOVA (on n).
#
# Input : results/sandinggai_summary/sdg_cores.csv,
#         data/raw/Scar_orientation_data.xlsx, data/raw/SDG_core_metric.xlsx
# Output: results/sdg_jamt/sdg_jamt_tests.csv (feature set x factor),
#         sdg_jamt_scar_counts.csv (per level, and all cores of the factor),
#         sdg_jamt_scar_count_tests.csv (Kruskal-Wallis and Welch p per factor)
# Seed  : SEED_J = SEED + 2400000; before each test SEED_J + 100 x factor index
#         + 10 (W*d) or + 20 (PERMANOVA), the same for every feature set, so
#         the three feature sets share the permutations. The seeds are those of
#         the one-off check, outside the pipeline, that reproduced JAMT's
#         Table 2; the core-type R2 values checked below come from it.

source("analysis/scripts/setup.R")
OUT <- "sdg_jamt"
SEED_J <- SEED + 2400000L
MIN_N <- 3L                                   # JAMT: safe_filter_groups(min_n = 3)
FACTORS <- c("core_type", "raw_material", "layer")
FACTOR_LEVELS <- list(core_type = SDG_TYPE_ORDER, raw_material = c("chert", "sandstone"),
                      layer = c("3", "4"))

# ---- cores and scars -------------------------------------------------------------------
cores <- readr::read_csv(here::here("results", "sandinggai_summary", "sdg_cores.csv"),
                         show_col_types = FALSE) %>%
  select(ID, layer, core_type, raw_material, n) %>%
  mutate(layer = as.character(layer))
s49 <- sdg_sample()
stopifnot(nrow(cores) == 49L, setequal(cores$ID, s49$ID),
          identical(cores$core_type, s49$core_type[match(cores$ID, s49$ID)]),
          identical(cores$raw_material, s49$raw_material[match(cores$ID, s49$ID)]),
          identical(cores$layer, as.character(s49$layer[match(cores$ID, s49$ID)])))

specs <- specimen_vectors(read_scar_orientation())[cores$ID]
stopifnot(!any(vapply(specs, is.null, TRUE)),
          all(vapply(specs, function(s) s$n_kept == s$n_scar && all(s$good), TRUE)),
          all(vapply(specs, function(s) s$n_kept, 1) == cores$n))

# ---- one sample per factor (JAMT's rule) -----------------------------------------------
sample_of <- function(f) {
  g <- cores[[f]]
  tt <- table(g)
  keep <- g %in% names(tt)[tt >= MIN_N]
  list(ID = cores$ID[keep], n = cores$n[keep],
       group = factor(g[keep], levels = intersect(FACTOR_LEVELS[[f]], g[keep])))
}
SAMPLES <- setNames(lapply(FACTORS, sample_of), FACTORS)
stopifnot(identical(vapply(SAMPLES, function(s) length(s$ID), 1L),
                    c(core_type = 48L, raw_material = 49L, layer = 49L)),
          identical(vapply(SAMPLES, function(s) nlevels(s$group), 1L),
                    c(core_type = 6L, raw_material = 2L, layer = 2L)),
          !any(vapply(SAMPLES, function(s) anyNA(s$group), TRUE)),
          identical(unique(cores$core_type[!cores$ID %in% SAMPLES$core_type$ID]), "Bifacial_centripetal"))

# ---- features --------------------------------------------------------------------------
Pw <- power_rows(sh_coef_list(lapply(specs, `[[`, "v_hat"), SH_WEIGHT))
stopifnot(all(Pw > 0))
NP <- log(Pw) - rowMeans(log(Pw))
PM <- t(vapply(specs, function(s) pair_mean_features(s[c("v_hat", "r_hat")]),
               numeric(length(PM_FEATURES))))
rownames(NP) <- rownames(PM) <- cores$ID
stopifnot(!anyNA(NP), !anyNA(PM), identical(colnames(PM), PM_FEATURES))
FEAT <- list(NP_dir = NP, PM_dir = PM[, PM_DIR, drop = FALSE], PM = PM)

# ---- PERMANOVA and W*d -----------------------------------------------------------------
rows <- list()
for (fi in seq_along(FACTORS)) {
  s <- SAMPLES[[FACTORS[fi]]]
  for (fs in names(FEAT)) {
    d <- stats::dist(FEAT[[fs]][s$ID, , drop = FALSE])
    set.seed(SEED_J + 100L * fi + 10L)
    w <- WdStar::WdS.test(d, s$group, nrep = N_PERM)
    set.seed(SEED_J + 100L * fi + 20L)
    a <- vegan::adonis2(d ~ group, data = data.frame(group = s$group), permutations = N_PERM)
    rows[[length(rows) + 1L]] <- data.frame(
      features = fs, factor = FACTORS[fi], n_cores = length(s$ID), df = as.integer(a$Df[1]),
      permanova_R2 = a$R2[1], permanova_F = a$F[1], permanova_p = a[["Pr(>F)"]][1],
      wd_stat = unname(w$statistic), wd_p = unname(w$p.value))
  }
}
tests <- do.call(rbind, rows)
r2_type <- function(fs) tests$permanova_R2[tests$features == fs & tests$factor == "core_type"]
stopifnot(nrow(tests) == 9L, !anyNA(tests),
          all(tests$n_cores[tests$factor == "core_type"] == 48L),
          all(tests$n_cores[tests$factor != "core_type"] == 49L),
          identical(tests$df, rep(c(5L, 1L, 1L), each = 3L)),
          abs(r2_type("NP_dir") - 0.175) < 0.002,      # the one-off check: 0.1753
          abs(r2_type("PM") - 0.139) < 0.002)          # the one-off check: 0.1392
save_result(tests, "sdg_jamt_tests.csv", OUT)

# ---- scar count by group ---------------------------------------------------------------
count_rows <- function(f) {
  s <- SAMPLES[[f]]
  one <- function(level, x) data.frame(factor = f, level = level, n_cores = length(x),
                                       scars_median = stats::median(x), scars_min = min(x),
                                       scars_max = max(x))
  rbind(do.call(rbind, lapply(levels(s$group), function(l) one(l, s$n[s$group == l]))),
        one("all", s$n))
}
counts <- rbind(count_rows("core_type"), count_rows("layer"))
count_tests <- do.call(rbind, lapply(c("core_type", "layer"), function(f) {
  s <- SAMPLES[[f]]
  kw <- stats::kruskal.test(s$n, s$group)
  w <- stats::oneway.test(n ~ group, data = data.frame(n = s$n, group = s$group), var.equal = FALSE)
  data.frame(factor = f, levels = nlevels(s$group), n_cores = length(s$n),
             kw_stat = unname(kw$statistic), kw_df = unname(kw$parameter), kw_p = kw$p.value,
             welch_F = unname(w$statistic), welch_df1 = unname(w$parameter[1]),
             welch_df2 = unname(w$parameter[2]), welch_p = w$p.value)
}))
stopifnot(sum(counts$n_cores[counts$factor == "core_type" & counts$level != "all"]) == 48L,
          sum(counts$n_cores[counts$factor == "layer" & counts$level != "all"]) == 49L,
          !anyNA(counts), !anyNA(count_tests))
save_result(counts, "sdg_jamt_scar_counts.csv", OUT)
save_result(count_tests, "sdg_jamt_scar_count_tests.csv", OUT)

print(tests, digits = 4, row.names = FALSE)
print(counts, row.names = FALSE)
print(count_tests, digits = 4, row.names = FALSE)
