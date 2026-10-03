# shuidonggou12/R/05_bispectrum.R
# -----------------------------------------------------------------------------
# The direction bispectrum of the SDG12 cores: what it detects on a single core
# beyond SPI, ER and IR, and whether it separates dolomite from chert.
#
# SETS. Every scar of the core, and the body scars alone (the shaping of the
# core, the part Cao et al. compare between materials). Platform scars are flat
# by construction and the sphere is not their null (03), and every microblade
# set is organised on SPI, ER and IR already (03), so neither is read here.
#
# FEATURES. Exactly those of R/null_model/33 and 35: the 28 non-zero triples to
# l = 6 of the closed-form vMF density of the unit removal directions (h = 0.35,
# kappa = 50 resampling factor), unit mass, NOT normalised to unit power
# (core_features() of R/null_model/bispec_common.R, weights from the fits).
#
# SINGLE CORE (as stage 33). Mahalanobis D^2 about the mean and covariance of
# 5000 random cores of the same scar count (results/null_model/
# bispec_null_fits.rds); detected when D^2 exceeds the 97.5th percentile of
# those random cores. The main project's baseline stops at n = 60; L5-8521
# carries 62 scars, so the baseline is extended here for every count past 60
# that occurs, with the chain of stages 31-32 (5000 random cores, seed
# SEED_S12 + 3100 + n; cached in sdg12_bispec_null_ext.rds). Set beside the
# SPI / ER / IR verdict of 03: both / bispectrum only / parameters only /
# neither.
#
# MATERIALS (as stage 35). Each feature standardised by the random mean and SD
# of the core's own scar count, then sign(z) log(1 + |z|); Euclidean distance.
#   W*d, dolomite vs chert, no covariates                     (WdStar)
#   W*d after n + SPI + ER + IR, Freedman-Lane            primary partial test
#   every scar only: W*d after n + SPI + ER + IR + the shares of platform
#     and microblade scars (the core's composition), Freedman-Lane    check
#   partial dbRDA, material | n + SPI + ER + IR            check
#   betadisper on the covariate residuals                     spread check
# N_PERM permutations, seed SEED_S12 + 10 for every test.
#
# Output: shuidonggou12/results/sdg12_bispectrum_cores.csv    per core x set
#         shuidonggou12/results/sdg12_bispectrum_classes.csv  per material x set
#         shuidonggou12/results/sdg12_bispectrum_tests.csv
#         shuidonggou12/results/sdg12_bispectrum_features.csv the signed-log z
#         shuidonggou12/results/sdg12_bispec_null_ext.rds
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))
suppressPackageStartupMessages(library(vegan))

SEED_T  <- SEED_S12 + 10L
CLASSES <- c("both", "bispectrum only", "parameters only", "neither")
SETS    <- list(all = c("p", "f", "b"), body = "b")

fits <- readRDS(NULL_DIR("bispec_null_fits.rds"))
stopifnot(identical(fits$features, FEATURES))
WEIGHT <- fits$weight

scars <- read_s12_scars()
cores <- read_s12_cores() %>% filter(has_vectors)
par   <- readr::read_csv(S12_RES("sdg12_parameters.csv"), show_col_types = FALSE)

# --- the baseline past n = 60 ---------------------------------------------------------------
need <- sort(unique(unlist(lapply(SETS, function(s)
  vapply(split(scars, scars$core), function(g) sum(g$class %in% s), 1L)))))
need <- need[need > max(as.integer(names(fits$fits)))]
EXT <- S12_RES("sdg12_bispec_null_ext.rds")
ext <- if (file.exists(EXT)) readRDS(EXT) else list()
for (n in need) {
  key <- as.character(n)
  if (!is.null(ext[[key]])) next
  set.seed(SEED_S12 + 3100L + n)
  X <- bispec_rows(analytic_cilm(rand_units(n, N_REP), n, WEIGHT))
  f <- null_fit(X); d2 <- mahal2(X, f)
  f$bound <- unname(stats::quantile(d2, 0.975)); f$d2_null <- d2
  ext[[key]] <- f[c("mean", "sd", "vec", "val", "rank", "bound", "d2_null")]
  cat(sprintf("  bispectrum baseline extended to n = %d (bound %.1f)\n", n, f$bound))
}
if (length(need)) saveRDS(ext, EXT)
fit_of <- function(n) {
  f <- fits$fits[[as.character(n)]]
  if (is.null(f)) f <- ext[[as.character(n)]]
  if (is.null(f)) stop("no bispectrum baseline for n = ", n)
  f
}

# --- per core ------------------------------------------------------------------------------
bispec_set <- function(s) {
  out <- lapply(cores$core, function(cc) {
    g <- scars[scars$core == cc & scars$class %in% SETS[[s]], , drop = FALSE]
    n <- nrow(g)
    if (n < 3L) return(NULL)
    U <- unit_dirs(g)
    f <- fit_of(n)
    x <- core_features(U, WEIGHT)
    d2 <- mahal2(x, f)
    z  <- (x[1, ] - f$mean) / f$sd
    list(row = tibble::tibble(core = cc, set = s, n = n, D2 = d2, bound = f$bound,
                              pct = 100 * mean(f$d2_null < d2), detected = d2 > f$bound),
         slog = sign(z) * log1p(abs(z)))
  })
  out <- Filter(Negate(is.null), out)
  tab <- dplyr::bind_rows(lapply(out, `[[`, "row"))
  X <- do.call(rbind, lapply(out, `[[`, "slog"))
  colnames(X) <- FEATURES; rownames(X) <- tab$core
  list(tab = tab, X = X)
}
bs <- lapply(stats::setNames(names(SETS), names(SETS)), bispec_set)

tab <- dplyr::bind_rows(lapply(bs, `[[`, "tab")) %>%
  left_join(par %>% select(core, set, material, SPI, ER, IR, SPI_verdict, ER_verdict,
                           IR_verdict, organised_sphere), by = c("core", "set")) %>%
  left_join(cores %>% select(core, n_all, n_platform, n_microblade, n_body), by = "core") %>%
  mutate(class = dplyr::case_when(
    detected & organised_sphere  ~ CLASSES[1],
    detected & !organised_sphere ~ CLASSES[2],
    !detected & organised_sphere ~ CLASSES[3],
    TRUE                         ~ CLASSES[4]))

classes <- tab %>% mutate(material = ifelse(is.na(material), "other", material)) %>%
  group_by(set, material) %>%
  summarise(cores = dplyr::n(), bispectrum_detected = sum(detected),
            parameters_detected = sum(organised_sphere),
            both = sum(class == CLASSES[1]), bispectrum_only = sum(class == CLASSES[2]),
            parameters_only = sum(class == CLASSES[3]), neither = sum(class == CLASSES[4]),
            pct_median = stats::median(pct), .groups = "drop")
classes <- dplyr::bind_rows(classes, tab %>% group_by(set) %>%
  summarise(cores = dplyr::n(), bispectrum_detected = sum(detected),
            parameters_detected = sum(organised_sphere),
            both = sum(class == CLASSES[1]), bispectrum_only = sum(class == CLASSES[2]),
            parameters_only = sum(class == CLASSES[3]), neither = sum(class == CLASSES[4]),
            pct_median = stats::median(pct), .groups = "drop") %>%
  mutate(material = "all cores", .after = 1))

# --- dolomite against chert -----------------------------------------------------------------------
fl_wd <- function(X, grp, C) {
  HQ <- qr(cbind(1, C))
  R  <- qr.resid(HQ, X)
  obs <- WdStar::WdS(stats::dist(R), grp)
  set.seed(SEED_T)
  perm <- vapply(seq_len(N_PERM), function(i)
    WdStar::WdS(stats::dist(qr.resid(HQ, R[sample.int(nrow(R)), , drop = FALSE])), grp), 1)
  list(stat = obs, p = (1 + sum(perm >= obs)) / (N_PERM + 1), resid = R)
}
group_tests <- function(s) {
  b <- bs[[s]]
  t <- tab[tab$set == s, ][match(rownames(b$X), tab$core[tab$set == s]), ]
  keep <- !is.na(t$material)
  X <- b$X[keep, , drop = FALSE]; t <- t[keep, ]
  dat <- data.frame(material = mat_factor(t$material), n_scar = as.numeric(t$n),
                    SPI = t$SPI, ER = t$ER, IR = t$IR,
                    share_platform = t$n_platform / t$n_all,
                    share_microblade = t$n_microblade / t$n_all)
  COVS <- c("n_scar", "SPI", "ER", "IR")
  set.seed(SEED_T); wd_raw <- WdStar::WdS.test(stats::dist(X), dat$material, nrep = N_PERM)
  fl <- fl_wd(X, dat$material, as.matrix(dat[, COVS]))
  rows <- tibble::tibble(set = s, cores = nrow(X),
                         test = c("W*d, material alone",
                                  "W*d, material | n + SPI + ER + IR (Freedman-Lane)"),
                         statistic = c(unname(wd_raw$statistic), fl$stat),
                         p = c(as.numeric(wd_raw$p.value), fl$p))
  if (s == "all") {
    fl2 <- fl_wd(X, dat$material, as.matrix(dat[, c(COVS, "share_platform", "share_microblade")]))
    rows <- dplyr::bind_rows(rows, tibble::tibble(set = s, cores = nrow(X),
      test = "W*d, material | n + SPI + ER + IR + composition (Freedman-Lane)",
      statistic = fl2$stat, p = fl2$p))
  }
  m_part <- dbrda(X ~ material + Condition(n_scar + SPI + ER + IR), data = dat,
                  distance = "euclidean")
  set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
  set.seed(SEED_T); bd <- permutest(betadisper(stats::dist(fl$resid), dat$material),
                                    permutations = N_PERM)
  tw <- stats::t.test(t$pct[dat$material == "dolomite"], t$pct[dat$material == "chert"])
  dplyr::bind_rows(rows, tibble::tibble(set = s, cores = nrow(X),
    test = c("dbRDA, material | n + SPI + ER + IR", "betadisper on covariate residuals",
             "D2 percentile, Welch t"),
    statistic = c(a_part$F[1], bd$tab$F[1], unname(tw$statistic)),
    p = c(a_part$`Pr(>F)`[1], bd$tab$`Pr(>F)`[1], tw$p.value),
    share_of_inertia = c(m_part$CCA$tot.chi / m_part$tot.chi, NA, NA)))
}
tests <- dplyr::bind_rows(lapply(names(SETS), group_tests))

feat <- dplyr::bind_rows(lapply(names(bs), function(s)
  dplyr::bind_cols(tibble::tibble(core = rownames(bs[[s]]$X), set = s),
                   tibble::as_tibble(bs[[s]]$X))))

s12_write(tab, "sdg12_bispectrum_cores.csv")
s12_write(classes, "sdg12_bispectrum_classes.csv")
s12_write(tests, "sdg12_bispectrum_tests.csv")
s12_write(feat, "sdg12_bispectrum_features.csv")

cat("\n=== 05  bispectrum, SDG12 ===\n")
print(as.data.frame(classes), row.names = FALSE)
cat("\n  body scars, per core:\n")
print(as.data.frame(tab %>% filter(set == "body") %>% arrange(desc(pct)) %>%
  transmute(core, material, n, D2, bound, pct, detected, SPI_verdict, ER_verdict,
            IR_verdict, class)), row.names = FALSE, digits = 3)
cat("\n  material tests:\n")
print(as.data.frame(tests), row.names = FALSE, digits = 3)
