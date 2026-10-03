# liang_bua/R/04_bispectrum.R
# -----------------------------------------------------------------------------
# The direction bispectrum of the 21 Liang Bua cores: what it detects on a
# single core, and whether it separates the two hominin groups beyond what the
# scar count and SPI, ER and IR already read.
#
# FEATURES. Exactly those of R/null_model/33 and 35: the 28 non-zero triples to
# l = 6 of the closed-form vMF density of the unit removal directions (h = 0.35,
# kappa = 50 resampling factor), unit mass, NOT normalised to unit power
# (core_features() of R/null_model/bispec_common.R, weights from the fits).
#
# SINGLE CORE (as stage 33). Mahalanobis D^2 about the mean and covariance of
# 5000 random cores of the same scar count (results/null_model/
# bispec_null_fits.rds); detected when D^2 exceeds the 97.5th percentile of
# those random cores. Set beside the parameter verdict of 03 (organised = SPI
# above, ER above or IR below its interval): both / bispectrum only /
# parameters only / neither.
#
# GROUPS (as stage 35). Each feature standardised by the random mean and SD of
# the own scar count of the core, then sign(z) log(1 + |z|); Euclidean distance.
#   W*d, the two groups, no covariates                      (WdStar)
#   W*d after n + SPI + ER + IR, Freedman-Lane          primary partial test
#   partial dbRDA, Group | n + SPI + ER + IR            check
#   betadisper on the covariate residuals                   spread check
# Covariates are raw values, as in stage 35. N_PERM permutations, seed SEED_LB +
# 10 for every test. Run on the three samples of LB_SENSITIVITY.
#
# Also: D^2 percentile between groups (Welch t), and every feature between
# groups (Welch t, Holm) -- exploratory, to say which triples carry a
# difference if one exists.
#
# Output: liang_bua/results/lb_bispectrum_cores.csv    per core, primary sample
#         liang_bua/results/lb_bispectrum_features.csv the 28 signed-log z per core
#         liang_bua/results/lb_bispectrum_classes.csv  per group
#         liang_bua/results/lb_bispectrum_tests.csv    every sample x test
#         liang_bua/results/lb_bispectrum_by_feature.csv
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))
suppressPackageStartupMessages(library(vegan))

SEED_T <- SEED_LB + 10L
CLASSES <- c("both", "bispectrum only", "parameters only", "neither")

fits <- readRDS(NULL_DIR("bispec_null_fits.rds"))
stopifnot(identical(fits$features, FEATURES))
WEIGHT <- fits$weight

scars <- read_lb_scars()
cores <- readr::read_csv(LB_RES("lb_cores.csv"), show_col_types = FALSE)

bispec_of <- function(sample) {
  sel <- lb_select(scars, sample$cutoff, sample$polyline)
  out <- lapply(cores$core, function(cc) {
    U <- lb_vhat(sel[sel$core == cc, ])
    n <- nrow(U)
    f <- fits$fits[[as.character(n)]]
    if (is.null(f)) stop("scar count outside 3..60: ", cc)
    x  <- core_features(U, WEIGHT)
    d2 <- mahal2(x, f)
    z  <- (x[1, ] - f$mean) / f$sd
    fb <- par_fabric(U)
    list(row = tibble::tibble(core = cc, n = n, D2 = d2, bound = f$bound,
                              pct = 100 * mean(f$d2_null < d2), detected = d2 > f$bound,
                              SPI = fb[["SPI"]], ER = fb[["ER"]], IR = fb[["IR"]]),
         slog = sign(z) * log1p(abs(z)))
  })
  tab <- dplyr::bind_rows(lapply(out, `[[`, "row"))
  X <- do.call(rbind, lapply(out, `[[`, "slog"))
  colnames(X) <- FEATURES; rownames(X) <- tab$core
  tab$group <- cores$group[match(tab$core, cores$core)]
  list(tab = tab, X = X)
}

group_tests <- function(b, sample_name) {
  dat <- data.frame(group = group_factor(b$tab$group), n_scar = as.numeric(b$tab$n),
                    SPI = b$tab$SPI, ER = b$tab$ER, IR = b$tab$IR)
  X <- b$X
  COVS <- c("n_scar", "SPI", "ER", "IR")
  set.seed(SEED_T); wd_raw <- WdStar::WdS.test(stats::dist(X), dat$group, nrep = N_PERM)
  R_res <- stats::lm.fit(cbind(1, as.matrix(dat[, COVS])), X)$residuals
  HQ <- qr(cbind(1, as.matrix(dat[, COVS])))
  wd_obs <- WdStar::WdS(stats::dist(R_res), dat$group)
  set.seed(SEED_T)
  wd_perm <- vapply(seq_len(N_PERM), function(i)
    WdStar::WdS(stats::dist(qr.resid(HQ, R_res[sample.int(nrow(R_res)), , drop = FALSE])),
                dat$group), 1)
  wd_fl_p <- (1 + sum(wd_perm >= wd_obs)) / (N_PERM + 1)
  m_part <- dbrda(X ~ group + Condition(n_scar + SPI + ER + IR), data = dat,
                  distance = "euclidean")
  m_grp  <- dbrda(X ~ group, data = dat, distance = "euclidean")
  set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
  set.seed(SEED_T); a_grp  <- anova(m_grp,  permutations = N_PERM)
  set.seed(SEED_T); bd <- permutest(betadisper(stats::dist(R_res), dat$group),
                                    permutations = N_PERM)
  m_n <- dbrda(X ~ n_scar, data = dat, distance = "euclidean")
  set.seed(SEED_T); a_n <- anova(m_n, permutations = N_PERM)
  tot <- m_part$tot.chi
  tw <- stats::t.test(b$tab$pct[dat$group == GROUP_ORDER[1]],
                      b$tab$pct[dat$group == GROUP_ORDER[2]])
  tibble::tibble(
    sample = sample_name,
    test = c("W*d, group alone", "W*d, group | n + SPI + ER + IR (Freedman-Lane)",
             "dbRDA, group alone", "dbRDA, group | n + SPI + ER + IR",
             "dbRDA, scar count alone",
             "betadisper on covariate residuals",
             "D2 percentile, Welch t"),
    statistic = c(unname(wd_raw$statistic), wd_obs, a_grp$F[1], a_part$F[1], a_n$F[1],
                  bd$tab$F[1], unname(tw$statistic)),
    p = c(as.numeric(wd_raw$p.value), wd_fl_p, a_grp$`Pr(>F)`[1], a_part$`Pr(>F)`[1],
          a_n$`Pr(>F)`[1], bd$tab$`Pr(>F)`[1], tw$p.value),
    share_of_inertia = c(NA, NA, m_grp$CCA$tot.chi / tot, m_part$CCA$tot.chi / tot,
                         m_n$CCA$tot.chi / tot, NA, NA),
    covariates_share = c(NA, NA, NA, m_part$pCCA$tot.chi / tot, NA, NA, NA))
}

# --- every sample ------------------------------------------------------------------------
bs    <- lapply(LB_SENSITIVITY, bispec_of)
tests <- dplyr::bind_rows(lapply(names(bs), function(s) group_tests(bs[[s]], s)))

# --- the primary sample, per core and per group ---------------------------------------------
b <- bs$lin2024
par <- readr::read_csv(LB_RES("lb_parameters.csv"), show_col_types = FALSE)
stopifnot(all(par$n[match(b$tab$core, par$core)] == b$tab$n))
tab <- b$tab %>%
  left_join(par %>% select(core, SPI_verdict, ER_verdict, IR_verdict, organised),
            by = "core") %>%
  mutate(class = dplyr::case_when(
    detected & organised  ~ CLASSES[1],
    detected & !organised ~ CLASSES[2],
    !detected & organised ~ CLASSES[3],
    TRUE                  ~ CLASSES[4])) %>%
  left_join(cores %>% select(core, ID, Object_ID, Context, delaTorre2011, Platform_n),
            by = "core")

classes <- tab %>%
  mutate(group = group_factor(group)) %>%
  group_by(group) %>%
  summarise(cores = dplyr::n(), bispectrum_detected = sum(detected),
            parameters_detected = sum(organised),
            both = sum(class == CLASSES[1]), bispectrum_only = sum(class == CLASSES[2]),
            parameters_only = sum(class == CLASSES[3]), neither = sum(class == CLASSES[4]),
            pct_median = stats::median(pct), .groups = "drop") %>%
  mutate(group = as.character(group))
classes <- dplyr::bind_rows(classes, classes %>% select(-group, -pct_median) %>%
  summarise(dplyr::across(dplyr::everything(), sum)) %>%
  mutate(group = "All", pct_median = stats::median(tab$pct), .before = 1))

# every feature, H. floresiensis against H. sapiens (exploratory)
gx <- b$tab$group
by_feat <- dplyr::bind_rows(lapply(FEATURES, function(f) {
  x <- b$X[gx == GROUP_ORDER[1], f]; y <- b$X[gx == GROUP_ORDER[2], f]
  tt <- stats::t.test(x, y)
  tibble::tibble(feature = f, mean_Hf = mean(x), mean_Hs = mean(y),
                 t = unname(tt$statistic), p = tt$p.value)
})) %>% mutate(p_holm = stats::p.adjust(p, "holm")) %>% arrange(p)

lb_write(tab, "lb_bispectrum_cores.csv")
lb_write(dplyr::bind_cols(tibble::tibble(core = rownames(b$X), group = gx),
                          tibble::as_tibble(b$X)), "lb_bispectrum_features.csv")
lb_write(classes, "lb_bispectrum_classes.csv")
lb_write(tests, "lb_bispectrum_tests.csv")
lb_write(by_feat, "lb_bispectrum_by_feature.csv")

cat("\n=== 04  bispectrum, Liang Bua ===\n")
print(as.data.frame(classes), row.names = FALSE)
cat("\n  per core:\n")
print(as.data.frame(tab %>% arrange(group, desc(pct)) %>%
  transmute(core, group, n, D2, bound, pct, detected, SPI_verdict, ER_verdict,
            IR_verdict, class)), row.names = FALSE, digits = 3)
cat("\n  group tests:\n")
print(as.data.frame(tests), row.names = FALSE, digits = 3)
cat("\n  features, smallest p first (Welch, Holm over 28):\n")
print(as.data.frame(head(by_feat, 6)), row.names = FALSE, digits = 3)
