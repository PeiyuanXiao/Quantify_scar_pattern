# shuidonggou12/R/06_reduction.R
# -----------------------------------------------------------------------------
# Does the scar pattern change with reduction, as Cao et al.'s reading of the
# core shapes says it does?
#
# THE PAPER. PC1 of the core shapes rises with log SDI and falls with
# log(cortex% + 1) on dolomite cores (adjusted R2 0.34) and not on chert cores;
# read as: microblades are taken from one narrow face, the core is reduced from
# that side and ends conical or semi-conical (Cao et al.: 1523, 1525). The
# shape data are not shared, but the reading makes a prediction about the
# scars that can be checked on them: on dolomite cores, the working face should
# extend further round the platform the more reduced the core is; on chert
# cores, not.
#
# THE WORKING FACE. Per core with a usable platform frame and at least 3
# microblades of the platform (00: three_start_values()): span3 = the mean
# angular span (deg) of every 3 microblade starts about the platform centre in
# the platform plane, 0 = all at one point, up to 240 = evenly round it;
# Rstart3 = the mean length of their mean unit radius (1 = one point). Both are
# three-start values: within a core they do not move with the number of starts
# they are read from, while the span of every start does (checked below by
# cutting the larger faces down to 3-8 starts). Across cores span3 still rises
# with the number of microblades, because a wider face carries more of them.
#
# REDUCTION. The paper's two measures: log SDI and log(cortex% + 1); and log
# volume. SDI counts the microblades among its scars, which is why span3, not
# the raw span, is the reading.
#
# TESTS, per material, the paper's form: span3 ~ log SDI + log(cortex% + 1)
# (lm; F test, standardised coefficients), and Spearman's rho of span3 with
# each measure; the same with the 0% cortex cores left out as a check, and the
# cortex-free cores against the rest (Welch). The prediction is stated in
# advance; every other reading against reduction (the other per-core readings
# of 03 and 04) is exploratory, with Holm's correction over that family. The
# one exploratory result that survives Holm (platform CPI against cortex on
# dolomite cores) is checked against the platform scar count.
#
# Output: shuidonggou12/results/sdg12_working_face.csv        per core
#         shuidonggou12/results/sdg12_reduction_tests.csv     span3 / Rstart3
#         shuidonggou12/results/sdg12_working_face_cortex.csv
#         shuidonggou12/results/sdg12_span_subsample_check.csv
#         shuidonggou12/results/sdg12_reduction_explore.csv
#         shuidonggou12/results/sdg12_cpi_check.csv
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))

scars <- read_s12_scars()
cores <- read_s12_cores() %>% filter(has_vectors)
par   <- readr::read_csv(S12_RES("sdg12_parameters.csv"), show_col_types = FALSE)
pc    <- readr::read_csv(S12_RES("sdg12_platform_cores.csv"), show_col_types = FALSE)

wf <- dplyr::bind_rows(lapply(cores$core, function(cc) {
  g  <- scars[scars$core == cc, ]
  fr <- platform_frame(g)
  if (is.null(fr) || !fr$usable) return(NULL)
  f <- g[g$class == "f", , drop = FALSE]
  if (!nrow(f)) return(NULL)
  ff <- f[signed_plunge(unit_dirs(f), fr$normal) < 0, , drop = FALSE]
  if (!nrow(ff)) return(NULL)
  r  <- sweep(pts_start(ff), 2, fr$centre)
  th <- atan2(as.vector(r %*% fr$e2), as.vector(r %*% fr$e1))
  tv <- three_start_values(th)
  tibble::tibble(core = cc, n_microblade_platform = nrow(ff),
                 span_all = if (nrow(ff) >= 2L) span_of(th) else NA_real_,
                 span3 = tv[["span3"]], Rstart3 = tv[["Rstart3"]])
})) %>%
  left_join(cores %>% select(core, material, SDI, cortex_pct, volume, surface, n_all), by = "core") %>%
  mutate(log_SDI = log(SDI), log_cortex = log(cortex_pct + 1), log_volume = log(volume))

# --- the prediction ---------------------------------------------------------------------------
sp <- function(x, y) { k <- stats::cor.test(x, y, method = "spearman", exact = FALSE)
  c(rho = unname(k$estimate), p = k$p.value) }
pred_rows <- list()
for (m in MAT_ORDER) for (v in c("span3", "Rstart3")) for (sub in c("all", "cortex > 0")) {
  d <- wf %>% filter(material == m, !is.na(.data[[v]]))
  if (sub == "cortex > 0") d <- d %>% filter(cortex_pct > 0)
  y <- as.numeric(scale(d[[v]]))
  fit <- stats::lm(y ~ scale(log_SDI) + scale(log_cortex), data = d)
  sm <- summary(fit); fs <- sm$fstatistic
  cf <- stats::coef(sm)
  a1 <- sp(d[[v]], d$log_SDI); a2 <- sp(d[[v]], d$log_cortex); a3 <- sp(d[[v]], d$log_volume)
  pred_rows[[length(pred_rows) + 1L]] <- tibble::tibble(
    material = m, reading = v, cores = sub, n = nrow(d),
    lm_F = unname(fs[1]), lm_df1 = unname(fs[2]), lm_df2 = unname(fs[3]),
    lm_p = stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE), adj_R2 = sm$adj.r.squared,
    beta_log_SDI = cf[2, 1], p_log_SDI = cf[2, 4],
    beta_log_cortex = cf[3, 1], p_log_cortex = cf[3, 4],
    rho_log_SDI = a1[["rho"]], p_rho_log_SDI = a1[["p"]],
    rho_log_cortex = a2[["rho"]], p_rho_log_cortex = a2[["p"]],
    rho_log_volume = a3[["rho"]], p_rho_log_volume = a3[["p"]])
}
pred <- dplyr::bind_rows(pred_rows)

# cortex-free against cortex-bearing cores, per material (Welch)
cx <- dplyr::bind_rows(lapply(MAT_ORDER, function(m) {
  d <- wf %>% filter(material == m, !is.na(span3))
  tt <- stats::t.test(d$span3[d$cortex_pct == 0], d$span3[d$cortex_pct > 0])
  tibble::tibble(material = m, cores_no_cortex = sum(d$cortex_pct == 0),
                 cores_with_cortex = sum(d$cortex_pct > 0),
                 span3_no_cortex = mean(d$span3[d$cortex_pct == 0]),
                 span3_with_cortex = mean(d$span3[d$cortex_pct > 0]),
                 microblades_no_cortex = mean(d$n_microblade_platform[d$cortex_pct == 0]),
                 microblades_with_cortex = mean(d$n_microblade_platform[d$cortex_pct > 0]),
                 p_welch = tt$p.value)
}))

# Does span3 move with the number of starts it is read from? Within one core it
# must not (a U-statistic): every core with at least 8 microblades of the
# platform is cut down to k = 3..8 random starts (R_SUB draws per k, seed
# SEED_S12 + 60 + k), and the span of the k starts is set beside the span3 of
# the same k starts. Across cores the two rise together for another reason --
# a wider face carries more microblades -- which this check separates.
R_SUB <- 200L
big <- wf$core[!is.na(wf$n_microblade_platform) & wf$n_microblade_platform >= 8L]
th_of <- function(cc) {
  g <- scars[scars$core == cc, ]; fr <- platform_frame(g)
  f <- g[g$class == "f", , drop = FALSE]
  ff <- f[signed_plunge(unit_dirs(f), fr$normal) < 0, , drop = FALSE]
  r <- sweep(pts_start(ff), 2, fr$centre)
  atan2(as.vector(r %*% fr$e2), as.vector(r %*% fr$e1))
}
TH <- lapply(stats::setNames(big, big), th_of)
subchk <- dplyr::bind_rows(lapply(3:8, function(k) {
  set.seed(SEED_S12 + 60L + k)
  per <- vapply(TH, function(th) {
    z <- replicate(R_SUB, { s <- th[sample.int(length(th), k)]
      c(span_of(s), three_start_values(s)[["span3"]]) })
    rowMeans(z)
  }, numeric(2))
  tibble::tibble(k = k, cores = length(TH), span_of_k_starts = mean(per[1, ]),
                 span3_of_k_starts = mean(per[2, ]))
}))
rho_n <- sp(wf$span3[!is.na(wf$span3) & !is.na(wf$material)],
            wf$n_microblade_platform[!is.na(wf$span3) & !is.na(wf$material)])

# --- exploratory: the other per-core readings against reduction -----------------------------------
EXPL <- c(
  "platform scars: rarefied SPI"          = "platform|rarefied_SPI",
  "platform scars: rarefied ER"        = "platform|rarefied_ER",
  "body scars: rarefied SPI"              = "body|rarefied_SPI",
  "body scars: rarefied ER"            = "body|rarefied_ER",
  "body scars: rarefied IR"              = "body|rarefied_IR",
  "microblade scars: rarefied ER"      = "microblade|rarefied_ER",
  "body scars: share struck upwards"        = "pc|share_up",
  "microblades: angle to the platform"      = "pc|microblade_angle_median",
  "microblades: CV of length"               = "pc|microblade_length_cv",
  "platform scars: share struck from the face" = "pc|share_face",
  "platform scars: median CPI"              = "pc|cpi_median")
val_of <- function(key) {
  s <- strsplit(key, "|", fixed = TRUE)[[1]]
  if (s[1] == "pc") stats::setNames(pc[[s[2]]], pc$core)
  else { z <- par[par$set == s[1], ]; stats::setNames(z[[s[2]]], z$core) }
}
red <- cores %>% transmute(core, material, log_SDI = log(SDI), log_cortex = log(cortex_pct + 1),
                           log_volume = log(volume))
ex <- dplyr::bind_rows(lapply(names(EXPL), function(lbl) {
  v <- val_of(EXPL[[lbl]])
  dplyr::bind_rows(lapply(MAT_ORDER, function(m) {
    d <- red %>% filter(material == m) %>% mutate(y = v[core]) %>% filter(!is.na(y))
    dplyr::bind_rows(lapply(c("log_SDI", "log_cortex", "log_volume"), function(x) {
      a <- sp(d$y, d[[x]])
      tibble::tibble(reading = lbl, material = m, measure = x, n = nrow(d),
                     rho = a[["rho"]], p = a[["p"]])
    }))
  }))
})) %>% mutate(p_holm = stats::p.adjust(p, "holm")) %>% arrange(p)

# the one exploratory result that survives Holm: is it the platform scar count?
cpi_chk <- local({
  d <- pc %>% filter(material == "dolomite", !is.na(cpi_median)) %>%
    left_join(cores %>% select(core, cortex_pct), by = "core")
  fit <- stats::lm(cpi_median ~ n_platform + log(cortex_pct + 1), d)
  cf <- stats::coef(summary(fit))
  a <- sp(d$cpi_median, d$n_platform)
  tibble::tibble(material = "dolomite", cores = nrow(d),
                 rho_cpi_with_platform_scars = a[["rho"]], p_rho = a[["p"]],
                 lm_coef_log_cortex = cf[3, 1], lm_p_log_cortex = cf[3, 4],
                 lm_coef_platform_scars = cf[2, 1], lm_p_platform_scars = cf[2, 4])
})

s12_write(wf, "sdg12_working_face.csv")
s12_write(pred, "sdg12_reduction_tests.csv")
s12_write(cx, "sdg12_working_face_cortex.csv")
s12_write(subchk, "sdg12_span_subsample_check.csv")
s12_write(ex, "sdg12_reduction_explore.csv")
s12_write(cpi_chk, "sdg12_cpi_check.csv")

cat("\n=== 06  the working face and reduction ===\n")
print(as.data.frame(wf %>% filter(!is.na(material)) %>% group_by(material) %>%
  summarise(cores = dplyr::n(), with_span3 = sum(!is.na(span3)),
            span3_mean = mean(span3, na.rm = TRUE), Rstart3_mean = mean(Rstart3, na.rm = TRUE),
            .groups = "drop")), row.names = FALSE, digits = 3)
print(as.data.frame(pred %>% select(material, reading, cores, n, lm_F, lm_p, adj_R2, beta_log_SDI,
                                    beta_log_cortex, rho_log_SDI, p_rho_log_SDI, rho_log_cortex,
                                    p_rho_log_cortex, rho_log_volume, p_rho_log_volume)),
      row.names = FALSE, digits = 3)
cat("\n  cortex-free against cortex-bearing cores:\n")
print(as.data.frame(cx), row.names = FALSE, digits = 3)
cat(sprintf("\n  span3 against the number of microblades, across cores: rho = %.2f (p = %.2g)\n",
            rho_n[["rho"]], rho_n[["p"]]))
cat("  within cores, cut down to k starts (span of k starts vs span3 of the same k):\n")
print(as.data.frame(subchk), row.names = FALSE, digits = 3)
cat("\n  exploratory readings against reduction, smallest p first (Holm over the family):\n")
print(as.data.frame(head(ex, 10)), row.names = FALSE, digits = 3)
cat("\n  platform CPI vs cortex, dolomite, with the platform scar count:\n")
print(as.data.frame(cpi_chk), row.names = FALSE, digits = 3)
