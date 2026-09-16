# R/null_model/16_displacement.R
# -----------------------------------------------------------------------------
# TASK 2 -- for every group contrast that gets a significance test, how much of
# the observed difference would scar count alone produce, and in which direction?
#
# THE CONTRASTS
#   EXP type pairs            ten pairs of the five types  x SPI, Elong, Iso, P_gird
#   EXP vs SDG                the two assemblages          x SPI, Elong, Iso, P_gird
#   Discoid vs Levallois      the peripheral sample        x CPI, PRA
# For the four ratio parameters the peripheral contrast IS the EXP Discoid-
# Levallois pair (the same 5 and 21 cores), so it is not listed twice.
#
# THE QUANTITIES
#   displacement   null median at group A's median n  minus  at group B's
#   observed       median of A's values minus median of B's
#   share          |displacement| / |observed|
#   direction      "inflating" -- same sign: scar count manufactures part of the gap
#                  "masking"   -- opposite sign: scar count HIDES part of a real gap
#
# Masking is flagged on its own, whatever its share. An inflated difference is a
# false positive waiting to happen and the share says how big; a masked one is a
# true difference being under-reported, which is the more consequential error
# and must not disappear under a threshold.
#
# CPI AND PRA have a flat null median (the measured drift from n = 3 to 60 is
# 0.12-0.21 deg, under 1% of the narrowest band), so their displacement is set
# to exactly zero and their direction to "none". Reading it off the simulated
# medians instead would hand them a sign drawn from Monte Carlo noise, and with
# it a spurious "masking" flag.
#
# N COMPARABILITY is reported as a test AND an effect size: Mann-Whitney on the
# two groups' scar counts, and Cliff's delta (the rank-biserial correlation,
# 2U / (nA nB) - 1; positive means group A carries more scars). Its magnitude is
# labelled on Romano et al.'s (2006) cut-offs -- negligible < 0.147 < small
# < 0.33 < medium < 0.474 < large -- and the n distributions are called
# comparable when that label is negligible or small.
#
# The significance test of each parameter contrast is the pairwise analogue of
# the main analysis's Kruskal-Wallis: Mann-Whitney, Holm-adjusted within each
# parameter's family of ten type pairs, unadjusted for the single contrasts.
#
# Input : results/verdicts/verdicts.csv
#         results/baseline/baseline_table.csv  (null medians, SPI analytic)
# Output: results/verdicts/displacement.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

t0 <- proc.time()[["elapsed"]]
VER_DIR <- function(...) {
  p <- here::here("results", "verdicts", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

RATIO4 <- c("SPI", "Elong", "Iso", "P_gird")
FLAT   <- c(CPI = 90, PRA = 30)

ver <- readr::read_csv(VER_DIR("verdicts.csv"), show_col_types = FALSE)
tab <- readr::read_csv(here::here("results", "baseline", "baseline_table.csv"),
                       comment = "#", show_col_types = FALSE)

null_median_at <- function(par, nn) {
  if (par %in% names(FLAT)) return(rep(FLAT[[par]], length(nn)))
  d <- tab[tab$parameter == par, ]
  d <- d[order(d$n), ]
  stats::approx(log(d$n), d$null_median, xout = log(nn), rule = 2)$y
}

cliff_label <- function(d) {
  a <- abs(d)
  dplyr::case_when(a < 0.147 ~ "negligible", a < 0.33 ~ "small",
                   a < 0.474 ~ "medium", TRUE ~ "large")
}

contrast_row <- function(family, label, par, A, B) {
  nA <- A$n; nB <- B$n
  wn <- suppressWarnings(stats::wilcox.test(nA, nB, exact = FALSE))
  delta <- 2 * unname(wn$statistic) / (length(nA) * length(nB)) - 1

  mnA <- stats::median(nA); mnB <- stats::median(nB)
  bA <- null_median_at(par, mnA); bB <- null_median_at(par, mnB)
  disp <- bA - bB
  obs  <- stats::median(A$value) - stats::median(B$value)
  eps  <- 1e-12

  direction <- if (abs(disp) < eps) "none (no displacement)" else
    if (abs(obs) < eps) "undefined (no observed difference)" else
    if (sign(disp) == sign(obs)) "inflating" else "masking"

  wv <- suppressWarnings(stats::wilcox.test(A$value, B$value, exact = FALSE))

  tibble::tibble(
    family = family, contrast = label, parameter = par,
    nA = nrow(A), nB = nrow(B),
    median_n_A = mnA, median_n_B = mnB,
    IQR_n_A = stats::IQR(nA), IQR_n_B = stats::IQR(nB),
    range_n_A = sprintf("%g-%g", min(nA), max(nA)),
    range_n_B = sprintf("%g-%g", min(nB), max(nB)),
    n_test = "Mann-Whitney", n_test_p = wn$p.value,
    n_cliffs_delta = delta, n_effect_size = cliff_label(delta),
    n_comparable = cliff_label(delta) %in% c("negligible", "small"),
    baseline_A = bA, baseline_B = bB,
    displacement = disp, observed_difference = obs,
    share = if (abs(obs) < eps) NA_real_ else abs(disp) / abs(obs),
    direction = direction,
    test = "Mann-Whitney", test_p = wv$p.value)
}

rows <- list()

# --- EXP type pairs, four ratio parameters -------------------------------------
exp <- ver[ver$assemblage == "EXP" & ver$type %in% TYPOLOGY_ORDER, ]
for (pr in utils::combn(TYPOLOGY_ORDER, 2, simplify = FALSE)) {
  for (par in RATIO4) {
    d <- exp[exp$parameter == par, ]
    rows[[length(rows) + 1L]] <- contrast_row(
      "EXP type pair", paste(pr[1], "-", pr[2]), par,
      d[d$type == pr[1], ], d[d$type == pr[2], ])
  }
}

# --- EXP vs SDG --------------------------------------------------------------
for (par in RATIO4) {
  a <- exp[exp$parameter == par, ]
  b <- ver[ver$assemblage == "SDG" & ver$parameter == par, ]
  rows[[length(rows) + 1L]] <- contrast_row("EXP vs SDG", "EXP - SDG", par, a, b)
}

# --- peripheral Discoid vs Levallois, CPI and PRA ------------------------------
for (par in names(FLAT)) {
  d <- exp[exp$parameter == par, ]
  rows[[length(rows) + 1L]] <- contrast_row(
    "peripheral Discoid vs Levallois", "Discoid - Levallois", par,
    d[d$type == "Discoid", ], d[d$type == "Levallois", ])
}

disp <- dplyr::bind_rows(rows) %>%
  group_by(family, parameter) %>%
  mutate(test_p_adj = if (dplyr::first(family) == "EXP type pair")
                        stats::p.adjust(test_p, "holm") else test_p,
         adjustment = if (dplyr::first(family) == "EXP type pair")
                        "Holm, within parameter" else "none (single test)") %>%
  ungroup() %>%
  mutate(flag_share_gt_half = !is.na(share) & share > 0.5,
         flag_masking = direction == "masking") %>%
  arrange(factor(family, levels = c("EXP type pair", "EXP vs SDG",
                                    "peripheral Discoid vs Levallois")),
          contrast, factor(parameter, levels = PARAMS))

readr::write_csv(disp, VER_DIR("displacement.csv"))
cat(sprintf("  16 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
