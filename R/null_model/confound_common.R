# R/null_model/confound_common.R
# -----------------------------------------------------------------------------
# Shared layer for the scar-count confound analysis (06-09). Sits on top of
# null_common.R and on the saved output of 02_null_distributions.R; it adds no
# parameter definition and no new simulation of its own.
#
# TWO THINGS IT PROVIDES
#
#   null_q()  the null quantile curve of a parameter read off at an arbitrary
#             scar count, interpolated in log n -- the scale the width decays
#             on. Used to turn a scar-count difference into a displacement in
#             the parameter's own units.
#
#   null_u()  the NULL-QUANTILE SCORE of an observed value: the proportion of
#             null replicates at that specimen's own n that fall below it.
#
# WHY A QUANTILE SCORE AND NOT A Z-SCORE. The null distributions are bounded
# (SPI, Elong, Iso, P_gird on 0..1; CPI on 0..180; PRA on 0..90) and strongly
# skewed at small n, and the SHAPE changes with n, not only the location and
# spread -- Iso's null is left-skewed at n = 5 and near-symmetric at n = 40. A
# z-score against the null mean and SD therefore does not mean the same thing
# at two different scar counts, which is the one thing the standardisation has
# to guarantee. The quantile score does: under the null it is exactly U(0,1) at
# every n by construction, so any n-dependence that survives it is real. The
# score is also reported as a probit, qnorm(u), for the multivariate block,
# because PERMANOVA on Euclidean distances is not rank-invariant and a bounded
# 0..1 coordinate would compress differences at the ends.
#
# Nothing here re-simulates: null_u() reads results/null_model/null_replicates.rds
# (5000 replicates per scar count, seed 20260914) exactly as 02 wrote it.
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

CONF_SEED <- SEED + 1L

# the block the framework comparison tests (scratch/param_framework_permanova.R)
PARAM4 <- c("SPI", "Elong", "Iso", "P_gird")

# --- the saved null ----------------------------------------------------------

.null_qs <- NULL
.null_lk <- NULL

null_load <- function() {
  if (is.null(.null_qs)) {
    .null_qs <<- readr::read_csv(NULL_DIR("null_quantiles.csv"),
                                 show_col_types = FALSE)
  }
  invisible(NULL)
}

# a quantile column of the null curve, read off at arbitrary n
null_q <- function(par, nn, col = "q500", nulltype = "isotropic") {
  null_load()
  d <- .null_qs[.null_qs$null == nulltype & .null_qs$parameter == par, ]
  d <- d[order(d$n), ]
  stats::approx(log(d$n), d[[col]], xout = log(nn), rule = 2)$y
}

# sorted replicate vectors, one per (null, parameter, n)
null_lookup <- function() {
  if (is.null(.null_lk)) {
    reps <- readRDS(NULL_DIR("null_replicates.rds"))
    out <- list()
    for (nl in unique(reps$null)) {
      pars <- unique(reps$parameter[reps$null == nl])
      for (p in pars) {
        d <- reps[reps$null == nl & reps$parameter == p, ]
        ns <- sort(unique(d$n))
        out[[nl]][[p]] <- list(
          n = ns,
          vals = lapply(ns, function(k) sort(d$value[d$n == k])))
      }
    }
    .null_lk <<- out
  }
  .null_lk
}

# Null-quantile score of one value at one scar count.
#
# u = P(null value at this n <= observed), interpolated in log n between the two
# simulated counts that bracket it and clamped at the ends of the grid. The
# midpoint convention (rank + 0.5)/(N + 1) keeps u strictly inside (0, 1) so
# qnorm(u) is always finite; with 5000 replicates the clamp bites only outside
# roughly the outer 0.01 per mille.
null_u1 <- function(lk, nulltype, par, value, nn) {
  L <- lk[[nulltype]][[par]]
  if (is.na(value) || is.na(nn)) return(NA_real_)
  k <- findInterval(nn, L$n, all.inside = TRUE)
  u_at <- function(i) {
    v <- L$vals[[i]]
    (findInterval(value, v) + 0.5) / (length(v) + 1)
  }
  n1 <- L$n[k]; n2 <- L$n[k + 1L]
  w <- (log(nn) - log(n1)) / (log(n2) - log(n1))
  w <- min(max(w, 0), 1)                       # clamp outside the simulated grid
  (1 - w) * u_at(k) + w * u_at(k + 1L)
}

null_u <- function(par, value, nn, nulltype = "isotropic") {
  lk <- null_lookup()
  vapply(seq_along(value),
         function(i) null_u1(lk, nulltype, par, value[i], nn[i]), numeric(1))
}

# --- the observed tables, in one shape ---------------------------------------
# One row per (specimen, parameter): block, core type where one exists, the
# parameter's own n_used, the value, and the null-quantile score.
#
# SDG carries NO core-type label anywhere in this project -- the
# Archeaogical_model sheet of Scar_orientation_data.xlsx has no Typology column
# at all, and neither SPHARM_direction.csv nor SPHARM_morphology.csv supplies
# one. `core_type` is therefore NA for every SDG specimen and the SDG side of
# any type contrast cannot be run here. See 06 for what is reported instead.

.rdp <- function(f) readr::read_csv(here::here("results", "params", f),
                                    show_col_types = FALSE)

observed_long <- function() {
  fabric <- .rdp("fabric.csv"); pgird <- .rdp("p_gird.csv")
  cpi <- .rdp("cpi.csv");       pra <- .rdp("pra.csv")

  grab <- function(tb, par) {
    d <- tb[!is.na(tb[[par]]) & !is.na(tb$n_used), ]
    tibble::tibble(ID = d$ID, block = d$block, parameter = par,
                   n = as.numeric(d$n_used), value = d[[par]],
                   core_type = ifelse(d$block == "SDG", NA_character_,
                                      merge_levallois(d$Typology)))
  }
  out <- dplyr::bind_rows(
    grab(fabric, "SPI"), grab(fabric, "Elong"), grab(fabric, "Iso"),
    grab(pgird, "P_gird"), grab(cpi, "CPI"), grab(pra, "PRA"))
  out <- out[is.na(out$core_type) | out$core_type != "Biface", ]
  out$u <- NA_real_
  for (p in unique(out$parameter)) {
    i <- out$parameter == p
    out$u[i] <- null_u(p, out$value[i], out$n[i])
  }
  out$z_null <- stats::qnorm(out$u)
  out
}

# The EXP four-parameter block in one wide frame: the matrix the main analysis
# tests (PARAM4 = SPI, Elong, Iso, P_gird), its null-standardised twin, and the
# scar counts each was measured on.
exp_block <- function(obs = observed_long()) {
  d <- obs[obs$block == "EXP" & obs$parameter %in% PARAM4, ]
  wide <- function(col) {
    d %>% select(ID, core_type, parameter, all_of(col)) %>%
      pivot_wider(names_from = parameter, values_from = all_of(col)) %>%
      arrange(ID)
  }
  v <- wide("value"); z <- wide("z_null"); nn <- wide("n")
  stopifnot(identical(v$ID, z$ID), identical(v$ID, nn$ID))
  list(ID = v$ID,
       type = typology_factor(v$core_type),
       X = as.matrix(v[, PARAM4]),
       Z = as.matrix(z[, PARAM4]),
       N = as.matrix(nn[, PARAM4]),
       # SPI, Elong and Iso are all read off the same scar set, and P_gird off
       # the same specimen's start points, so one scar count serves the block;
       # fabric's n_used is the one the main analysis reports
       n = nn[["SPI"]])
}

# Console output in this module is errors and runtime only, as the brief asks,
# so the path lines save_figure() prints are swallowed. The files are named in
# each script header.
quiet <- function(expr) {
  invisible(utils::capture.output(
    suppressMessages(suppressWarnings(expr)), type = "output"))
}

# --- effect size, matching the main analysis's test ----------------------------

# Kruskal-Wallis epsilon-squared: (H - k + 1) / (N - k). The proportion of rank
# variance the grouping explains; 0 when the groups are exchangeable.
kw_eps2 <- function(value, grp) {
  grp <- factor(grp)
  kw <- stats::kruskal.test(value, grp)
  N <- length(value); k <- nlevels(grp)
  c(H = as.numeric(kw$statistic), df = as.integer(kw$parameter),
    p = kw$p.value, eps2 = (as.numeric(kw$statistic) - k + 1) / (N - k))
}
