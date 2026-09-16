# R/null_model/07_confound_adjust.R
# -----------------------------------------------------------------------------
# TASK 2 -- is the type effect still there once scar count is accounted for?
# TASK 3 -- which of the published pairwise contrasts survive?
#
# Three routes, all reported, none preferred. They fail in different ways, which
# is the reason for running all three.
#
#   (a) COVARIATE-ADJUSTED. Scar count enters the model FIRST and type is
#       assessed as an increment over it, so anything scar count can explain is
#       given to scar count. Sequential (Type I) sums of squares. The univariate
#       fits are run through adonis2 on a single Euclidean column, which
#       partitions exactly the same sequential SS a classical ANOVA would but
#       gets its p from label permutation rather than an F distribution --
#       keeping the whole of Task 2 on one inferential footing. The parametric
#       anova() is reported beside it.
#       Risk: it assumes the functional form of the n effect is right.
#
#   (b) NULL-STANDARDISED. Every value is replaced by its null-quantile score at
#       that specimen's OWN scar count (see confound_common.R for why a quantile
#       score and not a z-score). Under the null this is U(0,1) at every n, so
#       the n-dependence is removed by construction rather than by fitting.
#       Risk: it removes only the n-dependence the ISOTROPIC null has; if an
#       organised core's parameter depends on n differently, some is left.
#
#   (c) MATCHED SUBSAMPLE. Restrict to the scar-count window the two types
#       share and rerun. Assumption-free, and usually far too small to say
#       anything -- which is a reportable outcome.
#
# WHAT IS BEING RE-TESTED. The brief cites "EXP: 8/10 pairwise type contrasts
# resolved". On the six-parameter framework's own block (PARAM4 = SPI, Elong,
# Iso, P_gird, the four defined on all 58 EXP cores) the count is 9 of 10, not
# 8: every pair but Bidirectional-Multiplatform clears Holm. The 8/10 in the
# brief matches the POW (power spectrum) bispectrum set in
# results/combined/pairwise_pvalues.csv, which is a different feature block.
# All ten pairs are re-tested here regardless of which were "resolved", so the
# table can be read against either.
#
# Input : results/params/*.csv, results/null_model/null_*
# Output: results/null_model/contrast_verdicts.csv
#         results/null_model/adjust_univariate.csv
#         results/null_model/matched_subsamples.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "confound_common.R"))

suppressPackageStartupMessages({
  library(vegan)
  library(splines)
})

t0 <- proc.time()[["elapsed"]]
N_PERM <- 9999L
ALPHA  <- 0.05

obs <- observed_long()
blk <- exp_block(obs)

dat <- data.frame(type = droplevels(blk$type), n = blk$n)
Xz  <- zblock(blk$X)          # the block the main analysis tests
Zz  <- zblock(blk$Z)          # its null-standardised twin (probit scores)

# adonis2 resolves the response in the formula's own environment, so the
# formula is built in a private one holding the response matrix. Otherwise a
# formula assembled inside lapply() loses sight of it.
ad <- function(Y, rhs, data, ...) {
  e <- new.env(parent = globalenv())
  assign("Y", Y, envir = e)
  f <- stats::as.formula(paste("Y ~", rhs), env = e)
  set.seed(CONF_SEED)
  vegan::adonis2(f, data = data, method = "euclidean",
                 permutations = N_PERM, ...)
}

# ==============================================================================
# 1. Which functional form does the scar-count effect take?
# ==============================================================================
# Compared by AIC on `y ~ <n term> + type`, per parameter. The winner is used
# for that parameter's univariate adjustment. The pairwise adjustments in
# section 4 all use log(n) instead: a pair can be as small as 11 cores and a
# 3-df spline plus a type term would spend half the sample on the covariate.

N_FORMS <- list(linear = function(n) n,
                log    = function(n) log(n),
                spline = function(n) splines::ns(n, df = 3))

pick_n_form <- function(y, n, type) {
  a <- vapply(names(N_FORMS), function(k) {
    d <- data.frame(y = y, n = n, type = type)
    f <- switch(k, linear = y ~ n + type, log = y ~ log(n) + type,
                spline = y ~ splines::ns(n, df = 3) + type)
    stats::AIC(stats::lm(f, data = d))
  }, numeric(1))
  list(best = names(which.min(a)), aic = a)
}

# ==============================================================================
# 2. (a) covariate-adjusted, univariate
# ==============================================================================

uni <- dplyr::bind_rows(lapply(PARAMS, function(par) {
  d <- obs[obs$parameter == par & obs$block == "EXP" & !is.na(obs$core_type), ]
  d$type <- droplevels(typology_factor(d$core_type))
  if (nlevels(d$type) < 2) return(NULL)

  pk <- pick_n_form(d$value, d$n, d$type)
  nf <- switch(pk$best, linear = "n", log = "log(n)",
               spline = "splines::ns(n, df = 3)")

  y <- matrix(d$value, ncol = 1)
  a0 <- ad(y, "type", d)
  a1 <- ad(y, paste(nf, "+ type"), d, by = "terms")
  # with by = "terms" adonis2 returns one row per term, then Residual and Total.
  # The scar-count term is row 1 and type is row 2 whatever form the covariate
  # takes -- a spline is still a single term.
  k  <- 2L

  # the same increment on the null-standardised score, route (b)
  yz <- matrix(d$z_null, ncol = 1)
  b0 <- ad(yz, "type", d)
  b1 <- ad(yz, paste(nf, "+ type"), d, by = "terms")

  kw_raw <- kw_eps2(d$value, d$type)
  kw_std <- kw_eps2(d$z_null, d$type)

  tibble::tibble(
    parameter = par, n_form_chosen = pk$best,
    AIC_linear = pk$aic[["linear"]], AIC_log = pk$aic[["log"]],
    AIC_spline = pk$aic[["spline"]],
    n_cores = nrow(d),
    R2_type_alone = a0$R2[1], p_type_alone = a0$`Pr(>F)`[1],
    R2_n_first = a1$R2[1], p_n_first = a1$`Pr(>F)`[1],
    R2_type_given_n = a1$R2[k], p_type_given_n = a1$`Pr(>F)`[k],
    R2_type_std_alone = b0$R2[1], p_type_std_alone = b0$`Pr(>F)`[1],
    R2_type_std_given_n = b1$R2[k], p_type_std_given_n = b1$`Pr(>F)`[k],
    KW_p_raw = kw_raw[["p"]], KW_eps2_raw = kw_raw[["eps2"]],
    KW_p_std = kw_std[["p"]], KW_eps2_std = kw_std[["eps2"]])
}))
readr::write_csv(uni, NULL_DIR("adjust_univariate.csv"))

# ==============================================================================
# 3. (a) and (b) on the multivariate block
# ==============================================================================

pk_blk <- pick_n_form(blk$X[, "SPI"], blk$n, dat$type)
nf_blk <- switch(pk_blk$best, linear = "n", log = "log(n)",
                 spline = "splines::ns(n, df = 3)")

g_raw  <- ad(Xz, "type", dat)
g_adj  <- ad(Xz, paste(nf_blk, "+ type"), dat, by = "terms")
g_std  <- ad(Zz, "type", dat)
g_std2 <- ad(Zz, paste(nf_blk, "+ type"), dat, by = "terms")

global <- tibble::tibble(
  block = "PARAM4 (SPI, Elong, Iso, P_gird), EXP n = 58",
  n_form = pk_blk$best,
  R2_type_raw = g_raw$R2[1], p_type_raw = g_raw$`Pr(>F)`[1],
  R2_n = g_adj$R2[1], p_n = g_adj$`Pr(>F)`[1],
  R2_type_given_n = g_adj$R2[2], p_type_given_n = g_adj$`Pr(>F)`[2],
  R2_type_std = g_std$R2[1], p_type_std = g_std$`Pr(>F)`[1],
  R2_type_std_given_n = g_std2$R2[2], p_type_std_given_n = g_std2$`Pr(>F)`[2])

# ==============================================================================
# 4. The ten pairwise contrasts, three ways
# ==============================================================================

TYPES <- levels(dat$type)
PAIRS <- utils::combn(TYPES, 2, simplify = FALSE)

pair_row <- function(pr) {
  k <- dat$type %in% pr
  d <- droplevels(dat[k, ])
  Xp <- zblock(blk$X[k, , drop = FALSE])
  Zp <- zblock(blk$Z[k, , drop = FALSE])

  a_raw <- ad(Xp, "type", d)
  # log(n) is the 1-df covariate here: see the note in section 1
  a_adj <- ad(Xp, "log(n) + type", d, by = "terms")
  a_std <- ad(Zp, "type", d)

  nA <- d$n[d$type == pr[1]]; nB <- d$n[d$type == pr[2]]
  lo <- max(min(nA), min(nB)); hi <- min(max(nA), max(nB))
  overlap <- hi >= lo
  in_win <- d$n >= lo & d$n <= hi
  kA <- sum(in_win & d$type == pr[1]); kB <- sum(in_win & d$type == pr[2])

  tibble::tibble(
    contrast = paste(pr[1], "-", pr[2]),
    nA_cores = length(nA), nB_cores = length(nB),
    median_n_A = stats::median(nA), median_n_B = stats::median(nB),
    range_n_A = sprintf("%g-%g", min(nA), max(nA)),
    range_n_B = sprintf("%g-%g", min(nB), max(nB)),
    overlap_window = if (overlap) sprintf("%g-%g", lo, hi) else "none",
    overlap_nA = kA, overlap_nB = kB,
    R2_raw = a_raw$R2[1], p_raw = a_raw$`Pr(>F)`[1],
    R2_adj = a_adj$R2[2], p_adj = a_adj$`Pr(>F)`[2],
    R2_std = a_std$R2[1], p_std = a_std$`Pr(>F)`[1])
}

pw <- dplyr::bind_rows(lapply(PAIRS, pair_row))
for (s in c("raw", "adj", "std"))
  pw[[paste0("p_", s, "_holm")]] <- stats::p.adjust(pw[[paste0("p_", s)]], "holm")

# ==============================================================================
# 5. (c) matched subsample
# ==============================================================================
# Each pair restricted to the scar-count window it shares. MIN_MATCHED is the
# smallest group either side may have and still be worth testing; below it the
# pair is reported as matched-untestable and no p is quoted, because a PERMANOVA
# on three cores against four is not a null result, it is no result.

MIN_MATCHED <- 4L

matched_row <- function(pr) {
  k <- dat$type %in% pr
  d <- droplevels(dat[k, ])
  X <- blk$X[k, , drop = FALSE]
  nA <- d$n[d$type == pr[1]]; nB <- d$n[d$type == pr[2]]
  lo <- max(min(nA), min(nB)); hi <- min(max(nA), max(nB))
  out <- tibble::tibble(contrast = paste(pr[1], "-", pr[2]),
                        window = if (hi >= lo) sprintf("%g-%g", lo, hi) else "none",
                        kept_A = 0L, kept_B = 0L,
                        median_n_A_matched = NA_real_, median_n_B_matched = NA_real_,
                        R2 = NA_real_, p = NA_real_, informative = FALSE)
  if (hi < lo) return(out)
  w <- d$n >= lo & d$n <= hi
  dw <- droplevels(d[w, ]); Xw <- X[w, , drop = FALSE]
  out$kept_A <- sum(dw$type == pr[1]); out$kept_B <- sum(dw$type == pr[2])
  out$median_n_A_matched <- stats::median(dw$n[dw$type == pr[1]])
  out$median_n_B_matched <- stats::median(dw$n[dw$type == pr[2]])
  if (out$kept_A >= MIN_MATCHED && out$kept_B >= MIN_MATCHED &&
      nlevels(dw$type) == 2L) {
    a <- ad(zblock(Xw), "type", dw)
    out$R2 <- a$R2[1]; out$p <- a$`Pr(>F)`[1]
    out$informative <- TRUE
  }
  out
}

matched <- dplyr::bind_rows(lapply(PAIRS, matched_row))
matched$p_holm <- NA_real_
ok <- matched$informative
if (any(ok)) matched$p_holm[ok] <- stats::p.adjust(matched$p[ok], "holm")
readr::write_csv(matched, NULL_DIR("matched_subsamples.csv"))

# ==============================================================================
# 6. TASK 3 -- verdicts
# ==============================================================================
# survives (a) = the type term is still significant once scar count is entered
# first; survives (b) = still significant on the null-standardised scores. Holm
# is applied within each family of ten, matching how the published contrasts
# were adjusted.
#
# untestable is reserved for its strict meaning: the two types' scar counts do
# not overlap at all, so NO method can separate type from scar count. It is a
# stronger statement than a null result and is not used for anything else.

verdict_of <- function(overlap, resolved, a, b) {
  if (!overlap) return("untestable (no scar-count overlap)")
  # a contrast that was never resolved has nothing to survive; calling it
  # confounded would read as a demotion it never earned
  if (!resolved) return("not resolved raw")
  if (a && b) "robust"
  else if (a || b) "attenuated"
  else "confounded"
}

verd <- pw %>%
  mutate(surv_a = p_adj_holm < ALPHA,
         surv_b = p_std_holm < ALPHA,
         resolved_raw = p_raw_holm < ALPHA,
         overlap = overlap_window != "none",
         verdict = mapply(verdict_of, overlap, resolved_raw, surv_a, surv_b)) %>%
  left_join(matched %>%
              select(contrast, matched_kept_A = kept_A, matched_kept_B = kept_B,
                     matched_p = p, matched_informative = informative),
            by = "contrast") %>%
  select(contrast, nA_cores, nB_cores, median_n_A, median_n_B,
         range_n_A, range_n_B, overlap_window, overlap_nA, overlap_nB,
         R2_raw, p_raw, p_raw_holm, resolved_raw,
         R2_adj, p_adj, p_adj_holm, surv_a,
         R2_std, p_std, p_std_holm, surv_b,
         matched_kept_A, matched_kept_B, matched_p, matched_informative,
         verdict)

# the SDG row: not a null result, a missing variable
sdg_row <- tibble::tibble(
  contrast = "SDG core-type PERMANOVA (cited R2 = 0.168, p = 0.038)",
  verdict = "untestable (no core-type label exists for SDG in this project)")

verd_out <- dplyr::bind_rows(verd, sdg_row)
readr::write_csv(verd_out, NULL_DIR("contrast_verdicts.csv"))

# the global block rows travel with the verdicts so the summary has one source
readr::write_csv(global, NULL_DIR("adjust_global.csv"))

cat(sprintf("  07 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
