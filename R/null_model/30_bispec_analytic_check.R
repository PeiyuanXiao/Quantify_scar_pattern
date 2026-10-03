# R/null_model/30_bispec_analytic_check.R
# -----------------------------------------------------------------------------
# STEP 1 of the bispectrum baseline -- may the closed form stand in for the
# production SPHARM chain?
#
# The random baseline needs 5000 cores at every scar count from 3 to 60. The
# production coefficients (data/raw/SPHARM_direction.csv, the SP-SPHARM run of
# Xiao et al. 2026) come from a numerical chain -- a vMF kernel density on a
# 72 x 36 grid, resampled onto a Driscoll-Healy grid, expanded with pyshtools
# -- that is far too slow for that. bispec_common.R computes the coefficients
# in closed form instead. This stage checks the closed form against the
# production coefficients of the 58 EXP cores and STOPS the run if it fails.
#
#   A. DEGREE BY DEGREE, same frame. The production file was computed on the
#      SVD-aligned directions (data/raw/directions_aligned_svd.csv), so the
#      closed form is evaluated on those too: for each core and degree l, the
#      least-squares slope of the production coefficients on the closed-form
#      ones, relative to l = 1. With the vMF weight w_l alone the ratio falls to
#      about 0.72 at l = 6; the resampling step of the production chain is a
#      second vMF smoothing (kappa = 50), and with its factor folded in the
#      ratio stays within a few per cent of 1 through l = 6.
#
#   B. THE 28 FEATURES, closed form vs production, per core, NOT normalised.
#      The production density carries a different total mass, so its
#      coefficients are first scaled to unit mass (a_00 = 1/sqrt(4 pi), as in
#      the closed form). Reported as the RMS difference over the 58 cores in
#      units of the spread of each feature, and as a correlation.
#
#   C. HOW NOISY IS PRODUCTION ITSELF? The production chain is not exactly
#      rotation invariant -- its grids are fixed in the specimen frame. The
#      SPHARM_analysis project kept a validation run of the same scars in the
#      unaligned frame; the feature difference between the two production runs
#      is the numerical noise of the chain itself and the yardstick for B. The
#      file lives outside this repository; if it is absent the comparison is
#      skipped and said so.
#
# Also checked: the 15 admissible triples left out of the 28 vanish identically
# on the production coefficients, and the closed form gives the same features
# from the workbook v_hat as from the aligned directions (rotation invariance
# on real data).
#
# THE GATE: every feature correlates >= 0.9 with production, and the corrected
# slope ratio is within 10% of 1 at every degree 1..6. Otherwise stop.
#
# Input : data/raw/SPHARM_direction.csv, data/raw/directions_aligned_svd.csv,
#         data/raw/Scar_orientation_data.xlsx
#         [optional] the unaligned-frame production run, PROD_RAWFRAME below
# Output: results/null_model/bispec_analytic_degree.csv
#         results/null_model/bispec_analytic_features.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "bispec_common.R"))

t0 <- proc.time()[["elapsed"]]

PROD_RAWFRAME <- "H:/SPHARM_analysis/analysis/data/derived_data/validation/raw/SPHARM_direction.csv"
GATE_COR   <- 0.9
GATE_RATIO <- 0.10

prod <- read_spharm_direction()
ids  <- filter_exp(prod[, c("ID", "Typology")])$ID
stopifnot(length(ids) == 58L)
coef_cols <- paste0("coeff_", 0:(2L * 441L - 1L))
unit_mass <- function(CF) CF * (A00 / CF[, cf_c0(0, 0)])
CF_prod   <- unit_mass(as.matrix(prod[match(ids, prod$ID), coef_cols]))
X_prod    <- bispec_rows(CF_prod)

# the 15 triples not among the 28 vanish on production coefficients
all_names <- vapply(TRIPLES_ALL, function(tr) tr$name, "")
dropped <- setdiff(all_names, FEATURES)
X_drop  <- bispec_rows(CF_prod, TRIPLES_ALL[all_names %in% dropped])
if (length(dropped) != 15L || max(abs(X_drop)) > 1e-12 * max(abs(X_prod)))
  stop("the triples left out of the 28 are not identically zero")

# directions: the aligned file (production frame) and the workbook v_hat
dal <- read.csv(raw_path("directions_aligned_svd.csv"))
U_al <- lapply(ids, function(i) as.matrix(dal[dal$ID == i, c("ux", "uy", "uz")]))
specs <- specimen_vectors(read_scar_orientation())
U_vh <- lapply(ids, function(i) specs[[i]]$v_hat)
stopifnot(identical(vapply(U_al, nrow, 1L), vapply(U_vh, nrow, 1L)))

closed_cf <- function(Ulist, weight)
  do.call(rbind, lapply(Ulist, function(U) analytic_cilm(U, nrow(U), weight)))

W_PLAIN <- W_L                       # the vMF weight alone
W_CORR  <- W_L * DEGREE_FACTOR       # with the resampling factor
CF_plain <- closed_cf(U_al, W_PLAIN)
CF_corr  <- closed_cf(U_al, W_CORR)

# --- A. degree by degree ---------------------------------------------------------
deg_idx <- function(l) c(vapply(0:l, function(m) cf_c0(l, m), 1L),
                         vapply(seq_len(l), function(m) cf_c1(l, m), 1L))
deg_tab <- dplyr::bind_rows(lapply(1:10, function(l) {
  ix <- deg_idx(l)
  one <- function(CFa) {
    s  <- vapply(seq_along(ids), function(r)
      sum(CF_prod[r, ix] * CFa[r, ix]) / sum(CFa[r, ix]^2), 1)
    cr <- vapply(seq_along(ids), function(r) stats::cor(CF_prod[r, ix], CFa[r, ix]), 1)
    c(slope = stats::median(s), rel_iqr = stats::IQR(s) / stats::median(s),
      cor_min = min(cr), cor_median = stats::median(cr))
  }
  a <- one(CF_plain); b <- one(CF_corr)
  tibble::tibble(l = l, slope_plain = a[["slope"]], slope_corr = b[["slope"]],
                 rel_iqr = b[["rel_iqr"]], coef_cor_min = b[["cor_min"]],
                 coef_cor_median = b[["cor_median"]],
                 resample_factor = DEGREE_FACTOR[l + 1L] / DEGREE_FACTOR[2L])
}))
deg_tab <- deg_tab %>%
  mutate(ratio_plain = slope_plain / slope_plain[l == 1],
         ratio_corr  = slope_corr  / slope_corr[l == 1],
         in_features = l <= BISPEC_LMAX) %>%
  select(l, in_features, ratio_plain, resample_factor, ratio_corr, rel_iqr,
         coef_cor_median, coef_cor_min)

# --- B / C. the 28 features ---------------------------------------------------------
sdv <- apply(X_prod, 2, stats::sd)
rel_rms <- function(X, Y) sqrt(colMeans((X - Y)^2)) / sdv
cors    <- function(X, Y) vapply(FEATURES, function(k) stats::cor(X[, k], Y[, k]), 1)

B_plain <- bispec_rows(CF_plain)
B_corr  <- bispec_rows(CF_corr)
B_vhat  <- bispec_rows(closed_cf(U_vh, W_CORR))
frame_gap <- max(abs(B_vhat - B_corr)) / max(abs(B_corr))
if (frame_gap > 1e-10) stop("closed form differs between the workbook and aligned frames")

feat_tab <- tibble::tibble(feature = FEATURES,
                           relrms_plain = rel_rms(B_plain, X_prod),
                           relrms_corr  = rel_rms(B_corr, X_prod),
                           cor_plain = cors(B_plain, X_prod),
                           cor_corr  = cors(B_corr, X_prod))

HAVE_RAWFRAME <- file.exists(PROD_RAWFRAME)
if (HAVE_RAWFRAME) {
  pr <- utils::read.csv(PROD_RAWFRAME)
  X_rawframe <- bispec_rows(unit_mass(as.matrix(pr[match(ids, pr$ID), coef_cols])))
  feat_tab$relrms_prod_rawframe <- rel_rms(X_rawframe, X_prod)
  feat_tab$cor_prod_rawframe    <- cors(X_rawframe, X_prod)
  feat_tab$relrms_corr_vs_rawframe <- rel_rms(B_corr, X_rawframe)
}

readr::write_csv(deg_tab,  NULL_DIR("bispec_analytic_degree.csv"))
readr::write_csv(feat_tab, NULL_DIR("bispec_analytic_features.csv"))

# --- report -------------------------------------------------------------------------
cat("=== STEP 1  closed-form vMF coefficients vs the production SPHARM chain ===\n")
cat(sprintf("  58 EXP cores, kappa = 1/h^2 = %.2f, resampling kappa = %d\n",
            KAPPA, RESAMPLE_KAPPA))
cat("\n  A. production / closed-form slope per degree, relative to l = 1\n")
print(as.data.frame(deg_tab), row.names = FALSE, digits = 3)

s <- function(x) sprintf("median %.3f, max %.3f", stats::median(x), max(x))
cat("\n  B. the 28 features (not normalised), RMS difference over 58 cores / feature SD\n")
cat(sprintf("     closed form, w_l only           : %s | min cor %.3f\n",
            s(feat_tab$relrms_plain), min(feat_tab$cor_plain)))
cat(sprintf("     closed form, w_l x resampling    : %s | min cor %.3f\n",
            s(feat_tab$relrms_corr), min(feat_tab$cor_corr)))
if (HAVE_RAWFRAME) {
  cat("\n  C. production against itself, unaligned frame vs aligned frame\n")
  cat(sprintf("     production, rotated input        : %s | min cor %.3f\n",
              s(feat_tab$relrms_prod_rawframe), min(feat_tab$cor_prod_rawframe)))
  cat(sprintf("     closed form vs unaligned run     : %s\n",
              s(feat_tab$relrms_corr_vs_rawframe)))
} else {
  cat("\n  C. skipped: the unaligned-frame production run was not found at\n     ",
      PROD_RAWFRAME, "\n", sep = "")
}
cat(sprintf("\n  closed form, workbook v_hat vs aligned directions: max rel diff %.1e\n",
            frame_gap))

ok_cor   <- all(feat_tab$cor_corr >= GATE_COR)
ok_ratio <- all(abs(deg_tab$ratio_corr[deg_tab$in_features] - 1) <= GATE_RATIO)
cat(sprintf("\n  GATE  every feature cor >= %.2f: %s | degree ratio within %.0f%% of 1 for l <= 6: %s\n",
            GATE_COR, ok_cor, 100 * GATE_RATIO, ok_ratio))
if (!(ok_cor && ok_ratio))
  stop("the closed form does not reproduce the production features; ",
       "stages 31-33 would build the baseline on the wrong quantity")
cat("  -> the closed form, with the resampling factor, replaces the production chain\n")
cat(sprintf("  30 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
