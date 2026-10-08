# sh_coef_check.R -- may the closed-form coefficients (spharm_power.R) stand in
# for the production SPHARM chain? On the 58 EXP cores, in the frame of the
# production file (SVD-aligned directions):
#   degree by degree, l = 1..10: the median over cores of the least-squares
#     slope of the production coefficients on the closed-form ones, relative to
#     l = 1, with the vMF weight alone and with the resampling factor;
#   the power spectrum P_1..P_6: closed form (with the resampling factor) against
#     production, per degree over the 58 cores (correlation, RMS difference / SD).
# Production coefficients are scaled to unit mass first.
#
# Input : data/raw/SPHARM_direction.csv, data/raw/directions_aligned_svd.csv
# Output: results/sh_coef_check/degree_check.csv, power_check.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "sh_coef_check"

prod <- read_spharm_direction()
ids  <- filter_exp(prod[, c("ID", "Typology")])$ID
stopifnot(length(ids) == 58L)
coef_cols <- paste0("coeff_", 0:(2L * 441L - 1L))
unit_mass <- function(CF) CF * (A00 / CF[, cf_c0(0, 0)])
CF_prod   <- unit_mass(as.matrix(prod[match(ids, prod$ID), coef_cols]))

dal  <- utils::read.csv(raw_path("directions_aligned_svd.csv"))
U_al <- lapply(ids, function(i) as.matrix(dal[dal$ID == i, c("ux", "uy", "uz")]))

closed_cf <- function(Ulist, weight)
  do.call(rbind, lapply(Ulist, function(U) sh_coef(U, nrow(U), weight, lmax = SH_LMAX)))
CF_plain <- closed_cf(U_al, W_L)                   # the vMF weight alone
CF_corr  <- closed_cf(U_al, W_L * DEGREE_FACTOR)   # with the resampling factor

# ---- degree by degree ----------------------------------------------------------------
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
         in_features = l <= POWER_LMAX) %>%
  select(l, in_features, ratio_plain, resample_factor, ratio_corr, rel_iqr,
         coef_cor_median, coef_cor_min)
save_result(deg_tab, "degree_check.csv", OUT)

# ---- the power spectrum ---------------------------------------------------------------
P_prod <- power_rows(CF_prod)
P_corr <- power_rows(CF_corr)
pow_tab <- tibble::tibble(
  l = seq_len(POWER_LMAX), feature = POWER_FEATURES,
  cor = vapply(seq_len(POWER_LMAX), function(k) stats::cor(P_corr[, k], P_prod[, k]), 1),
  relrms = sqrt(colMeans((P_corr - P_prod)^2)) / apply(P_prod, 2, stats::sd),
  ratio_median = apply(P_prod / P_corr, 2, stats::median))
save_result(pow_tab, "power_check.csv", OUT)
print(as.data.frame(pow_tab), row.names = FALSE, digits = 4)
