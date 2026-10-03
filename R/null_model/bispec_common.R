# R/null_model/bispec_common.R
# -----------------------------------------------------------------------------
# Shared layer for the direction BISPECTRUM and its random baseline (stages
# 30-33, 35). The bispectrum itself is not redefined here: cilm_to_complex(),
# build_triples() and bispectrum_features() are sourced from
# R/bispectrum/bispectrum_core.R.
#
# WHAT IS NEW HERE is only the route from scar directions to SH coefficients.
# The production coefficients (data/raw/SPHARM_direction.csv) come from a
# numerical chain run in the SPHARM_analysis project: a von Mises-Fisher kernel
# density evaluated on a 72 x 36 bearing/plunge grid, re-sampled onto a 64 x 128
# Driscoll-Healy grid, expanded with pyshtools to l = 20 and rounded to 1e-8.
# That is far too slow to repeat 5000 times at every scar count. The vMF kernel
# density has a closed-form expansion instead (Funk-Hecke):
#
#   a_lm = w_l * mean_i Y_lm(x_i) ,   w_l = I_{l+1/2}(kappa) / I_{1/2}(kappa)
#
# with kappa = 1 / h^2, h = 0.35 the bandwidth of the production run, and Y_lm
# orthonormal real harmonics. Stage 30 checks this against the production
# features and fixes the one degree-dependent factor the numerical chain adds
# (DEGREE_FACTOR below).
#
# Coefficients are written in the SHTOOLS real layout the production files use
# (cosine terms in component 0, sine terms in component 1, 4-pi normalised
# associated Legendre functions without the Condon-Shortley phase, divided by
# sqrt(4 pi) to make them orthonormal), so that cilm_to_complex() reads them
# exactly as it reads a production row. They are the coefficients of the kernel
# density with total mass 1, so a_00 = 1/sqrt(4 pi) on every core, and they
# are NOT normalised to unit power: the features keep how concentrated the
# directions are, together with how they are grouped and arranged.
#
# Sourced by 30-33 and 35. Writes nothing.
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))
source(here::here("R", "bispectrum", "bispectrum_core.R"))

BISPEC_LMAX <- 6L                         # direction bispectrum, as in 01
BANDWIDTH   <- 0.35                       # the production KDE bandwidth
KAPPA       <- 1 / BANDWIDTH^2            # = 8.16
SH_LMAX     <- LMAX_DATA                  # coefficients to l = 20, as stored

# vMF kernel weight per degree, l = 0..SH_LMAX. The exponentially scaled Bessel
# function keeps the ratio exact without overflow.
vmf_weight <- function(kappa, lmax = SH_LMAX)
  besselI(kappa, (0:lmax) + 0.5, expon.scaled = TRUE) /
    besselI(kappa, 0.5, expon.scaled = TRUE)

W_L <- vmf_weight(KAPPA)

# The production chain re-samples the grid density onto the DH grid with a
# normalised kernel exp(50 * cos(angle)) -- a second vMF smoothing, kappa = 50
# (kde_vector_to_dh_grid() in SPHARM_analysis/.../kde_to_spharm.py). Stage 30
# shows that this, and only this, is what separates the closed form from the
# production coefficients, so it is folded into the closed form here.
RESAMPLE_KAPPA <- 50
DEGREE_FACTOR  <- vmf_weight(RESAMPLE_KAPPA)

# --- the 28 features -----------------------------------------------------------
# The 43 admissible triples at lmax = 6, minus the 15 that vanish identically for
# a real field: odd l1+l2+l3 WITH a repeated degree (the Wigner-3j terms pair
# and cancel). These are exactly the 15 columns 01's zero-variance filter drops,
# checked against 01's own output in stage 30.

TRIPLES_ALL <- build_triples(BISPEC_LMAX)
.is_null_triple <- function(tr) {
  l <- as.integer(strsplit(sub("^B_", "", tr$name), "_")[[1]])
  sum(l) %% 2L == 1L && anyDuplicated(l) > 0L
}
TRIPLES <- Filter(Negate(.is_null_triple), TRIPLES_ALL)
FEATURES <- vapply(TRIPLES, `[[`, "", "name")
stopifnot(length(FEATURES) == 28L)

# --- real spherical harmonics --------------------------------------------------

# For unit rows U (N x 3), call f(l, m, Yc, Ys) for every l = 0..lmax, m = 0..l
# with the 4-pi normalised real harmonics (no Condon-Shortley phase) evaluated at
# the N points. Ys is NULL for m = 0. Standard stable three-term recursion.
.sh_real_each <- function(U, lmax, f) {
  x  <- U[, 3]
  s  <- sqrt(pmax(0, 1 - x * x))
  ph <- atan2(U[, 2], U[, 1])
  pmm <- rep(1, length(x))
  for (m in 0:lmax) {
    if (m == 1L) pmm <- sqrt(3) * s
    else if (m >= 2L) pmm <- pmm * sqrt((2 * m + 1) / (2 * m)) * s
    cm <- if (m == 0L) NULL else cos(m * ph)
    sm <- if (m == 0L) NULL else sin(m * ph)
    p2 <- NULL; p1 <- pmm
    for (l in m:lmax) {
      if (l == m + 1L) {
        p0 <- p1; p1 <- sqrt(2 * m + 3) * x * pmm; p2 <- p0
      } else if (l >= m + 2L) {
        a <- sqrt((4 * l * l - 1) / (l * l - m * m))
        b <- sqrt((2 * l + 1) * ((l - 1)^2 - m * m) / ((2 * l - 3) * (l * l - m * m)))
        pn <- a * x * p1 - b * p2
        p2 <- p1; p1 <- pn
      }
      if (m == 0L) f(l, m, p1, NULL) else f(l, m, p1 * cm, p1 * sm)
    }
  }
  invisible(NULL)
}

# Closed-form coefficients for R replicate cores of n scars each.
# U holds the n * R unit directions replicate by replicate (rows 1..n are
# replicate 1). Returns an R x 882 matrix in the SHTOOLS real layout.
#   weight  per-degree multiplier, l = 0..SH_LMAX (default: vMF x resampling)
analytic_cilm <- function(U, n, weight = W_L * DEGREE_FACTOR) {
  R  <- nrow(U) %/% n
  stopifnot(R * n == nrow(U))
  CF <- matrix(0, R, 2L * 441L)
  k  <- 1 / sqrt(4 * pi)                  # 4-pi normalised -> orthonormal
  .sh_real_each(U, SH_LMAX, function(l, m, Yc, Ys) {
    CF[, cf_c0(l, m)] <<- weight[l + 1L] * k * colMeans(matrix(Yc, n, R))
    if (!is.null(Ys))
      CF[, cf_c1(l, m)] <<- weight[l + 1L] * k * colMeans(matrix(Ys, n, R))
  })
  CF
}

# --- the bispectrum, many cores at once ----------------------------------------
# Row-wise equivalent of bispectrum_features(cilm_to_complex(cf, 6), TRIPLES)
# -- the same arithmetic, vectorised over replicates. Checked against the
# per-row functions below at source time.
A00 <- 1 / sqrt(4 * pi)                   # a_00 of a unit-mass density
bispec_rows <- function(CF, triples = TRIPLES) {
  A <- matrix(0 + 0i, nrow(CF), (BISPEC_LMAX + 1L)^2)
  for (l in 0:BISPEC_LMAX) {
    A[, lm_index(l, 0)] <- complex(real = CF[, cf_c0(l, 0)], imaginary = 0)
    if (l >= 1) for (m in 1:l) {
      cc <- CF[, cf_c0(l, m)]; ss <- CF[, cf_c1(l, m)]
      A[, lm_index(l,  m)] <- complex(real = cc, imaginary = -ss) / sqrt(2)
      A[, lm_index(l, -m)] <- ((-1)^m) * complex(real = cc, imaginary = ss) / sqrt(2)
    }
  }
  out <- vapply(triples, function(tr)
    Re(tr$iL * as.vector((A[, tr$i1, drop = FALSE] * A[, tr$i2, drop = FALSE] *
                          A[, tr$i3, drop = FALSE]) %*% tr$w)),
    numeric(nrow(CF)))
  if (!is.matrix(out)) out <- matrix(out, nrow = 1L)
  colnames(out) <- vapply(triples, `[[`, "", "name")
  out
}

# the 28 features of one core from its unit directions U (n x 3), through the
# closed-form coefficients: the one path for real and random cores alike
core_features <- function(U, weight = W_L * DEGREE_FACTOR)
  bispec_rows(analytic_cilm(U, nrow(U), weight))

# n uniform directions for each of R replicates, replicate by replicate -- the
# sampler of the SPI / ER / IR baseline (rand_unit(): normal vectors,
# normalised), R times over
rand_units <- function(n, R) {
  M <- matrix(stats::rnorm(3L * n * R), n * R, 3L)
  M / sqrt(rowSums(M^2))
}

# Mahalanobis D^2 of each row of X about a null (mean, covariance), through the
# correlation matrix for conditioning and a pseudo-inverse when it is near
# singular: eigenvalues below PINV_TOL x the largest are dropped.
PINV_TOL <- 1e-10
null_fit <- function(X) {
  mu <- colMeans(X); sdv <- apply(X, 2, stats::sd)
  C  <- stats::cor(X)
  e  <- eigen(C, symmetric = TRUE)
  keep <- e$values > PINV_TOL * e$values[1]
  list(mean = mu, sd = sdv, cov = stats::cov(X), cor = C,
       vec = e$vectors[, keep, drop = FALSE], val = e$values[keep],
       rank = sum(keep), cond = e$values[1] / e$values[length(e$values)])
}
mahal2 <- function(X, fit) {
  Z <- sweep(sweep(X, 2, fit$mean), 2, fit$sd, "/")
  P <- Z %*% fit$vec
  rowSums(sweep(P^2, 2, fit$val, "/"))
}

# --- self-tests (cheap, run on every source) -----------------------------------
local({
  set.seed(PROJECT_SEED)
  # (1) addition theorem, every degree to 20:
  #     sum_m Yc(x)Yc(y) + Ys(x)Ys(y) = (2l+1) P_l(x . y)  (4-pi normalisation)
  U <- rand_units(2L, 1L)
  acc <- numeric(SH_LMAX + 1L)
  .sh_real_each(U, SH_LMAX, function(l, m, Yc, Ys) {
    acc[l + 1L] <<- acc[l + 1L] + Yc[1] * Yc[2] +
      (if (is.null(Ys)) 0 else Ys[1] * Ys[2])
  })
  t <- sum(U[1, ] * U[2, ]); P <- numeric(SH_LMAX + 1L); P[1] <- 1; P[2] <- t
  for (l in 2:SH_LMAX) P[l + 1L] <- ((2 * l - 1) * t * P[l] - (l - 1) * P[l - 1L]) / l
  if (max(abs(acc - (2 * (0:SH_LMAX) + 1) * P)) > 1e-9)
    stop("real spherical harmonics fail the addition theorem")

  # (2) the vectorised bispectrum equals 01's per-row functions
  U  <- rand_units(12L, 3L)
  CF <- analytic_cilm(U, 12L)
  ref <- t(apply(CF, 1, function(cf) bispectrum_features(
    cilm_to_complex(cf, lmax = BISPEC_LMAX), TRIPLES)))
  if (max(abs(bispec_rows(CF) - ref)) > 1e-13 * max(abs(ref)))
    stop("bispec_rows() disagrees with bispectrum_features(cilm_to_complex())")

  # (3) rotation invariance of the whole chain
  Q  <- qr.Q(qr(matrix(stats::rnorm(9), 3)))
  B0 <- bispec_rows(analytic_cilm(U, 12L))
  B1 <- bispec_rows(analytic_cilm(U %*% t(Q), 12L))
  if (max(abs(B0 - B1)) > 1e-10 * max(abs(B0)))
    stop("closed-form bispectrum is not rotation invariant")
})
