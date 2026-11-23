# spharm_power.R -- the spherical-harmonic power spectrum of a set of unit
# vectors, and the two-group W*d test with Freedman-Lane permutation that the
# group tests of the pair-mean spectrum (pair_mean.R) use.
#
# The power spectrum is now used only to check the closed-form coefficients
# against the production SPHARM chain (sh_coef_check.R) and as the published
# form in the false-positive simulation (NP_dir, sh_false_pos.R).
#
# Coefficients are the closed-form expansion of the von Mises-Fisher kernel
# density of the vectors (Funk-Hecke): a_lm = w_l mean_i Y_lm(x_i), with
# w_l = I_{l+1/2}(kappa) / I_{1/2}(kappa), kappa = 1 / BANDWIDTH^2, times the
# factor of the kappa = RESAMPLE_KAPPA resampling of the production chain. They
# are stored in the SHTOOLS real layout (882 columns, l <= 20; cosine terms in
# component 0, sine terms in component 1; orthonormal real harmonics without
# the Condon-Shortley phase) and have unit mass, a_00 = 1/sqrt(4 pi). The power
# of degree l is P_l = sum_m a_lm^2, l = 1..6.

BANDWIDTH      <- 0.35                   # the production KDE bandwidth
KAPPA          <- 1 / BANDWIDTH^2        # = 8.16; also the concentration of the vMF
                                         # perturbation in the false-positive simulation
RESAMPLE_KAPPA <- 50                     # resampling kernel of the production chain
SH_LMAX        <- 20L                    # degrees of the coefficient layout
POWER_LMAX     <- 6L                     # degrees of the power spectrum

# 1-based column of coefficient (l, m) in the 882-column layout
N_DATA <- SH_LMAX + 1L
cf_c0 <- function(l, m) 0L * 441L + l * N_DATA + m + 1L
cf_c1 <- function(l, m) 1L * 441L + l * N_DATA + m + 1L
A00 <- 1 / sqrt(4 * pi)                  # a_00 of a unit-mass density

# vMF kernel weight per degree, l = 0..lmax (exponentially scaled Bessel ratio)
vmf_weight <- function(kappa, lmax = SH_LMAX)
  besselI(kappa, (0:lmax) + 0.5, expon.scaled = TRUE) /
    besselI(kappa, 0.5, expon.scaled = TRUE)

W_L           <- vmf_weight(KAPPA)
DEGREE_FACTOR <- vmf_weight(RESAMPLE_KAPPA)
SH_WEIGHT     <- W_L * DEGREE_FACTOR

# For unit rows U (N x 3), call f(l, m, Yc, Ys) for every l = 0..lmax, m = 0..l
# with the 4-pi normalised real harmonics (no Condon-Shortley phase) at the N
# points. Ys is NULL for m = 0. Standard stable three-term recursion.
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

# Coefficients of R cores of n vectors each, degrees 0..lmax. U holds the
# n * R unit vectors core by core (rows 1..n are core 1). Returns R x 882.
sh_coef <- function(U, n, weight = SH_WEIGHT, lmax = POWER_LMAX) {
  R  <- nrow(U) %/% n
  stopifnot(R * n == nrow(U))
  CF <- matrix(0, R, 2L * 441L)
  k  <- 1 / sqrt(4 * pi)                  # 4-pi normalised -> orthonormal
  .sh_real_each(U, lmax, function(l, m, Yc, Ys) {
    CF[, cf_c0(l, m)] <<- weight[l + 1L] * k * colMeans(matrix(Yc, n, R))
    if (!is.null(Ys))
      CF[, cf_c1(l, m)] <<- weight[l + 1L] * k * colMeans(matrix(Ys, n, R))
  })
  CF
}

# The same for a list of cores of different scar counts, in one pass over all
# vectors (equal to sh_coef() core by core up to rounding).
sh_coef_list <- function(Ulist, weight = SH_WEIGHT, lmax = POWER_LMAX) {
  n  <- vapply(Ulist, nrow, 1L)
  U  <- do.call(rbind, Ulist)
  id <- rep.int(seq_along(Ulist), n)
  CF <- matrix(0, length(Ulist), 2L * 441L)
  k  <- 1 / sqrt(4 * pi)
  .sh_real_each(U, lmax, function(l, m, Yc, Ys) {
    CF[, cf_c0(l, m)] <<- weight[l + 1L] * k * rowsum(Yc, id, reorder = FALSE)[, 1] / n
    if (!is.null(Ys))
      CF[, cf_c1(l, m)] <<- weight[l + 1L] * k * rowsum(Ys, id, reorder = FALSE)[, 1] / n
  })
  CF
}

# the columns of each degree l = 1..POWER_LMAX
POWER_COLS <- lapply(1:POWER_LMAX, function(l)
  c(vapply(0:l, function(m) cf_c0(l, m), 1L),
    vapply(seq_len(l), function(m) cf_c1(l, m), 1L)))
POWER_FEATURES <- paste0("P_", 1:POWER_LMAX)

# P_l = sum_m a_lm^2 per row of a coefficient matrix
power_rows <- function(CF) {
  out <- vapply(POWER_COLS, function(ix) rowSums(CF[, ix, drop = FALSE]^2),
                numeric(nrow(CF)))
  if (!is.matrix(out)) out <- matrix(out, nrow = 1L)
  colnames(out) <- POWER_FEATURES
  out
}

# n uniform directions for each of R cores, core by core (normal vectors,
# normalised)
rand_units <- function(n, R) rand_unit(n * R)


# Two-group W*d for Euclidean distances, |mean1 - mean2|^2 / (tr S1 / n1 +
# tr S2 / n2) (= WdStar::WdS), on K permutations stacked column-wise:
# E is N x (p * K).
wd_stack <- function(E, g1, p) {
  n1 <- sum(g1); n2 <- sum(!g1)
  a1 <- colSums(E[g1, , drop = FALSE]);  a2 <- colSums(E[!g1, , drop = FALSE])
  q1 <- colSums(E[g1, , drop = FALSE]^2); q2 <- colSums(E[!g1, , drop = FALSE]^2)
  m1 <- a1 / n1; m2 <- a2 / n2
  K <- length(a1) / p
  d2 <- colSums(matrix((m1 - m2)^2, p, K))
  t1 <- colSums(matrix((q1 - n1 * m1^2) / (n1 - 1), p, K))
  t2 <- colSums(matrix((q2 - n2 * m2^2) / (n2 - 1), p, K))
  d2 / (t1 / n1 + t2 / n2)
}

# Freedman-Lane: residualise X on the design, permute the residual rows,
# re-residualise, recompute. perms: N x K, one permutation per column.
#
# A permutation that reproduces the observed partition gives a statistic equal
# to the observed one in exact arithmetic, but the two can differ by ~1e-16
# after floating-point summation in a different order, so a strict `>=` counts
# such ties on some platforms and not on others. They are counted as ties by
# a relative tolerance of FL_TIE_TOL.
FL_TIE_TOL <- 1e-9
fl_p <- function(X, Dsg, g1, perms) {
  Q <- qr.Q(qr(Dsg))
  E0 <- X - Q %*% crossprod(Q, X)
  obs <- wd_stack(E0, g1, ncol(X))
  N <- nrow(X); K <- ncol(perms)
  Eb <- E0[as.vector(perms), , drop = FALSE]
  Eb <- matrix(aperm(array(Eb, c(N, K, ncol(X))), c(1, 3, 2)), N, ncol(X) * K)
  Eb <- Eb - Q %*% crossprod(Q, Eb)
  pb <- wd_stack(Eb, g1, ncol(X))
  c(stat = obs, p = (1 + sum(pb >= obs - FL_TIE_TOL * abs(obs))) / (K + 1))
}

# Haar-uniform rotation in SO(3)
rand_rotation <- function() {
  q <- qr(matrix(stats::rnorm(9), 3L))
  Q <- qr.Q(q) %*% diag(sign(diag(qr.R(q))))
  if (det(Q) < 0) Q[, 1] <- -Q[, 1]
  Q
}

# one vMF draw about every row of M (unit rows), Wood (1994); kappa = Inf
# returns M
rvmf_about <- function(M, kappa) {
  if (!is.finite(kappa)) return(M)
  N <- nrow(M)
  u <- stats::runif(N)
  w <- 1 + log(u + (1 - u) * exp(-2 * kappa)) / kappa
  G <- matrix(stats::rnorm(3L * N), N, 3L)
  G <- G - rowSums(G * M) * M
  G <- G / sqrt(rowSums(G^2))
  w * M + G * sqrt(pmax(0, 1 - w^2))
}
