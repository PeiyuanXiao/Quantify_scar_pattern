# R/bispectrum/bispectrum_core.R
# -----------------------------------------------------------------------------
# The bispectrum machinery, in one place: Wigner-3j, the real SHTOOLS `cilm`
# layout -> complex a_lm, the admissible degree triples and the invariant
# B(l1,l2,l3) itself. The coefficients are used as they are: no power
# normalisation, so the features keep how concentrated the directions are.
#
# Sourced by R/null_model/bispec_common.R, which computes the coefficients in
# closed form and vectorises the features over many cores; the per-core
# functions here are its reference (checked at source time there).
#
# Defines: LMAX_DATA, N_DATA, USE_GSL, wigner3j_racah, wigner3j, lm_index,
#          cf_c0, cf_c1, cilm_to_complex, i_pow, build_triples,
#          bispectrum_features. Reads nothing, writes nothing.
# -----------------------------------------------------------------------------

LMAX_DATA <- 20L        # degrees stored in the files (power_l0..power_l20)

USE_GSL   <- requireNamespace("gsl", quietly = TRUE)  # auto: use gsl if present

# ==============================================================================
# 1. Wigner-3j symbol  (+ startup self-test)
# ==============================================================================

# Self-contained Racah formula, log-gamma stabilised (valid well beyond l=20).
wigner3j_racah <- function(j1, j2, j3, m1, m2, m3) {
  if (m1 + m2 + m3 != 0)                       return(0)
  if (j3 < abs(j1 - j2) || j3 > j1 + j2)       return(0)
  if (abs(m1) > j1 || abs(m2) > j2 || abs(m3) > j3) return(0)
  lf  <- function(n) lgamma(n + 1)
  tri <- lf(j1 + j2 - j3) + lf(j1 - j2 + j3) + lf(-j1 + j2 + j3) - lf(j1 + j2 + j3 + 1)
  fac <- lf(j1 + m1) + lf(j1 - m1) + lf(j2 + m2) + lf(j2 - m2) + lf(j3 + m3) + lf(j3 - m3)
  pref <- 0.5 * (tri + fac)
  kmin <- max(0, j2 - j3 - m1, j1 - j3 + m2)
  kmax <- min(j1 + j2 - j3, j1 - m1, j2 + m2)
  if (kmax < kmin) return(0)
  k <- kmin:kmax
  denom <- lf(k) + lf(j1 + j2 - j3 - k) + lf(j1 - m1 - k) + lf(j2 + m2 - k) +
           lf(j3 - j2 + m1 + k) + lf(j3 - j1 - m2 + k)
  s <- sum((-1)^k * exp(pref - denom))
  ((-1)^(j1 - j2 - m3)) * s
}

if (USE_GSL) {
  # GSL takes TWICE each angular momentum / projection.
  wigner3j <- function(j1, j2, j3, m1, m2, m3)
    gsl::coupling_3j(2*j1, 2*j2, 2*j3, 2*m1, 2*m2, 2*m3)
  message("Wigner-3j provider: gsl::coupling_3j")
} else {
  wigner3j <- wigner3j_racah
  message("Wigner-3j provider: built-in Racah formula (install `gsl` to use GSL)")
}

# startup self-test against analytic values
local({
  chk <- function(got, want, lab)
    if (abs(got - want) > 1e-9) stop(sprintf("Wigner-3j self-test FAILED: %s", lab))
  chk(wigner3j(1, 1, 0, 0, 0, 0), -1 / sqrt(3),   "(1 1 0;0 0 0)")
  chk(wigner3j(2, 2, 2, 0, 0, 0), -sqrt(2 / 35),  "(2 2 2;0 0 0)")
  chk(wigner3j(1, 1, 2, 1, -1, 0), 1 / sqrt(30),  "(1 1 2;1 -1 0)")
  chk(wigner3j(2, 2, 0, 0, 0, 0),  1 / sqrt(5),   "(2 2 0;0 0 0)")
  message("Wigner-3j self-test passed.")
})

# ==============================================================================
# 2. cilm (real, SHTOOLS layout) -> complex a_lm
# ==============================================================================
# Stored layout (verified against the files):
#   coeff_k  with  k = component*441 + l*21 + m ,  m = 0..l
#   component 0 = cosine / +m part, component 1 = sine / -m part.
# Standard real -> complex transform (a_{l,-m} = (-1)^m conj(a_{lm})):
#   a_{l,0}  = c0(l,0)
#   a_{l,m}  =  (c0(l,m) - i c1(l,m)) / sqrt(2)        (m > 0)
#   a_{l,-m} = (-1)^m (c0(l,m) + i c1(l,m)) / sqrt(2)  (m > 0)

N_DATA <- LMAX_DATA + 1L                       # 21
# 1-based linear index into the complex a_lm vector for (l, m), m in -l..l
lm_index <- function(l, m) l * l + l + m + 1L
# 1-based column index of coeff_k (k 0-based) -> R data column / vector slot
cf_c0 <- function(l, m) 0L * 441L + l * N_DATA + m + 1L
cf_c1 <- function(l, m) 1L * 441L + l * N_DATA + m + 1L

cilm_to_complex <- function(cf, lmax = LMAX_DATA) {
  A <- complex(length.out = (lmax + 1L)^2)
  for (l in 0:lmax) {
    A[lm_index(l, 0)] <- complex(real = cf[cf_c0(l, 0)], imaginary = 0)
    if (l >= 1) for (m in 1:l) {
      cc <- cf[cf_c0(l, m)]; ss <- cf[cf_c1(l, m)]
      A[lm_index(l,  m)] <- complex(real = cc, imaginary = -ss) / sqrt(2)
      A[lm_index(l, -m)] <- ((-1)^m) * complex(real = cc, imaginary = ss) / sqrt(2)
    }
  }
  A
}

# ==============================================================================
# 3. Bispectrum: pre-compute admissible triples + 3j weights once per lmax
# ==============================================================================

# i^L without floating residue (L integer)
i_pow <- function(L) switch(L %% 4L + 1L,
                            complex(real = 1,  imaginary = 0),
                            complex(real = 0,  imaginary = 1),
                            complex(real = -1, imaginary = 0),
                            complex(real = 0,  imaginary = -1))

build_triples <- function(lmax, lmin = 1L) {
  triples <- list()
  for (l1 in lmin:lmax) for (l2 in l1:lmax) {
    l3max <- min(l1 + l2, lmax)
    if (l2 > l3max) next
    for (l3 in l2:l3max) {
      if (l3 < abs(l1 - l2)) next
      i1 <- i2 <- i3 <- integer(0); w <- numeric(0)
      for (m1 in -l1:l1) for (m2 in -l2:l2) {
        m3 <- -(m1 + m2)
        if (abs(m3) > l3) next
        wv <- wigner3j(l1, l2, l3, m1, m2, m3)
        if (wv != 0) {
          i1 <- c(i1, lm_index(l1, m1))
          i2 <- c(i2, lm_index(l2, m2))
          i3 <- c(i3, lm_index(l3, m3))
          w  <- c(w, wv)
        }
      }
      triples[[length(triples) + 1L]] <- list(
        name = sprintf("B_%d_%d_%d", l1, l2, l3),
        i1 = i1, i2 = i2, i3 = i3, w = w, iL = i_pow(l1 + l2 + l3)
      )
    }
  }
  triples
}

bispectrum_features <- function(A, triples) {
  vapply(triples, function(tr) {
    s <- sum(tr$w * A[tr$i1] * A[tr$i2] * A[tr$i3])
    Re(tr$iL * s)
  }, numeric(1))
}
