# R/null_model/spi_exact.R
# -----------------------------------------------------------------------------
# The EXACT finite-n null distribution of unit-vector SPI, with no simulation.
#
# SPI = |sum v_i| / n for n unit vectors uniform on S^2. The resultant length
# r = |sum v_i| is Rayleigh's random flight in three dimensions (Rayleigh 1919;
# Treloar 1946), and its distribution follows from the characteristic function
# of one unit step, phi(k) = sin(k) / k. For any spherically symmetric vector in
# R^3,
#
#     P(r <= R) = (2/pi) * int_0^Inf phi(k)^n * ( sin(kR)/k - R cos(kR) ) dk .
#
# (Check at n = 1: the integral gives 0 below R = 1 and 1 above it, as it must
# for a single unit step.)
#
# WHY THIS AND NOT THE chi-square LIMIT. n * SPI^2 -> chisq(3)/3 is true only as
# n grows. At n = 3 the limit puts the upper 95% bound at 1.019 -- above SPI's
# maximum of 1 -- and it is still 0.058 high at n = 4. The integral above is
# exact at every n, so it can stand as SPI's PRIMARY baseline from n = 3 up,
# with the simulation demoted to what it should be: an independent check of it.
# Treloar's closed polynomial form is exact too, but it is an alternating sum of
# binomial terms that loses all precision in double arithmetic past n of about
# 15, and no multiple-precision package is available here; the integral has no
# such cancellation.
#
# NUMERICS. The integrand oscillates, so it is integrated one pi-wide piece at a
# time up to a cut-off K chosen from the tail bound
#     |int_K^Inf| <~ (1 + R) K^(1-n) / (n - 1)
# set to 1e-9. That makes n = 3 the slow case (about 10^4 pieces) and n >= 6
# nearly free. Near k = 0 the bracket cancels to R^3 k^2 / 3 and the series is
# used instead, so there is no 0/0.
#
# Validated in 10_baseline_table.R against 5000-replicate simulation at every n.
# -----------------------------------------------------------------------------

.spi_integrand <- function(k, n, R) {
  out <- numeric(length(k))
  small <- k < 1e-4
  kk <- k[!small]
  out[!small] <- (sin(kk) / kk)^n * (sin(kk * R) / kk - R * cos(kk * R))
  out[small] <- R^3 * k[small]^2 / 3
  out
}

# P(SPI <= s) for n unit vectors
spi_cdf <- function(s, n) {
  if (s <= 0) return(0)
  if (s >= 1) return(1)
  R <- n * s
  # tail tolerance 1e-8 on the CDF: a quantile error of order 1e-8 / density,
  # four orders below the Monte Carlo error it is validated against, and it cuts
  # the n = 3 case to a third of the pieces 1e-9 would need
  K <- max(20, ((1 + R) / ((n - 1) * 1e-8))^(1 / (n - 1)))
  edges <- unique(c(seq(0, K, by = pi), K))
  tot <- sum(vapply(seq_len(length(edges) - 1L), function(j)
    stats::integrate(.spi_integrand, edges[j], edges[j + 1L], n = n, R = R,
                     rel.tol = 1e-10, abs.tol = 1e-13,
                     subdivisions = 200L)$value, numeric(1)))
  min(1, max(0, 2 / pi * tot))
}

# the p-quantile of SPI at n
spi_quantile <- function(p, n, lower = 1e-9, upper = 1 - 1e-9) {
  stats::uniroot(function(s) spi_cdf(s, n) - p, c(lower, upper),
                 tol = 1e-10)$root
}

# several quantiles at one n, bracketing each root with the previous one so the
# root-finder never searches the whole unit interval twice
spi_quantiles <- function(probs, n) {
  o <- order(probs)
  out <- numeric(length(probs))
  lo <- 1e-9
  for (i in o) {
    out[i] <- spi_quantile(probs[i], n, lower = lo)
    lo <- max(1e-9, out[i] - 1e-6)
  }
  out
}

# density by central difference, for the standard error of a simulated quantile
spi_density <- function(s, n, h = 1e-4) {
  (spi_cdf(min(s + h, 1), n) - spi_cdf(max(s - h, 0), n)) / (2 * h)
}
