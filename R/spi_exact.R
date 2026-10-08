# spi_exact.R -- the exact finite-n null distribution of unit-vector SPI.
#
# SPI = |sum v_i| / n for n unit vectors uniform on S^2. The resultant length
# r = |sum v_i| is Rayleigh's random flight in three dimensions (Rayleigh 1919;
# Treloar 1946); with the characteristic function of one step phi(k) = sin(k)/k,
#
#     P(r <= R) = (2/pi) * int_0^Inf phi(k)^n * ( sin(kR)/k - R cos(kR) ) dk .
#
# The integrand oscillates, so it is integrated one pi-wide piece at a time up
# to a cut-off K set from the tail bound (1 + R) K^(1-n) / (n - 1). Near k = 0
# the bracket cancels to R^3 k^2 / 3 and the series is used instead.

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
