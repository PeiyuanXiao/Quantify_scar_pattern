# null_model.R -- the random core of the SPI / ER / IR baseline and the fabric
# evaluator every unit shares. A random core is n unit directions uniform on
# the sphere; SPI, ER and IR are computed as spharmlithic computes them for the
# real specimens (SPI by spharmlithic itself, ER and IR by the arithmetic of its
# compute_ei(); fabric.R checks the two agree to the bit).

N_REP <- 5000L                          # random cores per scar count

PARAMS      <- c("SPI", "ER", "IR", "CPI", "PRA")
NULL_PARAMS <- c("SPI", "ER", "IR")       # the ones with a random baseline
# theoretical range of each parameter
PAR_RANGE <- c(SPI = 1, ER = 1, IR = 1, CPI = 180, PRA = 90)
# value each baseline parameter takes as n -> Inf under the isotropic null
PAR_ASYMPTOTE <- c(SPI = 0, ER = 0, IR = 1)

# n unit vectors uniform on S^2
rand_unit <- function(n) {
  M <- matrix(stats::rnorm(3L * n), n, 3L)
  M / sqrt(rowSums(M^2))
}

# the exact basis of a synthetic gradient core: CPI and PRA are read against
# the origin and the z = 0 plane
RING_CENTRE <- c(0, 0, 0)
RING_NORMAL <- c(0, 0, 1)

# SPI, ER, IR of the unit directions V (n x 3)
par_fabric <- function(V) {
  # the arithmetic of spharmlithic::compute_ei() without its one-row data
  # frame (three quarters of its time): T = t(U) %*% U / n, eigenvalues sorted
  # descending and clamped at 0. fabric.R checks the two agree to the bit.
  lam <- pmax(sort(eigen((t(V) %*% V) / nrow(V), symmetric = TRUE)$values,
                   decreasing = TRUE), 0)
  ok <- lam[1] > 1e-10
  c(SPI = spharmlithic::compute_spi(V[, 1], V[, 2], V[, 3]),
    ER = if (ok) 1 - lam[2] / lam[1] else NA_real_,
    IR = if (ok) lam[3] / lam[1] else NA_real_)
}
