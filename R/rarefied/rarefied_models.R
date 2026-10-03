# R/rarefied/rarefied_models.R
# -----------------------------------------------------------------------------
# The simple organisation models the rarefied-index simulations share: one
# model per index, each set by one number, at a weak and a strong level. Sourced by
# 01_scar_count_bias.R and 03_false_positive_groups.R, so both simulate cores
# the same way.
#
#   SPI    directions von Mises-Fisher about MU, concentration kappa
#          (weak kappa = 1, strong kappa = 2)
#   ER  the same, each scar then given a random sign: an opposed (bipolar)
#          spread about one axis (weak kappa = 1, strong 3)
#   IR    directions near a plane: azimuth uniform, angle off the plane
#          N(0, sigma) (weak sigma = 0.6 rad, strong 0.3 rad)
#
# Each model sets the one parameter it is built for; only that parameter is
# read off it. All three parameters are rotation-invariant, so the choice of
# MU changes nothing.
#
# THE vMF SAMPLER IS BASE R, on purpose. These models used to call
# Directional::rvmf, which ignores set.seed() (Rfast draws from its own
# generator), so the SPI and ER blocks came out different on every run.
# rvmf_unit() is Wood's (1994) algorithm on R's own generator -- the same one
# R/null_model/gradient_generator.R uses -- so every block reproduces from its
# seed. Changed 2026-09-30.
# -----------------------------------------------------------------------------

M_PARAMS <- c("SPI", "ER", "IR")

MU <- c(1, 0, 0)

# von Mises-Fisher on S^2, Wood (1994): w = 1 + log(u + (1-u) e^{-2k}) / k
rvmf_unit <- function(n, kappa, mu = MU) {
  mu <- mu / sqrt(sum(mu^2))
  u <- stats::runif(n)
  w <- 1 + log(u + (1 - u) * exp(-2 * kappa)) / kappa
  G <- matrix(stats::rnorm(3L * n), n, 3L)
  G <- G - outer(as.vector(G %*% mu), mu)
  G <- G / sqrt(rowSums(G^2))
  outer(w, mu) + G * sqrt(pmax(0, 1 - w^2))
}

near_plane <- function(n, sigma) {
  phi <- stats::runif(n, 0, 2 * pi)
  e   <- stats::rnorm(n, 0, sigma)
  cbind(cos(e) * cos(phi), cos(e) * sin(phi), sin(e))
}

M_MODELS <- list(
  SPI   = list(level = c(weak = 1, strong = 2),
               gen = function(n, k) rvmf_unit(n, k)),
  ER = list(level = c(weak = 1, strong = 3),
               gen = function(n, k) rvmf_unit(n, k) * sample(c(-1, 1), n, TRUE)),
  IR   = list(level = c(weak = 0.6, strong = 0.3),
               gen = function(n, s) near_plane(n, s)))
