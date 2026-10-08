# rarefied_models.R -- the organisation models the rarefied-index simulations
# share: one model per index, each set by one number, at a weak and a strong
# level.
#
#   SPI  directions von Mises-Fisher about MU (weak kappa = 1, strong 2)
#   ER   the same, each scar given a random sign: an opposed spread about one
#        axis (weak kappa = 1, strong 3)
#   IR   azimuth uniform, angle off a plane N(0, sigma) (weak 0.6, strong 0.3 rad)
#
# The vMF sampler is Wood (1994) on the base R generator, so every block
# reproduces from its seed.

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
