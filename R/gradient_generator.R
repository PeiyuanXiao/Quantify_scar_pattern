# gradient_generator.R -- five controlled gradients of scar pattern on one
# synthetic core (base R only).
#
# The synthetic core: a circular plan outline of radius 1 in the z = 0 plane,
# starts jittered by N(0, 0.04), unit directions. Each family varies one aspect
# of the pattern and holds the rest neutral:
#   polarity    SPI  vMF cluster (kappa 40) on one in-plane axis, 0-50% flipped
#   dispersion  ER   bipolar axis spread in the plane by a half-width of 0-90 deg
#   filling     IR   uniform azimuth, out-of-plane band half-width 0-90 deg
#   radial      CPI  periphery starts, in-plane angle to the outward radial 180-0
#   plunge      PRA  periphery starts aimed at the centre, plunging 0-90 deg
# gradient_seed() maps (family, step, realisation, stream) to one integer, so
# the simulation and any rerun get the same scars.

GRADIENT_SEED    <- 2226L  # = PROJECT_SEED
GRADIENT_N       <- 40L
CORE_RADIUS      <- 1
START_JITTER     <- 0.04
FLAT_SCATTER_DEG <- 3          # out-of-plane wobble of nominally in-plane directions

.DEG <- pi / 180

# von Mises-Fisher on S^2, Wood (1994): w = 1 + log(u + (1-u) e^{-2k}) / k
.rvmf_gradient <- function(n, mu, kappa) {
  mu <- mu / sqrt(sum(mu^2))
  u <- stats::runif(n)
  w <- 1 + log(u + (1 - u) * exp(-2 * kappa)) / kappa
  G <- matrix(stats::rnorm(3L * n), n, 3L)
  G <- G - outer(as.vector(G %*% mu), mu)
  G <- G / sqrt(rowSums(G^2))
  outer(w, mu) + G * sqrt(pmax(0, 1 - w^2))
}

# ---- start positions ---------------------------------------------------------

.pos_surface <- function(n) {
  r  <- 0.8 * CORE_RADIUS * sqrt(stats::runif(n))
  ph <- stats::runif(n, 0, 2 * pi)
  cbind(r * cos(ph), r * sin(ph), stats::rnorm(n, 0, START_JITTER))
}

# an arc of the periphery centred on the -x side; half_deg = 180 is the full ring
.pos_arc <- function(n, half_deg, centre_deg = 180) {
  ph <- (centre_deg + stats::runif(n, -half_deg, half_deg)) * .DEG
  r  <- CORE_RADIUS + stats::rnorm(n, 0, START_JITTER)
  cbind(r * cos(ph), r * sin(ph), stats::rnorm(n, 0, START_JITTER))
}

.pos_ring <- function(n) .pos_arc(n, 180)

# in-plane unit direction at azimuth psi, with a small out-of-plane wobble
.flat_dir <- function(psi) {
  e <- stats::rnorm(length(psi), 0, FLAT_SCATTER_DEG) * .DEG
  cbind(cos(e) * cos(psi), cos(e) * sin(psi), sin(e))
}

# ---- the families -------------------------------------------------------------

GRADIENTS <- list(

  polarity = list(
    label = "Polarity", target = "SPI", kind = "direction",
    from = "unipolar", to = "opposed",
    axis_label = "scars flipped to the opposite pole (%)",
    steps = (0:20) / 40, display = function(x) 100 * x,
    generate = function(n, x) {
      S <- .pos_surface(n)
      V <- .rvmf_gradient(n, c(1, 0, 0), 40)
      k <- round(x * n)
      if (k > 0) { i <- sample.int(n, k); V[i, ] <- -V[i, , drop = FALSE] }
      list(S = S, V = V)
    }),

  dispersion = list(
    label = "Angular dispersion", target = "ER", kind = "direction",
    from = "one axis", to = "every azimuth",
    axis_label = "in-plane spread about the axis, half-width (deg)",
    steps = seq(0, 90, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_surface(n)
      psi <- stats::runif(n, -x, x) * .DEG + pi * stats::rbinom(n, 1, 0.5)
      list(S = S, V = .flat_dir(psi))
    }),

  filling = list(
    label = "Spherical filling", target = "IR", kind = "direction",
    from = "flat girdle", to = "whole sphere",
    axis_label = "out-of-plane spread, half-width (deg)",
    steps = seq(0, 90, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_surface(n)
      z <- stats::runif(n, -sin(x * .DEG), sin(x * .DEG))
      ph <- stats::runif(n, 0, 2 * pi)
      s <- sqrt(pmax(0, 1 - z^2))
      list(S = S, V = cbind(s * cos(ph), s * sin(ph), z))
    }),

  radial = list(
    label = "Direction-radial", target = "CPI", kind = "position",
    from = "centripetal", to = "centrifugal",
    axis_label = "angle between removal and outward radial (deg)",
    steps = seq(180, 0, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_ring(n)
      outward <- atan2(S[, 2], S[, 1])
      side <- ifelse(stats::runif(n) < 0.5, -1, 1)
      a <- (x + stats::rnorm(n, 0, 10)) * .DEG
      list(S = S, V = .flat_dir(outward + side * a))
    }),

  plunge = list(
    label = "Plunge", target = "PRA", kind = "plunge",
    from = "in the plane", to = "perpendicular",
    axis_label = "plunge below the junction plane (deg)",
    steps = seq(0, 90, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_ring(n)
      az <- atan2(-S[, 2], -S[, 1]) + stats::rnorm(n, 0, 10) * .DEG
      b <- abs(x + stats::rnorm(n, 0, 5))
      b <- ifelse(b > 90, 180 - b, b) * .DEG
      list(S = S, V = cbind(cos(b) * cos(az), cos(b) * sin(az), -sin(b)))
    })
)

# ---- public API ---------------------------------------------------------------

gradient_families <- function() names(GRADIENTS)

gradient_steps <- function(family) GRADIENTS[[family]]$steps

FAMILY_INDEX <- c(polarity = 1L, dispersion = 2L, filling = 3L,
                  radial = 4L, plunge = 5L)

gradient_family_index <- function(family) unname(FAMILY_INDEX[family])

gradient_seed <- function(family, step, r = 0L,
                          stream = c("realisation", "subsample", "thumbnail")) {
  stream <- match.arg(stream)
  fi <- gradient_family_index(family)
  si <- match(stream, c("realisation", "subsample", "thumbnail"))
  as.integer(GRADIENT_SEED + si * 1e8 + fi * 1e6 + step * 1e4 + r)
}

# One configuration of `n` scars at gradient position `x`.
generate_gradient <- function(family, x, n = GRADIENT_N, seed = NULL) {
  if (!family %in% gradient_families())
    stop("unknown gradient family '", family, "'", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  g <- GRADIENTS[[family]]$generate(n, x)
  g$V <- g$V / sqrt(rowSums(g$V^2))        # unit length, never anything else
  c(g, list(family = family, x = x, n = n))
}

# The r-th full-size (40-scar) realisation at step index `step`: the object the
# simulation subsamples and the schematics draw.
gradient_realisation <- function(family, step, r) {
  x <- gradient_steps(family)[step]
  generate_gradient(family, x, GRADIENT_N,
                    seed = gradient_seed(family, step, r, "realisation"))
}
