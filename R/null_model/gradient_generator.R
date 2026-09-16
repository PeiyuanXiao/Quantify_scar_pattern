# R/null_model/gradient_generator.R
# -----------------------------------------------------------------------------
# Six controlled gradients of scar pattern on one synthetic core.
#
# WHY THIS EXISTS. What each parameter registers used to be shown on our own
# experimental cores, which invites the objection "these are your cores, why
# should I trust the result on mine?". These gradients answer it with geometry:
# every scar is generated to a stated rule, so any claim about what a parameter
# does is a claim about the rule, not about an assemblage.
#
# STANDALONE. Base R only, no project code. Source it anywhere:
#   source("gradient_generator.R")
#   g <- generate_gradient("polarity", 0.25, n = 40, seed = 1)
#   g$S   # n x 3 start points      g$V   # n x 3 unit directions
#
# THE SYNTHETIC CORE, identical for every gradient
#   plan outline   a circle of radius 1 in the z = 0 plane
#   junction plane z = 0, unit normal +z
#   starts         jittered by N(0, 0.04) radially and vertically, so no
#                  configuration is degenerate
#   directions     unit vectors, never scaled
#
# THE SIX FAMILIES. Each varies ONE aspect of the pattern and holds the rest at
# a stated neutral setting, so a response in the matrix can be read as the
# parameter's own sensitivity and not as a coupling the design put in.
#
#   polarity     SPI     starts over the flaking surface; directions a tight
#                        cluster (von Mises-Fisher, kappa = 40, about 13 deg)
#                        on one in-plane axis; a fraction of scars, 0 to 50%,
#                        flipped to the opposite pole
#   dispersion   Elong   starts over the surface; directions bipolar on one
#                        axis (random sign), spread IN THE JUNCTION PLANE by a
#                        uniform half-width of 0 to 90 deg. At 90 every azimuth
#                        is covered: isotropic in plan view.
#   filling      Iso     starts over the surface; directions uniform in azimuth
#                        and spread OUT OF THE PLANE by a band half-width of 0 to
#                        90 deg. At 0 a flat girdle, at 90 uniform on the sphere.
#   start_org    P_gird  starts on an arc of the periphery, half-width 10 to 180
#                        deg (one platform to the full girdle); directions in the
#                        plane, anywhere in the half-plane pointing ONTO the core
#   radial       CPI     starts round the whole periphery; directions in the
#                        plane at a set angle to the OUTWARD radial, 180 deg
#                        (centripetal) through 90 (chordal, either sense) to 0
#                        (centrifugal), with N(0, 10 deg) scatter
#   plunge       PRA     starts round the periphery; directions aimed at the
#                        centre in plan (N(0, 10 deg) scatter) and plunging below
#                        the junction plane by 0 to 90 deg (N(0, 5 deg) scatter,
#                        folded into 0..90)
#
# TWO DEFINITIONS WERE TIGHTENED FROM THEIR PLAIN-LANGUAGE LABELS, deliberately.
#   * "Angular dispersion, concentrated -> isotropic" and "spherical filling,
#     single axis -> multi-directional" would, if both ran to a full sphere,
#     move SPI, Elong and Iso together and be the same gradient twice. They are
#     separated along the eigenvalues instead: dispersion widens the directions
#     within the plane (lambda2 grows against lambda1, lambda3 stays near 0), and
#     filling starts from that flat spread and fills the third axis (lambda3
#     grows). Polarity ends where dispersion begins -- one tight, opposed axis --
#     so the three direction gradients form one continuous path.
#   * Start-point organisation does not use isotropic directions. Scars cannot be
#     struck off a core, so directions are confined to the half-plane pointing
#     onto it. That makes SPI fall as the girdle closes -- a physical coupling
#     reported as such, not designed away.
#
# SEEDS. gradient_seed() maps (family, step, realisation, stream) to one
# integer, so a figure, the simulation and a reader rerunning either get the
# same scars.
# -----------------------------------------------------------------------------

GRADIENT_SEED    <- 20260915L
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
    label = "Angular dispersion", target = "Elong", kind = "direction",
    from = "one axis", to = "every azimuth",
    axis_label = "in-plane spread about the axis, half-width (deg)",
    steps = seq(0, 90, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_surface(n)
      psi <- stats::runif(n, -x, x) * .DEG + pi * stats::rbinom(n, 1, 0.5)
      list(S = S, V = .flat_dir(psi))
    }),

  filling = list(
    label = "Spherical filling", target = "Iso", kind = "direction",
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

  start_org = list(
    label = "Start-point organisation", target = "P_gird", kind = "position",
    from = "one platform", to = "full girdle",
    axis_label = "arc of the periphery holding the starts, half-width (deg)",
    steps = seq(10, 180, length.out = 21), display = identity,
    generate = function(n, x) {
      S <- .pos_arc(n, x)
      inward <- atan2(-S[, 2], -S[, 1])
      list(S = S, V = .flat_dir(inward + stats::runif(n, -90, 90) * .DEG))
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

gradient_seed <- function(family, step, r = 0L,
                          stream = c("realisation", "subsample", "independent",
                                     "thumbnail")) {
  stream <- match.arg(stream)
  fi <- match(family, gradient_families())
  si <- match(stream, c("realisation", "subsample", "independent", "thumbnail"))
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
