# R/null_model/null_common.R
# -----------------------------------------------------------------------------
# Shared layer for the null-model and power evaluation of the six scar-pattern
# parameters. Nothing here redefines a parameter: every simulated replicate is
# pushed through the SAME functions the main analysis uses.
#
#   SPI, Elong, Iso   spharmlithic::compute_SPI / compute_EI   (as fabric.R)
#   P_gird            eig_desc(orientation_tensor(U)), 2*(l2-l3) (as p_gird.R)
#   CPI, PRA          ring_angles(S, v_hat, centre, normal)     (as cpi.R/pra.R)
#                     reduced to one number per specimen with median(), which is
#                     exactly what cpi.R and pra.R do.
#
# THE ONE SUBSTITUTION, stated plainly. On a real specimen CPI and PRA take
# their (centre, normal) from the peripheral outline mesh read out of the .igs
# file (outline_basis() in R/utils/iges.R). A synthetic replicate has no
# outline, so the basis is supplied exactly: centre = origin, normal = (0,0,1),
# with the start points placed on the unit circle in that plane. No other
# substitution is made; no parameter is reimplemented.
#
# WHAT THAT COSTS -- corrected 2026-09-14. This note previously said the exact
# basis made the comparison conservative, because outline-fitting error "can
# only widen the observed spread". That was wrong in two ways.
#
#   1. The null side is EXACT, not approximate, so there is no limit being
#      taken. SPI, Elong, Iso and P_gird are SO(3) invariants, so no basis
#      enters them at all. CPI and PRA do take a basis, but under the isotropic
#      direction null neither depends on which one: |v . n| is U(0,1) for ANY
#      unit n (hat-box), and the in-plane angle between a uniform direction and
#      ANY fixed in-plane reference is U(0,180) for any centre and any normal.
#      A misfitted outline would therefore reproduce exactly the same null
#      bands. Nothing about the null is idealised.
#
#   2. The error sits only on the OBSERVED side, and it is not conservative in
#      general. A perturbed centre or normal moves a measured CPI or PRA in
#      either direction, so its effect is to make separability calls near the
#      band edge unreliable in BOTH directions -- specimens wrongly inside as
#      readily as wrongly outside -- not to bias the comparison one way.
#
# The one place a direction can be signed is at a boundary, and CPI is there.
# CPI is capped at 180 deg and the observed peripheral cores sit at 150-180, so
# a perturbation of the basis can only move a near-ceiling per-scar angle DOWN,
# pulling the specimen median toward the null. For CPI, and only for CPI, basis
# error is therefore conservative -- it understates centripetality. PRA's
# observed values sit near 40 deg, in the interior of 0-90, where the
# perturbation is symmetric and simply adds noise.
#
# Practical consequence: treat the CPI margin as a floor, and treat any
# CPI or PRA specimen sitting within a hair of its band edge as undecided
# rather than decided. See R/null_model/09_summary_confound.R.
#
# Sourced by every stage of this module except the gradient generator, which
# stands alone. Writes nothing itself. It also sources and vouches for
# scar_baseline() (R/null_model/scar_baseline.R), the project-local lookup that
# reads results/baseline/.
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(spharmlithic)
})

# --- the baseline lookup ------------------------------------------------------
# scar_baseline() belongs to this project, not to spharmlithic: it reads
# results/baseline/, which this module's own simulation writes. It is sourced
# here so every stage downstream gets it, and then CHECKED, because an older
# copy of the same name is still exported by installed builds of spharmlithic
# from before it was moved. A stale installed copy reads CSVs shipped inside
# the package, which no longer track this project's results, so it would answer
# plausibly and wrongly. .GlobalEnv is searched before any attached package, so
# the source below wins -- but silently relying on search-path order is exactly
# the kind of thing that stops being true one refactor later.

source(here::here("R", "null_model", "scar_baseline.R"))

local({
  f <- get0("scar_baseline", mode = "function")
  ok <- !is.null(f) &&
    identical(attr(f, "scar_baseline_impl"), .SCAR_BASELINE_IMPL)
  if (!ok) {
    where <- if (is.null(f)) "nowhere -- it is not defined" else {
      e <- environment(f)
      if (isNamespace(e)) paste0("package '", environmentName(e), "'")
      else paste(utils::find("scar_baseline"), collapse = ", ")
    }
    stop("scar_baseline() does not resolve to this project's definition; it ",
         "resolves to ", where, ".\n",
         "  The authoritative version is R/null_model/scar_baseline.R, which ",
         "reads results/baseline/ directly.\n",
         "  If an installed spharmlithic still exports scar_baseline(), it ",
         "predates the move and carries its own stale copy of the baseline ",
         "CSVs; remove it from the package and reinstall, or at minimum do ",
         "not attach spharmlithic after sourcing null_common.R.",
         call. = FALSE)
  }
})

NULL_DIR <- function(...) {
  p <- here::here("results", "null_model", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}
NULL_FIG <- function(...) {
  p <- here::here("figures", "null_model", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

SEED       <- 20260914L
N_GRID     <- c(5L, 8L, 10L, 12L, 15L, 20L, 25L, 30L, 40L)
# The grid is extended in both directions, for two different reasons.
# DOWNWARD: the smallest SDG core carries 3 scars, and a band that stops at 5
# cannot be overlaid on it (04_figures.R).
# UPWARD: 10_baseline_table.R validates its fitted formulae OUT OF RANGE against
# the n = 80..200 rows, which no fit ever sees.
N_GRID_EXT <- c(3L, 4L, 50L, 60L, 80L, 100L, 140L, 200L)
N_REP      <- 5000L

PARAMS   <- c("SPI", "Elong", "Iso", "P_gird", "CPI", "PRA")
# theoretical range of each parameter (axis limits, relative band width)
PAR_RANGE <- c(SPI = 1, Elong = 1, Iso = 1, P_gird = 1, CPI = 180, PRA = 90)
# value each parameter takes as n -> Inf under the isotropic null (NA = none)
PAR_ASYMPTOTE <- c(SPI = 0, Elong = 0, Iso = 1, P_gird = 0, CPI = 90, PRA = 30)

# --- samplers -----------------------------------------------------------------

# n unit vectors uniform on S^2
rand_unit <- function(n) {
  M <- matrix(stats::rnorm(3L * n), n, 3L)
  M / sqrt(rowSums(M^2))
}

# the fixed start-point ring CPI and PRA are read against: n equally spaced
# points on the unit circle in the z = 0 plane. Deterministic, so a replicate
# randomises directions and nothing else.
RING_CENTRE <- c(0, 0, 0)
RING_NORMAL <- c(0, 0, 1)
ring_points <- function(n) {
  th <- 2 * pi * (seq_len(n) - 1) / n
  cbind(cos(th), sin(th), 0)
}

# Reflect directions into the inward-pointing hemisphere relative to their own
# start radius: the constrained null, in which a scar cannot point off the core.
# Reflection through the origin is a measure-preserving bijection between the
# two hemispheres, so the result is exactly uniform on the inward one.
inward_flip <- function(V, S, centre = RING_CENTRE) {
  R <- sweep(S, 2, centre)
  out <- rowSums(V * R) > 0
  V[out, ] <- -V[out, , drop = FALSE]
  V
}

# --- parameter evaluators: thin wrappers, no definitions ----------------------

par_fabric <- function(V) {
  ei <- compute_EI(V[, 1], V[, 2], V[, 3])
  c(SPI = compute_SPI(V[, 1], V[, 2], V[, 3]), Elong = ei$E, Iso = ei$I)
}

par_pgird <- function(U) {
  e <- eig_desc(orientation_tensor(U))
  2 * (e$lam[2] - e$lam[3])
}

# per-scar angles, straight out of geometry.R
par_ring_scars <- function(S, V) ring_angles(S, V, RING_CENTRE, RING_NORMAL)

# the per-specimen reduction cpi.R / pra.R apply
par_ring <- function(S, V) {
  a <- par_ring_scars(S, V)
  c(CPI = stats::median(a$cpi, na.rm = TRUE),
    PRA = stats::median(a$pra, na.rm = TRUE))
}

# --- block preparation ---------------------------------------------------------

# the z-scored block the main analysis tests (zblock() in the framework script):
# drop zero-variance columns, then scale
zblock <- function(X) {
  X <- as.matrix(X)
  X <- X[, apply(X, 2, stats::sd) >= 1e-12, drop = FALSE]
  scale(X)
}
