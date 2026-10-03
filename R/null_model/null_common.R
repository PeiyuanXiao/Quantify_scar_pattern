# R/null_model/null_common.R
# -----------------------------------------------------------------------------
# Shared layer for the null model of the three direction parameters, SPI,
# ER and IR, and for the gradient models of all five. Nothing here
# redefines a parameter: every simulated replicate is pushed through the SAME
# functions the main analysis uses.
#
#   SPI, ER, IR   spharmlithic::compute_SPI / compute_EI   (as fabric.R)
#
# The null side is EXACT: SPI, ER and IR are SO(3) invariants, so no basis
# enters them, and a replicate is n unit directions uniform on the sphere.
#
# NULL_PARAMS is the set that is simulated and judged here; PARAMS is all five,
# for the gradient models, which report the value of every parameter. The two
# angles are read descriptively (R/debitage_params/cpi_pra_describe.R).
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

SEED       <- PROJECT_SEED     # R/utils/settings.R
N_GRID     <- c(5L, 8L, 10L, 12L, 15L, 20L, 25L, 30L, 40L)
# The grid is extended in both directions, for two different reasons.
# DOWNWARD: the smallest SDG core carries 3 scars, and a band that stops at 5
# cannot be overlaid on it (04_figures.R).
# UPWARD: 10_baseline_table.R validates its fitted formulae OUT OF RANGE against
# the n = 80..200 rows, which no fit ever sees.
N_GRID_EXT <- c(3L, 4L, 50L, 60L, 80L, 100L, 140L, 200L)
N_REP      <- 5000L

PARAMS      <- c("SPI", "ER", "IR", "CPI", "PRA")
NULL_PARAMS <- c("SPI", "ER", "IR")       # the ones with a random baseline
# the name a reader sees in a figure or a report; PARAMS stays the column key
PAR_NAME <- c(SPI = "SPI", ER = "ER", IR = "IR", CPI = "CPI", PRA = "PRA")
# theoretical range of each parameter (axis limits, relative band width)
PAR_RANGE <- c(SPI = 1, ER = 1, IR = 1, CPI = 180, PRA = 90)
# value each baseline parameter takes as n -> Inf under the isotropic null
PAR_ASYMPTOTE <- c(SPI = 0, ER = 0, IR = 1)

# --- samplers -----------------------------------------------------------------

# n unit vectors uniform on S^2
rand_unit <- function(n) {
  M <- matrix(stats::rnorm(3L * n), n, 3L)
  M / sqrt(rowSums(M^2))
}

# the exact basis of the synthetic gradient core: CPI and PRA of a gradient
# model are read against the origin and the z = 0 plane
RING_CENTRE <- c(0, 0, 0)
RING_NORMAL <- c(0, 0, 1)

# --- parameter evaluators: thin wrappers, no definitions ----------------------

par_fabric <- function(V) {
  ei <- compute_EI(V[, 1], V[, 2], V[, 3])
  c(SPI = compute_SPI(V[, 1], V[, 2], V[, 3]), ER = ei$E, IR = ei$I)
}



# --- block preparation ---------------------------------------------------------

# the z-scored block the main analysis tests (zblock() in the framework script):
# drop zero-variance columns, then scale
zblock <- function(X) {
  X <- as.matrix(X)
  X <- X[, apply(X, 2, stats::sd) >= 1e-12, drop = FALSE]
  scale(X)
}
