# R/null_model/22_gradients_simulate.R
# -----------------------------------------------------------------------------
# Simulate the six synthetic gradients: every step, every scar count 3..40,
# by subsampling and, as a cross-check, by fresh generation.
#
# SUBSAMPLING is the primary method. At each n, D_DRAWS draws each pick one of
# R_REAL 40-scar realisations at random and keep a random n-subset of its scars.
# Scars are never removed in a fixed order -- that would tie n to which scars
# survive -- and a random subset reads naturally as partial preservation of one
# knapping event.
#
# FRESH GENERATION at every n is the cross-check: D_DRAWS new n-scar
# configurations from the same rule. Where the rule fixes a count (polarity
# flips round(f x n) scars) the two can differ at small n through rounding; the
# comparison stage reports how much.
#
# Parallel over (family, step). The cache is keyed on the generator and compute
# files' md5 sums and on every constant, so any change to how scars are made or
# measured forces a rerun, and nothing else does.
#
# Runtime: about 4 min on 12 workers; seconds when cached.
#
# Output: results/gradients/gradient_sim.rds        curves + the n = 20 draws
#         results/gradients/gradient_curves.csv     median and IQR per
#                                                   family x step x n x method x parameter
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_compute.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
})

t0 <- proc.time()[["elapsed"]]
GRAD_DIR <- function(...) {
  p <- here::here("results", "gradients", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

SPEC <- list(
  md5 = unname(tools::md5sum(c(here::here("R", "null_model", "gradient_generator.R"),
                               here::here("R", "null_model", "gradient_compute.R")))),
  steps = lapply(gradient_families(), gradient_steps),
  R_REAL = R_REAL, D_DRAWS = D_DRAWS, N_AXIS = N_AXIS, N_MATRIX = N_MATRIX,
  seed = GRADIENT_SEED)

RDS <- GRAD_DIR("gradient_sim.rds")
cached <- if (file.exists(RDS)) readRDS(RDS) else NULL

if (is.null(cached) || !identical(cached$spec, SPEC)) {
  jobs <- unlist(lapply(gradient_families(), function(f)
    lapply(seq_along(gradient_steps(f)), function(s) list(family = f, step = s))),
    recursive = FALSE)

  # worker-side functions carry globalenv, never this script's environment, so
  # the cluster handle is never serialised into a job
  init_fun <- function(root) {
    setwd(root)
    suppressPackageStartupMessages(library(dplyr))
    source(file.path(root, "R", "null_model", "gradient_compute.R"))
    NULL
  }
  job_fun <- function(j) run_gradient_job(j$family, j$step)
  environment(init_fun) <- globalenv()
  environment(job_fun)  <- globalenv()

  n_core <- max(1L, min(12L, parallel::detectCores() - 2L))
  run_all_jobs <- function() {
    cl <- parallel::makeCluster(n_core)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, init_fun, here::here())
    parallel::parLapplyLB(cl, jobs, job_fun)
  }
  res <- run_all_jobs()

  cached <- list(spec = SPEC,
                 curves = dplyr::bind_rows(lapply(res, `[[`, "curves")),
                 draws20 = dplyr::bind_rows(lapply(res, `[[`, "draws20")))
  saveRDS(cached, RDS, compress = "xz")
}

readr::write_csv(cached$curves, GRAD_DIR("gradient_curves.csv"))
cat(sprintf("  22 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
