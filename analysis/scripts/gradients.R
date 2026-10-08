# gradients.R -- the five synthetic gradients (gradient_generator.R) at 20
# scars per core. At every gradient step, D_DRAWS draws each pick one of R_REAL
# 40-scar realisations at random and keep a random 20 of its scars; the five
# parameters of every draw come from gradient_params(). Parallel over
# (family, step).
#
# Input : none
# Output: results/gradients/gradient_sim.rds (spec, curves, the n = 20 draws),
#         gradient_curves.csv (median and IQR per family x step x parameter)
# Seed  : gradient_seed(family, step, r, stream), from GRADIENT_SEED

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "gradients"

SPEC <- list(steps = lapply(gradient_families(), gradient_steps),
             R_REAL = R_REAL, D_DRAWS = D_DRAWS, N_MATRIX = N_MATRIX,
             seed = GRADIENT_SEED)

jobs <- unlist(lapply(gradient_families(), function(f)
  lapply(seq_along(gradient_steps(f)), function(s) list(family = f, step = s))),
  recursive = FALSE)

# worker-side functions carry globalenv, never this script, so the cluster
# handle is never serialised into a job
init_fun <- function(root) {
  setwd(root)
  source(file.path(root, "analysis", "scripts", "setup.R"))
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

sim <- list(spec = SPEC,
            curves = dplyr::bind_rows(lapply(res, `[[`, "curves")),
            draws20 = dplyr::bind_rows(lapply(res, `[[`, "draws20")))
rds_path <- file.path(results_dir(OUT), "gradient_sim.rds")
saveRDS(sim, rds_path, compress = "xz")
cat(sprintf("  wrote %s\n", fs_rel(rds_path)))
save_result(sim$curves, "gradient_curves.csv", OUT)
