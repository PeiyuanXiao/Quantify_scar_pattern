# R/null_model/10a_iso_extension.R
# -----------------------------------------------------------------------------
# TASK 3, simulation half -- extend the direction-fabric null past n = 60.
#
# Iso's signal is its LOWER bound, and that bound was the weakest extrapolation
# in the fitted set: 0.066 out of range, against 0.001-0.024 for everything
# else. The remedy is to stop extrapolating over the range readers actually
# reach. Iso is simulated at every 5 from 65 to 200 (every integer to 60 already
# exists), so the table itself runs to 200 and the formula is only ever used
# past it.
#
# SPI and Elong come out of the same par_fabric() call as Iso, so they are kept
# rather than thrown away. SPI's are used as the large-n validation of its
# analytic baseline (10_baseline_table.R); nothing else changes for Elong.
#
# THE VALIDATION COUNTS. Once the table runs to 200 there is no simulated count
# past it left to test a formula against, and an extrapolation that is never
# checked out of range is not checked. So four counts beyond the table -- 250,
# 300, 400, 500 -- are simulated purely as held-out targets. They never enter
# the table or any fit.
#
# Seed discipline as in stage 10: set.seed(SEED + n) per count, so none of these
# streams overlaps the 3..60 ones and any single count reproduces on its own.
#
# Runtime: about 2 min, single-threaded; cached thereafter.
#
# Output: results/null_model/null_replicates_fabric_ext.rds
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages(library(dplyr))

t0 <- proc.time()[["elapsed"]]

N_EXT <- seq(65L, 200L, by = 5L)          # enters the table
N_VAL <- c(250L, 300L, 400L, 500L)        # held out, never fitted or tabled
REPS  <- N_REP

sim_fabric_n <- function(n) {
  set.seed(SEED + n)
  M <- t(vapply(seq_len(REPS), function(i) par_fabric(rand_unit(n)), numeric(3)))
  # computed before tibble(): inside it, `n` already names the 5000-long column
  rl <- if (n %in% N_VAL) "validation" else "table"
  tibble::tibble(null = "isotropic", n = n, rep = seq_len(REPS),
                 SPI = M[, "SPI"], Elong = M[, "Elong"], Iso = M[, "Iso"],
                 role = rl)
}

RAW  <- NULL_DIR("null_replicates_fabric_ext.rds")
want <- sort(c(N_EXT, N_VAL))
cached <- if (file.exists(RAW)) readRDS(RAW) else NULL
reuse <- !is.null(cached) && identical(sort(unique(cached$n)), want) &&
  max(cached$rep) == REPS
if (!reuse) {
  saveRDS(dplyr::bind_rows(lapply(want, sim_fabric_n)), RAW, compress = "xz")
}

cat(sprintf("  10a runtime: %.1f s (%s)\n", proc.time()[["elapsed"]] - t0,
            if (reuse) "replicates reused" else "simulated"))
