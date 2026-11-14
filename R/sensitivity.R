# sensitivity.R -- helpers shared by the sensitivity units
# (analysis/scripts/sens_*.R, supplementary S8): reading a result table, the
# reproduction checks against the main analysis, and a few summaries. Every
# name carries the prefix sens_ / SENS_ so that nothing here masks a package
# function or a name of another unit.

# the four core summaries of CPI and PRA compared between Levallois and Discoid
SENS_MEAS <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")

SENS_TOL   <- 1e-12   # against tables written by readr (full precision)
SENS_TOL_W <- 1e-9    # against tables written by utils::write.csv (15 digits)

# a result table written by another unit: results/<...>
sens_read <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)

# a and b equal to within a relative tolerance, same length, no NA
sens_near <- function(a, b, tol = SENS_TOL)
  length(a) == length(b) && !anyNA(a) && !anyNA(b) && all(abs(a - b) <= tol * pmax(1, abs(b)))

# a reproduction check: stops the unit, naming the check, when it fails
sens_check <- function(ok, what) {
  if (!isTRUE(ok)) stop("REPRODUCTION CHECK FAILED: ", what, call. = FALSE)
  cat(sprintf("  check passed: %s\n", what))
  invisible(TRUE)
}

# median, 2.5% and 97.5% quantiles
sens_q3 <- function(x) stats::quantile(x, c(0.5, 0.025, 0.975), names = FALSE, na.rm = TRUE)

# signed Cohen d, first minus second, pooled SD as liangbua_groups.R
sens_cohen_d <- function(x, y) (mean(x) - mean(y)) / sqrt((stats::var(x) + stats::var(y)) / 2)
