# R/null_model/12_package_data.R
# -----------------------------------------------------------------------------
# Ship the baseline reference into spharmlithic, so scar_baseline() can answer
# without this project or any simulation being present.
#
# Three files go into inst/extdata/:
#   scar_baseline_table.csv      median and the two 95% bounds, every integer
#                                n = 3..60, all six parameters, both nulls
#   scar_baseline_fits.csv       asymptote + s * a * n^(-b), for n past 60
#   scar_baseline_quantiles.csv  19 quantiles per (null, parameter, n), which is
#                                what the percentile in the return value is
#                                interpolated from
#
# THE PACKAGE PATH is not hard-coded: no absolute path belongs under R/ in this
# project. It is taken from SPHARMLITHIC_SRC if set, and otherwise assumed to be
# a sibling checkout. If neither exists the script says so and writes nothing,
# because silently skipping the copy would let the package and the simulation
# drift apart without anyone noticing.
#
# Input : results/baseline/*.csv
# Output: <package>/inst/extdata/scar_baseline_*.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

t0 <- proc.time()[["elapsed"]]

BASE_DIR <- function(...) here::here("results", "baseline", ...)

PKG <- Sys.getenv("SPHARMLITHIC_SRC", unset = NA_character_)
if (is.na(PKG)) {
  PKG <- normalizePath(file.path(here::here(), "..", "spharmlithic",
                                 "spharmlithic"),
                       winslash = "/", mustWork = FALSE)
}
if (!file.exists(file.path(PKG, "DESCRIPTION"))) {
  stop("spharmlithic source not found at '", PKG, "'. Set SPHARMLITHIC_SRC to ",
       "the package root (the directory holding DESCRIPTION) and rerun.",
       call. = FALSE)
}
EXT <- file.path(PKG, "inst", "extdata")
dir.create(EXT, recursive = TRUE, showWarnings = FALSE)

SIGNAL_SIDE <- c(SPI = "above", Elong = "above", Iso = "below",
                 P_gird = "above", CPI = "above", PRA = "either")

# PRA is the one parameter with no organised end -- a removal can be too steep
# or too flat and neither is "more knapped" -- so it is judged two-sided and
# carries signal_side "either". The four ratio parameters and CPI are one-sided.
#
# The table is built from the FINAL quantile grid (10b_baseline_final.R), not
# from the simulation summary, so both of 10b's changes travel into the package:
# SPI's rows are the exact random-flight law, and Iso runs to n = 200. The five
# headline columns are simply five of the grid's nineteen probability levels,
# and the one-sided 5% points come with them.
fine <- readr::read_csv(BASE_DIR("baseline_quantiles_fine.csv"),
                        show_col_types = FALSE)
col_of <- function(p) dplyr::case_when(
  abs(p - 0.025) < 1e-9 ~ "null_lower05", abs(p - 0.05) < 1e-9 ~ "null_p05",
  abs(p - 0.5)   < 1e-9 ~ "null_median",  abs(p - 0.95) < 1e-9 ~ "null_p95",
  abs(p - 0.975) < 1e-9 ~ "null_upper95", TRUE ~ NA_character_)

tab <- fine %>%
  mutate(col = col_of(prob)) %>%
  filter(!is.na(col)) %>%
  select(null, parameter, n, col, q) %>%
  tidyr::pivot_wider(names_from = col, values_from = q) %>%
  mutate(signal_side = unname(SIGNAL_SIDE[parameter]),
         baseline_source = ifelse(null == "isotropic" & parameter == "SPI",
                                  "analytic", "simulated")) %>%
  select(null, parameter, n, null_median, null_lower05, null_upper95,
         signal_side, null_p05, null_p95, baseline_source) %>%
  arrange(null, factor(parameter, levels = PARAMS), n)
stopifnot(!anyNA(tab$null_median), !anyNA(tab$null_p05), !anyNA(tab$null_p95))

fits <- readr::read_csv(BASE_DIR("baseline_fits.csv"), show_col_types = FALSE)

readr::write_csv(tab,  file.path(EXT, "scar_baseline_table.csv"))
readr::write_csv(fits, file.path(EXT, "scar_baseline_fits.csv"))
readr::write_csv(fine, file.path(EXT, "scar_baseline_quantiles.csv"))

cat(sprintf("  12: wrote 3 files to %s (%.1f s)\n", EXT,
            proc.time()[["elapsed"]] - t0))
