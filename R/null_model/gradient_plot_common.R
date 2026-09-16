# R/null_model/gradient_plot_common.R
# -----------------------------------------------------------------------------
# Shared by the gradient figure stages (23-26): the simulation output, the
# baseline bound at any scar count, the clearing test, and labels.
#
# THE BOUND. A value clears its baseline when it lies past the 95% central null
# band on the parameter's signal side -- above for SPI, Elong, P_gird and CPI,
# below for Iso, either side for PRA, which has no organised end. The band comes
# from the reader-facing baseline itself (baseline_table.csv, with SPI analytic;
# cpi_pra_reference.csv for the angles), so the gradients are judged by exactly
# the numbers a reader of the paper would use.
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_compute.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

GRAD_DIR <- function(...) {
  p <- here::here("results", "gradients", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}
quiet <- function(expr) invisible(utils::capture.output(
  suppressMessages(suppressWarnings(expr)), type = "output"))

SIM <- readRDS(GRAD_DIR("gradient_sim.rds"))

.BT <- readr::read_csv(here::here("results", "baseline", "baseline_table.csv"),
                       comment = "#", show_col_types = FALSE)
.CP <- readr::read_csv(here::here("results", "baseline", "cpi_pra_reference.csv"),
                       show_col_types = FALSE)
.CP <- .CP[.CP$null == "isotropic", ]

SIGNAL <- c(SPI = "above", Elong = "above", Iso = "below", P_gird = "above",
            CPI = "above", PRA = "either")

band_at <- function(par, n) {
  d <- if (par %in% c("CPI", "PRA")) .CP[.CP$parameter == par, ] else
    .BT[.BT$parameter == par, ]
  d <- d[order(d$n), ]
  f <- function(col) stats::approx(log(d$n), d[[col]], xout = log(n), rule = 2)$y
  lo <- f("null_lower05"); hi <- f("null_upper95")
  list(lower = lo, upper = hi, median = f("null_median"), width = hi - lo)
}

# > 0 when the value clears on its signal side (PRA: either side)
margin_at <- function(par, value, n) {
  b <- band_at(par, n)
  switch(SIGNAL[[par]],
         above  = value - b$upper,
         below  = b$lower - value,
         either = pmax(value - b$upper, b$lower - value))
}
clears_at <- function(par, value, n) margin_at(par, value, n) > 0

FAMILY_ORDER <- c("polarity", "dispersion", "filling", "start_org", "radial", "plunge")
TARGET_OF <- vapply(GRADIENTS, `[[`, character(1), "target")
FAMILY_OF <- stats::setNames(names(TARGET_OF), TARGET_OF)

PAR_LIMITS <- list(SPI = c(0, 1), Elong = c(0, 1), Iso = c(0, 1), P_gird = c(0, 1),
                   CPI = c(0, 180), PRA = c(0, 90))
PAR_LAB <- c(SPI = "SPI", Elong = "Elong", Iso = "Iso", P_gird = "P[gird]",
             CPI = "CPI~(degree)", PRA = "PRA~(degree)")
PAR_FMT <- c(SPI = "%.2f", Elong = "%.2f", Iso = "%.2f", P_gird = "%.2f",
             CPI = "%.0f°", PRA = "%.0f°")

disp_x <- function(family, x) GRADIENTS[[family]]$display(x)
# the radial gradient runs from 180 down to 0, so its axis is drawn reversed
reversed_axis <- function(family) {
  s <- gradient_steps(family)
  s[length(s)] < s[1]
}

COL_ARROW  <- "#27404F"
COL_START  <- "#27404F"
COL_CORE   <- "grey62"
COL_BOUND  <- "#B03A2E"
COL_CURVE  <- "#27404F"
COL_RIBBON <- "#7FA3B8"
