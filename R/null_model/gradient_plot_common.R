# R/null_model/gradient_plot_common.R
# -----------------------------------------------------------------------------
# Shared by the gradient figure stages (23-24): the simulation output, the
# baseline bound at any scar count, the clearing test, and labels.
#
# THE BOUND. A value clears its baseline when it lies past the 95% central null
# band on the parameter's signal side -- above for SPI and ER, below for
# IR. The band comes from the reader-facing baseline itself
# (baseline_table.csv, with SPI analytic), so the gradients are judged by
# exactly the numbers a reader of the paper would use.
#
# The radial and plunge gradients (CPI, PRA) are simulated and drawn, and
# their values reported, but no figure judges them against a band, marks them
# as clearing, or scales them by a band width. has_baseline() is the switch
# every stage reads.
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

SIGNAL <- c(SPI = "above", ER = "above", IR = "below")
has_baseline <- function(par) par %in% NULL_PARAMS

band_at <- function(par, n) {
  if (!has_baseline(par)) stop(par, " has no random baseline", call. = FALSE)
  d <- .BT[.BT$parameter == par, ]
  d <- d[order(d$n), ]
  f <- function(col) stats::approx(log(d$n), d[[col]], xout = log(n), rule = 2)$y
  lo <- f("null_lower05"); hi <- f("null_upper95")
  list(lower = lo, upper = hi, median = f("null_median"), width = hi - lo)
}

# > 0 when the value clears on its signal side
margin_at <- function(par, value, n) {
  b <- band_at(par, n)
  switch(SIGNAL[[par]],
         above  = value - b$upper,
         below  = b$lower - value,
         either = pmax(value - b$upper, b$lower - value))
}
clears_at <- function(par, value, n) margin_at(par, value, n) > 0

FAMILY_ORDER <- c("polarity", "dispersion", "filling", "radial", "plunge")
TARGET_OF <- vapply(GRADIENTS, `[[`, character(1), "target")
FAMILY_OF <- stats::setNames(names(TARGET_OF), TARGET_OF)

PAR_LIMITS <- list(SPI = c(0, 1), ER = c(0, 1), IR = c(0, 1),
                   CPI = c(0, 180), PRA = c(0, 90))
# plotmath, for parse(); the plain-text names are PAR_NAME in null_common.R
PAR_LAB <- c(SPI = "SPI", ER = "ER", IR = "IR",
             CPI = "CPI~(degree)", PRA = "PRA~(degree)")
PAR_FMT <-c(SPI = "%.2f", ER = "%.2f", IR = "%.2f",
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
