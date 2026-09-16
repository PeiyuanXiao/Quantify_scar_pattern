# R/null_model/11_baseline_figures.R
# -----------------------------------------------------------------------------
# TASK 3 -- fig_baseline_reference.png, the reference chart.
# TASK 4 -- CPI and PRA, kept out of the table and given their own small figure.
#
# This figure is a LOOKUP TOOL, not an argument. It carries none of our own
# specimens: EXP, SDG and the ideal models are all in the analysis figures, and
# a reader holding their own core should not have to read past our data to find
# the line their value has to clear. What it does carry is the null band, the
# side a real value has to fall on to mean anything, and the ideal-model
# ceiling, so a value can be placed between floor and ceiling at a glance.
#
# It departs from theme_spharm() in one way on purpose: it is GRIDDED. The house
# style has no panel grid because our figures are read as patterns; this one is
# read as coordinates, and a reader with n = 17 has to be able to find 17.
#
# CPI AND PRA ARE NOT IN IT. Their null median does not move with n at all
# (90 deg and 30 deg at every count; 135 deg for CPI under the inward-
# constrained null), because each is the median of per-scar angles whose
# distribution is free of n -- uniform on 0..180 for CPI, arcsine of a uniform
# for PRA. Only the WIDTH of their band narrows. The four ratio parameters are
# eigenvalue or resultant ratios of an n-point cloud, and those are biased by
# how few points there are, so both their location and their width move. Putting
# CPI and PRA in the same table would invite a reader to look up a median that
# never changes.
#
# Input : results/baseline/null_quantiles.csv, baseline_table.csv
#         results/params/{fabric,p_gird}.csv     (the ideal-model ceilings)
# Output: figures/baseline/fig_baseline_reference.png
#         figures/baseline/fig_cpi_pra_width.png
#         results/baseline/cpi_pra_reference.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

t0 <- proc.time()[["elapsed"]]

BASE_DIR <- function(...) {
  p <- here::here("results", "baseline", ...); dir.create(dirname(p),
    recursive = TRUE, showWarnings = FALSE); p }
BASE_FIG <- function(...) {
  p <- here::here("figures", "baseline", ...); dir.create(dirname(p),
    recursive = TRUE, showWarnings = FALSE); p }
quiet <- function(expr) invisible(utils::capture.output(
  suppressMessages(suppressWarnings(expr)), type = "output"))

RATIO4 <- c("SPI", "Elong", "Iso", "P_gird")
qs  <- readr::read_csv(BASE_DIR("null_quantiles.csv"), show_col_types = FALSE)
# the ideal-model ceiling: the most organised value any of the twelve ideal
# models reaches -- the maximum for SPI, Elong and P_gird, the minimum for Iso,
# whose organised end is the low one -- read straight from the parameter tables
.rdp  <- function(f) readr::read_csv(here::here("results", "params", f),
                                     show_col_types = FALSE)
.im_f <- .rdp("fabric.csv"); .im_f <- .im_f[.im_f$block == "IM", ]
.im_p <- .rdp("p_gird.csv"); .im_p <- .im_p[.im_p$block == "IM" & !is.na(.im_p$P_gird), ]
ceil <- tibble::tibble(
  parameter = c("SPI", "Elong", "Iso", "P_gird"),
  ideal_value = c(max(.im_f$SPI), max(.im_f$Elong), min(.im_f$Iso), max(.im_p$P_gird)),
  ideal_specimen = c(.im_f$ID[which.max(.im_f$SPI)], .im_f$ID[which.max(.im_f$Elong)],
                     .im_f$ID[which.min(.im_f$Iso)], .im_p$ID[which.max(.im_p$P_gird)]))

LAB <- list(
  SPI    = expression(SPI == group("|", bar(hat(bolditalic(v))), "|")),
  Elong  = expression(E == 1 - lambda[2] / lambda[1]),
  Iso    = expression(Iso == lambda[3] / lambda[1]),
  P_gird = expression(P[gird] == 2 * (lambda[2] - lambda[3])))

SIG_ABOVE <- c(SPI = TRUE, Elong = TRUE, Iso = FALSE, P_gird = TRUE)

COL_BAND   <- "#4A6E8A"
COL_SIGNAL <- "#802520"
COL_CEIL   <- "#1A1A1A"

NBREAK <- c(3, 5, 10, 15, 20, 30, 40, 60)
# enough minor lines to locate an odd n like 17 by eye, not so many that they
# texture the shaded region
MINORS <- c(4, 6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 22, 25, 35, 45, 50, 55)
YLIM   <- c(-0.03, 1.03)

ref_panel <- function(par) {
  b <- qs[qs$null == "isotropic" & qs$parameter == par & qs$n <= 60, ] %>% arrange(n)
  up <- SIG_ABOVE[[par]]
  bound <- if (up) b$q975 else b$q025
  cv <- ceil$ideal_value[ceil$parameter == par]

  # the signal region: everything beyond the bound, shaded and labelled inside
  sig <- tibble::tibble(n = b$n,
                        lo = if (up) bound else YLIM[1],
                        hi = if (up) YLIM[2] else bound)
  # label placed at the wide end of the region, mid-way into it
  at <- which.min(abs(b$n - 45))
  y_lab <- if (up) (bound[at] + YLIM[2]) / 2 else (YLIM[1] + bound[at]) / 2

  ggplot() +
    geom_ribbon(data = sig, aes(n, ymin = lo, ymax = hi),
                fill = COL_SIGNAL, alpha = 0.09) +
    geom_line(data = b, aes(n, if (up) q975 else q025),
              colour = COL_SIGNAL, linewidth = 0.55) +
    geom_ribbon(data = b, aes(n, ymin = q025, ymax = q975),
                fill = COL_BAND, alpha = 0.18) +
    geom_ribbon(data = b, aes(n, ymin = q250, ymax = q750),
                fill = COL_BAND, alpha = 0.30) +
    geom_line(data = b, aes(n, q500), colour = "#2E4656", linewidth = 0.6) +
    geom_hline(yintercept = cv, linetype = "dashed",
               colour = COL_CEIL, linewidth = 0.45) +
    annotate("text", x = 3.15, y = cv, label = "ideal-model ceiling",
             hjust = 0, vjust = if (par == "Iso") -0.6 else 1.5,
             size = 2.9, colour = COL_CEIL) +
    annotate("text", x = 45, y = y_lab, label = "values here\nare non-random",
             hjust = 0.5, vjust = 0.5, size = 3.0, colour = COL_SIGNAL,
             lineheight = 0.95, fontface = "bold") +
    scale_x_log10(breaks = NBREAK, labels = NBREAK, minor_breaks = MINORS,
                  expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = YLIM, breaks = seq(0, 1, 0.25),
                       minor_breaks = seq(0, 1, 0.125),
                       expand = expansion(0)) +
    labs(x = "n, vectors entering the computation", y = LAB[[par]]) +
    theme_spharm(base_size = 10) +
    theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.3),
          panel.grid.minor = element_line(colour = "grey94", linewidth = 0.2),
          panel.border = element_rect(colour = "grey70", fill = NA,
                                      linewidth = 0.4))
}

fig <- wrap_plots(lapply(RATIO4, ref_panel), nrow = 2) +
  plot_annotation(tag_levels = "a")
quiet(save_figure(fig, "fig_baseline_reference.png", NULL, width = 10.4,
                  height = 7.2))
file.rename(here::here("figures", "fig_baseline_reference.png"),
            BASE_FIG("fig_baseline_reference.png"))

# ==============================================================================
# TASK 4 -- CPI and PRA
# ==============================================================================

cp <- qs[qs$parameter %in% c("CPI", "PRA") & qs$n <= 60, ] %>%
  mutate(series = dplyr::case_when(
    parameter == "CPI" & null == "isotropic" ~ "CPI, isotropic null (median 90 deg)",
    parameter == "CPI" & null == "inward"    ~ "CPI, inward-constrained null (median 135 deg)",
    parameter == "PRA" & null == "isotropic" ~ "PRA, isotropic null (median 30 deg)",
    TRUE ~ NA_character_)) %>%
  filter(!is.na(series)) %>%
  arrange(series, n)

ref_cp <- cp %>%
  select(parameter, null, n, null_median = q500, null_lower05 = q025,
         null_upper95 = q975, width95) %>%
  arrange(parameter, null, n)
readr::write_csv(ref_cp, BASE_DIR("cpi_pra_reference.csv"))

SER_COLS <- c("#4A6E8A", "#7A5195", "#BA8530")
names(SER_COLS) <- unique(cp$series)

p_w <- ggplot(cp, aes(n, width95, colour = series)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = SER_COLS, name = NULL) +
  scale_x_log10(breaks = NBREAK, labels = NBREAK, minor_breaks = MINORS) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "n, vectors entering the computation",
       y = expression("width of the 95% null band" ~ (degree))) +
  theme_spharm(base_size = 10) +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.3),
        panel.grid.minor = element_line(colour = "grey94", linewidth = 0.2),
        panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
        legend.position = "bottom", legend.direction = "vertical",
        legend.margin = margin(t = -2))

p_m <- ggplot(cp, aes(n, q500, colour = series)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = SER_COLS, guide = "none") +
  scale_x_log10(breaks = NBREAK, labels = NBREAK, minor_breaks = MINORS) +
  scale_y_continuous(limits = c(0, 180), breaks = seq(0, 180, 45)) +
  labs(x = "n, vectors entering the computation",
       y = expression("null median" ~ (degree))) +
  theme_spharm(base_size = 10) +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.3),
        panel.grid.minor = element_line(colour = "grey94", linewidth = 0.2),
        panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4))

fig2 <- p_m + p_w +
  patchwork::plot_layout(widths = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "a")
quiet(save_figure(fig2, "fig_cpi_pra_width.png", NULL, width = 10.4, height = 4.6))
file.rename(here::here("figures", "fig_cpi_pra_width.png"),
            BASE_FIG("fig_cpi_pra_width.png"))

cat(sprintf("  11 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
