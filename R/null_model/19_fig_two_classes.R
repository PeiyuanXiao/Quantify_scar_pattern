# R/null_model/19_fig_two_classes.R
# -----------------------------------------------------------------------------
# FIGURE B -- the two classes of parameter, and why only one of them can be
# compared across cores of different size without a baseline.
#
#   left   the null median of the four RATIO-TYPE parameters against n. SPI, Elong
#          and P_gird fall, Iso rises. A resultant length or an eigenvalue ratio
#          of an n-point cloud is biased by how few points there are, so the
#          value a completely random core gives depends on n. Two cores with
#          different scar counts are therefore not on a common scale.
#   right  the null median of the two PER-SCAR ANGULAR parameters, CPI and PRA,
#          with their 95% band. The median is flat and only the band narrows:
#          each is the median of per-scar angles whose distribution does not
#          depend on n, so values ARE on a common scale.
#
# The flat claim is not asserted. The drift printed on the right panel is the
# measured one, read from baseline_flat_median_check.csv: the total change in
# the null median from n = 3 to n = 60 fitted on the log scale.
#
# The x range is 3..60 on both panels so they can be read against each other;
# Iso's extension to n = 200 lives in the table, not here.
#
# Input : results/baseline/{baseline_table,cpi_pra_reference,
#                           baseline_flat_median_check}.csv
# Output: figures/verdicts/fig_two_classes.png
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

t0 <- proc.time()[["elapsed"]]
quiet <- function(expr) invisible(utils::capture.output(
  suppressMessages(suppressWarnings(expr)), type = "output"))
BASE <- function(f) here::here("results", "baseline", f)

tab  <- readr::read_csv(BASE("baseline_table.csv"), comment = "#", show_col_types = FALSE)
cpr  <- readr::read_csv(BASE("cpi_pra_reference.csv"), show_col_types = FALSE)
flat <- readr::read_csv(BASE("baseline_flat_median_check.csv"), show_col_types = FALSE)

NB <- c(3, 5, 10, 20, 40, 60)
DEG <- "°"

# ---- left: ratio-type parameters ---------------------------------------------
L <- tab %>% filter(n <= 60)
COLS4 <- c(SPI = "#4A6E8A", Elong = "#BA8530", Iso = "#802520", P_gird = "#788C4A")
LAB4  <- c(SPI = "SPI", Elong = "Elong", Iso = "Iso", P_gird = "P[gird]")
ends  <- L %>% filter(n == 60) %>% mutate(lab = LAB4[parameter]) %>%
  arrange(null_median)
# SPI and P_gird converge by n = 60 (0.115 vs 0.124), so their end labels would
# print on top of each other. Labels are pushed apart to a minimum gap, and a
# short leader ties each back to the end of its own line.
GAP <- 0.055
ends$y_lab <- ends$null_median
for (i in seq_len(nrow(ends))[-1])
  ends$y_lab[i] <- max(ends$y_lab[i], ends$y_lab[i - 1] + GAP)

p_left <- ggplot(L, aes(n, null_median, colour = parameter)) +
  geom_line(linewidth = 0.85) +
  geom_segment(data = ends, aes(x = 60, xend = 64, y = null_median, yend = y_lab),
               linewidth = 0.35, show.legend = FALSE) +
  geom_text(data = ends, aes(x = 64, y = y_lab, label = lab), hjust = -0.1,
            size = 3.3, parse = TRUE, show.legend = FALSE) +
  annotate("text", x = 3, y = 1, hjust = 0, vjust = 1, size = 3.1,
           lineheight = 1.0,
           label = paste("Ratio-type: the random baseline moves with n,",
                         "so values from cores with different n are",
                         "not on a common scale", sep = "\n")) +
  scale_colour_manual(values = COLS4, guide = "none") +
  scale_x_log10(breaks = NB, labels = NB, limits = c(3, 88)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "n, vectors entering the computation",
       y = "null median (random core)") +
  theme_spharm(base_size = 10)

# ---- right: per-scar angular parameters --------------------------------------
R <- cpr %>% filter(null == "isotropic", n <= 60)
COLS2 <- c(CPI = "#4A6E8A", PRA = "#BA8530")
dr <- flat %>% filter(null == "isotropic")
drift_of <- function(p) dr$total_drift_over_grid_deg[dr$parameter == p]
ends2 <- R %>% filter(n == 60)

p_right <- ggplot(R, aes(n)) +
  geom_ribbon(aes(ymin = null_lower05, ymax = null_upper95, fill = parameter),
              alpha = 0.18) +
  geom_line(aes(y = null_median, colour = parameter), linewidth = 0.85) +
  geom_text(data = ends2, aes(y = null_median, label = parameter, colour = parameter),
            hjust = -0.25, size = 3.3, show.legend = FALSE) +
  annotate("text", x = 60, y = 180, hjust = 1, vjust = 1, size = 3.1,
           lineheight = 1.0,
           label = sprintf(paste("Per-scar angular: the median is flat in n",
                                 "(drift n = 3 to 60: CPI %.2f%s, PRA %.2f%s),",
                                 "only the band narrows -- values are",
                                 "on a common scale", sep = "\n"),
                           drift_of("CPI"), DEG, drift_of("PRA"), DEG)) +
  scale_colour_manual(values = COLS2, guide = "none") +
  scale_fill_manual(values = COLS2, guide = "none") +
  scale_x_log10(breaks = NB, labels = NB, limits = c(3, 88)) +
  scale_y_continuous(limits = c(0, 180), breaks = seq(0, 180, 45)) +
  labs(x = "n, vectors entering the computation",
       y = sprintf("null median and 95%% band (%s)", DEG)) +
  theme_spharm(base_size = 10)

fig <- p_left + p_right +
  patchwork::plot_annotation(tag_levels = "a")
quiet(save_figure(fig, "fig_two_classes.png", "verdicts", width = 10.4, height = 4.6))

cat(sprintf("  19 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
