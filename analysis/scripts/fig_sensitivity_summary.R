# fig_sensitivity_summary.R -- supplementary figure (S8.0): how often the
# Levallois - Discoid comparisons of CPI and PRA come out significant when the
# data or the reference are perturbed.
#
#   a  direction recording error sigma (sens_angle_jitter.R)
#   b  share f of truncated scar starts (sens_start_truncation.R)
#   c  centre shift in the plane, % of the mean outline radius
#      (sens_reference_frame.R)
#   d  tilt of the plane normal (sens_reference_frame.R)
# x: the size of the perturbation, 0 = the main analysis; y: the share of
# replicates with Welch p < 0.05 (at 0: the observed result, 0 or 1). One line
# per summary: CPI mean, CPI GMD, PRA mean, PRA GMD (colours of R/palette.R).
# Within each panel the four series are moved apart horizontally by a small
# fixed offset so that coinciding lines stay visible. The nominal 5% level is
# the dashed line of Figure 3c (COL_ACCENT, 0.5 pt, dash "44").
#
# Input : results/sens_angle_jitter/jitter_levdisc.csv,
#         results/sens_start_truncation/trunc_levdisc.csv,
#         results/sens_reference_frame/frame_levdisc.csv
# Output: figures/sensitivity/fig_sensitivity_summary.png (600 dpi);
#         results/fig_sensitivity_summary/fig_sensitivity_summary_values.csv
#         (the values drawn)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "fig_sensitivity_summary"

# ---- style (fig_scarcount.R, fig_archaeo.R) --------------------------------------
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5
LW_LINE <- 0.7; LW_RED <- 0.5; LT_RED <- "44"      # LW_RED, LT_RED as fig_scarcount.R
PT_DOT <- 1.4                                      # point diameter, mm
DODGE <- 0.018                                     # horizontal offset, share of the x range
FIG_W <- 190; FIG_H <- 66; TITLE_H <- 5
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME)

MEAS_LAB <- c(CPI_mean = "CPI mean", CPI_GMD = "CPI GMD", PRA_mean = "PRA mean", PRA_GMD = "PRA GMD")
MEAS_COL <- c(CPI_mean = unname(PAL_TYPE[["Unidirectional"]]), CPI_GMD = unname(PAL_TYPE[["Multiplatform"]]),
              PRA_mean = unname(PAL_TYPE[["Discoid"]]), PRA_GMD = unname(PAL_TYPE[["Bidirectional"]]))

rd <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)
jit <- rd("sens_angle_jitter", "jitter_levdisc.csv")
trc <- rd("sens_start_truncation", "trunc_levdisc.csv")
frm <- rd("sens_reference_frame", "frame_levdisc.csv")

# ---- the values drawn ------------------------------------------------------------
# panels c and d: the baseline (x = 0) and the settings "<prefix><size>"
frame_panel <- function(panel, prefix) {
  s <- frm[frm$setting == "baseline" | startsWith(frm$setting, prefix), ]
  x <- numeric(nrow(s))
  k <- s$setting != "baseline"
  x[k] <- as.numeric(sub(prefix, "", s$setting[k], fixed = TRUE))
  data.frame(panel = panel, x = x, measure = s$measure, share = s$pct_p_lt_05 / 100, replicates = s$replicates)
}
vals <- rbind(
  data.frame(panel = "a", x = jit$sigma, measure = jit$measure, share = jit$pct_p_lt_05 / 100,
             replicates = jit$replicates),
  data.frame(panel = "b", x = trc$f, measure = trc$measure, share = trc$pct_p_lt_05 / 100,
             replicates = trc$replicates),
  frame_panel("c", "shift_"),
  frame_panel("d", "tilt_"))
vals <- vals[order(vals$panel, vals$measure, vals$x), ]
rownames(vals) <- NULL
stopifnot(!anyNA(vals$share), all(vals$share >= 0 & vals$share <= 1),
          all(table(vals$panel, vals$measure) == c(a = 5, b = 5, c = 4, d = 3)),
          setequal(unique(vals$measure), SENS_MEAS))
# the main analysis (x = 0) is the same in every panel: PRA GMD significant, the rest not
x0 <- vals[vals$x == 0, ]
stopifnot(all(x0$share[x0$measure == "PRA_GMD"] == 1), all(x0$share[x0$measure != "PRA_GMD"] == 0))
save_result(vals, "fig_sensitivity_summary_values.csv", OUT)

# ---- panels ---------------------------------------------------------------------
PANELS <- list(
  a = list(title = "Direction recording error", xlab = expression("SD of the deflection "*sigma),
           breaks = c(0, 5, 10, 15, 20), labels = deg_lab),
  b = list(title = "Truncated starting points", xlab = expression("Share of scars truncated "*italic(f)),
           breaks = c(0, 0.1, 0.2, 0.3, 0.5), labels = num_lab),
  c = list(title = "Centre of the core moved", xlab = "Shift (% of the mean outline radius)",
           breaks = c(0, 5, 10, 20), labels = num_lab),
  d = list(title = "Plane of intersection tilted", xlab = "Tilt of the normal",
           breaks = c(0, 5, 10), labels = deg_lab))

panel_plot <- function(p) {
  d <- vals[vals$panel == p, ]
  sp <- PANELS[[p]]
  rng <- diff(range(sp$breaks))
  d$xd <- d$x + (match(d$measure, SENS_MEAS) - 2.5) * DODGE * rng
  d$measure <- factor(d$measure, levels = SENS_MEAS)
  g <- ggplot(d, aes(xd, share, colour = measure, group = measure)) +
    geom_hline(yintercept = 0.05, colour = COL_ACCENT, linewidth = pt(LW_RED), linetype = LT_RED) +
    geom_line(linewidth = pt(LW_LINE)) +
    geom_point(shape = 16, size = size16(PT_DOT), stroke = 0) +
    scale_colour_manual(values = MEAS_COL, labels = MEAS_LAB, name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = sp$breaks, labels = sp$labels, expand = expansion(mult = 0.06)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab,
                       expand = expansion(mult = 0.03)) +
    labs(x = sp$xlab, y = if (p == "a") "Share of replicates with p < 0.05" else NULL) +
    theme_fig +
    theme(legend.position = "bottom", legend.text = element_text(size = FS_LEG),
          legend.key.width = unit(6, "mm"), legend.key.height = unit(3, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
          axis.text.y = if (p == "a") element_text(size = FS_TICK, colour = "black") else element_blank())
  if (p == "b")                          # the panel with no point near the line at its right end
    g <- g + annotate("text", x = max(sp$breaks), y = 0.05, label = "5%", colour = COL_ACCENT,
                      family = FONT, size = fs(FS_LEG), hjust = 1, vjust = -0.5)
  g
}

letters_row <- lapply(names(PANELS), function(p) row_letter(p, PANELS[[p]]$title, title_dx = 4))
plots_row <- lapply(names(PANELS), panel_plot)
fig <- wrap_plots(c(letters_row, plots_row), nrow = 2, byrow = TRUE,
                  heights = unit(c(TITLE_H, 1), c("mm", "null")), guides = "collect") &
  theme(legend.position = "bottom")
save_figure(fig, "fig_sensitivity_summary.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
