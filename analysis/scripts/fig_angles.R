# fig_angles.R -- Figure: CPI and PRA of the experimental peripheral cores,
# Levallois against Discoid (fig-angles of the manuscript).
# Experimental cores only. Drawn in the style of fig_archaeo.R (box plots over
# jittered dots, bracket with the Welch p), with the shared theme and helpers of
# R/palette.R; constants are those of fig_archaeo.R unless noted.
#
#   Double column, 190 mm wide like every figure of the paper (so the type, lines
#   and dots read at the scale of fig_archaeo.R, fig_scarcount.R and
#   fig_sh_lda.R), one row of 4 panels (panel letters only): a CPI mean,
#   b CPI GMD, c PRA mean, d PRA GMD, each value computed per core from its scars
#   (GMD = gini_md()). Two groups per panel: Discoidal (5 cores), Levallois (21
#   cores, all subtypes together); x labels: group name only.
#   Per group, as the box-plot panels of fig_archaeo.R: one dot per core in the
#   group colour (PAL_TYPE, shape 16, 1.3 mm, opacity 0.7) jittered under a black
#   box plot (no fill, 0.5 pt outline, 1.1 pt median, whiskers to 1.5 x IQR, no
#   outliers drawn) with the group mean as a larger black dot; a black bracket
#   (0.4 pt, end ticks down) over the two boxes with the p value of the Welch t
#   test (6.5 pt, italic p, fp() of R/palette.R). Same bracket and label
#   offsets as fig_archaeo.R, as shares of the range of the core values.
#   y: each panel its own range, as the box-plot panels of fig_archaeo.R: the
#   range of its core values, 6% of it below, and above it the bracket and its
#   label; breaks scales::breaks_pretty(n = 4).
#
# p values: Welch t tests of the Levallois against the Discoid core values, as
# cpi_mean_p, cpi_gmd_p, pra_mean_p and pra_gmd_p of paper/_analysis.R (computed
# there from results/angle_summary/cpi_pra_descriptive.csv); written to
# fig_angles_tests.csv, which paper/_analysis.R checks against its own values.
#
# Input : results/scar_angles/cpi_per_scar.csv (block EXP); the core values are
#         checked against results/angle_summary/cpi_pra_descriptive.csv
# Output: figures/fig_angles.png (600 dpi);
#         results/fig_angles/fig_angles_values.csv (the core values drawn, with
#         their jittered x), results/fig_angles/fig_angles_tests.csv (group
#         means and Welch p of each panel)
# Seed  : PROJECT_SEED + 900000 (horizontal jitter of the dots, one draw for all
#         four panels; PROJECT_SEED is the seed name of R/settings.R)

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

SEED_JIT <- PROJECT_SEED + 900000L

GROUPS  <- c("Discoid", "Levallois")
LABELS  <- c(Discoid = "Discoidal", Levallois = "Levallois")       # shown; the data keep "Discoid"
GRP_COL <- unname(PAL_TYPE[GROUPS])
MEAS    <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
Y_TITLE <- c(CPI_mean = "CPI mean (\u00b0)", CPI_GMD = "CPI GMD (\u00b0)",
             PRA_mean = "PRA mean (\u00b0)", PRA_GMD = "PRA GMD (\u00b0)")
TOL <- 1e-9

# ---- style: R/palette.R (make_theme_fig, row_letter) as every figure; the rest as
# fig_archaeo.R unless noted ----------------------------------------------------------
FONT      <- "Arial"      # p labels only; the theme has it
FS_P      <- 6.5          # p values over the box plots
BOX_COL   <- "black"      # box plots, their means and the bracket
# line widths, pt
LW_BOX <- 0.5; LW_MEDIAN <- 1.1; LW_BRACKET <- 0.4
# points: diameter, mm
PT_BOX_DOT <- 1.3; A_CORE <- 0.7          # cores under the box plots
PT_BOX_MEAN <- 1.8                        # group mean on the box plots
BOX_W <- 0.55             # box width (x units)
BOX_JIT <- 0.22           # dots under the box plots: horizontal jitter, +-
BOX_X <- c(0.4, 2.6)      # x range: boxes at 1 and 2
# y room below the lowest core; the bracket above the highest core, its end ticks,
# its label, and the room above the bracket; shares of the range of the core values
# of the panel, as fig_archaeo.R
Y_PAD <- 0.06
BR_GAP <- 0.06; BR_TICK <- 0.025; BR_TXT <- 0.015; BR_HEAD <- 0.10

# ---- geometry, mm --------------------------------------------------------------
FIG_W <- 190              # double column, as every figure of the paper
TITLE_H <- 5              # line of a panel letter
PANEL_H <- 50             # height of the frames

# ---- helpers (shared definitions in R/palette.R) ------------------------------
theme_fig <- make_theme_fig()
rel <- function(...) here::here("results", ...)

# ---- data ----------------------------------------------------------------------
scar <- utils::read.csv(rel("scar_angles", "cpi_per_scar.csv"))
scar <- scar[scar$block == "EXP", c("ID", "cls", "scar", "CPI", "PRA")]
names(scar)[2] <- "class"
stopifnot(setequal(scar$class, GROUPS), !anyNA(scar[c("CPI", "PRA")]),
          !anyDuplicated(scar[c("ID", "scar")]))

desc <- utils::read.csv(rel("angle_summary", "cpi_pra_descriptive.csv"))
desc <- desc[desc$assemblage == "EXP", ]
stopifnot(!anyDuplicated(desc$ID), setequal(desc$ID, scar$ID))

# core values; must equal those of angle_summary.R
core <- do.call(rbind, lapply(split(scar, scar$ID), function(x) data.frame(
  ID = x$ID[1], class = x$class[1], n_scar = nrow(x),
  CPI_mean = mean(x$CPI), CPI_GMD = gini_md(x$CPI),
  PRA_mean = mean(x$PRA), PRA_GMD = gini_md(x$PRA))))
chk <- desc[match(core$ID, desc$ID), ]
d_chk <- abs(unname(as.matrix(chk[MEAS])) - unname(as.matrix(core[MEAS])))
stopifnot(!anyNA(chk$ID), all(chk$class == core$class), all(chk$n_scar == core$n_scar),
          !anyNA(d_chk), max(d_chk) < TOL)
cat(sprintf("\nCore values (CPI/PRA mean and GMD) of %d cores equal cpi_pra_descriptive.csv: max |difference| %.2e deg\n",
            nrow(core), max(d_chk)))
core$slot <- match(core$class, GROUPS)
n_core <- as.integer(table(factor(core$class, GROUPS)))
stopifnot(identical(n_core, c(5L, 21L)))
X_LAB <- unname(LABELS[GROUPS])

# ---- p values: Welch t test, Levallois against Discoid, as paper/_analysis.R ----------
tests <- do.call(rbind, lapply(seq_along(MEAS), function(i) {
  m <- MEAS[i]
  tt <- stats::t.test(core[[m]][core$slot == 2], core[[m]][core$slot == 1])
  data.frame(panel = letters[i], measure = m, n_Discoid = n_core[1], n_Levallois = n_core[2],
             mean_Discoid = mean(core[[m]][core$slot == 1]), mean_Levallois = mean(core[[m]][core$slot == 2]),
             p_welch = tt$p.value)
}))
P_WELCH <- stats::setNames(tests$p_welch, MEAS)
stopifnot(!anyNA(P_WELCH))
cat("\np values (Welch t test, Levallois against Discoid)\n")
print(transform(tests, label = paste("p", fp(p_welch))), row.names = FALSE, digits = 6)

# ---- jitter ------------------------------------------------------------------------
core <- core[order(core$slot, core$ID), ]
set.seed(SEED_JIT)
core$x_box <- core$slot + stats::runif(nrow(core), -BOX_JIT, BOX_JIT)

save_result(core[c("ID", "class", "n_scar", "x_box", MEAS)], "fig_angles_values.csv", "fig_angles")
save_result(tests, "fig_angles_tests.csv", "fig_angles")

# ---- y ranges ----------------------------------------------------------------------
# each panel its own: the range r of its core values, Y_PAD x d below, and above
# the bracket (BR_GAP x d over the highest core) plus BR_HEAD x d; d = diff(r)
Y <- lapply(stats::setNames(MEAS, MEAS), function(m) {
  r <- range(core[[m]]); d <- diff(r)
  list(d = d, lim = c(r[1] - Y_PAD * d, r[2] + (BR_GAP + BR_HEAD) * d))
})

# ---- console: values for checking --------------------------------------------------
box_stats <- function(x) stats::quantile(x, c(0, 0.25, 0.5, 0.75, 1), names = FALSE, type = 7)
cat("\nCore values per group (deg): minimum, quartiles (type 7), median, maximum\n")
st <- do.call(rbind, lapply(MEAS, function(m) do.call(rbind, lapply(1:2, function(s) {
  b <- box_stats(core[[m]][core$slot == s])
  data.frame(measure = m, group = LABELS[[GROUPS[s]]], n = n_core[s], min = b[1], q1 = b[2],
             median = b[3], q3 = b[4], max = b[5], mean = mean(core[[m]][core$slot == s]))
}))))
print(st, row.names = FALSE, digits = 5)
cat("\ny axes (deg)\n")
print(data.frame(panel = letters[1:4], measure = MEAS,
                 lo = vapply(Y, function(y) y$lim[1], 1), hi = vapply(Y, function(y) y$lim[2], 1),
                 breaks = vapply(Y, function(y) {
                   b <- scales::breaks_pretty(n = 4)(y$lim); paste(b[b >= y$lim[1] & b <= y$lim[2]], collapse = ", ")
                 }, ""), row.names = NULL), row.names = FALSE, digits = 5)

# ---- panels --------------------------------------------------------------------
plot_panel <- function(m) {
  y <- Y[[m]]
  by <- max(core[[m]]) + BR_GAP * y$d                       # bracket above the highest core
  means <- data.frame(slot = 1:2, y = vapply(1:2, function(s) mean(core[[m]][core$slot == s]), 1))
  ggplot(core) +
    geom_point(aes(x = x_box, y = .data[[m]], colour = factor(slot)), shape = 16,
               size = size16(PT_BOX_DOT), stroke = 0, alpha = A_CORE) +
    geom_boxplot(aes(x = slot, y = .data[[m]], group = slot), colour = BOX_COL,
                 width = BOX_W, fill = NA, linewidth = pt(LW_BOX),
                 median.linewidth = pt(LW_MEDIAN), outlier.shape = NA) +
    geom_point(data = means, aes(x = slot, y = y), shape = 16, size = size16(PT_BOX_MEAN),
               stroke = 0, colour = BOX_COL) +
    annotate("segment", x = 1, xend = 2, y = by, yend = by, colour = BOX_COL,
             linewidth = pt(LW_BRACKET)) +
    annotate("segment", x = 1:2, xend = 1:2, y = by, yend = by - BR_TICK * y$d, colour = BOX_COL,
             linewidth = pt(LW_BRACKET)) +
    annotate("text", x = 1.5, y = by + BR_TXT * y$d, label = sprintf("italic(p)~'%s'", fp(P_WELCH[[m]])),
             parse = TRUE, vjust = 0, family = FONT, size = fs(FS_P)) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = BOX_X, breaks = 1:2, labels = X_LAB, expand = expansion(0)) +
    scale_y_continuous(limits = y$lim, breaks = scales::breaks_pretty(n = 4), labels = num_lab,
                       expand = expansion(0)) +
    labs(x = NULL, y = Y_TITLE[[m]]) +
    theme_fig
}

# ---- assemble ------------------------------------------------------------------
cells <- c(lapply(letters[1:4], row_letter), lapply(MEAS, plot_panel))
design <- c(area(1, 1), area(1, 2), area(1, 3), area(1, 4),
            area(2, 1), area(2, 2), area(2, 3), area(2, 4))
heights <- unit(c(TITLE_H, PANEL_H), "mm")
# four frame columns of the same width W; everything else has a fixed size
build <- function(W) wrap_plots(cells, design = design, widths = unit(rep(W, 4), "mm"), heights = heights)
W0 <- 35
d0 <- fig_size(build(W0), FIG_W)
W <- W0 + (FIG_W - d0[["w"]]) / 4
fig <- build(W)
d1 <- fig_size(fig, FIG_W)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
FIG_H <- d1[["h"]]
cat(sprintf("\nFigure %.0f x %.1f mm; frames %.1f x %.0f mm each\n", FIG_W, FIG_H, W, PANEL_H))

save_figure(fig, "fig_angles.png", width = FIG_W, height = FIG_H, units = "mm")
