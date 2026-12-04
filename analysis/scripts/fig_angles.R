# fig_angles.R -- Figure 3: CPI and PRA of the experimental peripheral cores
# (fig-angles of the manuscript).
#
#   Double column, 190 mm wide like every figure of the paper, with the shared
#   theme and helpers of R/palette.R.
#   Top: a key of the two groups, Discoidal (5 cores) and Levallois (21 cores,
#   all subtypes together), then two scatter panels, one point per core:
#     a  CPI mean against CPI GMD,
#     b  PRA mean against PRA GMD,
#   each core value computed from its scars (GMD = gini_md()). Points in the
#   group colour (PAL_TYPE, shape 16, 1.8 mm, opacity 0.8); the four specimens
#   drawn below are ringed in black and numbered. Along the top and right of each
#   panel, box plots of the two groups on the axis of the panel (fill the group
#   colour at 45%, black outline 0.5 pt, median 1.1 pt, whiskers to 1.5 x IQR,
#   cores beyond them as open dots, group mean as a black dot), each with the
#   p value of the Welch t test of Levallois against Discoid.
#   Axes: the range of the core values, 6% of it added on x and 9% on y; the box
#   plots share the axis of their panel.
#   Bottom: four specimens in plan view (R/plan_views.R), numbered as in the
#   panels, with their type, number of scars, and mean / GMD of CPI and PRA; then
#   the PRA colour bar and the line key of the plan views.
#
# p values: Welch t tests of the Levallois against the Discoid core values, as
# cpi_mean_p, cpi_gmd_p, pra_mean_p and pra_gmd_p of paper/_analysis.R (computed
# there from results/angle_summary/cpi_pra_descriptive.csv); written to
# fig_angles_tests.csv, which paper/_analysis.R checks against its own values.
#
# Input : results/scar_angles/cpi_per_scar.csv (block EXP); the core values are
#         checked against results/angle_summary/cpi_pra_descriptive.csv;
#         figures/figure_assets/cpi_specimens.csv and cpi_<specimen>.png (the plan
#         views, drawn by analysis/scripts/fig_cpi_specimens.py)
# Output: figures/fig_angles.png (600 dpi);
#         results/fig_angles/fig_angles_values.csv (the core values drawn, with the
#         number of each specimen shown), results/fig_angles/fig_angles_tests.csv
#         (group means and Welch p of each axis)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

FIGURE  <- "fig_angles"                                            # rows of cpi_specimens.csv
GROUPS  <- c("Discoid", "Levallois")
LABELS  <- c(Discoid = "Discoidal", Levallois = "Levallois")       # shown; the data keep "Discoid"
MEAS    <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
AX_TITLE <- c(CPI_mean = "CPI mean (°)", CPI_GMD = "CPI GMD (°)",
              PRA_mean = "PRA mean (°)", PRA_GMD = "PRA GMD (°)")
PANELS  <- list(a = c(x = "CPI_mean", y = "CPI_GMD"), b = c(x = "PRA_mean", y = "PRA_GMD"))
TOL <- 1e-9

# ---- style: R/palette.R (make_theme_fig, row_letter) as every figure ---------------
FONT    <- "Arial"
FS_KEY  <- 7.5            # key of the groups
FS_P    <- 6.5            # p values, specimen numbers
# points: diameter, mm
PT_CORE <- 1.8; A_CORE <- 0.8             # cores
PT_RING <- 3.0; LW_RING <- 0.7            # ring round a specimen (diameter mm, line pt)
PT_MEAN <- 1.3                            # group mean on the box plots
PT_OUT  <- 1.1; LW_OUT <- 0.5             # cores beyond the whiskers
# line widths, pt
LW_BOX <- 0.5; LW_MEDIAN <- 1.1
BOX_W   <- 0.55           # box width (group positions 1 and 2)
BOX_LIM <- c(0.35, 2.65)  # extent of the box-plot strips across the boxes
A_FILL  <- 0.45           # box fill: the group colour at this opacity
X_PAD <- 0.06; Y_PAD <- 0.09               # shares of the range of the core values
NUM_DX <- 1.6; NUM_DY <- 1.1               # specimen number from its point, mm

# ---- geometry, mm --------------------------------------------------------------
FIG_W   <- 190            # double column, as every figure of the paper
KEY_H   <- 4              # line of the group key
KEY_X0  <- 9              # left end of the group key
TITLE_H <- 5              # line of a panel letter
MARG    <- 10             # depth of the box-plot strips (top: height; right: width)
PANEL_H <- 52             # height of the scatter frames
GAP_AB  <- 3              # between the right strip of a and the axis of b
SPEC_L  <- 3              # left edge of the first plan view
SPEC_R  <- 1.5            # right margin after the last plan view
SPEC_TOP_GAP <- 4         # from the bottom of the panels to the specimen titles
KEY_GAP <- 2              # from the scale bars to the PRA key

# ---- helpers (shared definitions in R/palette.R and R/plan_views.R) ---------------
theme_fig <- make_theme_fig()
rel <- function(...) here::here("results", ...)
p_expr <- function(p) bquote(italic(p) ~ .(fp(p)))
theme_strip <- theme(axis.text = element_blank(), axis.ticks = element_blank(),
                     axis.title = element_blank(), axis.ticks.length = unit(0, "mm"),
                     panel.border = element_blank(), panel.background = element_blank(),
                     plot.margin = margin(0, 0, 0, 0))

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
  ID = x$ID[1], class = x$class[1], n_scar = nrow(x), n_cpi = nrow(x),
  CPI_mean = mean(x$CPI), CPI_GMD = gini_md(x$CPI),
  PRA_mean = mean(x$PRA), PRA_GMD = gini_md(x$PRA))))
chk <- desc[match(core$ID, desc$ID), ]
d_chk <- abs(unname(as.matrix(chk[MEAS])) - unname(as.matrix(core[MEAS])))
stopifnot(!anyNA(chk$ID), all(chk$class == core$class), all(chk$n_scar == core$n_scar),
          all(chk$n_cpi == core$n_cpi), !anyNA(d_chk), max(d_chk) < TOL)
cat(sprintf("\nCore values (CPI/PRA mean and GMD) of %d cores equal cpi_pra_descriptive.csv: max |difference| %.2e deg\n",
            nrow(core), max(d_chk)))
core$slot <- match(core$class, GROUPS)
n_core <- as.integer(table(factor(core$class, GROUPS)))
stopifnot(identical(n_core, c(5L, 21L)))

# the specimens of the plan views, numbered in their order
views <- read_plan_views(FIGURE, core)
core$spec <- match(core$ID, views$ID)                              # NA: not shown below
views <- cbind(views[c("order", "ID", "specimen", "file", "width_mm", "height_mm", "dpi", "mm_per_mm", "img")],
               core[match(views$ID, core$ID), c("class", "n_scar", MEAS)])
cat("\nSpecimens drawn in plan view\n")
print(views[c("order", "specimen", "class", "n_scar", MEAS, "mm_per_mm")], row.names = FALSE, digits = 4)

# ---- p values: Welch t test, Levallois against Discoid, as paper/_analysis.R ----------
tests <- do.call(rbind, lapply(seq_along(MEAS), function(i) {
  m <- MEAS[i]
  tt <- stats::t.test(core[[m]][core$slot == 2], core[[m]][core$slot == 1])
  data.frame(panel = c("a", "a", "b", "b")[i], axis = c("x", "y", "x", "y")[i], measure = m,
             n_Discoid = n_core[1], n_Levallois = n_core[2],
             mean_Discoid = mean(core[[m]][core$slot == 1]), mean_Levallois = mean(core[[m]][core$slot == 2]),
             p_welch = tt$p.value)
}))
P_WELCH <- stats::setNames(tests$p_welch, MEAS)
stopifnot(!anyNA(P_WELCH))
cat("\np values (Welch t test, Levallois against Discoid)\n")
print(transform(tests, label = paste("p", fp(p_welch))), row.names = FALSE, digits = 6)

core <- core[order(core$slot, core$ID), ]
save_result(core[c("ID", "class", "n_scar", "spec", MEAS)], "fig_angles_values.csv", "fig_angles")
save_result(tests, "fig_angles_tests.csv", "fig_angles")

# ---- axis ranges -------------------------------------------------------------------
pad_range <- function(v, s) { r <- range(v); r + c(-1, 1) * s * diff(r) }
LIM <- c(lapply(stats::setNames(MEAS[c(1, 3)], MEAS[c(1, 3)]), function(m) pad_range(core[[m]], X_PAD)),
         lapply(stats::setNames(MEAS[c(2, 4)], MEAS[c(2, 4)]), function(m) pad_range(core[[m]], Y_PAD)))
brk <- scales::breaks_pretty(n = 5)

# ---- console: values for checking --------------------------------------------------
cat("\nBox plots (deg): quartiles (type 7, as geom_boxplot), mean, cores beyond 1.5 x IQR\n")
print(do.call(rbind, lapply(MEAS, function(m) do.call(rbind, lapply(1:2, function(s) {
  v <- core[[m]][core$slot == s]; q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
  out <- v[v < q[1] - 1.5 * diff(q[c(1, 3)]) | v > q[3] + 1.5 * diff(q[c(1, 3)])]
  data.frame(measure = m, group = LABELS[[GROUPS[s]]], q1 = q[1], median = q[2], q3 = q[3],
             mean = mean(v), beyond = paste(sprintf("%.1f", out), collapse = ", "))
})))), row.names = FALSE, digits = 5)
cat("\nAxes (deg)\n")
print(data.frame(measure = MEAS, lo = vapply(LIM[MEAS], `[`, 1, 1), hi = vapply(LIM[MEAS], `[`, 1, 2),
                 breaks = vapply(MEAS, function(m) { b <- brk(LIM[[m]])
                   paste(b[b >= LIM[[m]][1] & b <= LIM[[m]][2]], collapse = ", ") }, "")),
      row.names = FALSE, digits = 5)

# ---- panels ------------------------------------------------------------------------
GRP_COL  <- stats::setNames(unname(PAL_TYPE[GROUPS]), GROUPS)
GRP_FILL <- stats::setNames(grDevices::adjustcolor(GRP_COL, alpha.f = A_FILL), GROUPS)
means <- do.call(rbind, lapply(MEAS, function(m) data.frame(
  measure = m, slot = 1:2, class = GROUPS, value = vapply(1:2, function(s) mean(core[[m]][core$slot == s]), 1))))

scatter_panel <- function(xm, ym, W) {
  sp <- core[!is.na(core$spec), ]
  dx <- NUM_DX * diff(LIM[[xm]]) / W
  dy <- NUM_DY * diff(LIM[[ym]]) / PANEL_H
  ggplot(core, aes(.data[[xm]], .data[[ym]])) +
    geom_point(aes(colour = class), shape = 16, size = size16(PT_CORE), stroke = 0, alpha = A_CORE) +
    geom_point(data = sp, shape = 21, fill = NA, colour = "black",
               size = size21(PT_RING, stroke_of(LW_RING)), stroke = stroke_of(LW_RING)) +
    geom_text(data = sp, aes(x = .data[[xm]] + dx, y = .data[[ym]] + dy, label = spec),
              hjust = 0, vjust = 0, family = FONT, fontface = "bold", size = fs(FS_P)) +
    scale_colour_manual(values = GRP_COL) +
    scale_x_continuous(limits = LIM[[xm]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    scale_y_continuous(limits = LIM[[ym]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    labs(x = AX_TITLE[[xm]], y = AX_TITLE[[ym]]) +
    theme_fig
}

box_layers <- function(m, horizontal) {
  d <- core; d$value <- d[[m]]
  mn <- means[means$measure == m, ]
  aes_box <- if (horizontal) aes(x = value, y = slot, group = slot, fill = class)
             else aes(x = slot, y = value, group = slot, fill = class)
  aes_mn <- if (horizontal) aes(x = value, y = slot) else aes(x = slot, y = value)
  list(
    geom_boxplot(data = d, mapping = aes_box, orientation = if (horizontal) "y" else "x",
                 width = BOX_W, colour = "black", linewidth = pt(LW_BOX),
                 median.linewidth = pt(LW_MEDIAN), staple.linewidth = 0,
                 outlier.shape = 21, outlier.fill = "white", outlier.colour = "black",
                 outlier.size = size21(PT_OUT, stroke_of(LW_OUT)), outlier.stroke = stroke_of(LW_OUT)),
    geom_point(data = mn, mapping = aes_mn, shape = 16, size = size16(PT_MEAN), stroke = 0,
               colour = "black"),
    scale_fill_manual(values = GRP_FILL)
  )
}

top_strip <- function(m) {                     # box plots along x, p value above on the right
  ggplot() + box_layers(m, TRUE) +
    scale_x_continuous(limits = LIM[[m]], expand = expansion(0)) +
    scale_y_continuous(limits = BOX_LIM, expand = expansion(0)) +
    labs(title = p_expr(P_WELCH[[m]])) +
    theme_fig + theme_strip +
    theme(plot.title = element_text(size = FS_P, hjust = 1, margin = margin(0, 0, 0.6, 0, unit = "mm")),
          plot.title.position = "panel")
}

right_strip <- function(m) {                   # box plots along y, p value below
  ggplot() + box_layers(m, FALSE) +
    scale_x_continuous(limits = BOX_LIM, expand = expansion(0)) +
    scale_y_continuous(limits = LIM[[m]], expand = expansion(0)) +
    labs(x = p_expr(P_WELCH[[m]])) +
    theme_fig + theme_strip +
    theme(axis.title.x = element_text(size = FS_P, margin = margin(1.2, 0, 0, 0, unit = "mm")))
}

# ---- assemble the top: key, letters, strips and scatter panels -------------------
build_top <- function(W) {
  cells <- list(
    plot_spacer(),                             # the key of the groups, drawn by draw_figure()
    row_letter("a"), row_letter("b"),
    top_strip(PANELS$a[["x"]]), top_strip(PANELS$b[["x"]]),
    scatter_panel(PANELS$a[["x"]], PANELS$a[["y"]], W), right_strip(PANELS$a[["y"]]),
    scatter_panel(PANELS$b[["x"]], PANELS$b[["y"]], W), right_strip(PANELS$b[["y"]]))
  design <- c(area(1, 1, 1, 5),
              area(2, 1), area(2, 4),
              area(3, 1), area(3, 4),
              area(4, 1), area(4, 2), area(4, 4), area(4, 5))
  wrap_plots(cells, design = design,
             widths = unit(c(W, MARG, GAP_AB, W, MARG), "mm"),
             heights = unit(c(KEY_H, TITLE_H, MARG, PANEL_H), "mm"))
}
W0 <- 60
d0 <- fig_size(build_top(W0), FIG_W)
W <- W0 + (FIG_W - d0[["w"]]) / 2
top <- build_top(W)
d1 <- fig_size(top, FIG_W)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
TOP_H <- d1[["h"]]

# ---- the specimen row and the key: positions, mm --------------------------------
SPEC_W <- views$width_mm[1]
stopifnot(all(views$width_mm == SPEC_W))
n_spec <- nrow(views)
spec_gap <- (FIG_W - SPEC_L - SPEC_R - n_spec * SPEC_W) / (n_spec - 1)
spec_x0 <- SPEC_L + (seq_len(n_spec) - 1) * (SPEC_W + spec_gap)
spec_title <- sprintf("%d  %s", views$order, views$specimen)
spec_detail <- lapply(seq_len(n_spec), function(k) c(
  sprintf("%s, %d scars", LABELS[[views$class[k]]], views$n_scar[k]),
  sprintf("CPI %.0f° / %.0f°   PRA %.0f° / %.0f°",
          views$CPI_mean[k], views$CPI_GMD[k], views$PRA_mean[k], views$PRA_GMD[k])))
spec_col <- unname(PAL_TYPE[views$class])
# heights: measure by drawing once on a throwaway device
probe <- function(y_top) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = FIG_W, height = 200, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  pushViewport(viewport(x = 0, y = 0, width = unit(FIG_W, "mm"), height = unit(200, "mm"),
                        just = c("left", "bottom")))
  y_spec <- draw_plan_views(views, spec_x0, y_top, spec_title, spec_detail, spec_col, font = FONT)
  y_key <- draw_plan_key(y_spec - KEY_GAP, x_bar = KEY_BAR_X, x_lines = KEY_LINES_X, font = FONT)
  c(spec = y_spec, key = y_key)
}
KEY_BAR_X <- spec_x0[1] + 24; KEY_LINES_X <- spec_x0[3] + 8   # bar under views 1-2, lines under 3-4
pr <- probe(200)
BOT_H <- SPEC_TOP_GAP + (200 - pr[["key"]])
FIG_H <- TOP_H + BOT_H
cat(sprintf("\nFigure %.0f x %.1f mm: top %.1f mm (scatter frames %.1f x %.0f mm), specimens and key %.1f mm;\n  plan views %.0f x %.0f mm, %.1f mm apart\n",
            FIG_W, FIG_H, TOP_H, W, PANEL_H, BOT_H, SPEC_W, views$height_mm[1], spec_gap))

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, y = 0, width = unit(FIG_W, "mm"), height = unit(FIG_H, "mm"),
                        just = c("left", "bottom")))
  pushViewport(viewport(x = 0, y = unit(FIG_H, "mm"), width = unit(FIG_W, "mm"),
                        height = unit(TOP_H, "mm"), just = c("left", "top")))
  grid.draw(patchworkGrob(top))
  popViewport()
  draw_point_key(x0 = KEY_X0, y = FIG_H - KEY_H / 2,
                 labels = sprintf("%s (n = %d)", LABELS[GROUPS], n_core),
                 col = GRP_COL, pch = 16, d = PT_CORE, alpha = A_CORE, font = FONT, fs = FS_KEY)
  y_spec <- draw_plan_views(views, spec_x0, BOT_H - SPEC_TOP_GAP, spec_title, spec_detail, spec_col,
                            font = FONT)
  draw_plan_key(y_spec - KEY_GAP, x_bar = KEY_BAR_X, x_lines = KEY_LINES_X, font = FONT)
  popViewport()
}
save_figure(draw_figure, "fig_angles.png", width = FIG_W, height = FIG_H, units = "mm")
