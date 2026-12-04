# fig_angles.R -- Figure 3: CPI and PRA of the experimental discoidal and
# Levallois cores (fig-angles of the manuscript).
#
#   Double column, 190 mm wide like every figure of the paper, with the shared
#   theme and helpers of R/palette.R. The figure compares the two groups, as the
#   text does: Welch t tests of the core means and GMDs of CPI and PRA,
#   Levallois (21 cores, all subtypes together) against Discoid (5 cores).
#   a  For each of CPI mean, CPI GMD, PRA mean and PRA GMD: the value of every
#      core by group (points in the group colour, PAL_TYPE, spread sideways so
#      that they do not overlap), and beside each group its mean with the 95%
#      confidence interval of the mean (t interval).
#   b  Under each panel of a: the difference of the group means (Levallois minus
#      Discoid) with its 95% Welch confidence interval, on one axis shared by the
#      four panels, with a dashed line at 0; above each panel, Welch's t, its df
#      and p. A difference whose interval excludes 0 is drawn in black with its
#      statistics in bold; the others in grey.
#   c  Four cores, for display: two discoidal, then two Levallois, each type
#      ordered by mean PRA (about 40 deg, then about 34 deg), under a bracket
#      naming the type (the style of fig_archaeo.R). For each core: the PRA
#      colour strip (0 deg at the foot, 90 deg at the top), the plan view
#      (R/plan_views.R assets; a discoidal core viewed from the face with more
#      scars, a Levallois core from the face with fewer, its main flaking
#      surface) and the mean and GMD of CPI and of PRA. The cores of c are not
#      marked in a.
#   Axes of a: the range of the core values and intervals, 8% of it added; b: the
#   range of the intervals and 0, 12% of it added.
#
# p values and intervals: stats::t.test (Welch), Levallois against Discoid, as
# cpi_mean_p ... pra_gmd_ci_hi of paper/_analysis.R; written to
# fig_angles_tests.csv, which paper/_analysis.R checks against its own values.
#
# Input : results/scar_angles/cpi_per_scar.csv (block EXP); the core values are
#         checked against results/angle_summary/cpi_pra_descriptive.csv;
#         figures/figure_assets/cpi_specimens.csv and cpi_<specimen>.png (the plan
#         views, drawn by analysis/scripts/fig_cpi_specimens.py)
# Output: figures/fig_angles.png (600 dpi);
#         results/fig_angles/fig_angles_values.csv (the core values drawn, with the
#         position in c of each core shown there), results/fig_angles/fig_angles_tests.csv
#         (group means, difference, 95% CI, t, df and Welch p of each summary)
# Seed  : none (the sideways spread of the points is deterministic)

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
DIFF_TITLE <- "Levallois −\ndiscoidal (°)"
HEADING  <- c(Discoid = "Discoidal cores", Levallois = "Levallois cores")   # brackets of c
TOL <- 1e-9

# ---- style: R/palette.R (make_theme_fig, row_letter) as every figure ---------------
FONT     <- "Arial"
FS_SMALL <- 6.5           # p values, labels of the strips
FS_TYPE  <- 7.5           # headings of c
FS_VAL   <- 7.5           # values of c
PT_CORE  <- 1.6; A_CORE <- 0.8            # cores: diameter mm, opacity
PT_MEAN  <- 1.5                           # group mean, difference: diameter mm
LW_CI    <- 0.75                          # confidence intervals, pt
LW_ZERO  <- 0.5; COL_ZERO <- "grey55"     # line at 0 of b
COL_NS   <- "grey60"; COL_NS_TXT <- "grey40"   # differences whose interval includes 0: mark, text
X_LIM    <- c(0.45, 2.55)                 # x of a and b; groups at 1 and 2
X_CI     <- 0.33                          # mean and interval to the right of the points of a group
SWARM_D  <- 1.08                          # least distance between points, in diameters
Y_PAD_A  <- 0.08; Y_PAD_B <- 0.12

# ---- geometry, mm --------------------------------------------------------------
FIG_W   <- 190            # double column, as every figure of the paper
TITLE_H <- 5              # line of a panel letter
H_A     <- 38             # frames of a
H_B     <- 18             # frames of b
# vertical gaps, set so that they are even: the foot of a (its group names) to the
# baseline of b equals the foot of b (its frames) to the baseline of c, and the
# baseline of each letter to the top of its panel (frame, statistics or heading)
# is about 2 mm
TITLE_B <- 5              # letter line of b
TITLE_C <- 5.67           # letter line of c (b has no axis text below its frames)
M_SIDE  <- 1              # left and right margins of c
LAB_W   <- 4.5            # room for the labels left of a PRA strip
STRIP_W <- 2.0            # PRA strip
GAP_SP  <- 1.5            # strip to the plan view
GAP_IN  <- 4              # between the two cores of a type
# heading of each type in c: a bracket as that of "Rarefied" in fig_archaeo.R, a
# line at the mid-height of the name, broken for it, with end ticks pointing down
LW_RULE <- 0.4            # line of the bracket, pt
BRACKET_GAP  <- 1.5       # line to the name, either side, mm
BRACKET_TICK <- 1.2       # end ticks, mm
HEAD_GAP <- 1.0           # foot of the end ticks to the top of the plan views, mm
TYPE_H  <- 1.96           # foot of the top part (a, b and the letter of c) to the top of the plan views
VAL_GAP <- 1.5            # plan view to the first line of values
VAL_STEP <- 3.4           # between the lines of values
FOOT    <- 1.5            # below the last line of values

# ---- helpers (shared definitions in R/palette.R and R/plan_views.R) ---------------
theme_fig <- make_theme_fig()
rel <- function(...) here::here("results", ...)
pad_range <- function(v, s) { r <- range(v); r + c(-1, 1) * s * diff(r) }
brk <- scales::breaks_pretty(n = 5)

# sideways offsets (mm) of points at heights y (mm), so that no two centres are
# closer than d: the points are placed from the lowest up, each at the first free
# offset of 0, +s, -s, +2s, -2s, ...
swarm_mm <- function(y, d, s = 0.55 * d) {
  cand <- c(0, as.vector(rbind(seq_len(40), -seq_len(40)))) * s
  x <- numeric(length(y)); placed <- integer(0)
  for (i in order(y)) {
    for (cx in cand) {
      if (all((x[placed] - cx)^2 + (y[placed] - y[i])^2 >= d^2 - 1e-9)) { x[i] <- cx; break }
    }
    placed <- c(placed, i)
  }
  x
}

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

# the cores of c, in their order: Discoid, Discoid, Levallois, Levallois
views <- read_plan_views(FIGURE, core)
core$pos_c <- match(core$ID, views$ID)                             # NA: not shown in c
views <- cbind(views[c("order", "ID", "specimen", "file", "width_mm", "height_mm", "dpi", "mm_per_mm", "img")],
               core[match(views$ID, core$ID), c("class", "n_scar", MEAS)])
stopifnot(nrow(views) == 4L, identical(views$class, rep(GROUPS, each = 2)),
          length(unique(views$width_mm)) == 1, length(unique(views$height_mm)) == 1)
cat("\nCores of c\n")
print(views[c("order", "specimen", "class", "n_scar", MEAS)], row.names = FALSE, digits = 4)

# ---- tests: Welch t test, Levallois against Discoid, as paper/_analysis.R -----------
tests <- do.call(rbind, lapply(MEAS, function(m) {
  lev <- core[[m]][core$class == "Levallois"]; dis <- core[[m]][core$class == "Discoid"]
  tt <- stats::t.test(lev, dis)
  data.frame(measure = m, n_Discoid = length(dis), n_Levallois = length(lev),
             mean_Discoid = mean(dis), mean_Levallois = mean(lev), diff = mean(lev) - mean(dis),
             ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], t = unname(tt$statistic),
             df = unname(tt$parameter), p_welch = tt$p.value)
}))
stopifnot(!anyNA(tests))
tests$ci_excludes_0 <- tests$ci_lo > 0 | tests$ci_hi < 0             # drawn in black in b
cat("\nLevallois - Discoid (Welch t test)\n")
print(tests[c("measure", "diff", "ci_lo", "ci_hi", "t", "df", "p_welch")], row.names = FALSE, digits = 4)

# group means and their 95% t intervals (a)
grp <- do.call(rbind, lapply(MEAS, function(m) do.call(rbind, lapply(seq_along(GROUPS), function(s) {
  v <- core[[m]][core$slot == s]; ci <- stats::t.test(v)$conf.int
  data.frame(measure = m, slot = s, class = GROUPS[s], mean = mean(v), lo = ci[1], hi = ci[2])
}))))

core_out <- core[order(core$slot, core$ID), ]
save_result(core_out[c("ID", "class", "n_scar", "pos_c", MEAS)], "fig_angles_values.csv", "fig_angles")
save_result(tests, "fig_angles_tests.csv", "fig_angles")

# ---- axis ranges -------------------------------------------------------------------
LIM_A <- lapply(stats::setNames(MEAS, MEAS), function(m)
  pad_range(c(core[[m]], grp$lo[grp$measure == m], grp$hi[grp$measure == m]), Y_PAD_A))
LIM_B <- pad_range(c(tests$ci_lo, tests$ci_hi, 0), Y_PAD_B)

# ---- panels ------------------------------------------------------------------------
GRP_COL <- stats::setNames(unname(PAL_TYPE[GROUPS]), GROUPS)
X_LAB   <- unname(LABELS[GROUPS])

strip_panel <- function(m, W) {               # a: the cores by group, mean and interval beside
  d <- core; d$value <- d[[m]]
  y_mm <- (d$value - LIM_A[[m]][1]) / diff(LIM_A[[m]]) * H_A
  d$x <- d$slot
  for (s in seq_along(GROUPS)) {
    k <- d$slot == s
    d$x[k] <- s + swarm_mm(y_mm[k], SWARM_D * PT_CORE) * diff(X_LIM) / W
  }
  g <- grp[grp$measure == m, ]
  ggplot() +
    geom_point(data = d, aes(x, value, colour = class), shape = 16, size = size16(PT_CORE),
               stroke = 0, alpha = A_CORE) +
    geom_segment(data = g, aes(x = slot + X_CI, xend = slot + X_CI, y = lo, yend = hi),
                 linewidth = pt(LW_CI), colour = "black", lineend = "butt") +
    geom_point(data = g, aes(slot + X_CI, mean), shape = 16, size = size16(PT_MEAN), stroke = 0,
               colour = "black") +
    scale_colour_manual(values = GRP_COL) +
    scale_x_continuous(limits = X_LIM, breaks = 1:2, labels = X_LAB, expand = expansion(0)) +
    scale_y_continuous(limits = LIM_A[[m]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    labs(x = NULL, y = AX_TITLE[[m]]) +
    theme_fig + theme(axis.ticks.x = element_blank())
}

# Welch's t, df and p of one comparison; bold where the interval excludes 0
stat_expr <- function(r) {
  s <- paste0("= ", sub("^-", "−", sprintf("%.2f", r$t)), "; df = ", sprintf("%.1f", r$df), ";")
  if (r$ci_excludes_0) bquote(bolditalic(t) ~ bold(.(s)) ~ bolditalic(p) ~ bold(.(fp(r$p_welch))))
  else bquote(italic(t) ~ .(s) ~ italic(p) ~ .(fp(r$p_welch)))
}

diff_panel <- function(m, first) {            # b: the difference and its interval, statistics above
  r <- tests[tests$measure == m, ]
  col <- if (r$ci_excludes_0) "black" else COL_NS
  ggplot(r) +
    geom_hline(yintercept = 0, linetype = "22", linewidth = pt(LW_ZERO), colour = COL_ZERO) +
    geom_segment(aes(x = 1.5, xend = 1.5, y = ci_lo, yend = ci_hi), linewidth = pt(LW_CI),
                 colour = col, lineend = "butt") +
    geom_point(aes(1.5, diff), shape = 16, size = size16(PT_MEAN), stroke = 0, colour = col) +
    scale_x_continuous(limits = X_LIM, expand = expansion(0)) +
    scale_y_continuous(limits = LIM_B, breaks = brk, labels = num_lab, expand = expansion(0)) +
    labs(x = NULL, y = if (first) DIFF_TITLE else NULL, title = stat_expr(r)) +
    theme_fig +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(size = FS_SMALL, hjust = 0.5,
                                    colour = if (r$ci_excludes_0) "black" else COL_NS_TXT,
                                    margin = margin(0, 0, 0.8, 0, unit = "mm")),
          plot.title.position = "panel")
}

# ---- assemble a, b and the letter of c (so that the three letters align) -----------
build_top <- function(W) {
  cells <- c(list(row_letter("a")), lapply(MEAS, strip_panel, W = W),
             list(row_letter("b")),
             lapply(seq_along(MEAS), function(i) diff_panel(MEAS[i], i == 1)),
             list(row_letter("c")))
  design <- c(area(1, 1, 1, 4), area(2, 1), area(2, 2), area(2, 3), area(2, 4),
              area(3, 1, 3, 4), area(4, 1), area(4, 2), area(4, 3), area(4, 4),
              area(5, 1, 5, 4))
  wrap_plots(cells, design = design, widths = unit(rep(W, 4), "mm"),
             heights = unit(c(TITLE_H, H_A, TITLE_B, H_B, TITLE_C), "mm"))
}
W0 <- 30
d0 <- fig_size(build_top(W0), FIG_W)
W <- W0 + (FIG_W - d0[["w"]]) / 4
top <- build_top(W)
d1 <- fig_size(top, FIG_W)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
TOP_H <- d1[["h"]]

# ---- c: positions, mm ------------------------------------------------------------------
PLAN_W <- views$width_mm[1]; PLAN_H <- views$height_mm[1]
UNIT_W <- LAB_W + STRIP_W + GAP_SP + PLAN_W                # one core: labels, strip, plan view
GAP_OUT <- FIG_W - 2 * M_SIDE - 4 * UNIT_W - 2 * GAP_IN    # between the two types
stopifnot(GAP_OUT > GAP_IN)
X_UNIT <- M_SIDE + c(0, UNIT_W + GAP_IN, 2 * UNIT_W + GAP_IN + GAP_OUT, 3 * UNIT_W + 2 * GAP_IN + GAP_OUT)
BOT_H <- TYPE_H + PLAN_H + VAL_GAP + 2 * VAL_STEP + FOOT          # below the letter line of c
FIG_H <- TOP_H + BOT_H
val_line <- function(name, m, g) sprintf("%s: Mean = %.0f°; GMD = %.0f°", name, m, g)
VAL_TXT <- c(val_line("CPI", views$CPI_mean, views$CPI_GMD), val_line("PRA", views$PRA_mean, views$PRA_GMD))
VAL_W <- local({
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = 100, height = 20, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  max(vapply(VAL_TXT, function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = FONT,
    fontsize = FS_VAL))), "mm", valueOnly = TRUE), 1))
})
stopifnot(VAL_W <= UNIT_W)
cat(sprintf("\nFigure %.0f x %.1f mm: a and b %.1f mm (frames %.1f mm wide; a %.0f mm, b %.0f mm high); c %.1f mm\n  plan views %.0f x %.0f mm; gaps %.1f mm within a type, %.1f mm between types; values %.1f mm wide\n",
            FIG_W, FIG_H, TOP_H, W, H_A, H_B, BOT_H, PLAN_W, PLAN_H, GAP_IN, GAP_OUT, VAL_W))

# ---- c: drawing ----------------------------------------------------------------------
strip_pra <- function(x0, y0) {                       # 0 deg at the foot, 90 deg at the top
  grid.raster(matrix(rev(grDevices::colorRampPalette(RAMP_PRA)(256)), ncol = 1), mm(x0), mm(y0),
              width = mm(STRIP_W), height = mm(PLAN_H), just = c("left", "bottom"), interpolate = TRUE)
  gp <- gpar(fontfamily = FONT, fontsize = FS_SMALL)
  xl <- x0 - 0.6
  grid.text("90°", mm(xl), mm(y0 + PLAN_H), just = c("right", "top"), gp = gp)
  grid.text("0°", mm(xl), mm(y0), just = c("right", "bottom"), gp = gp)
  grid.text("PRA", mm(xl - 1.2), mm(y0 + PLAN_H / 2), just = c("centre", "centre"), rot = 90, gp = gp)
}
draw_c <- function() {
  y_top <- BOT_H - TYPE_H                             # top of the plan views
  # a bracket over the two cores of each type, from the labels of the first strip to
  # the right edge of the second plan view: a line at the mid-height of the heading,
  # broken for it, with end ticks pointing down
  gp_h <- gpar(fontfamily = FONT, fontsize = FS_TYPE)
  gp_l <- gpar(col = "black", lwd = LW_RULE / 0.75, lineend = "butt", linejoin = "mitre")
  y_b <- y_top + HEAD_GAP + BRACKET_TICK
  for (g in GROUPS) {
    k <- which(views$class == g)
    x1 <- X_UNIT[min(k)] + 0.5; x2 <- X_UNIT[max(k)] + UNIT_W; xm <- (x1 + x2) / 2
    tw <- convertWidth(grobWidth(textGrob(HEADING[[g]], gp = gp_h)), "mm", valueOnly = TRUE)
    grid.lines(mm(c(x1, x1, xm - tw / 2 - BRACKET_GAP)), mm(c(y_b - BRACKET_TICK, y_b, y_b)), gp = gp_l)
    grid.lines(mm(c(xm + tw / 2 + BRACKET_GAP, x2, x2)), mm(c(y_b, y_b, y_b - BRACKET_TICK)), gp = gp_l)
    grid.text(HEADING[[g]], mm(xm), mm(y_b), just = c("centre", "centre"), gp = gp_h)
  }
  for (k in seq_len(nrow(views))) {
    x_strip <- X_UNIT[k] + LAB_W
    x_plan  <- x_strip + STRIP_W + GAP_SP
    strip_pra(x_strip, y_top - PLAN_H)
    grid.raster(views$img[[k]], mm(x_plan), mm(y_top), width = mm(PLAN_W), height = mm(PLAN_H),
                just = c("left", "top"), interpolate = TRUE)
    yv <- y_top - PLAN_H - VAL_GAP - VAL_STEP / 2 - c(0, VAL_STEP)
    lab <- c(val_line("CPI", views$CPI_mean[k], views$CPI_GMD[k]),
             val_line("PRA", views$PRA_mean[k], views$PRA_GMD[k]))
    for (j in 1:2) grid.text(lab[j], mm(x_strip), mm(yv[j]), just = c("left", "centre"),
                             gp = gpar(fontfamily = FONT, fontsize = FS_VAL))
  }
}

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, y = 0, width = mm(FIG_W), height = mm(FIG_H), just = c("left", "bottom")))
  pushViewport(viewport(x = 0, y = mm(FIG_H), width = mm(FIG_W), height = mm(TOP_H), just = c("left", "top")))
  grid.draw(patchworkGrob(top))
  popViewport()
  draw_c()
  popViewport()
}
save_figure(draw_figure, "fig_angles.png", width = FIG_W, height = FIG_H, units = "mm")
