# fig_shuidonggou.R -- the archaeological application: Shuidonggou locality 12,
# raw SPI and rarefied SPI of the platform scars of the microblade cores against
# the platform scar count.
#
#   Dolomite (31 cores) and chert (18), Cao et al. (2025) sample, the cores with
#   at least 3 platform scars. Each panel is square: one dot per core against
#   the number of its platform scars, and the least-squares line of the value
#   on the platform scar count over all 49 cores (dark grey, from the lowest to
#   the highest count) on its 95% confidence band (light grey); its slope and p
#   in an empty corner. On the right, same y axis, half as wide: the cores of
#   each material as light jittered dots under a black box plot (1.5 IQR
#   whiskers, mean as a black dot), and a bracket over the two boxes with the
#   p value of the group test.
#   a  raw SPI of the unit directions; group p of the Welch t test.
#   b  rarefied SPI (m = 3); group p of the Welch t test.
#   The core values are recomputed here as in shuidonggou_tests.R and checked
#   against its table; group p values are read from that table. Style, sizes
#   and assembly as fig_archaeo.R.
#
# Input : results/shuidonggou_vectors/sdg12_scars.csv, sdg12_cores.csv,
#         results/shuidonggou_tests/sdg12_parameter_tests.csv
# Output: figures/fig_shuidonggou.png (600 dpi);
#         results/fig_shuidonggou/fig_shuidonggou_values.csv (the core values drawn)
# Seed  : PROJECT_SEED + 1100000, one stream: first the horizontal jitter of
#         the dots in the scatter panels, then that of the dots under the box
#         plots; RAREFIED_SEED inside rarefied_indices()

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

SEED_JIT <- PROJECT_SEED + 1100000L
TOL <- 1e-9

GROUPS    <- MAT_ORDER                  # dolomite, chert
GROUP_LAB <- c("Dolomite", "Chert")     # legend of a
N_CORES   <- c(31L, 18L)
GRP_COL   <- unname(PAL_GROUP[c("more", "fewer")])   # dolomite has more scars
MIN_SCARS <- 3L                         # platform scars a core needs to enter
KINDS     <- c("raw", "rarefied")       # panels a and b
SHOW_BAND <- TRUE                       # 95% confidence band of the fitted line
LEG_CORNER <- "tr"                      # legend corner of a (tl = top left, tr, bl, br)
# corner of the slope and p of each panel
SLOPE_CORNER <- c(raw_SPI = "bl", rarefied_SPI = "tr")

# ---- style (as fig_archaeo.R) ------------------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels
FS_TITLE  <- 7.5          # axis titles
FS_LEG    <- 6.5          # legend of a; slope and p
FS_P      <- 6.5          # p values over the box plots
FS_LETTER <- 10
FRAME_COL <- "grey30"
FIT_COL   <- COL_DARK
BAND_COL  <- "grey85"; BAND_ALPHA <- 0.6
BOX_COL   <- "black"      # box plots, their means and the bracket
# line widths, pt
LW_FRAME <- 0.5; LW_FIT <- 0.6
LW_BOX <- 0.5; LW_MEDIAN <- 1.1; LW_BRACKET <- 0.4
# points: diameter, mm
PT_CORE <- 1.6; A_CORE <- 0.7             # scatter panels
PT_BOX_DOT <- 1.3; A_BOX_DOT <- 0.45      # cores under the box plots
PT_BOX_MEAN <- 1.8                        # group mean on the box plots
JIT <- 0.2                # scatter: horizontal jitter, +- scars
BOX_W <- 0.55             # box width (x units of the box-plot panel)
BOX_JIT <- 0.22           # dots under the box plots: horizontal jitter, +-
N_GRID <- 101             # points along the fitted line and its band

# ---- geometry ------------------------------------------------------------------
FIG_W <- 190              # mm; the height follows from square scatter panels
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter, mm
BOX_FRAC <- 0.5           # box-plot panel width, share of the scatter panel side
BOX_GAP <- 1              # scatter frame to box-plot frame, mm
BOX_X <- c(0.4, 2.6)      # x range of the box-plot panel: boxes at 1 and 2
# y room beyond the data and the band, shares of their range: default, on the
# side of the slope text; the bracket above the highest core, its end ticks,
# its label, and the room above the bracket
Y_PAD <- 0.06; Y_PAD_TXT <- 0.12
BR_GAP <- 0.06; BR_TICK <- 0.025; BR_TXT <- 0.015; BR_HEAD <- 0.10
# legend of a; slope and p, mm
LEG_INSET <- 1.5; LEG_KEY_W <- 4; LEG_GAP <- 1.2; LEG_STEP <- 3.2
TXT_STEP <- 3.0

# ---- helpers (as fig_archaeo.R) -----------------------------------------------------
pt <- function(x) x / 0.75 / ggplot2::.pt         # line width in pt -> linewidth
fs <- function(x) x / ggplot2::.pt                # font size in pt -> text size
mm <- function(x) unit(x, "mm")
size16 <- function(d) d / 0.75                    # shape 16, stroke 0: diameter d mm
num_lab <- function(x) {                          # 0.5 not 0.50; true minus sign
  s <- format(x, trim = TRUE, drop0trailing = TRUE)
  s <- sub("^-", "\u2212", s)
  s[is.na(x)] <- NA
  s
}
# p value as in paper/_analysis.R: "< 0.001" below the floor, "= 0.018" above it
fp <- function(p, digits = 3) {
  floor_p <- 10^(-digits)
  ifelse(p < floor_p, paste0("< ", formatC(floor_p, format = "f", digits = digits)),
         paste0("= ", formatC(p, format = "f", digits = digits)))
}
# two significant digits, trailing zeros kept (0.020, 0.00087), true minus sign
sig2 <- function(x) {
  s <- formatC(signif(x, 2), digits = 2, format = "fg", flag = "#")
  sub("^-", "\u2212", sub("[.]$", "", trimws(s)))
}

theme_fig <- theme_bw(base_size = FS_TITLE, base_family = FONT) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, colour = FRAME_COL, linewidth = pt(LW_FRAME)),
        axis.ticks = element_line(colour = FRAME_COL, linewidth = pt(LW_FRAME)),
        axis.ticks.length = unit(1, "mm"),
        axis.text = element_text(size = FS_TICK, colour = "black"),
        axis.title = element_text(size = FS_TITLE),
        plot.margin = margin(1, 1.5, 1, 1, unit = "mm"),
        legend.position = "none")

rel <- function(...) here::here("results", ...)
read_res <- function(...) readr::read_csv(rel(...), show_col_types = FALSE)
# a panel letter alone on its line, at the left of its cell
row_letter <- function(letter) {
  g <- textGrob(letter, mm(M_LEFT), mm(TITLE_BASE), just = c("left", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = FS_LETTER, fontface = "bold"))
  wrap_elements(full = g, clip = FALSE) + theme(plot.margin = margin(0, 0, 0, 0))
}
near <- function(a, b) length(a) == length(b) && all(abs(a - b) < TOL)
# x and y of k text lines stacked in a corner of the panel (tl, tr, bl, br)
corner_xy <- function(corner, k, step) {
  left <- substr(corner, 2, 2) == "l"
  x <- if (left) mm(LEG_INSET) else unit(1, "npc") - mm(LEG_INSET)
  y <- if (substr(corner, 1, 1) == "t") unit(1, "npc") - mm(LEG_INSET + step * (seq_len(k) - 0.5)) else
    mm(LEG_INSET + step * (rev(seq_len(k)) - 0.5))
  list(x = x, y = y, hjust = if (left) "left" else "right")
}

# ---- core values: as shuidonggou_tests.R ----------------------------------------------
s12_scars <- read_res("shuidonggou_vectors", "sdg12_scars.csv")
s12_cores <- read_res("shuidonggou_vectors", "sdg12_cores.csv")
s12_cores <- s12_cores[s12_cores$has_vectors & s12_cores$material %in% GROUPS, ]
vals <- do.call(rbind, lapply(seq_len(nrow(s12_cores)), function(i) {
  g <- s12_scars[s12_scars$core == s12_cores$core[i] & s12_scars$class == "p", , drop = FALSE]
  if (nrow(g) < MIN_SCARS) return(NULL)
  U  <- unit_dirs(g)
  m3 <- rarefied_indices(list(v_hat = U), m = 3L)
  data.frame(core = s12_cores$core[i], material = s12_cores$material[i], n = nrow(U),
             raw_SPI = par_fabric(U)[["SPI"]], rarefied_SPI = m3$rarefied_SPI)
}))
vals$slot <- match(vals$material, GROUPS)
stopifnot(!anyNA(vals$slot), !anyNA(vals[c("raw_SPI", "rarefied_SPI")]))
VARS <- paste(KINDS, "SPI", sep = "_")                                 # raw_SPI, rarefied_SPI

# ---- checks against the result table ---------------------------------------------------
s12t <- read_res("shuidonggou_tests", "sdg12_parameter_tests.csv")
s12_row <- function(reading, v) {
  r <- s12t[s12t$reading == reading & s12t$variable == v, ]; stopifnot(nrow(r) == 1L); r
}
r_raw <- s12_row("platform scars: raw", "SPI")
r_rar <- s12_row("platform scars: rarefied index", "rarefied_SPI")
grp_mean <- function(v) unname(vapply(GROUPS, function(g) mean(vals[[v]][vals$material == g]), numeric(1)))
grp_n <- unname(vapply(GROUPS, function(g) sum(vals$material == g), integer(1)))
stopifnot(
  identical(grp_n, N_CORES),
  near(grp_n, c(r_raw$n_dolomite, r_raw$n_chert)), near(grp_n, c(r_rar$n_dolomite, r_rar$n_chert)),
  near(grp_mean("raw_SPI"),      c(r_raw$mean_dolomite, r_raw$mean_chert)),
  near(grp_mean("rarefied_SPI"), c(r_rar$mean_dolomite, r_rar$mean_chert)))

# group p values of the two panels (Welch t), from the result table
P_VAL <- c(raw = r_raw$p_welch, rarefied = r_rar$p_welch)
P_TEST <- c(raw = "Welch t", rarefied = "Welch t")
p_of <- function(v) P_VAL[[sub("_.*$", "", v)]]

# ---- fitted lines: value ~ platform scar count, all 49 cores ------------------------------
n_grid <- data.frame(n = seq(min(vals$n), max(vals$n), length.out = N_GRID))
fits <- lapply(stats::setNames(VARS, VARS), function(v) stats::lm(vals[[v]] ~ n, data = vals))
slope <- do.call(rbind, lapply(VARS, function(v) {
  co <- summary(fits[[v]])$coefficients["n", ]
  data.frame(variable = v, slope = co[["Estimate"]], se = co[["Std. Error"]],
             t = co[["t value"]], p = co[["Pr(>|t|)"]])
}))
band <- do.call(rbind, lapply(VARS, function(v) {
  pr <- stats::predict(fits[[v]], newdata = n_grid, interval = "confidence", level = 0.95)
  data.frame(variable = v, n = n_grid$n, fit = pr[, "fit"], lo = pr[, "lwr"], hi = pr[, "upr"])
}))

# ---- group means and 95% t intervals (console only) ---------------------------------
summ <- do.call(rbind, lapply(KINDS, function(kind) do.call(rbind, lapply(1:2, function(s) {
  x <- vals[[paste(kind, "SPI", sep = "_")]][vals$slot == s]
  ci <- stats::t.test(x)$conf.int
  data.frame(kind = kind, material = GROUPS[s], slot = s, cores = length(x),
             mean = mean(x), lo = ci[1], hi = ci[2], p = P_VAL[[kind]], test = P_TEST[[kind]])
}))))

# ---- jitter, axis ranges ---------------------------------------------------------
vals <- vals[order(vals$slot, vals$core), ]
set.seed(SEED_JIT)
vals$x <- vals$n + stats::runif(nrow(vals), -JIT, JIT)
vals$x_box <- vals$slot + stats::runif(nrow(vals), -BOX_JIT, BOX_JIT)
X_LIM <- range(vals$n) + c(-1, 1)                      # one x range for both panels
# range of the cores and the fitted line (or band) of a panel
data_range <- function(v) {
  b <- band[band$variable == v, ]
  range(vals[[v]], if (SHOW_BAND) c(b$lo, b$hi) else b$fit)
}
bracket_y <- function(v) max(vals[[v]]) + BR_GAP * diff(data_range(v))
y_lim <- function(v) {
  r <- data_range(v); d <- diff(r)
  bottom <- substr(SLOPE_CORNER[[v]], 1, 1) == "b"
  c(r[1] - (if (bottom) Y_PAD_TXT else Y_PAD) * d,
    max(r[2] + (if (bottom) Y_PAD else Y_PAD_TXT) * d, bracket_y(v) + BR_HEAD * d))
}

# ---- console: values for checking --------------------------------------------------
cat("\nCores and platform scar counts per material\n")
print(do.call(rbind, lapply(1:2, function(s) {
  n <- vals$n[vals$slot == s]
  data.frame(material = GROUPS[s], cores = length(n), n_min = min(n), n_max = max(n),
             n_mean = round(mean(n), 2))
})), row.names = FALSE)
cat("\nGroup means, 95% t intervals and the group p value of each panel\n")
out <- summ
out[c("mean", "lo", "hi")] <- lapply(out[c("mean", "lo", "hi")], round, 4)
out$p <- signif(out$p, 4); out$p_text <- paste("p", fp(summ$p))
print(out, row.names = FALSE)
cat("\nFitted lines, value ~ platform scar count (", nrow(vals), " cores)\n", sep = "")
print(data.frame(variable = slope$variable, slope = signif(slope$slope, 4), se = signif(slope$se, 4),
                 t = round(slope$t, 3), p = signif(slope$p, 4),
                 label = paste("Slope =", sig2(slope$slope), "per scar; p", fp(slope$p))),
      row.names = FALSE)
cat("\nAll checks passed: core counts and group means of raw SPI and rarefied SPI",
    "match sdg12_parameter_tests.csv (tolerance 1e-9).\n\n")

save_result(vals[c("core", "material", "n", "x", "raw_SPI", "rarefied_SPI")],
            "fig_shuidonggou_values.csv", "fig_shuidonggou")

# ---- panels --------------------------------------------------------------------
gp_txt <- gpar(fontfamily = FONT, fontsize = FS_LEG)

# a: legend inside the frame, the two materials, upright
legend_a <- function(corner) {
  labels <- as.list(GROUP_LAB)
  tw <- max(do.call(unit.c, lapply(labels, function(l) grobWidth(textGrob(l, gp = gp_txt)))))
  pos <- corner_xy(corner, 2, LEG_STEP)
  x0 <- if (pos$hjust == "left") pos$x else pos$x - tw - mm(LEG_GAP + LEG_KEY_W)
  xk <- x0 + mm(LEG_KEY_W / 2)
  gTree(children = gList(
    circleGrob(unit.c(xk, xk), pos$y, mm(PT_CORE / 2),
               gp = gpar(fill = grDevices::adjustcolor(GRP_COL, A_CORE), col = NA)),
    do.call(gList, lapply(1:2, function(i)
      textGrob(labels[[i]], x0 + mm(LEG_KEY_W + LEG_GAP), pos$y[i], just = c("left", "centre"),
               gp = gp_txt)))))
}

# slope and p of the fitted line, two lines in a corner
slope_text <- function(v, corner) {
  sl <- slope[slope$variable == v, ]
  labels <- list(paste("Slope =", sig2(sl$slope), "per scar"),
                 bquote(italic(p) ~ .(fp(sl$p))))
  pos <- corner_xy(corner, 2, TXT_STEP)
  gTree(children = do.call(gList, lapply(1:2, function(i)
    textGrob(labels[[i]], pos$x, pos$y[i], just = c(pos$hjust, "centre"), gp = gp_txt))))
}

plot_scatter <- function(v, legend) {
  b <- band[band$variable == v, ]
  p <- sub("^[a-z]+_", "", v)
  ggplot() +
    (if (SHOW_BAND) geom_ribbon(data = b, aes(x = n, ymin = lo, ymax = hi),
                                fill = BAND_COL, alpha = BAND_ALPHA)) +
    geom_line(data = b, aes(x = n, y = fit), colour = FIT_COL, linewidth = pt(LW_FIT)) +
    geom_point(data = vals, aes(x = x, y = .data[[v]], colour = factor(slot)),
               shape = 16, size = size16(PT_CORE), stroke = 0, alpha = A_CORE) +
    annotation_custom(slope_text(v, SLOPE_CORNER[[v]])) +
    (if (legend) annotation_custom(legend_a(LEG_CORNER))) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = X_LIM, breaks = scales::breaks_pretty(n = 5), labels = num_lab,
                       expand = expansion(0)) +
    scale_y_continuous(limits = y_lim(v), breaks = scales::breaks_pretty(n = 4),
                       labels = num_lab, expand = expansion(0)) +
    labs(x = "Platform scar count", y = if (startsWith(v, "raw")) p else paste("Rarefied", p)) +
    theme_fig +
    theme(aspect.ratio = 1, plot.margin = margin(1, 0, 1, 1, unit = "mm"))
}
# the cores as light dots, a black box plot over them with the mean as a black
# dot, and a bracket with the group p value
plot_box <- function(v) {
  d <- diff(data_range(v))
  by <- bracket_y(v)
  means <- data.frame(slot = 1:2, y = vapply(1:2, function(s) mean(vals[[v]][vals$slot == s]),
                                             numeric(1)))
  ggplot(vals) +
    geom_point(aes(x = x_box, y = .data[[v]], colour = factor(slot)), shape = 16,
               size = size16(PT_BOX_DOT), stroke = 0, alpha = A_BOX_DOT) +
    geom_boxplot(aes(x = slot, y = .data[[v]], group = slot), colour = BOX_COL,
                 width = BOX_W, fill = NA, linewidth = pt(LW_BOX),
                 median.linewidth = pt(LW_MEDIAN), outlier.shape = NA) +
    geom_point(data = means, aes(x = slot, y = y), shape = 16, size = size16(PT_BOX_MEAN),
               stroke = 0, colour = BOX_COL) +
    annotate("segment", x = 1, xend = 2, y = by, yend = by, colour = BOX_COL,
             linewidth = pt(LW_BRACKET)) +
    annotate("segment", x = 1:2, xend = 1:2, y = by, yend = by - BR_TICK * d, colour = BOX_COL,
             linewidth = pt(LW_BRACKET)) +
    annotate("text", x = 1.5, y = by + BR_TXT * d, label = sprintf("italic(p)~'%s'", fp(p_of(v))),
             parse = TRUE, vjust = 0, family = FONT, size = fs(FS_P)) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = BOX_X, expand = expansion(0)) +
    scale_y_continuous(limits = y_lim(v), expand = expansion(0)) +
    labs(x = NULL, y = NULL) +
    theme_fig +
    theme(aspect.ratio = 1 / BOX_FRAC,
          axis.text = element_blank(), axis.ticks = element_blank(),
          plot.margin = margin(1, 1.5, 1, BOX_GAP, unit = "mm"))
}

# ---- assemble ------------------------------------------------------------------
cells <- list(row_letter("a"), row_letter("b"),
              plot_scatter("raw_SPI", legend = TRUE), plot_box("raw_SPI"),
              plot_scatter("rarefied_SPI", legend = FALSE), plot_box("rarefied_SPI"))
design <- c(area(1, 1, 1, 2), area(1, 3, 1, 4),
            area(2, 1), area(2, 2), area(2, 3), area(2, 4))
# panels in mm: scatter side S, box plot S x BOX_FRAC wide
build <- function(S) wrap_plots(cells, design = design,
                                widths = unit(c(S, BOX_FRAC * S, S, BOX_FRAC * S), "mm"),
                                heights = unit(c(TITLE_H, S), "mm"))
# total width and height (mm) of the assembled figure, measured with the output device
fig_size <- function(fig) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = FIG_W, height = FIG_W, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- patchwork::patchworkGrob(fig)
  c(w = sum(convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
# the side S that fills FIG_W: everything but the panels has a fixed size
S0 <- 50
d0 <- fig_size(build(S0))
S <- (FIG_W - (d0[["w"]] - 2 * (1 + BOX_FRAC) * S0)) / (2 * (1 + BOX_FRAC))
fig <- build(S)
d1 <- fig_size(fig)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
FIG_H <- d1[["h"]]
cat(sprintf("Scatter panels %.1f mm square, box-plot panels %.1f x %.1f mm; figure %.0f x %.1f mm\n",
            S, BOX_FRAC * S, S, FIG_W, FIG_H))

save_figure(fig, "fig_shuidonggou.png", width = FIG_W, height = FIG_H, units = "mm")