# fig_archaeo.R -- the archaeological application: Liang Bua, raw value and
# rarefied index of IR and ER against scar count.
#
#   H. floresiensis (10 cores) and H. sapiens (11), Lin et al. (2024) sample
#   (lines >= 5 mm). Each panel is square: one dot per core against the number
#   of scars entering the computation, and the least-squares line of the value
#   on scar count over all 21 cores (dark grey, from the lowest to the highest
#   count) on its 95% confidence band (light grey); its slope and p in an empty
#   corner. On the right, same y axis, half as wide: the cores of each group as
#   light jittered dots under a black box plot (1.5 IQR whiskers, mean as a
#   black dot), and a bracket over the two boxes with the p value of the group
#   test. Over each scatter panel, as wide as it and on its x axis, a strip
#   with the kernel density of scar count in each group (default bandwidth,
#   light group colours, no outline), a dashed line from the axis to the curve
#   at each group mean, and
#   the p of the Welch t test of scar count.
#   a  raw IR.
#   b  rarefied IR (m = 3).
#   c  raw ER.
#   d  rarefied ER (m = 3).
#   All group p values are of the Welch t test, as in the text; the
#   Mann-Whitney W of raw ER is still checked against Lin et al.
#   The core values are recomputed here as in liangbua_groups.R and checked
#   against its table; group p values are read from the result tables. The
#   slope of raw IR is checked against the regression of Lin et al. as
#   reproduced by liangbua_replication.R.
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv,
#         results/liangbua_groups/lb_group_tests.csv,
#         results/liangbua_replication/lin2024_replication.csv
# Output: figures/fig_archaeo.png (600 dpi);
#         results/fig_archaeo/fig_archaeo_values.csv (the core values drawn)
# Seed  : PROJECT_SEED + 1000000, one stream: first the horizontal jitter of
#         the dots in the scatter panels, then that of the dots under the box
#         plots; RAREFIED_SEED inside rarefied_indices()

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

SEED_JIT <- PROJECT_SEED + 1000000L
TOL <- 1e-9

GROUPS   <- GROUP_ORDER                 # H. floresiensis, H. sapiens
N_CORES  <- c(10L, 11L)
GRP_COL  <- unname(PAL_GROUP[c("more", "fewer")])   # H. floresiensis has more scars
PARS     <- c("IR", "ER")               # rows of the figure
KINDS    <- c("raw", "rarefied")        # columns
W_ER_LIN <- 82                          # Mann-Whitney W of raw ER (H. sapiens), Lin et al.
SHOW_BAND <- TRUE                       # 95% confidence band of the fitted line
LEG_CORNER <- "tl"                      # legend corner of a (tl = top left, tr, bl, br)
# corner of the slope and p of each panel
SLOPE_CORNER <- c(raw_IR = "br", rarefied_IR = "br", raw_ER = "bl", rarefied_ER = "bl")

# ---- style (as fig_scarcount.R) ----------------------------------------------------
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
PT_BOX_DOT <- 1.3                         # cores under the box plots, opacity A_CORE
PT_BOX_MEAN <- 1.8                        # group mean on the box plots
JIT <- 0.2                # scatter: horizontal jitter, +- scars
BOX_W <- 0.55             # box width (x units of the box-plot panel)
BOX_JIT <- 0.22           # dots under the box plots: horizontal jitter, +-
N_GRID <- 101             # points along the fitted line and its band
A_DENS <- 0.18            # density strips: fill opacity, no outline
LW_DENS_MEAN <- 0.5; LT_DENS_MEAN <- "22"   # dashed lines at the group means
N_DENS <- 512             # points along each density curve

# ---- geometry ------------------------------------------------------------------
FIG_W <- 190              # mm; the height follows from square scatter panels
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter, mm
BOX_FRAC <- 0.5           # box-plot panel width, share of the scatter panel side
BOX_GAP <- 1              # scatter frame to box-plot frame, mm
BOX_X <- c(0.4, 2.6)      # x range of the box-plot panel: boxes at 1 and 2
DENS_FRAC <- 0.25         # density strip height, share of the scatter panel side;
                          # 1 mm (the scatter top margin) from the scatter frame
DENS_HEAD <- 0.35         # room above the highest density, share of it
# y room beyond the data and the band, shares of their range: default, on the
# side of the slope text; the bracket above the highest core, its end ticks,
# its label, and the room above the bracket
Y_PAD <- 0.06; Y_PAD_TXT <- 0.12
BR_GAP <- 0.06; BR_TICK <- 0.025; BR_TXT <- 0.015; BR_HEAD <- 0.10
# legend of a; slope and p, mm
LEG_INSET <- 1.5; LEG_KEY_W <- 4; LEG_GAP <- 1.2; LEG_STEP <- 3.2
TXT_STEP <- 3.0

# ---- helpers (as fig_scarcount.R) ---------------------------------------------------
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

# ---- core values: as liangbua_groups.R ------------------------------------------------
lb_scars <- read_res("liangbua_vectors", "lb_scars.csv")
lb_cores <- read_res("liangbua_vectors", "lb_cores.csv")
lb_sel <- liangbua_select(lb_scars, LB_CUTOFF_MM, FALSE)
vals <- do.call(rbind, lapply(seq_len(nrow(lb_cores)), function(i) {
  U  <- liangbua_vhat(lb_sel[lb_sel$core == lb_cores$core[i], ])
  fb <- par_fabric(U)
  m3 <- rarefied_indices(list(v_hat = U), m = 3L)
  data.frame(core = lb_cores$core[i], group = lb_cores$group[i], n = nrow(U),
             raw_IR = fb[["IR"]], rarefied_IR = m3$rarefied_IR,
             raw_ER = fb[["ER"]], rarefied_ER = m3$rarefied_ER)
}))
vals$slot <- match(vals$group, GROUPS)
stopifnot(!anyNA(vals$slot), !anyNA(vals[c("raw_IR", "rarefied_IR", "raw_ER", "rarefied_ER")]))
VARS <- paste(rep(KINDS, times = 2), rep(PARS, each = 2), sep = "_")   # raw_IR, rarefied_IR, ...

# ---- checks against the result tables ------------------------------------------------
lbt <- read_res("liangbua_groups", "lb_group_tests.csv")
rep <- read_res("liangbua_replication", "lin2024_replication.csv")
lb_row <- function(v) { r <- lbt[lbt$variable == v, ]; stopifnot(nrow(r) == 1L); r }
rep_val <- function(q) { r <- rep$reproduced[rep$quantity == q]; stopifnot(length(r) == 1L); r }
grp_mean <- function(v) unname(vapply(GROUPS, function(g) mean(vals[[v]][vals$group == g]), numeric(1)))
grp_n <- unname(vapply(GROUPS, function(g) sum(vals$group == g), integer(1)))
# Mann-Whitney W of raw ER, H. sapiens first (as liangbua_groups.R)
w_er <- unname(suppressWarnings(stats::wilcox.test(vals$raw_ER[vals$slot == 2],
                                                   vals$raw_ER[vals$slot == 1]))$statistic)
r_n <- lb_row("n"); r_ir <- lb_row("IR"); r_er <- lb_row("ER")
r_rir <- lb_row("rarefied_IR"); r_rer <- lb_row("rarefied_ER")
stopifnot(
  identical(grp_n, N_CORES), nrow(vals) == nrow(lb_cores),
  near(grp_mean("n"),           c(r_n$mean_Hf, r_n$mean_Hs)),
  near(grp_mean("raw_IR"),      c(r_ir$mean_Hf, r_ir$mean_Hs)),
  near(grp_mean("raw_ER"),      c(r_er$mean_Hf, r_er$mean_Hs)),
  near(grp_mean("rarefied_IR"), c(r_rir$mean_Hf, r_rir$mean_Hs)),
  near(grp_mean("rarefied_ER"), c(r_rer$mean_Hf, r_rer$mean_Hs)),
  w_er == rep_val("elongation, Mann-Whitney W"), w_er == W_ER_LIN)
# scar count: p of the Welch t test, from the result table
P_N <- r_n$p_welch
stopifnot(near(stats::t.test(vals$n[vals$slot == 1], vals$n[vals$slot == 2])$p.value, P_N))

# group p values of the four panels, from the result tables
P_VAL <- list(IR = c(raw = r_ir$p_welch, rarefied = r_rir$p_welch),
              ER = c(raw = r_er$p_welch, rarefied = r_rer$p_welch))
P_TEST <- c(raw = "Welch t", rarefied = "Welch t")
p_of <- function(v) P_VAL[[sub("^[a-z]+_", "", v)]][[sub("_.*$", "", v)]]
p_welch <- function(v) stats::t.test(vals[[v]][vals$slot == 1], vals[[v]][vals$slot == 2])$p.value
stopifnot(all(vapply(VARS, function(v) near(p_welch(v), p_of(v)), logical(1))))

# ---- fitted lines: value ~ scar count, all 21 cores ------------------------------------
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
# raw IR: the regression isotropy ~ n of Lin et al., as reproduced
f_ir <- summary(fits[["raw_IR"]])$fstatistic
stopifnot(near(unname(f_ir[["value"]]), rep_val("isotropy ~ n, F(1,19)")),
          near(slope$p[slope$variable == "raw_IR"], rep_val("isotropy ~ n, p")),
          unname(f_ir[["numdf"]]) == 1, unname(f_ir[["dendf"]]) == 19)

# ---- group means and 95% t intervals (console only) ---------------------------------
summ <- do.call(rbind, lapply(PARS, function(p) do.call(rbind, lapply(KINDS, function(kind)
  do.call(rbind, lapply(1:2, function(s) {
    x <- vals[[paste(kind, p, sep = "_")]][vals$slot == s]
    ci <- stats::t.test(x)$conf.int
    data.frame(parameter = p, kind = kind, group = GROUPS[s], slot = s, cores = length(x),
               mean = mean(x), lo = ci[1], hi = ci[2], p = P_VAL[[p]][[kind]],
               test = P_TEST[[kind]])
  }))))))

# ---- jitter, axis ranges ---------------------------------------------------------
vals <- vals[order(vals$slot, vals$core), ]
set.seed(SEED_JIT)
vals$x <- vals$n + stats::runif(nrow(vals), -JIT, JIT)
vals$x_box <- vals$slot + stats::runif(nrow(vals), -BOX_JIT, BOX_JIT)
X_LIM <- range(vals$n) + c(-1, 1)                      # one x range for all four panels
# kernel density of scar count in each group over that range; the group means
# and the height of the curve there
dens <- do.call(rbind, lapply(1:2, function(s) {
  k <- stats::density(vals$n[vals$slot == s], from = X_LIM[1], to = X_LIM[2], n = N_DENS)
  data.frame(slot = s, n = k$x, y = k$y, bw = k$bw)
}))
dens_mean <- data.frame(slot = 1:2, n = grp_mean("n"))
dens_mean$y <- vapply(1:2, function(s)
  stats::approx(dens$n[dens$slot == s], dens$y[dens$slot == s], dens_mean$n[s])$y, numeric(1))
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
cat("\nCores and scar counts per group\n")
print(do.call(rbind, lapply(1:2, function(s) {
  n <- vals$n[vals$slot == s]
  data.frame(group = GROUPS[s], cores = length(n), n_min = min(n), n_max = max(n),
             n_mean = round(mean(n), 2))
})), row.names = FALSE)
cat(sprintf("Scar count: Welch p = %.3g (%s); density bandwidth %s\n", P_N, paste("p", fp(P_N)),
            paste(sprintf("%s %.3f", GROUPS, unique(dens[c("slot", "bw")])$bw), collapse = ", ")))
cat("\nGroup means, 95% t intervals and the group p value of each panel\n")
out <- summ
out[c("mean", "lo", "hi")] <- lapply(out[c("mean", "lo", "hi")], round, 4)
out$p <- signif(out$p, 4); out$p_text <- paste("p", fp(summ$p))
print(out, row.names = FALSE)
cat("\nFitted lines, value ~ scar count (21 cores)\n")
print(data.frame(variable = slope$variable, slope = signif(slope$slope, 4), se = signif(slope$se, 4),
                 t = round(slope$t, 3), p = signif(slope$p, 4),
                 label = paste0("Slope = ", sig2(slope$slope), "; p ", fp(slope$p))),
      row.names = FALSE)
cat("\nAll checks passed: core counts, group means and Welch p of n, raw IR, raw ER, rarefied IR",
    "and rarefied ER match lb_group_tests.csv (tolerance 1e-9); Mann-Whitney W of raw ER =", w_er,
    "as in lin2024_replication.csv.\n")
cat(sprintf("Raw IR ~ scar count: F(1, 19) = %.4f, p = %.6f, as Lin et al. reproduced in lin2024_replication.csv.\n\n",
            f_ir[["value"]], slope$p[slope$variable == "raw_IR"]))

save_result(vals[c("core", "group", "n", "x", "raw_IR", "rarefied_IR", "raw_ER", "rarefied_ER")],
            "fig_archaeo_values.csv", "fig_archaeo")

# ---- panels --------------------------------------------------------------------
gp_txt <- gpar(fontfamily = FONT, fontsize = FS_LEG)

# a: legend inside the frame, the two groups, species names in italics
legend_a <- function(corner) {
  labels <- lapply(GROUPS, function(g) bquote(italic(.(g))))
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
  labels <- list(paste("Slope =", sig2(sl$slope)),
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
    labs(x = "Scar count", y = if (startsWith(v, "raw")) p else paste("Rarefied", p)) +
    theme_fig +
    theme(aspect.ratio = 1, plot.margin = margin(1, 0, 1, 1, unit = "mm"))
}

# strip over a scatter panel: the density of scar count in each group, a line
# at each group mean, and the p of the group test of scar count
plot_dens <- function() {
  pos <- corner_xy("tl", 1, TXT_STEP)
  ggplot(dens, aes(x = n, group = slot)) +
    geom_ribbon(aes(ymin = 0, ymax = y, fill = factor(slot)), alpha = A_DENS) +
    geom_segment(data = dens_mean, aes(x = n, xend = n, y = 0, yend = y, colour = factor(slot)),
                 linewidth = pt(LW_DENS_MEAN), linetype = LT_DENS_MEAN) +
    annotation_custom(textGrob(bquote(italic(p) ~ .(fp(P_N))), pos$x, pos$y,
                               just = c(pos$hjust, "centre"), gp = gp_txt)) +
    scale_fill_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = X_LIM, expand = expansion(0)) +
    scale_y_continuous(limits = c(0, max(dens$y) * (1 + DENS_HEAD)), expand = expansion(0)) +
    labs(x = NULL, y = NULL) +
    theme_fig +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.margin = margin(1, 0, 0, 1, unit = "mm"))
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
               size = size16(PT_BOX_DOT), stroke = 0, alpha = A_CORE) +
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
              plot_dens(), plot_dens(),
              plot_scatter("raw_IR", legend = TRUE), plot_box("raw_IR"),
              plot_scatter("rarefied_IR", legend = FALSE), plot_box("rarefied_IR"),
              row_letter("c"), row_letter("d"),
              plot_dens(), plot_dens(),
              plot_scatter("raw_ER", legend = FALSE), plot_box("raw_ER"),
              plot_scatter("rarefied_ER", legend = FALSE), plot_box("rarefied_ER"))
design <- c(area(1, 1, 1, 2), area(1, 3, 1, 4),
            area(2, 1), area(2, 3),
            area(3, 1), area(3, 2), area(3, 3), area(3, 4),
            area(4, 1, 4, 2), area(4, 3, 4, 4),
            area(5, 1), area(5, 3),
            area(6, 1), area(6, 2), area(6, 3), area(6, 4))
# panels in mm: scatter side S, density strip DENS_FRAC x S high, box plot
# BOX_FRAC x S wide
build <- function(S) wrap_plots(cells, design = design,
                                widths = unit(c(S, BOX_FRAC * S, S, BOX_FRAC * S), "mm"),
                                heights = unit(c(TITLE_H, DENS_FRAC * S, S,
                                                 TITLE_H, DENS_FRAC * S, S), "mm"))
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
cat(sprintf("Scatter panels %.1f mm square, density strips %.1f mm high, box-plot panels %.1f x %.1f mm; figure %.0f x %.1f mm\n",
            S, DENS_FRAC * S, BOX_FRAC * S, S, FIG_W, FIG_H))

save_figure(fig, "fig_archaeo.png", width = FIG_W, height = FIG_H, units = "mm")