# fig_archaeo.R -- Figure 7: the archaeological application, Liang Bua. Raw
# value and rarefied index (k = 3-6 scars kept) of IR and ER against scar
# count, the scar counts of the two groups, and the group difference d.
#
#   H. floresiensis (10 cores) and H. sapiens (11), Lin et al. (2024) sample
#   (lines >= 5 mm).
#   a-j  2 rows x 5 columns of square scatter panels: IR (a-e) and ER (f-j).
#        Columns: "Raw", then "Rarefied" in a bracket over four columns (a
#        line with the title in a gap and short end ticks pointing down), with
#        k = 3, 4, 5, 6 under it. One dot per core against the number of scars
#        entering the computation (jittered), the least-squares line of the
#        value on scar count over all 21 cores (dark grey, lowest to highest
#        count) on its 95% confidence band (light grey); slope and p on one
#        line above the frame, left-aligned with it. x shared (5-20); y free:
#        the dots and the band plus Y_PAD, ticks only within 0-1. Group legend
#        on the header line, left.
#   k    under a: scar count of each group as a horizontal box plot (black box,
#        1.5 IQR whiskers, mean as a black dot) over the cores (group colours,
#        jittered vertically), H. floresiensis above; same x axis as a and f;
#        groups by colour only. Welch p of scar count (no test name) between
#        the two boxes, at the left of the frame.
#   l, m under b-c and d-e: signed Cohen's d (H. floresiensis - H. sapiens) of
#        IR (l) and ER (m) with its bootstrap 95% interval, rows Raw and
#        k = 3-6 (the main results: lb_d_ci.csv, lb_subset_tests.csv); dashed
#        line at d = 0.
#   The bottom row is EFF_H_FRAC of the scatter panel side high; every frame
#   of it is aligned with the frames of the scatter grid above.
#   Checks: core values recomputed as in liangbua_groups.R, group means and the
#   Welch p of scar count against lb_group_tests.csv, rarefied k = 3 against
#   rarefied_indices() (m = 3) core by core, n and groups of
#   lb_subset_cores.csv, the raw ER Mann-Whitney W and the raw IR regression
#   against the Lin et al. replication, d at k = 3 the same in lb_d_ci.csv and
#   lb_subset_tests.csv.
#   Style and constants as the earlier fig_archaeo.R (box plot included);
#   dashed grey zero line of the interval panels (ZERO_COL, LW_ZERO, LT_ZERO).
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv,
#         results/liangbua_subsets/lb_subset_cores.csv, lb_subset_tests.csv,
#         results/liangbua_groups/lb_group_tests.csv, lb_d_ci.csv,
#         results/liangbua_replication/lin2024_replication.csv
# Output: figures/fig_archaeo.png (600 dpi);
#         results/fig_archaeo/fig_archaeo_values.csv (the values drawn, one long
#         table; kind = "point" (one core in one scatter panel: n, x, value),
#         "slope" (the fitted line of a scatter panel), "box" (one box of k:
#         whiskers, quartiles, median, mean; p = Welch p of scar count),
#         "box_point" (one core in k: n, value = its jittered y) or "d" (one row
#         of l or m))
# Seed  : PROJECT_SEED + 1000000, one stream: first the horizontal jitter of
#         the dots in the scatter panels, then the vertical jitter of the dots
#         in k; RAREFIED_SEED inside rarefied_indices() (check only)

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
PARS     <- c("IR", "ER")               # rows of the figure; panels l, m
K_SET    <- 3:6                         # rarefied columns: scars kept
COLS     <- c("raw", paste0("k", K_SET))
NC       <- length(COLS)
EFF_SPAN <- list(IR = 2:3, ER = 4:5)    # scatter columns under which l and m sit
X_BREAKS <- c(5, 10, 15, 20)
SHOW_BAND <- TRUE                       # 95% confidence band of the fitted line
W_ER_LIN <- 82                          # Mann-Whitney W of raw ER (H. sapiens), Lin et al.
RAW_IR_SHOWN <- c(slope = "0.020", p = "= 0.030")   # raw IR as the text reports it
EFF_K  <- c("Raw", K_SET)               # rows of l and m, top to bottom
NR     <- length(EFF_K)
stopifnot(NC == 5L, setequal(unlist(EFF_SPAN), 2:NC))

# ---- style (as the earlier fig_archaeo.R) ------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels
FS_TITLE  <- 7.5          # axis titles, column titles
FS_LEG    <- 6.5          # legend; slope and p
FRAME_COL <- "grey30"
FIT_COL   <- COL_DARK
BAND_COL  <- "grey85"; BAND_ALPHA <- 0.6
BOX_COL   <- "black"      # box plot of k and its means
# line widths, pt
LW_FRAME <- 0.5; LW_FIT <- 0.6
LW_BOX <- 0.5; LW_MEDIAN <- 1.1
LW_RULE  <- 0.4; RULE_COL <- "black"    # bracket of "Rarefied" (the bracket of the earlier box plots)
LW_CI    <- 0.6           # l, m: 95% intervals
ZERO_COL <- "grey70"; LW_ZERO <- 0.4; LT_ZERO <- "44"   # d = 0 (dashed zero line of the interval panels)
# points: diameter, mm
PT_CORE <- 1.3; A_CORE <- 0.7           # cores: scatter panels and k
PT_BOX_MEAN <- 1.8                      # group mean on the box plot
PT_D <- 1.6                             # d of l and m
JIT <- 0.2                # scatter: horizontal jitter, +- scars
BOX_W <- 0.55             # box height (y units of k)
BOX_JIT <- 0.22           # k: vertical jitter of the cores, +-
BOX_Y <- c(0.4, 2.6)      # y range of k: H. floresiensis at 2, H. sapiens at 1
P_Y <- 1.5                # k: the p value midway between the two boxes (y units)
N_GRID <- 101             # points along the fitted line and its band

# ---- geometry ------------------------------------------------------------------
FIG_W <- 190              # mm; the height follows from square scatter panels
TITLE_H <- 5              # line of a panel letter or a header, mm (row_letter())
HEADER_H <- 6.8           # top header row (2-line group legend + Rarefied bracket), mm
Y_PAD <- 0.06             # room beyond the data, share of their range (y of a-j, x of l, m)
LEG_KEY_W <- 4; LEG_GAP <- 1.2  # legend, mm
LEG_LINE_DY <- 1.65       # half-spacing between stacked legend rows, mm
M_LEFT <- 1               # legend from the left edge, mm (as the panel letters)
TITLE_MARGIN <- 1.5       # slope line to the frame, mm (column titles of fig_scarcount.R)
INSET <- formals(corner_xy)$inset          # text inset from the frame, mm (corner_xy())
FS_LEG_MM <- FS_LEG * 25.4 / 72            # height of the legend font, mm
BRACKET_GAP  <- 1.5       # bracket of "Rarefied": gap either side of the title, mm
BRACKET_TICK <- 1.2       # bracket of "Rarefied": end ticks, pointing down, mm
EFF_H_FRAC <- 0.75        # bottom row: panel height, share of the scatter panel side

# ---- helpers (shared definitions in R/palette.R) ------------------------------
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME)
theme_top_line <- theme(plot.title = element_text(size = FS_LEG, hjust = 0,
                                                  margin = margin(b = TITLE_MARGIN, unit = "mm")),
                        plot.title.position = "panel")
rel <- function(...) here::here("results", ...)
read_res <- function(...) readr::read_csv(rel(...), show_col_types = FALSE)
near <- function(a, b) length(a) == length(b) && all(abs(a - b) < TOL)
gp_txt <- gpar(fontfamily = FONT, fontsize = FS_LEG)
gp_title <- gpar(fontfamily = FONT, fontsize = FS_TITLE)
with_device <- function(expr) {          # layout in mm, measured with ragg
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = FIG_W, height = FIG_W, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  force(expr)
}
blank_cell <- theme(plot.margin = margin(0, 0, 0, 0))

# ---- raw values: as liangbua_groups.R ------------------------------------------------
lb_scars <- read_res("liangbua_vectors", "lb_scars.csv")
lb_cores <- read_res("liangbua_vectors", "lb_cores.csv")
lb_sel <- liangbua_select(lb_scars, LB_CUTOFF_MM, FALSE)
vals <- do.call(rbind, lapply(seq_len(nrow(lb_cores)), function(i) {
  U  <- liangbua_vhat(lb_sel[lb_sel$core == lb_cores$core[i], ])
  fb <- par_fabric(U)
  m3 <- rarefied_indices(list(v_hat = U), m = 3L)            # check of k = 3 only
  data.frame(core = lb_cores$core[i], group = lb_cores$group[i], n = nrow(U),
             raw_IR = fb[["IR"]], raw_ER = fb[["ER"]],
             m3_IR = m3$rarefied_IR, m3_ER = m3$rarefied_ER)
}))
vals$slot <- match(vals$group, GROUPS)
grp_n <- unname(vapply(GROUPS, function(g) sum(vals$group == g), integer(1)))
stopifnot(!anyNA(vals$slot), !anyNA(vals[c("raw_IR", "raw_ER", "m3_IR", "m3_ER")]),
          identical(grp_n, N_CORES), nrow(vals) == sum(N_CORES), !anyDuplicated(vals$core))

# ---- rarefied indices, k = 3-6 -----------------------------------------------------
lbs <- read_res("liangbua_subsets", "lb_subset_cores.csv")
stopifnot(setequal(lbs$k, K_SET), !anyNA(lbs[c("k", "core", "group", "n", "rarefied_ER", "rarefied_IR")]))
for (k in K_SET) {
  s <- lbs[lbs$k == k, ]
  i <- match(vals$core, s$core)
  stopifnot(nrow(s) == sum(N_CORES), !anyDuplicated(s$core), !anyNA(i),   # 21 cores
            identical(as.character(s$group[i]), as.character(vals$group)),
            all(s$n[i] == vals$n))                                       # scar count agrees
  vals[[paste0("k", k, "_IR")]] <- s$rarefied_IR[i]
  vals[[paste0("k", k, "_ER")]] <- s$rarefied_ER[i]
}
VARS <- paste(rep(COLS, times = 2), rep(PARS, each = NC), sep = "_")   # row-wise
stopifnot(!anyNA(vals[VARS]),
          near(vals$k3_IR, vals$m3_IR), near(vals$k3_ER, vals$m3_ER))   # k = 3 as rarefied_indices()

# ---- checks against the result tables ------------------------------------------------
lbt  <- read_res("liangbua_groups", "lb_group_tests.csv")
repl <- read_res("liangbua_replication", "lin2024_replication.csv")
lb_row  <- function(v) { r <- lbt[lbt$variable == v, ]; stopifnot(nrow(r) == 1L); r }
rep_val <- function(q) { r <- repl$reproduced[repl$quantity == q]; stopifnot(length(r) == 1L); r }
grp_mean <- function(v) unname(vapply(GROUPS, function(g) mean(vals[[v]][vals$group == g]), numeric(1)))
w_er <- unname(suppressWarnings(stats::wilcox.test(vals$raw_ER[vals$slot == 2],
                                                   vals$raw_ER[vals$slot == 1]))$statistic)
for (m in list(c("n", "n"), c("raw_IR", "IR"), c("raw_ER", "ER"),
               c("k3_IR", "rarefied_IR"), c("k3_ER", "rarefied_ER"))) {
  r <- lb_row(m[2])
  stopifnot(near(grp_mean(m[1]), c(r$mean_Hf, r$mean_Hs)))
}
stopifnot(w_er == rep_val("elongation, Mann-Whitney W"), w_er == W_ER_LIN)
# k: Welch p of scar count, from the result table
P_N <- lb_row("n")$p_welch
stopifnot(near(stats::t.test(vals$n[vals$slot == 1], vals$n[vals$slot == 2])$p.value, P_N))

# ---- jitter: one stream, scatter panels first, then k ----------------------------
vals <- vals[order(vals$slot, vals$core), ]
set.seed(SEED_JIT)
vals$x <- vals$n + stats::runif(nrow(vals), -JIT, JIT)
vals$y_box <- (3 - vals$slot) + stats::runif(nrow(vals), -BOX_JIT, BOX_JIT)
X_LIM <- range(vals$n) + c(-1, 1)
stopifnot(identical(X_LIM, c(5, 20)), all(X_BREAKS >= X_LIM[1] & X_BREAKS <= X_LIM[2]))

# ---- fitted lines: value ~ scar count, all 21 cores ------------------------------------
n_grid <- data.frame(n = seq(min(vals$n), max(vals$n), length.out = N_GRID))
fits <- lapply(stats::setNames(VARS, VARS), function(v) stats::lm(vals[[v]] ~ n, data = vals))
slope <- do.call(rbind, lapply(VARS, function(v) {
  co <- summary(fits[[v]])$coefficients["n", ]
  data.frame(v = v, variable = sub("^[a-z0-9]+_", "", v),
             k = if (startsWith(v, "raw")) "Raw" else sub("^k([0-9]+)_.*$", "\\1", v),
             slope = co[["Estimate"]], se = co[["Std. Error"]], t = co[["t value"]],
             df = fits[[v]]$df.residual, p = co[["Pr(>|t|)"]], n = stats::nobs(fits[[v]]))
}))
band <- do.call(rbind, lapply(VARS, function(v) {
  pr <- stats::predict(fits[[v]], newdata = n_grid, interval = "confidence", level = 0.95)
  data.frame(variable = v, n = n_grid$n, fit = pr[, "fit"], lo = pr[, "lwr"], hi = pr[, "upr"])
}))
# raw IR: the regression isotropy ~ n of Lin et al., as reproduced, and as printed
s_ir <- slope[slope$v == "raw_IR", ]
stopifnot(all(slope$n == sum(N_CORES)), all(slope$df == sum(N_CORES) - 2L),
          near(s_ir$p, rep_val("isotropy ~ n, p")),
          sig2(s_ir$slope) == RAW_IR_SHOWN[["slope"]], fp(s_ir$p) == RAW_IR_SHOWN[["p"]])

# ---- l, m: d of the main results -------------------------------------------------------
dci <- read_res("liangbua_groups", "lb_d_ci.csv")       # Raw and k = 3
sst <- read_res("liangbua_subsets", "lb_subset_tests.csv")   # k = 3-6
d_row <- function(p, k) {
  if (k == "Raw") {
    r <- dci[dci$variable == p, ]
    stopifnot(nrow(r) == 1L)
    return(c(d = r$d, ci_lo = r$ci_lo, ci_hi = r$ci_hi))
  }
  r <- sst[sst$variable == paste0("rarefied_", p) & sst$k == as.integer(k), ]
  stopifnot(nrow(r) == 1L)
  out <- c(d = r$d_signed, ci_lo = r$ci_lo, ci_hi = r$ci_hi)
  if (k == "3") {                                       # k = 3 in both files
    r3 <- dci[dci$variable == paste0("rarefied_", p), ]
    stopifnot(nrow(r3) == 1L, near(unname(out), c(r3$d, r3$ci_lo, r3$ci_hi)))
  }
  out
}
eff <- do.call(rbind, lapply(PARS, function(p) do.call(rbind, lapply(EFF_K, function(k)
  data.frame(variable = p, k = k, t(d_row(p, k)))))))
stopifnot(nrow(eff) == length(PARS) * NR, !anyNA(eff[c("d", "ci_lo", "ci_hi")]),
          all(eff$ci_lo <= eff$d & eff$d <= eff$ci_hi))
eff$y <- NR + 1 - match(eff$k, EFF_K)
eff_xlim <- lapply(stats::setNames(PARS, PARS), function(p) {
  e <- eff[eff$variable == p, ]
  r <- range(e$ci_lo, e$ci_hi, 0)
  r + c(-1, 1) * Y_PAD * diff(r)
})

# ---- headers and legend ------------------------------------------------------------
COL_TITLE <- c(list("Raw"), lapply(K_SET, function(k) bquote(italic(k) == .(k))))
EFF_LABELS <- parse(text = c("Raw", paste0("italic(k) == ", K_SET)))
D_TITLE <- expression(italic(d)*" ("*italic("H. floresiensis")*" \u2212 "*italic("H. sapiens")*")")
leg_labels <- Map(function(g, nc) bquote(italic(.(g)) ~ "(" * italic(n) == .(nc) * ")"),
                  GROUPS, grp_n)
RAREFIED_TITLE <- paste0("Rarefied (all ", sum(grp_n), " cores; min = ", min(vals$n), " scars)")

# a column title: centred over the panel area, its foot 1 mm above the bottom
# (the line of the panel letters)
header_cell <- function(label) {
  g <- textGrob(label, unit(0.5, "npc"), mm(1), just = c("centre", "bottom"), gp = gp_title)
  wrap_elements(panel = g, clip = FALSE) + blank_cell
}
# a bracket over the panel area: a line at mid-height from its left to its
# right edge, broken for the title, with end ticks pointing down
header_bracket <- function(label) {
  tw <- grobWidth(textGrob(label, gp = gp_title))
  y  <- unit(0.5, "npc")
  xl <- unit(0.5, "npc") - 0.5 * tw - mm(BRACKET_GAP)
  xr <- unit(0.5, "npc") + 0.5 * tw + mm(BRACKET_GAP)
  gp_l <- gpar(col = RULE_COL, lwd = LW_RULE / 0.75, lineend = "butt", linejoin = "mitre")
  g <- gTree(children = gList(
    polylineGrob(unit.c(unit(0, "npc"), unit(0, "npc"), xl), unit.c(y - mm(BRACKET_TICK), y, y), gp = gp_l),
    polylineGrob(unit.c(xr, unit(1, "npc"), unit(1, "npc")), unit.c(y, y, y - mm(BRACKET_TICK)), gp = gp_l),
    textGrob(label, unit(0.5, "npc"), y, just = "centre", gp = gp_title)))
  wrap_elements(panel = g, clip = FALSE) + blank_cell
}

# group legend on the header line, stacked on two lines from the left edge
legend_groups <- function() {
  x0 <- mm(M_LEFT)
  ys <- unit.c(unit(0.5, "npc") + mm(LEG_LINE_DY), unit(0.5, "npc") - mm(LEG_LINE_DY))
  g <- gTree(children = gList(
    circleGrob(rep(x0 + mm(LEG_KEY_W / 2), 2), ys, mm(PT_CORE / 2),
               gp = gpar(fill = grDevices::adjustcolor(GRP_COL, A_CORE), col = NA)),
    do.call(gList, lapply(1:2, function(i)
      textGrob(leg_labels[[i]], x0 + mm(LEG_KEY_W + LEG_GAP), ys[i], just = c("left", "centre"),
               gp = gp_txt)))))
  wrap_elements(full = g, clip = FALSE) + blank_cell
}

# ---- panels --------------------------------------------------------------------
slope_title <- function(v) {
  sl <- slope[slope$v == v, ]
  bquote("Slope = " * .(sig2(sl$slope)) * ", " * italic(p) ~ .(fp(sl$p)))
}
y_lim <- function(v) {
  b <- band[band$variable == v, ]
  r <- range(vals[[v]], if (SHOW_BAND) c(b$lo, b$hi) else b$fit)
  r + c(-1, 1) * Y_PAD * diff(r)
}
y_breaks <- function(l) {                # pretty breaks, only within 0-1
  b <- scales::breaks_pretty(n = 4)(l)
  b[b >= 0 & b <= 1]
}

plot_scatter <- function(v) {
  b <- band[band$variable == v, ]
  col <- match(sub("_[A-Z]+$", "", v), COLS)
  row <- match(sub("^[a-z0-9]+_", "", v), PARS)
  ggplot() +
    (if (SHOW_BAND) geom_ribbon(data = b, aes(x = n, ymin = lo, ymax = hi),
                                fill = BAND_COL, alpha = BAND_ALPHA)) +
    geom_line(data = b, aes(x = n, y = fit), colour = FIT_COL, linewidth = pt(LW_FIT)) +
    geom_point(data = vals, aes(x = x, y = .data[[v]], colour = factor(slot)),
               shape = 16, size = size16(PT_CORE), stroke = 0, alpha = A_CORE) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = X_LIM, breaks = X_BREAKS, labels = num_lab,
                       expand = expansion(0)) +
    scale_y_continuous(limits = y_lim(v), breaks = y_breaks, labels = num_lab,
                       expand = expansion(0)) +
    labs(title = slope_title(v),
         x = if (row == length(PARS) && col == ceiling(NC / 2)) "Scar count" else NULL,
         y = if (col == 1) PARS[row] else NULL) +
    theme_fig + theme_top_line
}

# k: the cores as light dots, a black box plot over them with the mean as a
# black dot; H. floresiensis above (y = 2), H. sapiens below (y = 1)
box_means <- data.frame(n = grp_mean("n"), y = 3 - seq_along(GROUPS))
P_LABEL <- bquote(italic(p) ~ .(fp(P_N)))
N_LABELS <- lapply(grp_n, function(nc) bquote(italic(n) == .(nc)))
plot_box <- function() {
  y_npc <- function(y) unit((y - BOX_Y[1]) / diff(BOX_Y), "npc")
  ggplot(vals) +
    geom_point(aes(x = n, y = y_box, colour = factor(slot)), shape = 16,
               size = size16(PT_CORE), stroke = 0, alpha = A_CORE) +
    geom_boxplot(aes(x = n, y = 3 - slot, group = slot), orientation = "y", colour = BOX_COL,
                 width = BOX_W, fill = NA, linewidth = pt(LW_BOX),
                 median.linewidth = pt(LW_MEDIAN), outlier.shape = NA) +
    geom_point(data = box_means, aes(x = n, y = y), shape = 16, size = size16(PT_BOX_MEAN),
               stroke = 0, colour = BOX_COL) +
    scale_colour_manual(values = stats::setNames(GRP_COL, 1:2)) +
    scale_x_continuous(limits = X_LIM, breaks = X_BREAKS, labels = num_lab,
                       expand = expansion(0)) +
    annotation_custom(textGrob(P_LABEL, mm(INSET), y_npc(P_Y),
                               just = c("left", "centre"), gp = gp_txt)) +
    annotation_custom(textGrob(N_LABELS[[1]], mm(INSET), y_npc(2),
                               just = c("left", "centre"),
                               gp = gpar(fontfamily = FONT, fontsize = FS_LEG, col = GRP_COL[1]))) +
    annotation_custom(textGrob(N_LABELS[[2]], unit(1, "npc") - mm(INSET), y_npc(1),
                               just = c("right", "centre"),
                               gp = gpar(fontfamily = FONT, fontsize = FS_LEG, col = GRP_COL[2]))) +
    scale_y_continuous(limits = BOX_Y, expand = expansion(0)) +
    labs(x = "Scar count", y = NULL) +
    theme_fig +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

plot_eff <- function(p) {
  e <- eff[eff$variable == p, ]
  ggplot(e) +
    geom_vline(xintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO), linetype = LT_ZERO) +
    geom_segment(aes(x = ci_lo, xend = ci_hi, y = y, yend = y), colour = COL_DARK,
                 linewidth = pt(LW_CI)) +
    geom_point(aes(x = d, y = y), shape = 16, size = size16(PT_D), stroke = 0, colour = COL_DARK) +
    scale_x_continuous(limits = eff_xlim[[p]], breaks = scales::breaks_pretty(n = 5),
                       labels = num_lab, expand = expansion(0)) +
    scale_y_continuous(limits = c(0.5, NR + 0.5), breaks = NR:1, labels = EFF_LABELS,
                       expand = expansion(0)) +
    labs(x = D_TITLE, y = NULL) +
    theme_fig
}

# ---- assemble ------------------------------------------------------------------
# a grid of 2 * NC columns: each scatter panel spans two; in the bottom row k
# spans those of a, l those of b and c, m those of d and e. Rows: header line,
# letters and column titles, IR, letters, ER, letters, bottom row
LET <- letters[seq_len(2 * NC + 3)]                   # a-e IR, f-j ER, k, l, m
sc <- function(j) c(2 * j - 1, 2 * j)                 # grid columns of scatter column j
sc_span <- function(js) unlist(lapply(js, sc))
build <- function(w, S) {
  cells <- c(list(legend_groups(), header_bracket(RAREFIED_TITLE)),
             lapply(LET[1:NC], row_letter), lapply(COL_TITLE, header_cell),
             lapply(VARS[1:NC], plot_scatter),
             lapply(LET[NC + 1:NC], row_letter),
             lapply(VARS[NC + 1:NC], plot_scatter),
             list(row_letter(LET[2 * NC + 1]), row_letter(LET[2 * NC + 2], PARS[1]),
                  row_letter(LET[2 * NC + 3], PARS[2])),
             list(plot_box()), lapply(PARS, plot_eff))
  ar <- function(r, cols) area(r, min(cols), r, max(cols))
  bottom <- list(sc(1), sc_span(EFF_SPAN$IR), sc_span(EFF_SPAN$ER))
  design <- do.call(c, c(list(ar(1, 1:2), ar(1, 3:(2 * NC))),
                         lapply(1:NC, function(j) ar(2, sc(j))), lapply(1:NC, function(j) ar(2, sc(j))),
                         lapply(1:NC, function(j) ar(3, sc(j))),
                         lapply(1:NC, function(j) ar(4, sc(j))), lapply(1:NC, function(j) ar(5, sc(j))),
                         lapply(bottom, function(cols) ar(6, cols)),
                         lapply(bottom, function(cols) ar(7, cols))))
  wrap_plots(cells, design = design, widths = unit(w, "mm"),
             heights = unit(c(HEADER_H, TITLE_H, S, TITLE_H, S, TITLE_H, EFF_H_FRAC * S), "mm"))
}
# cell indices of the plots in build(): scatter IR, scatter ER, k, l and m
IX_IR  <- 2 + 2 * NC + 1:NC
IX_ER  <- 2 + 4 * NC + 1:NC
IX_BOX <- 2 + 5 * NC + 3 + 1
IX_EFF <- IX_BOX + 1:2
# total size and panel sizes (mm) of an assembled figure
measure <- function(fig) with_device({
  g <- patchworkGrob(fig)
  ws <- convertWidth(g$widths, "mm", valueOnly = TRUE)
  hs <- convertHeight(g$heights, "mm", valueOnly = TRUE)
  pan <- g$layout[grepl("^panel-[0-9]+$", g$layout$name), c("name", "t", "l", "b", "r")]
  pan$i <- as.integer(sub("^panel-", "", pan$name))
  pan$w <- mapply(function(l, r) sum(ws[l:r]), pan$l, pan$r)
  pan$h <- mapply(function(t, b) sum(hs[t:b]), pan$t, pan$b)
  pan$x0 <- vapply(pan$l, function(l) sum(ws[seq_len(l - 1)]), numeric(1))
  list(w = sum(ws), h = sum(hs), pan = pan)
})
pan_of <- function(m, i) { r <- m$pan[m$pan$i == i, ]; stopifnot(nrow(r) == 1L); r }
# square scatter panels of side S filling FIG_W: the two grid columns of each
# scatter panel share S less whatever lies between them
S <- 30; w <- rep(S / 2, 2 * NC)
for (it in 1:30) {
  m <- measure(build(w, S))
  inner <- vapply(1:NC, function(j) pan_of(m, IX_IR[j])$w - sum(w[sc(j)]), numeric(1))
  side <- vapply(c(IX_IR, IX_ER), function(i) pan_of(m, i)$w, numeric(1))
  if (abs(m$w - FIG_W) < 0.005 && all(abs(side - S) < 0.005)) break
  S <- S + (FIG_W - m$w) / NC
  w <- rep((S - inner) / 2, each = 2)
}
fig <- build(w, S)
m1 <- measure(fig)
side <- vapply(c(IX_IR, IX_ER), function(i) pan_of(m1, i)$w, numeric(1))
stopifnot(abs(m1$w - FIG_W) < 0.01, all(abs(side - S) < 0.01),
          all(abs(vapply(c(IX_IR, IX_ER), function(i) pan_of(m1, i)$h, numeric(1)) - S) < 0.01))
FIG_H <- m1$h
# every frame of the bottom row on the frames of the scatter grid
left  <- function(p) p$x0
right <- function(p) p$x0 + p$w
pc <- lapply(IX_IR, function(i) pan_of(m1, i))
pk <- pan_of(m1, IX_BOX); pl <- pan_of(m1, IX_EFF[1]); pm <- pan_of(m1, IX_EFF[2])
stopifnot(abs(left(pk) - left(pc[[1]])) < 0.01, abs(right(pk) - right(pc[[1]])) < 0.01,
          abs(left(pl) - left(pc[[min(EFF_SPAN$IR)]])) < 0.01,
          abs(right(pl) - right(pc[[max(EFF_SPAN$IR)]])) < 0.01,
          abs(left(pm) - left(pc[[min(EFF_SPAN$ER)]])) < 0.01,
          abs(right(pm) - right(pc[[max(EFF_SPAN$ER)]])) < 0.01,
          abs(pk$h - EFF_H_FRAC * S) < 0.01, abs(pl$h - pk$h) < 0.01, abs(pm$h - pk$h) < 0.01)

# k: the p value clear of every core and of both boxes
p_w <- with_device(convertWidth(grobWidth(textGrob(P_LABEL, gp = gp_txt)), "mm", valueOnly = TRUE))
to_x <- diff(X_LIM) / pk$w; to_y <- diff(BOX_Y) / pk$h        # data units per mm in k
p_x <- X_LIM[1] + c(INSET, INSET + p_w) * to_x
p_y <- P_Y + c(-1, 1) * FS_LEG_MM / 2 * to_y
r_x <- PT_CORE / 2 * to_x; r_y <- PT_CORE / 2 * to_y
stopifnot(!any(vals$n + r_x >= p_x[1] & vals$n - r_x <= p_x[2] &
               vals$y_box + r_y >= p_y[1] & vals$y_box - r_y <= p_y[2]),
          p_y[1] > 1 + BOX_W / 2, p_y[2] < 2 - BOX_W / 2)

# k: the boxes as drawn
bx <- ggplot2::layer_data(plot_box(), 2L)
bx$slot <- 3 - round(bx$y)
bx <- bx[order(bx$slot), ]
stopifnot(identical(as.numeric(bx$slot), as.numeric(seq_along(GROUPS))),
          near(bx$xmiddle, unname(vapply(1:2, function(s) stats::median(vals$n[vals$slot == s]), numeric(1)))))

# ---- console and outputs ---------------------------------------------------------
cat(sprintf("\nScatter panels %.1f mm square; k %.1f x %.1f mm, l %.1f x %.1f mm, m %.1f x %.1f mm; figure %.0f x %.1f mm\n",
            S, pk$w, pk$h, pl$w, pl$h, pm$w, pm$h, FIG_W, FIG_H))
cat("\nk: scar count per group (box plot as drawn) and Welch p\n")
print(data.frame(group = GROUPS, cores = grp_n, whisker_lo = bx$xmin, q1 = bx$xlower,
                 median = bx$xmiddle, q3 = bx$xupper, whisker_hi = bx$xmax,
                 mean = round(grp_mean("n"), 2)), row.names = FALSE)
cat(sprintf("Welch p = %.3g (%s)\n", P_N, paste("p", fp(P_N))))
cat("\nLeast-squares slope of the value on scar count (21 cores)\n")
print(data.frame(slope[c("variable", "k")], slope = signif(slope$slope, 4), se = signif(slope$se, 4),
                 t = round(slope$t, 3), df = slope$df, p = signif(slope$p, 4),
                 shown = paste0("Slope = ", sig2(slope$slope), ", p ", fp(slope$p))), row.names = FALSE)
cat("\nl, m: d (H. floresiensis - H. sapiens) and bootstrap 95% interval\n")
print(data.frame(eff[c("variable", "k")], d = round(eff$d, 3), ci_lo = round(eff$ci_lo, 3),
                 ci_hi = round(eff$ci_hi, 3)), row.names = FALSE)
cat(sprintf("Raw IR ~ scar count: p = %.6f, as Lin et al. reproduced in lin2024_replication.csv.\n\n",
            s_ir$p))

# the values drawn, one long table
panel_of <- function(v) LET[match(v, VARS)]
values <- dplyr::bind_rows(
  do.call(rbind, lapply(VARS, function(v) {
    sl <- slope[slope$v == v, ]
    data.frame(kind = "point", panel = panel_of(v), variable = sl$variable, k = sl$k,
               core = vals$core, group = vals$group, n = vals$n, x = vals$x, value = vals[[v]])
  })),
  data.frame(kind = "slope", panel = panel_of(slope$v), variable = slope$variable, k = slope$k,
             slope = slope$slope, se = slope$se, t = slope$t, df = slope$df, p = slope$p),
  data.frame(kind = "box", panel = LET[2 * NC + 1], variable = "n", group = GROUPS,
             whisker_lo = bx$xmin, q1 = bx$xlower, median = bx$xmiddle, q3 = bx$xupper,
             whisker_hi = bx$xmax, mean = grp_mean("n"), p = P_N),
  data.frame(kind = "box_point", panel = LET[2 * NC + 1], variable = "n", core = vals$core,
             group = vals$group, n = vals$n, value = vals$y_box),
  data.frame(kind = "d", panel = LET[2 * NC + 1 + match(eff$variable, PARS)], variable = eff$variable,
             k = eff$k, d = eff$d, ci_lo = eff$ci_lo, ci_hi = eff$ci_hi))
stopifnot(sum(values$kind == "point") == length(VARS) * sum(N_CORES),
          sum(values$kind == "slope") == length(VARS), sum(values$kind == "box") == length(GROUPS),
          sum(values$kind == "box_point") == sum(N_CORES), sum(values$kind == "d") == length(PARS) * NR)
save_result(values, "fig_archaeo_values.csv", "fig_archaeo")
save_figure(fig, "fig_archaeo.png", width = FIG_W, height = FIG_H, units = "mm")
