# fig_scarcount.R -- Figure 5: scar count (random intervals, rarefaction and
# the false positives of the group tests).
#
#   a  SPI, ER and IR against the number of scars n entering the computation
#      (log axis): random cores as a 95% band (2.5-97.5%), a 50% band (25-75%)
#      and a median; the 58 EXP cores on top, coloured by core type, filled when
#      beyond the random interval on the organised side (verdicts.csv), open
#      otherwise. Fourth cell: the legend (core types, Discoid shown as
#      "Discoidal"; band and point fill).
#   b  change from k = 15 scars kept (EXP cores with >= 15 scars, mean per core
#      type): raw value one line per type in the type colour with a dot at each
#      k, rarefied index light grey. CPI and PRA: angle_bias.R drift of each
#      class minus its drift at m = 15; PRA IQR of Discoid and Levallois in their
#      type colours, means and GMDs of CPI and PRA light grey. Each cell carries
#      a two-entry legend in an empty corner (in the CPI and PRA cell the second
#      label runs on two lines).
#   c  false-positive rate of "no difference" comparisons, in one frame. Upper
#      block: Welch tests only (the rank tests in false_positive_groups.csv are
#      not drawn), per value a line from the minimum to the maximum over its 12
#      settings (3 parameters x 2 organisations x 2 designs) and a dot at the
#      median. Lower block: two spherical harmonic descriptors, no covariate:
#      the normalised power spectrum of the directions (the published form) and
#      the 22 spatiodirectional SP-SPHARM features (directions, starts and cross
#      spectrum). Each row joins a filled circle (10 cores per group) and a
#      filled triangle (20 cores per group); the legend of the two shapes sits
#      top right.
#
# Input : results/baseline/baseline_quantiles_fine.csv (95% band, median; the
#         bounds verdicts.csv uses), results/baseline/null_quantiles.csv (50% band),
#         results/verdicts/verdicts.csv,
#         results/rarefaction_demo/rarefaction_demo_by_type.csv,
#         results/angle_bias/angle_bias_by_class.csv,
#         results/false_pos_tests/false_positive_groups.csv,
#         results/sh_false_pos/pm_null_rates.csv
# Output: figures/fig_scarcount.png (600 dpi); results/fig_scarcount/
#         fig_scarcount_values.csv (the values drawn in c)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

SET_PARAMS <- c("SPI", "ER", "IR")
SIGNAL_SIDE <- c(SPI = "above", ER = "above", IR = "below")
N_EXP    <- 58L
A_BREAKS <- c(3, 5, 10, 20, 50, 100)
K_REF    <- 15                          # b: change from 15 scars kept
K_BREAKS <- c(3, 5, 10, 15)
C_CLASSES <- c("Discoid", "Levallois")
ANG_GREY  <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
WELCH_TESTS <- c("Welch t", "Welch ANOVA")      # c: the only tests drawn
# c, lower block, top to bottom: row name in the panel, features in
# pm_null_rates.csv (no covariate), name of its y position in cy
SH_ROWS <- data.frame(row = c("Normalised power spectrum", "Spatiodirectional SP-SPHARM"),
                      features = c("NP_dir", "PM"), key = c("np", "pm"))
SH_M     <- c(10, 20)
SH_SHAPE <- c("10" = 16, "20" = 17)   # c: filled circle, filled triangle (cores per group)

# core types: PAL_TYPE of R/palette.R; TYPE_LABELS renames types in the legend
# of a only (data values and PAL_TYPE names stay)
TYPE_LABELS <- c(Discoid = "Discoidal")
stopifnot(identical(names(PAL_TYPE), TYPOLOGY_ORDER),
          all(names(TYPE_LABELS) %in% names(PAL_TYPE)))
type_label <- function(x) ifelse(x %in% names(TYPE_LABELS), TYPE_LABELS[x], x)

LEG_GROUP2 <- c("Random scars, 50% and 95%", "Beyond the random range",
                "Within the random range")
# b: legend corner of each cell (tr = top right, br = bottom right)
B_LEG_CORNER <- c(SPI = "tr", ER = "tr", IR = "br", angle = "br")

# ---- style ---------------------------------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels, row names of c
FS_TITLE  <- 7.5          # column titles, axis titles
FS_BLOCK  <- 7            # block titles of c
FS_LEG    <- 6.5          # legends of a, b and c
FS_LETTER <- 10
FRAME_COL  <- "grey30"
ZERO_COL   <- "grey70"    # y = 0 of b
BAND95     <- "grey91"
BAND50     <- "grey78"
MEDIAN_COL <- "grey25"    # a: median of the random cores
GREY_LINE  <- "grey72"    # rarefied index; means and GMDs
KEY_PT_COL <- "grey30"    # legend of a: filled and open point
SEP_COL    <- "grey80"    # c: line between the blocks
# line widths, pt
LW_FRAME <- 0.5; LW_ZERO <- 0.4; LW_MEDIAN <- 0.6; LW_RAW <- 0.7; LW_GREY <- 0.4
LW_BL <- 0.4              # b legend: the threading line
LW_FOREST <- 0.5; LW_DUMB <- 0.5; LW_RED <- 0.5; LT_RED <- "44"
LW_SEP <- 0.4
# points: diameter, mm
PT_A <- 1.4; PT_A_STROKE <- 0.4; PT_ALPHA <- 0.85
PT_B <- 1.0
PT_C <- 2.0               # c: median dots and dumbbell ends

# ---- geometry, mm --------------------------------------------------------------
FIG_W <- 190; FIG_H <- 175
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter
ROW_H <- c(a = 1, b = 1.1)                   # relative panel heights of rows a, b
B_PAD <- 0.4              # b: x room either side of 3-15 (data units)
# legend of a
LEG_X0 <- 3; LEG_KEY_W <- 6; LEG_GAP <- 1.5; LEG_STEP <- 3.4
LEG_GROUP_GAP <- 1.8; LEG_DY <- 1.2
# legends of b
BL_KEY_W <- 7; BL_GAP <- 1.2; BL_STEP <- 3.2; BL_INSET <- 1.5
BL_LINE <- FS_LEG * 1.2 * 25.4 / 72   # line spacing inside one label, mm
# c: y in mm from the bottom of its panel, x in %
C_ROW_H <- 7; C_TITLE_H <- 3.6; C_GAP <- 3; C_PAD <- 1; C_TOP_PAD <- 0.8
C_PANEL_H <- C_PAD + 4 * C_ROW_H + 2 * C_TITLE_H + C_GAP + C_TOP_PAD
C_FRAME <- c(-2, 102)     # x range of the frame (%)
C_LABEL_MM <- 35.5        # left of the frame: row names and block titles
C_NAME_GAP <- 1.5         # row names to the frame
C_W_MM <- FIG_W - 2.5     # width of the c panel (figure less plot margins)
C_MM_PER_X <- (C_W_MM - C_LABEL_MM) / diff(C_FRAME)
C_X <- c(C_FRAME[1] - C_LABEL_MM / C_MM_PER_X, C_FRAME[2])
C_NAME_X <- C_FRAME[1] - C_NAME_GAP / C_MM_PER_X
C_BREAKS <- c(0, 5, 25, 50, 75, 100)
C_LEG_GAP <- 1; C_LEG_SEP <- 3
cy <- c(pm  = C_PAD + C_ROW_H / 2,
        np  = C_PAD + 1.5 * C_ROW_H,
        t2  = C_PAD + 2 * C_ROW_H + C_TITLE_H / 2,
        sep = C_PAD + 2 * C_ROW_H + C_TITLE_H + C_GAP / 2,
        rar = C_PAD + 2.5 * C_ROW_H + C_TITLE_H + C_GAP,
        raw = C_PAD + 3.5 * C_ROW_H + C_TITLE_H + C_GAP,
        top = C_PAD + 4 * C_ROW_H + C_TITLE_H + C_GAP,
        t1  = C_PAD + 4 * C_ROW_H + 1.5 * C_TITLE_H + C_GAP)

# ---- helpers (shared definitions in R/palette.R) ------------------------------
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME) +
  theme(plot.title = element_text(size = FS_TITLE, hjust = 0.5,
                                  margin = margin(b = 1.5, unit = "mm")))

rel <- function(...) here::here("results", ...)

# a, fourth cell: the legend of the figure, no frame, two groups
legend_a <- function() {
  y1 <- LEG_STEP * (0:length(PAL_TYPE))             # "Core type", then the types
  y2 <- max(y1) + LEG_STEP + LEG_GROUP_GAP + LEG_STEP * (0:2)
  top <- unit(0.5, "npc") + mm(LEG_DY + max(y2) / 2)
  yy <- function(d) top - mm(d)
  xk <- LEG_X0; kw <- LEG_KEY_W
  xc <- mm(xk + kw / 2); xt <- mm(xk + kw + LEG_GAP)
  r <- PT_A / 2 - 0.1
  lwd_pt <- PT_A_STROKE * ggplot2::.stroke / 2
  a85 <- function(col) grDevices::adjustcolor(col, PT_ALPHA)
  gp_t <- gpar(fontfamily = FONT, fontsize = FS_LEG)
  g <- gList(
    textGrob("Core type", mm(xk), yy(y1[1]), just = c("left", "centre"),
             gp = gpar(fontfamily = FONT, fontsize = FS_LEG, fontface = "bold")),
    circleGrob(xc, yy(y1[-1]), mm(r),
               gp = gpar(fill = a85(PAL_TYPE), col = a85(PAL_TYPE), lwd = lwd_pt)),
    textGrob(type_label(names(PAL_TYPE)), xt, yy(y1[-1]), just = c("left", "centre"), gp = gp_t),
    rectGrob(mm(xk), yy(y2[1]), mm(kw), mm(3), just = c("left", "centre"),
             gp = gpar(fill = BAND95, col = NA)),
    rectGrob(mm(xk), yy(y2[1]), mm(kw), mm(1.35), just = c("left", "centre"),
             gp = gpar(fill = BAND50, col = NA)),
    circleGrob(xc, yy(y2[2]), mm(r),
               gp = gpar(fill = a85(KEY_PT_COL), col = a85(KEY_PT_COL), lwd = lwd_pt)),
    circleGrob(xc, yy(y2[3]), mm(r), gp = gpar(fill = NA, col = a85(KEY_PT_COL), lwd = lwd_pt)),
    textGrob(LEG_GROUP2, xt, yy(y2), just = c("left", "centre"), gp = gp_t))
  wrap_elements(full = gTree(children = g), clip = FALSE) +
    theme(plot.margin = margin(0, 0, 0, 0))
}

# b: legend inside a cell, no frame, no title, two entries stacked in the top
# right ("tr") or bottom right ("br") corner: a dark grey line threading the
# type-coloured dots, then the light grey line of the cell. A line break in
# the second label continues it BL_LINE below, beside no key
b_legend <- function(dot_cols, labels, corner) {
  gp_t <- gpar(fontfamily = FONT, fontsize = FS_LEG)
  txt <- c(labels[1], strsplit(labels[2], "\n", fixed = TRUE)[[1]])
  n_more <- length(txt) - 2                       # continuation lines of label 2
  tw <- do.call(max, lapply(txt, function(s) grobWidth(textGrob(s, gp = gp_t))))
  x0 <- unit(1, "npc") - mm(BL_INSET) - tw - mm(BL_GAP + BL_KEY_W)
  y1 <- if (corner == "tr") unit(1, "npc") - mm(BL_INSET + BL_STEP / 2) else
    unit(0, "npc") + mm(BL_INSET + 1.5 * BL_STEP + n_more * BL_LINE)
  y2 <- y1 - mm(BL_STEP)
  y_txt <- unit.c(y1, y2 - mm(BL_LINE * (0:n_more)))
  xd <- x0 + mm((seq_along(dot_cols) - 0.5) / length(dot_cols) * BL_KEY_W)
  gTree(children = gList(
    segmentsGrob(x0, y1, x0 + mm(BL_KEY_W), y1,
                 gp = gpar(col = COL_DARK, lwd = LW_BL / 0.75, lineend = "butt")),
    circleGrob(xd, y1, mm(PT_B / 2), gp = gpar(fill = unname(dot_cols), col = NA)),
    segmentsGrob(x0, y2, x0 + mm(BL_KEY_W), y2,
                 gp = gpar(col = GREY_LINE, lwd = LW_GREY / 0.75, lineend = "butt")),
    textGrob(txt, x0 + mm(BL_KEY_W + BL_GAP), y_txt, just = c("left", "centre"),
             gp = gp_t)))
}

# c: the legend of the two dumbbell shapes, top right inside the frame, on the
# line of the first block title: "Cores per group:", circle 10, triangle 20
legend_c <- function() {
  x_r <- unit((100 - C_X[1]) / diff(C_X), "npc")
  y <- unit(cy[["t1"]] / C_PANEL_H, "npc")
  gp_t <- gpar(fontfamily = FONT, fontsize = FS_LEG)
  tw <- function(s) grobWidth(textGrob(s, gp = gp_t))
  d <- mm(PT_C)
  lab <- names(SH_SHAPE)
  x_t2 <- x_r - tw(lab[2])                        # "20"
  x_k2 <- x_t2 - mm(C_LEG_GAP) - d                # triangle
  x_t1 <- x_k2 - mm(C_LEG_SEP) - tw(lab[1])       # "10"
  x_k1 <- x_t1 - mm(C_LEG_GAP) - d                # circle
  x_t0 <- x_k1 - mm(C_LEG_SEP) - tw("Cores per group:")
  # as geom_point with size16(PT_C), stroke 0
  gp_k <- gpar(col = COL_DARK, fill = COL_DARK, fontsize = size16(PT_C) * ggplot2::.pt, lwd = 0)
  gTree(children = gList(
    textGrob("Cores per group:", x_t0, y, just = c("left", "centre"), gp = gp_t),
    pointsGrob(unit.c(x_k1, x_k2) + 0.5 * d, unit.c(y, y), pch = unname(SH_SHAPE), gp = gp_k),
    textGrob(lab, unit.c(x_t1, x_t2), y, just = c("left", "centre"), gp = gp_t)))
}

# ---- a: random bands and the 58 EXP cores ---------------------------------------------
fine <- utils::read.csv(rel("baseline", "baseline_quantiles_fine.csv"))
nq   <- utils::read.csv(rel("baseline", "null_quantiles.csv"))
ver  <- utils::read.csv(rel("verdicts", "verdicts.csv"))
cores_a <- filter_exp(ver[ver$parameter %in% SET_PARAMS, ],
                      id_col = "specimen", type_col = "type")
for (p in SET_PARAMS)
  if (sum(cores_a$parameter == p) != N_EXP) stop(p, ": expected ", N_EXP, " EXP cores")
stopifnot(!anyNA(cores_a[c("type", "n", "value", "bound", "is_signal")]),
          all(cores_a$signal_side == SIGNAL_SIDE[cores_a$parameter]),
          !anyDuplicated(paste(cores_a$specimen, cores_a$parameter)))
cores_a$type <- as.character(cores_a$type)
n_max <- max(cores_a$n)
if (n_max > 100) stop("a: scar counts above 100; extend A_BREAKS")
A_X <- c(3, if (n_max <= 50) 50 else 100)
n_a <- seq(A_X[1], A_X[2])
band <- do.call(rbind, lapply(SET_PARAMS, function(p) {
  pick <- function(pr) {
    g <- fine[fine$null == "isotropic" & fine$parameter == p & abs(fine$prob - pr) < 1e-9, ]
    g$q[match(n_a, g$n)]
  }
  q <- nq[nq$null == "isotropic" & nq$parameter == p, ]
  data.frame(parameter = p, n = n_a, lo95 = pick(0.025), med = pick(0.5), hi95 = pick(0.975),
             lo50 = q$q250[match(n_a, q$n)], hi50 = q$q750[match(n_a, q$n)])
}))
stopifnot(!anyNA(band), all(band$lo95 <= band$lo50), all(band$lo50 <= band$med),
          all(band$med <= band$hi50), all(band$hi50 <= band$hi95))
# filled = beyond the random interval in verdicts.csv; its bound must be the
# edge of the 95% band drawn
edge <- band[match(paste(cores_a$parameter, cores_a$n), paste(band$parameter, band$n)), ]
bound <- ifelse(cores_a$signal_side == "above", edge$hi95, edge$lo95)
beyond <- ifelse(cores_a$signal_side == "above", cores_a$value > bound, cores_a$value < bound)
if (any(abs(bound - cores_a$bound) > 1e-9) || any(beyond != cores_a$is_signal))
  stop("verdicts.csv does not match the 95% band drawn")
cores_a$fill <- ifelse(cores_a$is_signal, PAL_TYPE[cores_a$type], NA)
cores_a <- cores_a[order(cores_a$is_signal), ]       # filled points on top

# ---- b: rarefaction demo ---------------------------------------------------------
demo <- utils::read.csv(rel("rarefaction_demo", "rarefaction_demo_by_type.csv"))
stopifnot(all(demo$type %in% names(PAL_TYPE)), setequal(demo$index, SET_PARAMS),
          min(demo$k) == 3, max(demo$k) == K_REF,
          all(demo$offset_raw[demo$k == K_REF] == 0),
          all(demo$offset_rarefied[demo$k == K_REF] == 0),
          !anyNA(demo[c("offset_raw", "offset_rarefied")]))
k_set <- sort(unique(demo$k))
for (ty in unique(demo$type)) for (p in SET_PARAMS)
  if (!identical(sort(demo$k[demo$type == ty & demo$index == p]), k_set))
    stop(ty, " / ", p, ": k values incomplete or repeated")

# ---- b, fourth cell: angle bias per class ------------------------------------------
ab <- utils::read.csv(rel("angle_bias", "angle_bias_by_class.csv"))
stopifnot(setequal(ab$class, C_CLASSES), all(c(ANG_GREY, "PRA_IQR") %in% ab$summary))
ab <- ab[ab$summary %in% c(ANG_GREY, "PRA_IQR"), ]
m_set <- sort(unique(ab$m))
stopifnot(min(m_set) == 3, max(m_set) == K_REF, !anyNA(ab$mean_drift))
for (cl in C_CLASSES) for (s in unique(ab$summary))
  if (!identical(sort(ab$m[ab$class == cl & ab$summary == s]), m_set))
    stop(cl, " / ", s, ": m values incomplete or repeated")
ang <- ab %>%
  group_by(class, summary) %>%
  mutate(drift = mean_drift - mean_drift[m == K_REF]) %>%
  ungroup() %>%
  as.data.frame()
iqr <- ang[ang$summary == "PRA_IQR", ]
flat <- ang[ang$summary != "PRA_IQR", ]
# ---- c: false-positive rates (Welch tests; rank tests not drawn) ---------------
fp <- utils::read.csv(rel("false_pos_tests", "false_positive_groups.csv"))
fp <- fp[fp$test %in% WELCH_TESTS, ]
stopifnot(setequal(fp$test, WELCH_TESTS),
          setequal(fp$value, c("raw", "rarefied")), setequal(fp$parameter, SET_PARAMS),
          setequal(fp$organization, c("weak", "strong")),
          setequal(fp$design, c("two", "four")), !anyNA(fp$rate))
fp$row <- ifelse(fp$value == "raw", "Raw", "Rarefied")
if (anyDuplicated(paste(fp$row, fp$parameter, fp$organization, fp$design)) ||
    any(table(fp$row) != 12))
  stop("each line should hold 12 settings (3 parameters x 2 organisations x 2 designs)")
forest <- fp %>%
  group_by(row) %>%
  summarise(lo = min(rate), med = stats::median(rate), hi = max(rate), settings = n(),
            .groups = "drop") %>%
  mutate(across(lo:hi, ~ 100 * .x),
         y = ifelse(row == "Raw", cy[["raw"]], cy[["rar"]])) %>%
  as.data.frame()

sh <- utils::read.csv(rel("sh_false_pos", "pm_null_rates.csv"))
sh <- sh[sh$features %in% SH_ROWS$features & sh$covariates == "none", ]
if (nrow(sh) != 2 * nrow(SH_ROWS) || !setequal(sh$m, SH_M) || anyDuplicated(paste(sh$m, sh$features)))
  stop("pm_null_rates.csv: expected NP_dir and PM without covariates at 10 and 20 cores per group")
stopifnot(identical(names(SH_SHAPE), as.character(SH_M)))
ix_sh <- match(sh$features, SH_ROWS$features)
dumb <- data.frame(row = SH_ROWS$row[ix_sh], m = sh$m, rate = 100 * sh$rate,
                   y = unname(cy[SH_ROWS$key[ix_sh]]),
                   shape = unname(SH_SHAPE[as.character(sh$m)]))

# ---- panels --------------------------------------------------------------------
plot_a <- function(p) {
  b <- band[band$parameter == p, ]
  d <- cores_a[cores_a$parameter == p, ]
  ggplot() +
    geom_ribbon(data = b, aes(x = n, ymin = lo95, ymax = hi95), fill = BAND95) +
    geom_ribbon(data = b, aes(x = n, ymin = lo50, ymax = hi50), fill = BAND50) +
    geom_line(data = b, aes(x = n, y = med), colour = MEDIAN_COL, linewidth = pt(LW_MEDIAN)) +
    geom_point(data = d, aes(x = n, y = value), shape = 21,
               size = size21(PT_A, PT_A_STROKE), stroke = PT_A_STROKE,
               colour = unname(PAL_TYPE[d$type]), fill = unname(d$fill), alpha = PT_ALPHA) +
    scale_x_log10(limits = A_X, breaks = A_BREAKS[A_BREAKS <= A_X[2]], labels = num_lab,
                  expand = expansion(mult = 0.03)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = num_lab,
                       expand = expansion(mult = 0.04)) +
    labs(title = p, x = if (p == "ER") "Scars (n)" else NULL,
         y = if (p == "SPI") "Value" else NULL) +
    theme_fig
}

b_x_scale <- scale_x_continuous(limits = c(3 - B_PAD, K_REF + B_PAD), breaks = K_BREAKS,
                                expand = expansion(0))
b_zero <- geom_hline(yintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO))

plot_b <- function(p) {
  d <- demo[demo$index == p, ]
  ggplot(d, aes(x = k, group = type)) +
    b_zero +
    geom_line(aes(y = offset_rarefied), colour = GREY_LINE, linewidth = pt(LW_GREY)) +
    geom_line(aes(y = offset_raw, colour = type), linewidth = pt(LW_RAW)) +
    geom_point(aes(y = offset_raw, colour = type), shape = 16, size = size16(PT_B),
               stroke = 0) +
    annotation_custom(b_legend(PAL_TYPE, c("Raw", "Rarefied"), B_LEG_CORNER[[p]])) +
    scale_colour_manual(values = PAL_TYPE) +
    b_x_scale +
    scale_y_continuous(labels = num_lab, breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = 0.06)) +
    labs(title = p, x = if (p == "ER") "Scars kept" else NULL,
         y = if (p == "SPI") "Change from 15 scars" else NULL) +
    theme_fig
}

plot_b_angle <- function() {
  ggplot(ang, aes(x = m, y = drift, group = interaction(class, summary))) +
    b_zero +
    geom_line(data = flat, colour = GREY_LINE, linewidth = pt(LW_GREY)) +
    geom_line(data = iqr, aes(colour = class), linewidth = pt(LW_RAW)) +
    geom_point(data = iqr, aes(colour = class), shape = 16, size = size16(PT_B), stroke = 0) +
    annotation_custom(b_legend(PAL_TYPE[C_CLASSES], c("IQR of PRA", "Mean and GMD of\nCPI and PRA"),
                               B_LEG_CORNER[["angle"]])) +
    scale_colour_manual(values = PAL_TYPE) +
    b_x_scale +
    scale_y_continuous(labels = deg_lab, breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = 0.06)) +
    labs(title = "CPI and PRA", x = NULL, y = NULL) +
    theme_fig
}

plot_c <- function() {
  names_c <- data.frame(label = c("Raw", "Rarefied", SH_ROWS$row),
                        y = cy[c("raw", "rar", SH_ROWS$key)])
  blocks <- data.frame(label = c("SPI, ER, IR", "Spherical harmonic descriptors"), y = cy[c("t1", "t2")])
  x_lab <- ifelse(C_BREAKS == 5, sprintf('<span style="color:%s">5</span>', COL_ACCENT),
                  as.character(C_BREAKS))
  ggplot() +
    annotate("segment", x = C_FRAME[1], xend = C_FRAME[2], y = cy[["sep"]], yend = cy[["sep"]],
             colour = SEP_COL, linewidth = pt(LW_SEP)) +
    annotate("segment", x = 5, xend = 5, y = 0, yend = cy[["top"]], colour = COL_ACCENT,
             linewidth = pt(LW_RED), linetype = LT_RED) +
    geom_segment(data = forest, aes(x = lo, xend = hi, y = y, yend = y), colour = COL_DARK,
                 linewidth = pt(LW_FOREST)) +
    geom_point(data = forest, aes(x = med, y = y), shape = 16,
               size = size16(PT_C), stroke = 0, colour = COL_DARK) +
    geom_line(data = dumb, aes(x = rate, y = y, group = row), colour = COL_DARK,
              linewidth = pt(LW_DUMB)) +
    geom_point(data = dumb, aes(x = rate, y = y, shape = shape), size = size16(PT_C),
               stroke = 0, colour = COL_DARK) +
    geom_text(data = names_c, aes(x = C_NAME_X, y = y, label = label), hjust = 1,
              family = FONT, size = fs(FS_TICK)) +
    geom_text(data = blocks, aes(x = C_X[1], y = y, label = label), hjust = 0,
              family = FONT, size = fs(FS_BLOCK)) +
    annotation_custom(legend_c()) +
    annotate("rect", xmin = C_FRAME[1], xmax = C_FRAME[2], ymin = 0, ymax = C_PANEL_H,
             fill = NA, colour = FRAME_COL, linewidth = pt(LW_FRAME)) +
    scale_shape_identity() +
    scale_x_continuous(limits = C_X, breaks = C_BREAKS, labels = x_lab, expand = expansion(0)) +
    scale_y_continuous(limits = c(0, C_PANEL_H), expand = expansion(0)) +
    coord_cartesian(clip = "off") +
    labs(x = "False-positive rate (%)", y = NULL) +
    theme_fig +
    theme(panel.border = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          axis.text.x = ggtext::element_markdown(size = FS_TICK, colour = "black"),
          axis.title.x = element_text(hjust = (50 - C_X[1]) / diff(C_X)))
}

# ---- the values drawn in c -----------------------------------------------------
c_values <- rbind(
  data.frame(block = "SPI, ER, IR", row = forest$row, series = "Welch test",
             settings = forest$settings, min_pct = forest$lo, median_pct = forest$med,
             max_pct = forest$hi),
  data.frame(block = "Spherical harmonic descriptors", row = dumb$row,
             series = paste(dumb$m, "cores per group"), settings = 1L,
             min_pct = dumb$rate, median_pct = dumb$rate, max_pct = dumb$rate))
save_result(c_values, "fig_scarcount_values.csv", "fig_scarcount")

# ---- assemble ------------------------------------------------------------------
cells <- c(list(row_letter("a")), lapply(SET_PARAMS, plot_a), list(legend_a()),
           list(row_letter("b")), lapply(SET_PARAMS, plot_b), list(plot_b_angle()),
           list(row_letter("c"), free(plot_c(), type = "panel", side = "l")))
design <- c(area(1, 1, 1, 4), area(2, 1), area(2, 2), area(2, 3), area(2, 4),
            area(3, 1, 3, 4), area(4, 1), area(4, 2), area(4, 3), area(4, 4),
            area(5, 1, 5, 4), area(6, 1, 6, 4))
heights <- unit(c(TITLE_H, ROW_H[["a"]], TITLE_H, ROW_H[["b"]], TITLE_H, C_PANEL_H),
                c("mm", "null", "mm", "null", "mm", "mm"))
fig <- wrap_plots(cells, design = design, widths = rep(1, 4), heights = heights)

save_figure(fig, "fig_scarcount.png", width = FIG_W, height = FIG_H, units = "mm")
