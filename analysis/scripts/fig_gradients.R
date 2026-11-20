# fig_gradients.R -- Figure 2: the five synthetic gradients.
#
#   a  one row per gradient: a box with the sketch of its start, middle and end
#      states (figures/figure_assets/<gradient>.png, scaled to the box height
#      and centred), and the trend of the target parameter at n = 20 along the
#      gradient (median and IQR of the draws). The x axis is labelled with the
#      setting of the gradient at positions 0, 0.5 and 1, from
#      GRADIENTS[[family]]$display() of gradient_steps(); a dot on the median
#      marks each of these three states, the ones the sketches show. SPI, ER
#      and IR carry the 95% random interval at n = 20 (the width the GRR is
#      divided by in response_matrix.R).
#   b  two framed bubble blocks, one above the other. Upper: the gradient
#      response ratio GRR (R_star of response_matrix.csv) of SPI, ER, IR along
#      the five gradients on RAMP_RSTAR, white below 1, and its colour bar
#      (title on two lines). Lower: the change of CPI and PRA (the
#      per-draw scar means) along the direction-radial and plunge gradients
#      (max - min of the step medians, deg) on RAMP_CHANGE, and its colour bar.
#      Equal bubbles over dashed lines through the row and column centres. Both
#      frames and both bars are as wide, flush left and right, the columns of
#      each block spread evenly across it; together they fill the height of the
#      trend panels. The target cell of each gradient (TARGET: polarity-SPI,
#      dispersion-ER, filling-IR in the upper block, radial-CPI, plunge-PRA in
#      the lower) is outlined in COL_DARK, LWD_TARGET (0.8 pt) wide, on the
#      bubble edge (radius BUBBLE_D / 2, the bubble size unchanged); the outline
#      takes the place of the grey outline of a white bubble, and is drawn after
#      the fill and before the number. The other cells are drawn as before.
#
# Input : results/gradients/gradient_curves.csv, results/baseline/baseline_table.csv,
#         results/response_matrix/response_matrix.csv;
#         figures/figure_assets/<gradient>.png (the sketches of a, one per
#         gradient, transparent background)
# Output: figures/fig_gradients.png (600 dpi); results/fig_gradients/
#         fig_gradients_cells.csv (the values of the cells of b),
#         fig_gradients_states.csv (the readings at the three marked states)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(grid))

N_FIG    <- 20
FAMILIES <- c("polarity", "dispersion", "filling", "radial", "plunge")
# gradient names as in the text (manuscript Section 4.1) and Tables S1 and S4
ROW_LABEL <- c(polarity   = "Unidirectional \u2192 opposed",
               dispersion = "In-plane spread: one axis \u2192 all directions in the plane",
               filling    = "Out-of-plane spread: one plane \u2192 all directions in space",
               radial     = "Centripetal \u2192 centrifugal",
               plunge     = "Inclination: parallel \u2192 perpendicular")
SHORT_LABEL <- c(polarity = "Opposed", dispersion = "In-plane", filling = "Out-of-plane",
                 radial = "Centripetal", plunge = "Inclination")
SET_PARAMS <- c("SPI", "ER", "IR")                     # carry a random interval
ANG_PARAMS <- c("CPI", "PRA")
ALL_PARAMS <- c(SET_PARAMS, ANG_PARAMS)
TARGET   <- c(polarity = "SPI", dispersion = "ER", filling = "IR",
              radial = "CPI", plunge = "PRA")
POSITION_ROWS <- c("radial", "plunge")                 # block 2 of b
YLIM  <- list(SPI = c(0, 1), ER = c(0, 1), IR = c(0, 1),
              CPI = c(0, 180), PRA = c(0, 90))
YTICK <- list(SPI = c(0, 0.5, 1), ER = c(0, 0.5, 1), IR = c(0, 0.5, 1),
              CPI = c(0, 90, 180), PRA = c(0, 45, 90))
YLAB  <- list(SPI = c("0", "0.5", "1"), ER = c("0", "0.5", "1"),
              IR = c("0", "0.5", "1"), CPI = c("0", "90", "180"),
              PRA = c("0", "45", "90"))
# the three states of each gradient: start, middle, end (positions 0-1)
STATE_POS <- c(0, 0.5, 1)
# the settings at the two ends of each gradient, as the generation rules state
# them: polarity 0-50% of the scars flipped; dispersion, filling and plunge
# 0-90 deg; direction-radial 180 deg (centripetal) to 0 deg (centrifugal)
SETTING_ENDS <- list(polarity = c(0, 50), dispersion = c(0, 90), filling = c(0, 90),
                     radial = c(180, 0), plunge = c(0, 90))

# ---- style ---------------------------------------------------------------------
RIBBON_COL   <- "grey55"          # IQR of the draws
RIBBON_ALPHA <- 0.45
BAND_FILL  <- "grey91"            # random interval (as BAND95 of fig_scarcount.R)
FRAME_COL  <- "grey30"
BOX_COL    <- "grey75"
GRID_COL   <- "grey80"            # outline of white bubbles and of the colour bars
DASH_COL   <- "grey70"            # dashed grid lines of b
LT_DASH    <- "22"                # their dash pattern
LOW_TEXT   <- "grey45"            # numbers in white bubbles
RSTAR_MAX  <- 3                   # GRR at the dark end of RAMP_RSTAR
NEAR_WHITE <- 0.85                # relative luminance above which a bubble reads as white
FONT       <- "Arial"
FS_TICK    <- 6.5
FS_BUBBLE  <- 7
FS_B       <- 7.5                 # column and row names of b
FS_CB      <- 7.5               # colour-bar titles
FS_CB_SUB  <- 6.5               # second line of the GRR title
FS_TITLE   <- 8
FS_LETTER  <- 10
LWD        <- 0.5 / 0.75          # 0.5 pt (lwd 1 = 1/96 in)
LWD_THIN   <- 0.4 / 0.75          # 0.4 pt: dashed lines of b, bubble outline
LWD_TARGET <- 0.8 / 0.75          # 0.8 pt: outline of the target cells of b
TICK       <- 1                   # tick length, mm
PAD        <- 0.04                # axis expansion, share of the range
DOT_D      <- 1.4                 # state dots: diameter, mm
DOT_RING   <- 0.3                 # their white ring, mm

# ---- geometry, mm ------------------------------------------------------------
FIG_W <- 190
M_LEFT <- 1; M_RIGHT <- 1; M_TOP <- 8.5; M_BOTTOM <- 10
GAP_ROW <- 5; GAP_AX <- 10.5; TREND_W <- 30; ROW_H <- 22.3
FIG_H <- M_TOP + M_BOTTOM + 5 * ROW_H + 4 * GAP_ROW
B_TOP <- FIG_H - M_TOP                 # top of the first trend panel and of block 1
# b: two framed blocks in one column against the right margin, block 1 (GRR,
# five rows x SPI, ER, IR) above block 2 (change, the two position rows x CPI,
# PRA); both frames as wide as the three columns of block 1, the columns of
# each block spread evenly across its frame
STEP     <- 10.6                       # column centre to column centre
BUBBLE_D <- min(9, 0.85 * STEP)        # bubble diameter
PAD_X    <- STEP / 2 + 1               # frame to the centre of an outer column
BLK_W    <- 2 * PAD_X + 2 * STEP       # width of both frames and both bars
NAME_GAP <- 1.5                        # row names to the frames
GAP_AB   <- 6                          # trend panels of a to the row names of b
# text around the blocks and bars
SUB_STEP <- 2.9                        # second title line of a bar to the first
TXT_CB_TITLE  <- c(1.2 + SUB_STEP + 2.8, 1.2 + 2.8)   # bar top to its title top: GRR (two lines), Change
CB_TITLE <- list(c("GRR", "(change \u00f7 random width)"), "Change (\u00b0)")
TXT_CB_TICKS  <- 2.85                  # tick labels below a bar
TXT_COL_TITLE <- 3.5                   # column names above a block
CB_H <- 2.2
BAR_GAP  <- 3                          # a block to the title of its colour bar
GAP_PART <- GAP_ROW                    # GRR tick labels to the column names of block 2
# top to bottom: block 1, GRR bar, block 2, Change bar, from the top of the first
# trend panel of a to the bottom of the last. The rows of both blocks are
# ROW_STEP apart, with PAD_Y = ROW_STEP / 2 + 1 from the frame, so the two
# frames are 4 PAD_Y + 5 ROW_STEP = 7 ROW_STEP + 4 high together
FIXED_H  <- sum(BAR_GAP + TXT_CB_TITLE + CB_H) + TXT_CB_TICKS + GAP_PART + TXT_COL_TITLE
ROW_STEP <- (B_TOP - M_BOTTOM - FIXED_H - 4) / 7
PAD_Y    <- ROW_STEP / 2 + 1
blk_h    <- function(k) 2 * PAD_Y + (k - 1) * ROW_STEP   # frame height for k rows
BLK1_H <- blk_h(5); BLK2_H <- blk_h(2)
CB_Y <- c(B_TOP - BLK1_H - BAR_GAP - TXT_CB_TITLE[1] - CB_H, M_BOTTOM)   # bottom edges: GRR, Change
BLK2_TOP <- M_BOTTOM + CB_H + TXT_CB_TITLE[2] + BAR_GAP + BLK2_H
B_GAP <- (CB_Y[1] - TXT_CB_TICKS) - (BLK2_TOP + TXT_COL_TITLE)       # between the two parts
# width (mm) of the widest label at `size` pt, on the device of save_figure()
text_w <- function(labels, size) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = 100, height = 20, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  max(vapply(labels, function(l) convertWidth(grobWidth(textGrob(l, gp = gpar(
    fontfamily = FONT, fontsize = size))), "mm", valueOnly = TRUE), numeric(1)))
}
NAME_W   <- text_w(SHORT_LABEL, FS_B)  # widest row name of b
CB_OVER  <- text_w("180", FS_TICK) / 2 # the last tick label of a bar, beyond its end
FRAME_X0 <- FIG_W - M_RIGHT - CB_OVER - BLK_W   # left edge of both frames and bars
NAME_X   <- FRAME_X0 - NAME_GAP        # right edge of the row names
B_X      <- NAME_X - NAME_W            # panel letter b
TREND_X  <- B_X - GAP_AB - TREND_W
BOX_W    <- TREND_X - GAP_AX - M_LEFT  # the sketch box takes the rest of the width
row_y <- function(i) M_BOTTOM + (5 - i) * (ROW_H + GAP_ROW)
# centre of column j of k spread evenly across a frame: k equal steps, the outer
# ones half a step + 1 mm from the frame (k = 3 gives STEP and PAD_X)
col_c <- function(j, k) FRAME_X0 + 1 + (j - 0.5) * (BLK_W - 2) / k
row_c <- function(r, top) top - PAD_Y - (r - 1) * ROW_STEP             # row centres of a block
mm <- function(x) unit(x, "mm")
padded <- function(lim) lim + c(-1, 1) * PAD * diff(lim)
stopifnot(BOX_W > 0, BUBBLE_D < STEP, BUBBLE_D < ROW_STEP, abs(B_GAP - GAP_PART) < 1e-9,
          isTRUE(all.equal(col_c(1:3, 3), FRAME_X0 + PAD_X + (0:2) * STEP)),
          text_w(c(CB_TITLE[[1]][1], CB_TITLE[[2]]), FS_CB) <= BLK_W,
          text_w(CB_TITLE[[1]][2], FS_CB_SUB) <= BLK_W)
# each row title of a against the width of its sketch box: the widths are
# printed, and the run stops if one is wider than the box
row_label_w <- vapply(ROW_LABEL, text_w, numeric(1), size = FS_TITLE)
cat(sprintf("  row titles of a at %g pt; sketch box %.2f mm wide:\n", FS_TITLE, BOX_W))
for (f in FAMILIES) cat(sprintf("    %-11s %6.2f mm\n", f, row_label_w[[f]]))
if (any(row_label_w > BOX_W))
  stop(sprintf("row title wider than the sketch box (%.2f mm): %s", BOX_W,
               paste(FAMILIES[row_label_w[FAMILIES] > BOX_W], collapse = ", ")))
# ---- data --------------------------------------------------------------------
# the sketches of a: one image per gradient, all of the same shape, so they are
# drawn at one scale
sketches <- lapply(stats::setNames(FAMILIES, FAMILIES), function(f)
  png::readPNG(here::here("figures", "figure_assets", paste0(f, ".png"))))
sketch_asp <- vapply(sketches, function(m) ncol(m) / nrow(m), numeric(1))   # width / height
stopifnot(all(abs(sketch_asp - sketch_asp[1]) < 1e-9))
SKETCH_H <- min(ROW_H, BOX_W / sketch_asp[[1]])   # mm; fills the box height when the box is wide enough
SKETCH_W <- SKETCH_H * sketch_asp[[1]]

curves <- utils::read.csv(here::here("results", "gradients", "gradient_curves.csv"))
bt <- utils::read.csv(here::here("results", "baseline", "baseline_table.csv"),
                      comment.char = "#")
resp <- utils::read.csv(here::here("results", "response_matrix", "response_matrix.csv"))

stopifnot(all(curves$n == N_FIG),
          setequal(curves$family, FAMILIES), setequal(curves$parameter, ALL_PARAMS),
          !anyNA(curves[c("median", "q25", "q75")]))
for (f in FAMILIES) for (p in ALL_PARAMS) {
  s <- sort(curves$step[curves$family == f & curves$parameter == p])
  if (!identical(s, seq_len(max(s))))
    stop(sprintf("%s / %s: steps are not 1..%d", f, p, max(s)))
}
radial_x <- curves$x[curves$family == "radial" & curves$parameter == "CPI"]
radial_s <- curves$step[curves$family == "radial" & curves$parameter == "CPI"]
if (radial_x[radial_s == 1] != 180 || radial_x[radial_s == max(radial_s)] != 0)
  stop("radial gradient does not run from 180 deg (step 1) to 0 deg (last step)")

curves$pos <- stats::ave(curves$step, curves$family,
                         FUN = function(s) (s - 1) / (max(s) - 1))

band <- bt[bt$n == N_FIG & bt$parameter %in% SET_PARAMS,
           c("parameter", "null_lower05", "null_upper95")]
stopifnot(nrow(band) == 3)
band <- split(band, band$parameter)
for (p in SET_PARAMS) {
  w_resp <- unique(resp$null_width95[resp$parameter == p])
  w_bt <- band[[p]]$null_upper95 - band[[p]]$null_lower05
  if (length(w_resp) != 1 || abs(w_resp - w_bt) > 1e-12)
    stop(sprintf("%s: random interval at n = %d differs from response_matrix", p, N_FIG))
}

for (p in ALL_PARAMS) {
  v <- unlist(curves[curves$parameter == p, c("q25", "q75")])
  if (min(v) < YLIM[[p]][1] || max(v) > YLIM[[p]][2])
    stop(sprintf("%s values fall outside the fixed range", p))
}

# ---- a: settings of the gradients and the three states ---------------------------
# unit of the setting, from the axis label of the gradient
setting_unit <- function(f) {
  lab <- GRADIENTS[[f]]$axis_label
  if (grepl("(%)", lab, fixed = TRUE)) return("%")
  if (grepl("(deg)", lab, fixed = TRUE)) return("\u00b0")
  stop(f, ": no unit in the axis label")
}
num_txt <- function(v) format(round(v, 1), trim = TRUE, drop0trailing = TRUE)

# x tick labels: the setting at positions 0, 0.5 and 1 (between two steps it is
# interpolated; the middle label is rounded to a whole number)
x_ticks <- do.call(rbind, lapply(FAMILIES, function(f) {
  st  <- gradient_steps(f)
  d   <- curves[curves$family == f & curves$parameter == TARGET[[f]], ]
  d   <- d[order(d$step), ]
  stopifnot(length(st) == nrow(d), isTRUE(all.equal(d$x, st)))   # the curves follow the steps
  pos <- (seq_along(st) - 1) / (length(st) - 1)
  val <- GRADIENTS[[f]]$display(st)
  at  <- stats::approx(pos, val, xout = STATE_POS)$y
  lin <- val[1] + pos * (val[length(val)] - val[1])
  data.frame(family = f, position = STATE_POS, value = at,
             label = paste0(num_txt(round(at)), setting_unit(f)),
             linear = max(abs(val - lin)) < 1e-9 * max(1, abs(val)))
}))
for (f in FAMILIES) {
  ends <- x_ticks$value[x_ticks$family == f & x_ticks$position %in% c(0, 1)]
  if (!isTRUE(all.equal(ends, SETTING_ENDS[[f]])))
    stop(sprintf("%s: settings at the two ends (%s) differ from the generation rules", f,
                 paste(num_txt(ends), collapse = ", ")))
}
cat("  x tick labels (settings at positions 0, 0.5, 1):\n")
for (f in FAMILIES) {
  xt <- x_ticks[x_ticks$family == f, ]
  cat(sprintf("    %-11s %s%s\n", f, paste(xt$label, collapse = "  "),
              if (xt$linear[1]) "  (steps linear in the setting)" else
                sprintf("  NOT linear: setting at 0.5 = %s, labelled %s",
                        num_txt(xt$value[2]), xt$label[2])))
}

# the three states: the step nearest to each position; the median, q25 and q75
# of the target parameter there (CPI and PRA as per-draw scar means)
states <- do.call(rbind, lapply(FAMILIES, function(f) {
  d <- curves[curves$family == f & curves$parameter == TARGET[[f]], ]
  d <- d[order(d$pos), ]
  k <- vapply(STATE_POS, function(q) which.min(abs(d$pos - q)), integer(1))
  data.frame(family = f, target = TARGET[[f]], position = d$pos[k],
             setting = paste0(num_txt(GRADIENTS[[f]]$display(d$x[k])), setting_unit(f)),
             median = d$median[k], q25 = d$q25[k], q75 = d$q75[k])
}))
off <- abs(states$position - rep(STATE_POS, length(FAMILIES))) > 1e-9
if (any(off)) {
  cat("  state not on a step; the nearest step is marked:\n")
  print(cbind(states[off, c("family", "position")], wanted = rep(STATE_POS, length(FAMILIES))[off]),
        row.names = FALSE)
} else cat("  the three states fall on steps of every gradient (positions 0, 0.5, 1)\n")
cat("  readings at the three states:\n")
print(transform(states, position = round(position, 3), median = round(median, 3),
                q25 = round(q25, 3), q75 = round(q75, 3)), row.names = FALSE)
save_result(states, "fig_gradients_states.csv", "fig_gradients")

# ---- b: values of the bubbles -------------------------------------------------
rstar <- sapply(SET_PARAMS, function(p)
  vapply(FAMILIES, function(f) resp$R_star[resp$gradient == f & resp$parameter == p],
         numeric(1)))
stopifnot(!anyNA(rstar), max(rstar) <= RSTAR_MAX)
change <- sapply(ANG_PARAMS, function(p) vapply(POSITION_ROWS, function(f) {
  m <- curves$median[curves$family == f & curves$parameter == p]
  max(m) - min(m)
}, numeric(1)))
cat("  change of the step medians along the gradient (deg):\n")
print(round(change, 1))

# the values of the cells of b, for paper/_analysis.R to check the text against
cells <- rbind(
  data.frame(block = "R*", gradient = rep(FAMILIES, times = length(SET_PARAMS)),
             parameter = rep(SET_PARAMS, each = length(FAMILIES)), value = as.vector(rstar)),
  data.frame(block = "change", gradient = rep(POSITION_ROWS, times = length(ANG_PARAMS)),
             parameter = rep(ANG_PARAMS, each = length(POSITION_ROWS)), value = as.vector(change)))
save_result(cells, "fig_gradients_cells.csv", "fig_gradients")
# the target cells of b, one per gradient
n_target <- sum(outer(FAMILIES, SET_PARAMS, function(f, p) TARGET[f] == p)) +
  sum(outer(POSITION_ROWS, ANG_PARAMS, function(f, p) TARGET[f] == p))
stopifnot(n_target == length(FAMILIES))
# ---- colours -----------------------------------------------------------------
ramp_fill <- function(t, lo, hi) {
  m <- grDevices::colorRamp(c(lo, hi), space = "Lab")(pmin(pmax(t, 0), 1))
  grDevices::rgb(m, maxColorValue = 255)
}
rstar_fill  <- function(r) ifelse(r < 1, "white",
                                  ramp_fill((r - 1) / (RSTAR_MAX - 1), RAMP_RSTAR[["lo"]],
                                            RAMP_RSTAR[["hi"]]))
change_fill <- function(v) ramp_fill(v / 180, RAMP_CHANGE[["lo"]], RAMP_CHANGE[["hi"]])
rel_lum <- function(fill) {
  m <- grDevices::col2rgb(fill) / 255
  m <- ifelse(m <= 0.03928, m / 12.92, ((m + 0.055) / 1.055)^2.4)
  0.2126 * m[1, ] + 0.7152 * m[2, ] + 0.0722 * m[3, ]
}
# black or white, whichever contrasts more with the fill (WCAG)
text_on <- function(fill) {
  L <- rel_lum(fill)
  ifelse(1.05 / (L + 0.05) > (L + 0.05) / 0.05, "white", "black")
}
# ---- drawing helpers ---------------------------------------------------------
# inside a pushed panel viewport
draw_ribbon <- function(fam, par) {
  d <- curves[curves$family == fam & curves$parameter == par, ]
  d <- d[order(d$pos), ]
  grid.polygon(c(d$pos, rev(d$pos)), c(d$q25, rev(d$q75)), default.units = "native",
               gp = gpar(fill = grDevices::adjustcolor(RIBBON_COL, RIBBON_ALPHA), col = NA))
}

draw_median <- function(fam, par) {
  d <- curves[curves$family == fam & curves$parameter == par, ]
  d <- d[order(d$pos), ]
  grid.lines(d$pos, d$median, default.units = "native",
             gp = gpar(col = COL_DARK, lwd = LWD, linejoin = "round"))
}

# the three states on the median: dark dots in a white ring
draw_states <- function(fam) {
  s <- states[states$family == fam, ]
  x <- unit(s$position, "native"); y <- unit(s$median, "native")
  grid.circle(x, y, mm(DOT_D / 2 + DOT_RING), gp = gpar(fill = "white", col = NA))
  grid.circle(x, y, mm(DOT_D / 2), gp = gpar(fill = COL_DARK, col = NA))
}

draw_axes <- function(fam, par) {
  grid.rect(gp = gpar(fill = NA, col = FRAME_COL, lwd = LWD))
  yt <- unit(YTICK[[par]], "native")
  grid.segments(unit(0, "npc"), yt, unit(0, "npc") - mm(TICK), yt,
                gp = gpar(col = FRAME_COL, lwd = LWD))
  xt <- unit(STATE_POS, "native")
  grid.segments(xt, unit(0, "npc"), xt, unit(0, "npc") - mm(TICK),
                gp = gpar(col = FRAME_COL, lwd = LWD))
  grid.text(YLAB[[par]], unit(0, "npc") - mm(TICK + 0.7), yt, just = "right",
            gp = gpar(fontsize = FS_TICK))
  grid.text(x_ticks$label[x_ticks$family == fam], xt, unit(0, "npc") - mm(TICK + 0.7),
            just = c("centre", "top"), gp = gpar(fontsize = FS_TICK))
}

# a: the target parameter of one gradient
draw_trend <- function(x0, y0, fam, par, x_title) {
  pushViewport(viewport(mm(x0), mm(y0), mm(TREND_W), mm(ROW_H),
                        just = c("left", "bottom"),
                        xscale = padded(c(0, 1)), yscale = padded(YLIM[[par]])))
  if (par %in% SET_PARAMS) {
    b <- band[[par]]
    grid.rect(y = unit(b$null_lower05, "native"),
              height = unit(b$null_upper95 - b$null_lower05, "native"),
              just = "bottom", gp = gpar(fill = BAND_FILL, col = NA))
  }
  draw_ribbon(fam, par)
  draw_median(fam, par)
  draw_states(fam)
  draw_axes(fam, par)
  # y title at the same x in every row: clear of the widest tick label ("180")
  widest <- textGrob("180", gp = gpar(fontsize = FS_TICK))
  grid.text(par, unit(0, "npc") - mm(TICK + 0.7 + 1) - grobWidth(widest),
            unit(0.5, "npc"), rot = 90, just = c("centre", "bottom"),
            gp = gpar(fontsize = FS_TITLE))
  if (x_title) {
    tick_lab <- textGrob("0\u00b0", gp = gpar(fontsize = FS_TICK))
    grid.text("Gradient setting", unit(0.5, "npc"),
              unit(0, "npc") - mm(TICK + 0.7 + 1.2) - grobHeight(tick_lab),
              just = c("centre", "top"), gp = gpar(fontsize = FS_TITLE))
  }
  popViewport()
}

# b: one bubble; a white bubble carries the thin grey outline and grey text. A
# target cell: the fill, then the dark outline on the bubble edge in place of
# the grey one, then the number
draw_bubble <- function(x, y, fill, label, pale, target = FALSE) {
  grid.circle(mm(x), mm(y), mm(BUBBLE_D / 2),
              gp = gpar(fill = fill, col = if (pale && !target) GRID_COL else NA, lwd = LWD_THIN))
  if (target)
    grid.circle(mm(x), mm(y), mm(BUBBLE_D / 2),
                gp = gpar(fill = NA, col = COL_DARK, lwd = LWD_TARGET))
  grid.text(label, mm(x), mm(y),
            gp = gpar(fontsize = FS_BUBBLE, col = if (pale) LOW_TEXT else text_on(fill)))
}

# b: a horizontal colour bar w mm long with its bottom edge at y0, title above,
# ticks below
draw_colourbar <- function(x0, y0, w, title, lim, breaks, fill_fun) {
  k <- 300
  edges <- seq(lim[1], lim[2], length.out = k + 1)
  fills <- fill_fun((edges[-1] + edges[-(k + 1)]) / 2)
  xs <- x0 + w * (edges - lim[1]) / diff(lim)
  grid.rect(mm(xs[-(k + 1)]), mm(y0), mm(diff(xs)), mm(CB_H), just = c("left", "bottom"),
            gp = gpar(fill = fills, col = fills, lwd = 0.1))
  grid.rect(mm(x0), mm(y0), mm(w), mm(CB_H), just = c("left", "bottom"),
            gp = gpar(fill = NA, col = GRID_COL, lwd = LWD))
  bx <- x0 + w * (breaks - lim[1]) / diff(lim)
  grid.segments(mm(bx), mm(y0), mm(bx), mm(y0 - 0.8),
                gp = gpar(col = FRAME_COL, lwd = LWD))
  grid.text(format(breaks, trim = TRUE), mm(bx), mm(y0 - 1.2), just = c("centre", "top"),
            gp = gpar(fontsize = FS_TICK))
  # the title above the bar; a second line, if any, between the title and the bar
  y_t <- y0 + CB_H + 1.2
  if (length(title) > 1) {
    grid.text(title[2], mm(x0), mm(y_t), just = c("left", "bottom"),
              gp = gpar(fontsize = FS_CB_SUB))
    y_t <- y_t + SUB_STEP
  }
  grid.text(title[1], mm(x0), mm(y_t), just = c("left", "bottom"),
            gp = gpar(fontsize = FS_CB))
}

# b: one framed block of bubbles, BLK_W wide, its columns spread evenly: dashed
# lines through every row and column centre, the bubbles over them, column
# names above, row names on the left
draw_block <- function(top, rows, params, value, fill_fun, label_fun, pale_fun) {
  h <- blk_h(length(rows))
  xc <- col_c(seq_along(params), length(params)); yc <- row_c(seq_along(rows), top)
  dash <- gpar(col = DASH_COL, lwd = LWD_THIN, lty = LT_DASH)
  grid.segments(mm(FRAME_X0), mm(yc), mm(FRAME_X0 + BLK_W), mm(yc), gp = dash)
  grid.segments(mm(xc), mm(top - h), mm(xc), mm(top), gp = dash)
  for (r in seq_along(rows)) for (j in seq_along(params)) {
    v <- value[rows[r], params[j]]
    fill <- fill_fun(v)
    draw_bubble(xc[j], yc[r], fill, label_fun(v), pale_fun(v, fill),
                target = TARGET[[rows[r]]] == params[j])
  }
  grid.rect(mm(FRAME_X0), mm(top - h), mm(BLK_W), mm(h), just = c("left", "bottom"),
            gp = gpar(fill = NA, col = FRAME_COL, lwd = LWD))
  grid.text(params, mm(xc), mm(top + 1.5), just = c("centre", "bottom"),
            gp = gpar(fontsize = FS_B))
  grid.text(SHORT_LABEL[rows], mm(NAME_X), mm(yc), just = c("right", "centre"),
            gp = gpar(fontsize = FS_B))
}

draw_b <- function() {
  # block 1: GRR of SPI, ER, IR on the five gradients; GRR < 1 white
  draw_block(B_TOP, FAMILIES, SET_PARAMS, rstar, rstar_fill,
             function(v) sprintf("%.1f", v), function(v, fill) v < 1)
  # block 2: change of CPI and PRA along the two position gradients; a bubble
  # that reads as white is drawn like one of GRR < 1
  draw_block(BLK2_TOP, POSITION_ROWS, ANG_PARAMS, change, change_fill,
             function(v) sprintf("%d\u00b0", round(v)),
             function(v, fill) rel_lum(fill) > NEAR_WHITE)
  # the two colour bars, each under its block and as wide
  draw_colourbar(FRAME_X0, CB_Y[1], BLK_W, CB_TITLE[[1]], c(0, RSTAR_MAX), 0:3, rstar_fill)
  draw_colourbar(FRAME_X0, CB_Y[2], BLK_W, CB_TITLE[[2]], c(0, 180), c(0, 90, 180),
                 change_fill)
}
draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(gp = gpar(fontfamily = FONT, lineend = "butt")))
  grid.text("a", mm(M_LEFT), mm(FIG_H - 1), just = c("left", "top"),
            gp = gpar(fontsize = FS_LETTER, fontface = "bold"))
  grid.text("b", mm(B_X), mm(FIG_H - 1), just = c("left", "top"),
            gp = gpar(fontsize = FS_LETTER, fontface = "bold"))
  for (i in seq_along(FAMILIES)) {
    fam <- FAMILIES[i]
    y0 <- row_y(i)
    grid.rect(mm(M_LEFT), mm(y0), mm(BOX_W), mm(ROW_H), just = c("left", "bottom"),
              gp = gpar(fill = NA, col = BOX_COL, lwd = LWD))
    grid.raster(sketches[[fam]], mm(M_LEFT + BOX_W / 2), mm(y0 + ROW_H / 2),
                mm(SKETCH_W), mm(SKETCH_H), interpolate = TRUE)
    grid.text(ROW_LABEL[[fam]], mm(M_LEFT), mm(y0 + ROW_H + 1.5),
              just = c("left", "bottom"), gp = gpar(fontsize = FS_TITLE))
    draw_trend(TREND_X, y0, fam, TARGET[[fam]], x_title = i == length(FAMILIES))
  }
  draw_b()
  popViewport()
}

cat(sprintf("  sketches %.1f x %.1f mm (%.0f dpi) in boxes %.2f x %.1f mm\n", SKETCH_W, SKETCH_H,
            25.4 * ncol(sketches[[1]]) / SKETCH_W, BOX_W, ROW_H))
cat(sprintf(paste0("  figure %.0f x %.1f mm; sketch boxes %.2f mm wide; b: frames and bars %.1f mm wide, ",
                   "blocks %.2f and %.2f mm high; bubbles %.2f mm, column step %.1f mm, row step %.2f mm; ",
                   "%.1f mm between the two parts\n"),
            FIG_W, FIG_H, BOX_W, BLK_W, BLK1_H, BLK2_H, BUBBLE_D, STEP, ROW_STEP, B_GAP))
save_figure(draw_figure, "fig_gradients.png", width = FIG_W, height = FIG_H, units = "mm")