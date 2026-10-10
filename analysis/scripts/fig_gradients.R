# fig_gradients.R -- Figure 2: the five synthetic gradients.
#
#   a  one row per gradient: an empty box kept for the hand-drawn sketch, and the
#      trend of the target parameter at n = 20 along the gradient (median and
#      IQR of the draws, step rescaled to 0-1); SPI, ER and IR carry the 95%
#      random interval at n = 20 (the width R* is divided by in response_matrix.R).
#   b  R* of SPI, ER, IR along the five gradients (response_matrix.csv) and its
#      colour bar; below them the change of CPI and PRA (the per-draw scar
#      means) along the direction-radial and plunge gradients (max - min of the
#      step medians, deg) and its colour bar. Cells have rounded corners; white
#      cells and the target cells carry the same thin grey frame.
#
# Input : results/gradients/gradient_curves.csv, results/baseline/baseline_table.csv,
#         results/response_matrix/response_matrix.csv
# Output: figures/fig_gradients.png (600 dpi); results/fig_gradients/
#         fig_gradients_cells.csv (the values of the cells of b)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(grid))

N_FIG    <- 20
FAMILIES <- c("polarity", "dispersion", "filling", "radial", "plunge")
ROW_LABEL <- c(polarity = "Polarity", dispersion = "Angular dispersion",
               filling = "Spherical filling", radial = "Direction\u2013radial",
               plunge = "Plunge")
SHORT_LABEL <- c(polarity = "Polarity", dispersion = "Dispersion",
                 filling = "Filling", radial = "Radial", plunge = "Plunge")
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

# ---- style ---------------------------------------------------------------------
COL <- c(SPI = "#0072B2", ER = "#D55E00", IR = "#009E73",
         CPI = "#CC79A7", PRA = "#6A51A3")
RIBBON_ALPHA <- 0.28
BAND_FILL  <- grDevices::adjustcolor("grey55", alpha.f = 0.25)
FRAME_COL  <- "grey30"
BOX_COL    <- "grey75"
GRID_COL   <- "grey80"            # frame of white and target cells, colour-bar outline
LOW_TEXT   <- "grey45"            # numbers in white cells
RSTAR_LO   <- grDevices::hcl(240, 30, 80)   # R* = 1
RSTAR_HI   <- grDevices::hcl(240, 45, 40)   # R* = RSTAR_MAX
RSTAR_MAX  <- 3
CHANGE_LO  <- "#FFFFFF"                     # 0 deg
CHANGE_HI  <- grDevices::hcl(45, 60, 50)    # 180 deg
NEAR_WHITE <- 0.85                # relative luminance above which a cell reads as white
FONT       <- "Arial"
FS_TICK    <- 6.5
FS_CELL    <- 9
FS_CB      <- 7
FS_TITLE   <- 8
FS_LETTER  <- 10
LWD        <- 0.5 / 0.75          # 0.5 pt (lwd 1 = 1/96 in)
TICK       <- 1                   # tick length, mm
PAD        <- 0.04                # axis expansion, share of the range

# ---- geometry, mm ------------------------------------------------------------
FIG_W <- 190; FIG_H <- 150
M_LEFT <- 1; M_RIGHT <- 1; M_TOP <- 8.5; M_BOTTOM <- 10
GAP_ROW <- 5; GAP_AX <- 10.5; TREND_W <- 30
ROW_H <- (FIG_H - M_TOP - M_BOTTOM - 4 * GAP_ROW) / 5
# b: one column against the right margin; CELL is chosen so that the lower
# colour bar ends level with the last trend panel of a
CELL <- 14.5; CELL_GAP <- 1
CELL_R  <- 1.8                         # corner radius of the cells
BLK_W   <- 3 * CELL + 2 * CELL_GAP
BLK1_X0 <- FIG_W - M_RIGHT - BLK_W
NAME_X  <- BLK1_X0 - 1.5               # right edge of the row names of b
NAME_W  <- 13.5                        # widest row name ("Dispersion" at 8 pt, 13.3 mm)
B_X     <- NAME_X - NAME_W             # panel letter b
GAP_AB  <- 6                           # trend panels of a to the row names of b
TREND_X <- B_X - GAP_AB - TREND_W
BOX_W   <- TREND_X - GAP_AX - M_LEFT   # the sketch box takes the rest of the width
B_TOP   <- FIG_H - M_TOP               # top of the first row of a and of block 1
BLK1_BOTTOM <- B_TOP - 5 * CELL - 4 * CELL_GAP
BLK2_W  <- (BLK_W - CELL_GAP) / 2      # block 2: two columns as wide as block 1
CB_W <- BLK_W - 3; CB_H <- 2.2         # 3 mm short of block 1: room for "180"
# height of the text around the bars and block 2
TXT_CB_TITLE  <- 3.0                   # colour-bar title above its bar
TXT_CB_TICKS  <- 2.85                  # tick labels below a bar
TXT_COL_TITLE <- 3.5                   # column titles above block 2
# top to bottom: block 1, R* bar, block 2, Change bar (its bottom edge level
# with the last trend panel of a); the three free gaps between them are equal
B_GAP <- (BLK1_BOTTOM - M_BOTTOM - (TXT_CB_TITLE + CB_H + TXT_CB_TICKS) - TXT_COL_TITLE -
            (2 * CELL + CELL_GAP) - (TXT_CB_TITLE + CB_H)) / 3
CB_Y <- c(BLK1_BOTTOM - B_GAP - TXT_CB_TITLE - CB_H, M_BOTTOM)   # bottom edges: R*, Change
BLK2_TOP <- CB_Y[1] - TXT_CB_TICKS - B_GAP - TXT_COL_TITLE
row_y  <- function(i) M_BOTTOM + (5 - i) * (ROW_H + GAP_ROW)
cell_y <- function(r, top = B_TOP) top - r * CELL - (r - 1) * CELL_GAP
blk_x  <- function(j) BLK1_X0 + (j - 1) * (CELL + CELL_GAP)
blk2_x <- function(j) BLK1_X0 + (j - 1) * (BLK2_W + CELL_GAP)
mm <- function(x) unit(x, "mm")
padded <- function(lim) lim + c(-1, 1) * PAD * diff(lim)
stopifnot(B_GAP >= 2)                  # visible space between the parts of b

# ---- data --------------------------------------------------------------------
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

# ---- b: values of the two blocks ---------------------------------------------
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
# ---- colours -----------------------------------------------------------------
ramp_fill <- function(t, lo, hi) {
  m <- grDevices::colorRamp(c(lo, hi), space = "Lab")(pmin(pmax(t, 0), 1))
  grDevices::rgb(m, maxColorValue = 255)
}
rstar_fill  <- function(r) ifelse(r < 1, "white",
                                  ramp_fill((r - 1) / (RSTAR_MAX - 1), RSTAR_LO, RSTAR_HI))
change_fill <- function(v) ramp_fill(v / 180, CHANGE_LO, CHANGE_HI)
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
draw_ribbon <- function(fam, par, alpha) {
  d <- curves[curves$family == fam & curves$parameter == par, ]
  d <- d[order(d$pos), ]
  grid.polygon(c(d$pos, rev(d$pos)), c(d$q25, rev(d$q75)), default.units = "native",
               gp = gpar(fill = grDevices::adjustcolor(COL[[par]], alpha), col = NA))
}

draw_median <- function(fam, par) {
  d <- curves[curves$family == fam & curves$parameter == par, ]
  d <- d[order(d$pos), ]
  grid.lines(d$pos, d$median, default.units = "native",
             gp = gpar(col = COL[[par]], lwd = LWD, linejoin = "round"))
}

draw_axes <- function(par) {
  grid.rect(gp = gpar(fill = NA, col = FRAME_COL, lwd = LWD))
  yt <- unit(YTICK[[par]], "native")
  grid.segments(unit(0, "npc"), yt, unit(0, "npc") - mm(TICK), yt,
                gp = gpar(col = FRAME_COL, lwd = LWD))
  xt <- unit(c(0, 0.5, 1), "native")
  grid.segments(xt, unit(0, "npc"), xt, unit(0, "npc") - mm(TICK),
                gp = gpar(col = FRAME_COL, lwd = LWD))
  grid.text(YLAB[[par]], unit(0, "npc") - mm(TICK + 0.7), yt, just = "right",
            gp = gpar(fontsize = FS_TICK))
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
  draw_ribbon(fam, par, RIBBON_ALPHA)
  draw_median(fam, par)
  draw_axes(par)
  # y title at the same x in every row: clear of the widest tick label ("180")
  widest <- textGrob("180", gp = gpar(fontsize = FS_TICK))
  grid.text(par, unit(0, "npc") - mm(TICK + 0.7 + 1) - grobWidth(widest),
            unit(0.5, "npc"), rot = 90, just = c("centre", "bottom"),
            gp = gpar(fontsize = FS_TITLE))
  if (x_title)
    grid.text("Position along gradient", unit(0.5, "npc"), unit(0, "npc") - mm(TICK + 4),
              gp = gpar(fontsize = FS_TITLE))
  popViewport()
}

# b: one cell with rounded corners (square unless `w` is given); white cells
# (`grid_line`) and target cells carry the thin grey frame
draw_cell <- function(x0, y0, fill, label, text_col, grid_line, target = FALSE,
                      w = CELL) {
  grid.roundrect(mm(x0), mm(y0), mm(w), mm(CELL), r = mm(CELL_R),
                 just = c("left", "bottom"),
                 gp = gpar(fill = fill, col = if (grid_line || target) GRID_COL else NA,
                           lwd = LWD))
  grid.text(label, mm(x0 + w / 2), mm(y0 + CELL / 2),
            gp = gpar(fontsize = FS_CELL, col = text_col))
}

# b: a horizontal colour bar with its bottom edge at y0, title above, ticks below
draw_colourbar <- function(x0, y0, title, lim, breaks, fill_fun) {
  k <- 300
  edges <- seq(lim[1], lim[2], length.out = k + 1)
  fills <- fill_fun((edges[-1] + edges[-(k + 1)]) / 2)
  xs <- x0 + CB_W * (edges - lim[1]) / diff(lim)
  grid.rect(mm(xs[-(k + 1)]), mm(y0), mm(diff(xs)), mm(CB_H), just = c("left", "bottom"),
            gp = gpar(fill = fills, col = fills, lwd = 0.1))
  grid.rect(mm(x0), mm(y0), mm(CB_W), mm(CB_H), just = c("left", "bottom"),
            gp = gpar(fill = NA, col = GRID_COL, lwd = LWD))
  bx <- x0 + CB_W * (breaks - lim[1]) / diff(lim)
  grid.segments(mm(bx), mm(y0), mm(bx), mm(y0 - 0.8),
                gp = gpar(col = FRAME_COL, lwd = LWD))
  grid.text(format(breaks, trim = TRUE), mm(bx), mm(y0 - 1.2), just = c("centre", "top"),
            gp = gpar(fontsize = FS_TICK))
  grid.text(title, mm(x0), mm(y0 + CB_H + 1.2), just = c("left", "bottom"),
            gp = gpar(fontsize = FS_CB))
}

draw_b <- function() {
  # block 1: R* of SPI, ER, IR, top-aligned with the first trend panel of a
  for (r in seq_along(FAMILIES)) {
    f <- FAMILIES[r]
    grid.text(SHORT_LABEL[[f]], mm(NAME_X), mm(cell_y(r) + CELL / 2),
              just = c("right", "centre"), gp = gpar(fontsize = FS_TITLE))
    for (j in seq_along(SET_PARAMS)) {
      p <- SET_PARAMS[j]
      v <- rstar[f, p]
      fill <- rstar_fill(v)
      draw_cell(blk_x(j), cell_y(r), fill, sprintf("%.1f", v),
                if (v < 1) LOW_TEXT else text_on(fill), grid_line = v < 1,
                target = identical(TARGET[[f]], p))
    }
  }
  for (j in seq_along(SET_PARAMS))
    grid.text(SET_PARAMS[j], mm(blk_x(j) + CELL / 2), mm(B_TOP + 1.5),
              just = c("centre", "bottom"), gp = gpar(fontsize = FS_TITLE))

  # block 2: change of CPI and PRA along the two position gradients; two wide
  # columns spanning block 1, rows as tall as its rows; a cell that reads as
  # white is drawn like a cell of R* < 1
  for (k in seq_along(POSITION_ROWS)) {
    f <- POSITION_ROWS[k]
    y0 <- cell_y(k, BLK2_TOP)
    grid.text(SHORT_LABEL[[f]], mm(NAME_X), mm(y0 + CELL / 2),
              just = c("right", "centre"), gp = gpar(fontsize = FS_TITLE))
    for (j in seq_along(ANG_PARAMS)) {
      p <- ANG_PARAMS[j]
      v <- change[f, p]
      fill <- change_fill(v)
      pale <- rel_lum(fill) > NEAR_WHITE
      draw_cell(blk2_x(j), y0, fill, sprintf("%d\u00b0", round(v)),
                if (pale) LOW_TEXT else text_on(fill), grid_line = pale,
                target = identical(TARGET[[f]], p), w = BLK2_W)
    }
  }
  for (j in seq_along(ANG_PARAMS))
    grid.text(ANG_PARAMS[j], mm(blk2_x(j) + BLK2_W / 2), mm(BLK2_TOP + 1.5),
              just = c("centre", "bottom"), gp = gpar(fontsize = FS_TITLE))

  # the two colour bars: R* between the blocks, Change under block 2
  draw_colourbar(BLK1_X0, CB_Y[1], "R*", c(0, RSTAR_MAX), 0:3, rstar_fill)
  draw_colourbar(BLK1_X0, CB_Y[2], "Change (\u00b0)", c(0, 180), c(0, 90, 180),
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
    grid.text(ROW_LABEL[[fam]], mm(M_LEFT), mm(y0 + ROW_H + 1.5),
              just = c("left", "bottom"), gp = gpar(fontsize = FS_TITLE))
    draw_trend(TREND_X, y0, fam, TARGET[[fam]], x_title = i == length(FAMILIES))
  }
  draw_b()
  popViewport()
}

save_figure(draw_figure, "fig_gradients.png", width = FIG_W, height = FIG_H, units = "mm")
