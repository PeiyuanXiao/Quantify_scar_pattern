# fig_sandinggai.R -- Figure 4: CPI and PRA of the Sandinggai cores classified as
# centripetal (fig-sandinggai of the manuscript).
#
#   Double column, with the shared theme and helpers of R/palette.R. The cores classified as centripetal by
#   Li et al. (2022) (unifacial and bifacial centripetal); no groups are compared.
#   Left column, one point per core (COL_SDG, shape 16, opacity 0.8):
#     a  CPI mean against CPI GMD,
#     b  PRA mean against PRA GMD,
#     each core value computed from its scars (GMD = gini_md()).
#   Right column, c: four of the cores, one row each, for display (not marked in
#   a and b). In each row: a photograph of the core (MODEL_FILE, supplied by the
#   authors; an empty frame until then) in a box as large as the plan view with
#   its strip; the PRA colour strip (0 deg at the foot, 90 deg at the top, the
#   ramp of the arrows), labelled in every row; the plan view (R/plan_views.R
#   assets, viewed from the face with more scars); at the right, the mean and GMD
#   of CPI and of PRA, each name on a line above its two values.
#   The frames of a and b are square and flush with the rows of c: the top of a
#   with the top of the first row; the rows of c are spread so that the foot of
#   the last row is level with the foot of the axis title of b.
#   The width of the figure follows from these (wider than the 190 mm of the
#   other figures).
#   Axes of a and b: the range of the core values, 6% of it added on x and 9% on y.
#
# Input : results/scar_angles/sdg_cpi_pra_per_scar.csv; the core values are
#         checked against results/angle_summary/cpi_pra_descriptive.csv (block
#         SDG); figures/figure_assets/cpi_specimens.csv and cpi_<specimen>.png
#         (the plan views, drawn by analysis/scripts/fig_cpi_specimens.py);
#         figures/figure_assets/model_<specimen>.png if present (photographs)
# Output: figures/fig_sandinggai.png (600 dpi);
#         results/fig_sandinggai/fig_sandinggai_values.csv (the core values drawn,
#         with the row of c of each core shown there)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

FIGURE <- "fig_sandinggai"                                         # rows of cpi_specimens.csv
TYPES  <- c("Unifacial_centripetal", "Bifacial_centripetal")      # cores classified as centripetal
N_CORES <- 13L
MEAS   <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
AX_TITLE <- c(CPI_mean = "CPI mean (°)", CPI_GMD = "CPI GMD (°)",
              PRA_mean = "PRA mean (°)", PRA_GMD = "PRA GMD (°)")
PANELS <- list(a = c(x = "CPI_mean", y = "CPI_GMD"), b = c(x = "PRA_mean", y = "PRA_GMD"))
MODEL_FILE <- function(specimen) here::here("figures", "figure_assets", paste0("model_", specimen, ".png"))
TOL <- 1e-9

# ---- style: R/palette.R (make_theme_fig, row_letter) as every figure ---------------
FONT     <- "Arial"
FS_SMALL <- 6.5           # labels of the strips
FS_VAL   <- 9             # CPI and PRA values of c
VAL_STEP <- 4.0           # name line to value line, mm
VAL_SEP  <- 5.5           # CPI value line to the PRA name line, mm
PT_CORE <- 1.8; A_CORE <- 0.8
X_PAD <- 0.06; Y_PAD <- 0.09               # shares of the range of the core values
COL_MODEL <- "grey70"                      # frame of an empty photograph box

# ---- geometry, mm ------------------------------------------------------------------
TITLE_H <- 5              # line of a panel letter
GAP_LC  <- 4              # left column (a, b) to c
MARGIN_R <- 1.5           # after the longest value
GAP_MP  <- 6              # photograph box to the PRA strip (room for the strip labels)
STRIP_W <- 2.0            # PRA strip
GAP_SP  <- 1.5            # strip to the plan view
GAP_PV  <- 5              # plan view to the values
ROW_GAP_MIN <- 4          # gap between rows of c used to size a and b; the rows are then spread

# ---- helpers (shared definitions in R/palette.R and R/plan_views.R) ---------------
theme_fig <- make_theme_fig()
rel <- function(...) here::here("results", ...)
mm <- function(x) unit(x, "mm")

# ---- data ----------------------------------------------------------------------
scar <- utils::read.csv(rel("scar_angles", "sdg_cpi_pra_per_scar.csv"))
stopifnot(all(scar$block == "SDG"), all(scar$core_type %in% TYPES), !anyNA(scar[c("CPI", "PRA")]),
          !anyDuplicated(scar[c("ID", "scar")]))
desc <- utils::read.csv(rel("angle_summary", "cpi_pra_descriptive.csv"))
desc <- desc[desc$assemblage == "SDG", ]
stopifnot(!anyDuplicated(desc$ID), setequal(desc$ID, scar$ID), all(desc$type %in% TYPES))

core <- do.call(rbind, lapply(split(scar, scar$ID), function(x) data.frame(
  ID = x$ID[1], type = x$core_type[1], n_scar = nrow(x), n_cpi = nrow(x),
  CPI_mean = mean(x$CPI), CPI_GMD = gini_md(x$CPI),
  PRA_mean = mean(x$PRA), PRA_GMD = gini_md(x$PRA))))
chk <- desc[match(core$ID, desc$ID), ]
d_chk <- abs(unname(as.matrix(chk[MEAS])) - unname(as.matrix(core[MEAS])))
stopifnot(nrow(core) == N_CORES, !anyNA(chk$ID), all(chk$type == core$type),
          all(chk$n_scar == core$n_scar), all(chk$n_cpi == core$n_cpi), !anyNA(d_chk), max(d_chk) < TOL)
cat(sprintf("\nCore values (CPI/PRA mean and GMD) of %d cores equal cpi_pra_descriptive.csv: max |difference| %.2e deg\n",
            nrow(core), max(d_chk)))

views <- read_plan_views(FIGURE, core)
core$row_c <- match(core$ID, views$ID)                             # NA: not shown in c
views <- cbind(views[c("order", "ID", "specimen", "file", "width_mm", "height_mm", "dpi", "mm_per_mm", "img")],
               core[match(views$ID, core$ID), c("type", "n_scar", MEAS)])
stopifnot(length(unique(views$width_mm)) == 1, length(unique(views$height_mm)) == 1)
cat("\nCores of c\n")
print(views[c("order", "specimen", "type", "n_scar", MEAS)], row.names = FALSE, digits = 4)

core <- core[order(core$type, core$ID), ]
save_result(core[c("ID", "type", "n_scar", "row_c", MEAS)], "fig_sandinggai_values.csv", "fig_sandinggai")

# ---- a and b -------------------------------------------------------------------------
pad_range <- function(v, s) { r <- range(v); r + c(-1, 1) * s * diff(r) }
LIM <- c(lapply(stats::setNames(MEAS[c(1, 3)], MEAS[c(1, 3)]), function(m) pad_range(core[[m]], X_PAD)),
         lapply(stats::setNames(MEAS[c(2, 4)], MEAS[c(2, 4)]), function(m) pad_range(core[[m]], Y_PAD)))
brk <- scales::breaks_pretty(n = 5)

scatter_panel <- function(xm, ym) {
  ggplot(core, aes(.data[[xm]], .data[[ym]])) +
    geom_point(shape = 16, size = size16(PT_CORE), colour = COL_SDG, stroke = 0, alpha = A_CORE) +
    scale_x_continuous(limits = LIM[[xm]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    scale_y_continuous(limits = LIM[[ym]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    labs(x = AX_TITLE[[xm]], y = AX_TITLE[[ym]]) +
    theme_fig
}
build_left <- function(W, H) {
  wrap_plots(list(row_letter("a"), scatter_panel(PANELS$a[["x"]], PANELS$a[["y"]]),
                  row_letter("b"), scatter_panel(PANELS$b[["x"]], PANELS$b[["y"]])),
             ncol = 1, widths = unit(W, "mm"), heights = unit(c(TITLE_H, H, TITLE_H, H), "mm"))
}
# heights (mm) of the rows of an assembled left column, measured with ragg; attribute
# "xlab_b": the row of the lowest x-axis title (that of b)
row_heights <- function(fig) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = 300, height = 300, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- patchworkGrob(fig)
  structure(convertHeight(g$heights, "mm", valueOnly = TRUE),
            xlab_b = max(g$layout$t[grepl("^xlab-b", g$layout$name)]))
}

# ---- c: sizes --------------------------------------------------------------------------
PLAN_W <- views$width_mm[1]; PLAN_H <- views$height_mm[1]
MODEL_W <- STRIP_W + GAP_SP + PLAN_W       # photograph box: as large as the plan view with its strip
MODEL_H <- PLAN_H
n_spec  <- nrow(views)
SPAN_C  <- n_spec * PLAN_H + (n_spec - 1) * ROW_GAP_MIN      # rows of c, top of the first to foot of the last

# ---- a and b: square frames flush with the rows of c --------------------------------
# the column holds: letter, frame a, axis of a, letter, frame b, axis of b; the frames
# span SPAN_C from the top of a to the foot of b, so H = (SPAN_C - middle) / 2, and W = H
H0 <- 55
rh <- row_heights(build_left(H0, H0))
ia <- which(abs(rh - H0) < 1e-6)                                  # the two frame rows
stopifnot(length(ia) == 2)
middle <- sum(rh[(ia[1] + 1):(ia[2] - 1)])                       # axis of a and letter of b
H <- (SPAN_C - middle) / 2; W <- H
left <- build_left(W, H)
rh <- row_heights(left)
ia <- which(abs(rh - H) < 1e-6); stopifnot(length(ia) == 2)
TOP_OFF <- sum(rh[seq_len(ia[1] - 1)])                           # figure top to the top of frame a
LEFT_H  <- sum(rh)
LEFT_W  <- fig_size(left, 300)[["w"]]
stopifnot(abs(sum(rh[ia[1]:ia[2]]) - SPAN_C) < 1e-6)
FIG_H <- LEFT_H
Y_C_TOP <- FIG_H - TOP_OFF                                      # top of the first row of c
Y_C_FOOT <- sum(rh[(attr(rh, "xlab_b") + 1):length(rh)])         # foot of the axis title of b
ROW_GAP <- (Y_C_TOP - Y_C_FOOT - n_spec * PLAN_H) / (n_spec - 1)
stopifnot(ROW_GAP >= ROW_GAP_MIN)

# ---- c: positions, and the width of the figure ---------------------------------------
RX0     <- LEFT_W + GAP_LC
X_MODEL <- RX0
X_STRIP <- X_MODEL + MODEL_W + GAP_MP
X_PLAN  <- X_STRIP + STRIP_W + GAP_SP
X_VAL   <- X_PLAN + PLAN_W + GAP_PV
val_line <- function(m, g) sprintf("Mean = %.0f\u00b0; GMD = %.0f\u00b0", m, g)
VAL_TXT <- c("CPI:", "PRA:", val_line(views$CPI_mean, views$CPI_GMD), val_line(views$PRA_mean, views$PRA_GMD))
VAL_W <- local({
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = 100, height = 20, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  max(vapply(VAL_TXT, function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = FONT,
    fontsize = FS_VAL))), "mm", valueOnly = TRUE), 1))
})
FIG_W <- X_VAL + VAL_W + MARGIN_R
cat(sprintf("\nFigure %.1f x %.1f mm; frames of a and b %.1f x %.1f mm; c: plan views %.0f x %.0f mm, photograph boxes %.1f x %.1f mm, rows %.1f mm apart; values %.1f mm wide\n",
            FIG_W, FIG_H, W, H, PLAN_W, PLAN_H, MODEL_W, MODEL_H, ROW_GAP, VAL_W))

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
  gp_v <- gpar(fontfamily = FONT, fontsize = FS_VAL)
  grid.text("c", mm(RX0 - 3), mm(Y_C_TOP + 1), just = c("left", "bottom"),
            gp = gpar(fontfamily = FONT, fontsize = 10, fontface = "bold"))
  for (k in seq_len(n_spec)) {
    yt <- Y_C_TOP - (k - 1) * (PLAN_H + ROW_GAP)             # top of the row
    y0 <- yt - PLAN_H                                        # foot of the row
    f <- MODEL_FILE(views$specimen[k])
    if (file.exists(f)) {
      img <- png::readPNG(f)
      asp <- ncol(img) / nrow(img)
      w <- min(MODEL_W, MODEL_H * asp); h <- w / asp
      grid.raster(img, mm(X_MODEL + MODEL_W / 2), mm(yt - MODEL_H / 2), width = mm(w), height = mm(h))
    } else {
      grid.rect(mm(X_MODEL), mm(yt), mm(MODEL_W), mm(MODEL_H), just = c("left", "top"),
                gp = gpar(fill = NA, col = COL_MODEL, lwd = 0.5 / 0.75, lty = "22"))
      grid.text("Photograph", mm(X_MODEL + MODEL_W / 2), mm(yt - MODEL_H / 2),
                gp = gpar(fontfamily = FONT, fontsize = FS_SMALL, col = COL_MODEL))
    }
    strip_pra(X_STRIP, y0)
    grid.raster(views$img[[k]], mm(X_PLAN), mm(yt), width = mm(PLAN_W), height = mm(PLAN_H),
                just = c("left", "top"), interpolate = TRUE)
    # four lines centred on the row: CPI:, its values, PRA:, its values
    span <- 2 * VAL_STEP + VAL_SEP
    yv <- yt - PLAN_H / 2 + span / 2 - c(0, VAL_STEP, VAL_STEP + VAL_SEP, span)
    lab <- c("CPI:", val_line(views$CPI_mean[k], views$CPI_GMD[k]),
             "PRA:", val_line(views$PRA_mean[k], views$PRA_GMD[k]))
    for (j in 1:4) grid.text(lab[j], mm(X_VAL), mm(yv[j]), just = c("left", "centre"), gp = gp_v)
  }
}

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, y = 0, width = mm(FIG_W), height = mm(FIG_H), just = c("left", "bottom")))
  pushViewport(viewport(x = 0, y = mm(FIG_H), width = mm(LEFT_W), height = mm(LEFT_H), just = c("left", "top")))
  grid.draw(patchworkGrob(left))
  popViewport()
  draw_c()
  popViewport()
}
save_figure(draw_figure, "fig_sandinggai.png", width = FIG_W, height = FIG_H, units = "mm")
