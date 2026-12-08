# plan_views.R -- the specimen row and key shared by Figs 3 and 4
# (analysis/scripts/fig_angles.R and fig_sandinggai.R). Functions only.
#
# The plan views themselves are schematic assets drawn by
# analysis/scripts/fig_cpi_specimens.py into figures/figure_assets/cpi_<specimen>.png
# (transparent, at print size and 600 dpi, no text), listed in
# figures/figure_assets/cpi_specimens.csv with the print scale of each. Titles,
# 2 cm scale bars and the PRA key are drawn here, in the type of every figure.

PLAN_ASSETS_CSV <- function() here::here("figures", "figure_assets", "cpi_specimens.csv")

# The plan views of one figure, in their order, checked against the core values
# (n, mean CPI and mean PRA of cpi_pra_descriptive.csv). `core` needs ID, n_cpi,
# CPI_mean and PRA_mean. Returns the rows of cpi_specimens.csv with the images.
read_plan_views <- function(figure, core, tol = 1e-6) {
  a <- utils::read.csv(PLAN_ASSETS_CSV())
  a <- a[a$figure == figure, ]
  a <- a[order(a$order), ]
  stopifnot(nrow(a) > 0, identical(a$order, seq_len(nrow(a))), all(a$ID %in% core$ID))
  k <- match(a$ID, core$ID)
  stopifnot(all(a$n_cpi == core$n_cpi[k]),
            max(abs(a$CPI_mean - core$CPI_mean[k])) < tol,
            max(abs(a$PRA_mean - core$PRA_mean[k])) < tol)
  a$img <- lapply(a$file, function(f) png::readPNG(here::here("figures", "figure_assets", f)))
  px <- t(vapply(a$img, function(m) c(ncol(m), nrow(m)), numeric(2)))
  # drawn at print size: the pixels must be those of width_mm x height_mm at dpi
  stopifnot(all(abs(px[, 1] - a$width_mm * a$dpi / 25.4) < 1),
            all(abs(px[, 2] - a$height_mm * a$dpi / 25.4) < 1))
  a
}

# One row of plan views, drawn on the open device in mm from its bottom-left
# corner. Column k starts at x0[k]; the row hangs from y_top. Each view: a bold
# title (number and specimen, in col[k]), two lines of detail, the image at its
# print size, and a 2 cm scale bar under its right edge. Returns the y of the
# bottom of the row.
draw_plan_views <- function(views, x0, y_top, title, detail, col = "black",
                            font = "Arial", fs_title = 7.5, fs_text = 6.5,
                            line_title = 3.4, line_text = 2.8, gap_img = 1.0,
                            sb_gap = 2.2, sb_lw = 1.0, sb_label = "2 cm") {
  col <- rep_len(col, nrow(views))
  mm <- function(x) grid::unit(x, "mm")
  y_img_top <- y_top - line_title - length(detail[[1]]) * line_text - gap_img
  for (k in seq_len(nrow(views))) {
    w <- views$width_mm[k]; h <- views$height_mm[k]
    grid::grid.text(title[k], mm(x0[k]), mm(y_top), just = c("left", "top"),
                    gp = grid::gpar(fontfamily = font, fontsize = fs_title, fontface = "bold",
                                    col = col[k]))
    for (j in seq_along(detail[[k]]))
      grid::grid.text(detail[[k]][j], mm(x0[k]), mm(y_top - line_title - (j - 1) * line_text),
                      just = c("left", "top"), gp = grid::gpar(fontfamily = font, fontsize = fs_text))
    grid::grid.raster(views$img[[k]], mm(x0[k]), mm(y_img_top), width = mm(w), height = mm(h),
                      just = c("left", "top"), interpolate = TRUE)
    # 2 cm of the core at the print scale of this view
    L <- 20 * views$mm_per_mm[k]
    x1 <- x0[k] + w - 1
    yb <- y_img_top - h - sb_gap
    grid::grid.segments(mm(x1 - L), mm(yb), mm(x1), mm(yb),
                        gp = grid::gpar(col = "black", lwd = sb_lw / 0.75, lineend = "butt"))
    grid::grid.text(sb_label, mm(x1 - L - 1), mm(yb), just = c("right", "centre"),
                    gp = grid::gpar(fontfamily = font, fontsize = fs_text))
  }
  y_img_top - max(views$height_mm) - sb_gap - 1.5
}

# The key under the plan views: the PRA colour bar (left, from x_bar, bar_w wide)
# and the line key of the plan views (from x_lines), hanging from y_top. Returns
# the y of its bottom.
draw_plan_key <- function(y_top, x_bar, x_lines, bar_w = 42, bar_h = 2.6,
                          ramp = RAMP_PRA, font = "Arial", fs_title = 7.5, fs_text = 6.5,
                          col_line = COL_DARK) {
  mm <- function(x) grid::unit(x, "mm")
  gp_txt <- grid::gpar(fontfamily = font, fontsize = fs_text)
  # colour bar: 0-90 deg, the ramp of the plan views (linear in RGB, as matplotlib)
  grid::grid.text("Scar PRA (°)", mm(x_bar), mm(y_top), just = c("left", "top"),
                  gp = grid::gpar(fontfamily = font, fontsize = fs_title))
  yb <- y_top - 3.6 - bar_h
  grid::grid.raster(matrix(grDevices::colorRampPalette(ramp)(256), nrow = 1),
                    mm(x_bar), mm(yb), width = mm(bar_w), height = mm(bar_h),
                    just = c("left", "bottom"), interpolate = TRUE)
  grid::grid.rect(mm(x_bar), mm(yb), mm(bar_w), mm(bar_h), just = c("left", "bottom"),
                  gp = grid::gpar(fill = NA, col = "#BDBDBD", lwd = 0.4 / 0.75))
  for (v in c(0, 45, 90)) {
    xv <- x_bar + bar_w * v / 90
    grid::grid.segments(mm(xv), mm(yb), mm(xv), mm(yb - 0.6),
                        gp = grid::gpar(col = "black", lwd = 0.4 / 0.75))
    grid::grid.text(v, mm(xv), mm(yb - 1.0), just = c("centre", "top"), gp = gp_txt)
  }
  # line key: the two sides of the plane of intersection and the centre
  step <- 3.0
  y1 <- y_top - 1.4
  lab <- c("Scar on one side of the plane", "Scar on the other side", "Centre of the outline")
  grid::grid.segments(mm(x_lines), mm(y1), mm(x_lines + 6), mm(y1),
                      gp = grid::gpar(col = col_line, lwd = 1.1 / 0.75, lineend = "butt"))
  grid::grid.segments(mm(x_lines), mm(y1 - step), mm(x_lines + 6), mm(y1 - step),
                      gp = grid::gpar(col = col_line, lwd = 0.8 / 0.75, lty = "32", lineend = "butt"))
  grid::grid.points(mm(x_lines + 3), mm(y1 - 2 * step), pch = 16, size = mm(1.2 / 0.75),
                    gp = grid::gpar(col = "black"))
  for (j in 1:3)
    grid::grid.text(lab[j], mm(x_lines + 8), mm(y1 - (j - 1) * step), just = c("left", "centre"),
                    gp = gp_txt)
  min(yb - 1.0 - 2.6, y1 - 2 * step - 1.5)
}

# A key of point symbols in one line, drawn on the open device in mm from x0 at
# height y (the centre line): symbols pch (ggplot2 shape numbers 15-18),
# diameters d (mm; size d / 0.75, as size16() of R/palette.R) and colours col, each followed by its label.
draw_point_key <- function(x0, y, labels, col, pch = 16, d = 1.8, alpha = 1,
                           font = "Arial", fs = 7.5, gap_sym = 1.6, gap_item = 5) {
  mm <- function(x) grid::unit(x, "mm")
  n <- length(labels)
  pch <- rep_len(pch, n); d <- rep_len(d, n); col <- rep_len(col, n)
  gp_txt <- grid::gpar(fontfamily = font, fontsize = fs)
  x <- x0
  for (k in seq_len(n)) {
    grid::grid.points(mm(x + d[k] / 2), mm(y), pch = pch[k], size = mm(d[k] / 0.75),
                      gp = grid::gpar(col = grDevices::adjustcolor(col[k], alpha.f = alpha),
                                      fill = grDevices::adjustcolor(col[k], alpha.f = alpha)))
    xt <- x + d[k] + gap_sym
    grid::grid.text(labels[k], mm(xt), mm(y), just = c("left", "centre"), gp = gp_txt)
    w <- grid::convertWidth(grid::grobWidth(grid::textGrob(labels[k], gp = gp_txt)), "mm",
                            valueOnly = TRUE)
    x <- xt + w + gap_item
  }
  invisible(x)
}
