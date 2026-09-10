# R/outline/_outline_plot.R -- drawing primitives for the outline figures.
#
# Not a runnable step (hence the underscore): sourced by the numbered scripts
# beside it, which is the one place this project departs from "every script
# stands alone". The alternative was the same 150 lines of 3D projection in two
# files.
#
# WHY BASE GRAPHICS AND A HAND-ROLLED PROJECTION. These panels need a camera
# defined relative to each specimen's OWN fitted plane, and they need painter
# ordering so the outline passes through that plane instead of floating over
# it. Neither is available from a 3D package that owns its own camera, and an
# orthographic projection is six lines.
#
# WHY THE CAMERA IS PER-SPECIMEN. Every core sits in its own pose, so one fixed
# world viewpoint shows some outlines face-on and others edge-on -- EXP18 came
# out as a line. The camera is therefore built from the outline's own plane and
# tilted TILT_DEFAULT off its normal, which makes the panels comparable.

suppressPackageStartupMessages(library(here))

OUTLINE_BLUE  <- "#1f4e79"
OUTLINE_RED   <- "#b03a2e"
OUTLINE_GREEN <- "#1a7f37"
OUTLINE_PLANE <- "#7f9db9"
OUTLINE_INK   <- "#22262b"

# 40-55 degrees is the usable band: below it a flat specimen shows no relief at
# all, above it the loop is squashed and the removals overplot. EXP12 is the
# flat case that sets the lower bound (out-of-plane RMS 1.6 on a 59 diagonal).
TILT_DEFAULT <- 45

o_alpha <- function(col, a) adjustcolor(col, alpha.f = a)
o_cross <- function(a, b) c(a[2] * b[3] - a[3] * b[2],
                            a[3] * b[1] - a[1] * b[3],
                            a[1] * b[2] - a[2] * b[1])
o_unit <- function(v) v / sqrt(sum(v^2))

#' Camera basis: rows are screen-right, screen-up, view direction.
#'
#' `tilt` degrees off the outline normal, `spin` rotates the tilt direction
#' within the plane. Depends on fit_plane() returning a right-handed basis --
#' it does, and if it ever stopped the normal would point away from the camera.
outline_view <- function(ob, tilt = TILT_DEFAULT, spin = 0) {
  e1 <- ob$plane$basis[1, ]
  e2 <- ob$plane$basis[2, ]
  a <- spin * pi / 180
  t <- tilt * pi / 180
  ax <- cos(a) * e1 + sin(a) * e2
  r  <- -sin(a) * e1 + cos(a) * e2
  d  <- cos(t) * ob$normal + sin(t) * ax
  rbind(r, o_cross(d, r), d)
}
o_pr <- function(X, V) X %*% t(V)

#' Signed height of points above the fitted plane.
o_height <- function(X, ob) as.vector(sweep(X, 2, ob$centroid_area) %*% ob$normal)

#' Largest in-plane radius of the loop, the natural scale for a specimen.
o_radius <- function(ob, loop)
  max(sqrt(rowSums((sweep(loop, 2, ob$centroid_area) %*%
                    t(ob$plane$basis[1:2, , drop = FALSE]))^2)))

#' The plane patch: the outline's own silhouette, expanded.
o_patch <- function(ob, loop, expand = 1.10) {
  e1 <- ob$plane$basis[1, ]; e2 <- ob$plane$basis[2, ]
  s <- resample_arclength(loop, 160L, closed = TRUE)
  q <- sweep(s, 2, ob$centroid_area) %*% cbind(e1, e2) * expand
  sweep(outer(q[, 1], e1) + outer(q[, 2], e2), 2, ob$centroid_area, "+")
}

# Draw only the runs of a polyline that lie on one side of the plane, so the
# loop can be drawn in two passes around the plane patch.
o_split_line <- function(P, h, V, col, lwd, side, lty = 1) {
  runs <- which(if (side == "below") h < 0 else h >= 0)
  if (!length(runs)) return(invisible())
  brk <- c(0, which(diff(runs) != 1), length(runs))
  p <- o_pr(P, V)
  for (i in seq_len(length(brk) - 1)) {
    idx <- runs[(brk[i] + 1):brk[i + 1]]
    if (length(idx) < 2) next
    lines(p[idx, 1], p[idx, 2], col = col, lwd = lwd, lty = lty, lend = 1)
  }
}

#' A scale bar in the specimen's own units, placed in figure coordinates.
o_scalebar <- function(ob, V, xr, yr, loop, where = "bottomleft") {
  len <- signif(o_radius(ob, loop) / 2.5, 1)
  q <- o_pr(rbind(ob$centroid_area, ob$centroid_area + ob$plane$basis[1, ] * len), V)
  w <- sqrt(sum((q[2, ] - q[1, ])^2))
  x0 <- if (grepl("left", where)) xr[1] + 0.04 * diff(xr) else xr[2] - 0.04 * diff(xr) - w
  y0 <- yr[1] + 0.05 * diff(yr)
  segments(x0, y0, x0 + w, y0, lwd = 2.6, col = OUTLINE_INK, lend = 1)
  text(x0 + w / 2, y0, sprintf("%g model units", len), pos = 3, cex = 0.62,
       col = OUTLINE_INK, offset = 0.25)
}

#' One 3D panel: outline, removals, and optionally the fitted plane.
#'
#' `plane = FALSE` gives the plain survey view; `plane = TRUE` adds the fitted
#' plane, its area centroid, the normal, the outline's footprint on the plane
#' and drop lines from each start. On a near-planar core the footprint is what
#' actually conveys the relief: the gap between it and the solid loop IS the
#' out-of-plane offset.
outline_panel3d <- function(ob, loop, S, E, tilt = TILT_DEFAULT, spin = 0,
                            plane = TRUE, drops = plane, footprint = plane,
                            normal = plane, scale = TRUE, title = NULL,
                            sub = NULL, cex_pt = 0.6, fade = 0.25) {
  V <- outline_view(ob, tilt, spin)
  c0 <- ob$centroid_area
  hl <- o_height(loop, ob); hs <- o_height(S, ob); he <- o_height(E, ob)
  hmid <- (hs + he) / 2
  foot <- loop - outer(hl, ob$normal)
  patch <- if (plane) o_patch(ob, loop) else NULL

  allX <- rbind(loop, S, E, if (plane) foot, patch)
  pa <- o_pr(allX, V)
  xr <- range(pa[, 1]); yr <- range(pa[, 2])
  pad <- 0.06 * max(diff(xr), diff(yr))
  xr <- xr + c(-pad, pad); yr <- yr + c(-pad, pad)
  plot(NA, xlim = xr, ylim = yr, asp = 1, axes = FALSE, xlab = "", ylab = "")

  if (plane) {
    o_split_line(loop, hl, V, o_alpha(OUTLINE_BLUE, fade), 2.1, "below")
    bel <- which(hmid < 0)
    if (length(bel)) {
      ps <- o_pr(S[bel, , drop = FALSE], V); pe <- o_pr(E[bel, , drop = FALSE], V)
      segments(ps[, 1], ps[, 2], pe[, 1], pe[, 2],
               col = o_alpha(OUTLINE_RED, fade), lwd = 1.2)
    }
    q <- o_pr(patch, V)
    polygon(q[, 1], q[, 2], col = o_alpha(OUTLINE_PLANE, 0.11),
            border = o_alpha(OUTLINE_PLANE, 0.55), lwd = 0.9)
    if (footprint) {
      q <- o_pr(foot, V)
      lines(q[, 1], q[, 2], col = o_alpha(OUTLINE_INK, 0.38), lwd = 0.9, lty = 2)
    }
    if (drops) {
      a <- o_pr(S, V); b <- o_pr(S - outer(hs, ob$normal), V)
      segments(a[, 1], a[, 2], b[, 1], b[, 2],
               col = o_alpha(OUTLINE_INK, 0.35), lwd = 0.7)
    }
    o_split_line(loop, hl, V, OUTLINE_BLUE, 2.1, "above")
    abv <- which(hmid >= 0)
    if (length(abv)) {
      ps <- o_pr(S[abv, , drop = FALSE], V); pe <- o_pr(E[abv, , drop = FALSE], V)
      segments(ps[, 1], ps[, 2], pe[, 1], pe[, 2], col = OUTLINE_RED, lwd = 1.3)
    }
  } else {
    q <- o_pr(loop, V)
    lines(q[, 1], q[, 2], col = OUTLINE_BLUE, lwd = 1.8)
    ps <- o_pr(S, V); pe <- o_pr(E, V)
    segments(ps[, 1], ps[, 2], pe[, 1], pe[, 2], col = OUTLINE_RED, lwd = 1.0)
  }
  ps <- o_pr(S, V)
  points(ps[, 1], ps[, 2], pch = 16, cex = cex_pt, col = OUTLINE_RED)

  if (normal) {
    q <- o_pr(rbind(c0, c0 + ob$normal * o_radius(ob, loop) * 0.5), V)
    arrows(q[1, 1], q[1, 2], q[2, 1], q[2, 2], length = 0.075, angle = 20,
           col = OUTLINE_INK, lwd = 1.8)
    text(q[2, 1], q[2, 2], expression(hat(n)), pos = 4, cex = 0.9,
         col = OUTLINE_INK, offset = 0.25)
  }
  if (plane) {
    pc <- o_pr(matrix(c0, 1), V)
    points(pc[1, 1], pc[1, 2], pch = 21, bg = "white", col = OUTLINE_INK,
           cex = 1.4, lwd = 1.8)
    points(pc[1, 1], pc[1, 2], pch = 3, col = OUTLINE_INK, cex = 0.85, lwd = 1.5)
  }
  if (scale) o_scalebar(ob, V, xr, yr, loop)
  if (!is.null(title)) mtext(title, side = 3, line = 0.5, cex = 0.62, font = 2,
                             col = OUTLINE_INK)
  if (!is.null(sub)) mtext(sub, side = 3, line = -0.3, cex = 0.52, col = "grey30")
  invisible(list(V = V, xr = xr, yr = yr))
}

#' The same specimen seen straight down the outline normal.
outline_panel_flat <- function(ob, loop, S, E, pad = 1.06, title = NULL,
                               fade_all = FALSE) {
  B <- ob$plane$basis[1:2, , drop = FALSE]
  p2 <- function(M) sweep(M, 2, ob$centroid_area) %*% t(B)
  L <- p2(loop); s <- p2(S); e <- p2(E)
  rad <- max(abs(rbind(L, s, e))) * pad
  plot(NA, xlim = c(-rad, rad), ylim = c(-rad, rad), asp = 1, axes = FALSE,
       xlab = "", ylab = "")
  polygon(L[, 1], L[, 2], col = o_alpha(OUTLINE_PLANE, 0.10),
          border = OUTLINE_BLUE, lwd = 2.1)
  col <- if (fade_all) o_alpha(OUTLINE_RED, 0.32) else OUTLINE_RED
  arrows(s[, 1], s[, 2], e[, 1], e[, 2], length = 0.05, angle = 18,
         col = col, lwd = if (fade_all) 1.0 else 1.2)
  points(s[, 1], s[, 2], pch = 16, cex = if (fade_all) 0.5 else 0.6, col = col)
  points(0, 0, pch = 21, bg = "white", col = OUTLINE_INK, cex = 1.4, lwd = 1.8)
  points(0, 0, pch = 3, col = OUTLINE_INK, cex = 0.85, lwd = 1.5)
  if (!is.null(title)) mtext(title, side = 3, line = 0.3, cex = 0.6,
                             col = OUTLINE_INK)
  invisible(list(p2 = p2, rad = rad))
}

#' Open a PNG under figures/outline/ and report the path, mirroring
#' save_figure()'s contract for the base-graphics figures here.
outline_png <- function(name, width, height, dpi = 200) {
  p <- file.path(figures_dir("outline"), name)
  png(p, width = width, height = height, units = "in", res = dpi)
  invisible(p)
}
outline_png_close <- function(p) {
  dev.off()
  cat(sprintf("  wrote %s\n", fs_rel(p)))
  invisible(p)
}
