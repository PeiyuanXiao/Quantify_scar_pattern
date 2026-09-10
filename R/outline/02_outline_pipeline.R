# R/outline/02_outline_pipeline.R
# -----------------------------------------------------------------------------
# The methods figure: how CPI and PRA are built once the peripheral outline
# supplies the centre and the ring plane. Three panels for one specimen --
#
#   (a) the outline, its fitted plane, the enclosed-area centroid c, normal n
#   (b) one removal decomposed; PRA is the angle it makes with the plane
#   (c) the same seen down n; CPI is the in-plane angle from r to v
#
# WHICH REMOVAL PANEL (b) SHOWS. The one closest to the specimen's own median
# CPI and median PRA, not the longest. On EXP12 the longest removal climbs 16
# units out of a plane the whole core sits within 1.6 of, so its decomposition
# reads as a special case; the figure should explain the typical one.
#
# WHICH SPECIMENS. `PIPELINE_IDS` below. They should be cores that are in frame
# AS EXPORTED -- a repaired specimen would need the pose-repair story told in
# the caption before the figure could be read.
#
# Input : data/raw/outlines/<ID>.igs, data/raw/Scar_orientation_data.xlsx
# Output: figures/outline/pipeline_<ID>.png, one per specimen
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "outline", "_outline_plot.R"))

PIPELINE_IDS <- c("EXP07_Levallois preferential", "EXP12_Discoid")

# an arc between two unit directions, swept from `origin` in 3D
o_arc3 <- function(origin, a, b, rad, V, col, npt = 60, lwd = 1.5) {
  ang <- acos(max(min(sum(a * b), 1), -1))
  ax <- o_unit(b - sum(b * a) * a)
  t <- seq(0, ang, length.out = npt)
  P <- t(vapply(t, function(tt) origin + rad * (cos(tt) * a + sin(tt) * ax),
                numeric(3)))
  q <- o_pr(P, V)
  lines(q[, 1], q[, 2], col = col, lwd = lwd)
  q[round(npt / 2), ]
}

pipeline_figure <- function(id, tilt = TILT_DEFAULT, raw = read_scar_orientation()) {
  loop <- read_outline(outline_path(id))
  ob <- outline_basis(outline_path(id), 64L)
  g <- raw[raw$ID == id, , drop = FALSE]
  S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  E <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
  storage.mode(S) <- "double"; storage.mode(E) <- "double"
  c0 <- ob$centroid_area
  n <- ob$normal

  allv <- (E - S) / sqrt(rowSums((E - S)^2))
  allr <- sweep(S, 2, c0)
  allr <- allr / sqrt(rowSums(allr^2))
  all_pra <- asin(pmin(pmax(abs(as.vector(allv %*% n)), 0), 1)) * 180 / pi
  all_cpi <- acos(pmin(pmax(rowSums(project_to_plane(allv, n) *
                                    project_to_plane(allr, n)), -1), 1)) * 180 / pi
  k <- which.min(abs(all_pra - median(all_pra)) / mad(all_pra) +
                 abs(all_cpi - median(all_cpi)) / mad(all_cpi))

  s <- S[k, ]; e <- E[k, ]
  L <- sqrt(sum((e - s)^2))
  v <- o_unit(e - s)
  r <- o_unit(s - c0)
  vp <- o_unit(v - sum(v * n) * n)
  rp <- o_unit(r - sum(r * n) * n)
  PRA_k <- asin(min(abs(sum(v * n)), 1)) * 180 / pi
  CPI_k <- acos(max(min(sum(vp * rp), 1), -1)) * 180 / pi

  p <- outline_png(sprintf("pipeline_%s.png", sub("_.*$", "", id)),
                   width = 13.4, height = 4.9)
  on.exit(outline_png_close(p))
  par(mfrow = c(1, 3), mar = c(0.6, 0.6, 3.0, 0.6), oma = c(0, 0, 2.4, 0))

  # (a) what the outline gives you
  outline_panel3d(ob, loop, S, E, tilt = tilt,
                  title = "(a) outline -> fitted plane, area centroid c, normal n")
  legend("topleft", c("outline, above the plane", "outline, below it",
                      "its footprint on the plane"),
         col = c(OUTLINE_BLUE, o_alpha(OUTLINE_BLUE, 0.25),
                 o_alpha(OUTLINE_INK, 0.38)),
         lty = c(1, 1, 2), lwd = c(2.1, 2.1, 0.9), bty = "n", cex = 0.68)

  # (b) one removal decomposed
  info <- outline_panel3d(ob, loop, S, E, tilt = tilt, fade = 0.13,
                          cex_pt = 0.45, normal = FALSE, scale = FALSE,
                          title = sprintf("(b) a typical removal decomposed:  PRA = %.1f%s",
                                          PRA_k, "°"))
  V <- info$V
  seg <- function(a, b, ...) {
    q <- o_pr(rbind(a, b), V); arrows(q[1, 1], q[1, 2], q[2, 1], q[2, 2], ...)
  }
  seg(c0, s, length = 0.075, angle = 18, col = OUTLINE_GREEN, lwd = 2.2)
  seg(s, s + v * L, length = 0.075, angle = 18, col = OUTLINE_RED, lwd = 2.6)
  seg(s, s + vp * L, length = 0.075, angle = 18, col = o_alpha(OUTLINE_RED, 0.5),
      lwd = 1.8, lty = 2)
  q <- o_pr(rbind(s + v * L, s + vp * L), V)
  segments(q[1, 1], q[1, 2], q[2, 1], q[2, 2], col = o_alpha(OUTLINE_INK, 0.45),
           lwd = 0.8, lty = 3)
  m <- o_arc3(s, v, vp, L * 0.34, V, OUTLINE_INK)
  text(m[1], m[2], "PRA", pos = 4, cex = 0.75, col = OUTLINE_INK, offset = 0.2)
  qs <- o_pr(matrix(s, 1), V)
  points(qs[1, 1], qs[1, 2], pch = 16, cex = 1.1, col = OUTLINE_RED)
  legend("topleft", c("r  = c -> start", "v  = the removal",
                      "v projected into the plane"),
         col = c(OUTLINE_GREEN, OUTLINE_RED, o_alpha(OUTLINE_RED, 0.5)),
         lty = c(1, 1, 2), lwd = c(2.2, 2.6, 1.8), bty = "n", cex = 0.68)

  # (c) down the normal. Padded well past the outline so this panel does not
  # tower over the two foreshortened 3D ones beside it.
  fl <- outline_panel_flat(ob, loop, S, E, pad = 1.38, fade_all = TRUE,
                           title = NULL)
  p2 <- fl$p2; rad <- fl$rad
  rp2 <- p2(matrix(s, 1)); vp2 <- p2(matrix(s + vp * L, 1))
  arrows(0, 0, rp2[1, 1], rp2[1, 2], length = 0.07, angle = 18,
         col = OUTLINE_GREEN, lwd = 2.2)
  arrows(rp2[1, 1], rp2[1, 2], vp2[1, 1], vp2[1, 2], length = 0.07, angle = 18,
         col = OUTLINE_RED, lwd = 2.4)
  # CPI is measured from r -- the OUTWARD radius -- round to v, so the reference
  # ray is r continued past the start, dotted. CPI near 180 then reads as "the
  # removal turns straight back at the centre", which is what the number means.
  a1 <- o_unit(c(rp2[1, 1], rp2[1, 2]))
  a2 <- o_unit(c(vp2[1, 1] - rp2[1, 1], vp2[1, 2] - rp2[1, 2]))
  arcr <- rad * 0.20
  segments(rp2[1, 1], rp2[1, 2], rp2[1, 1] + a1[1] * arcr * 1.7,
           rp2[1, 2] + a1[2] * arcr * 1.7, col = o_alpha(OUTLINE_GREEN, 0.65),
           lwd = 1.1, lty = 3)
  th1 <- atan2(a1[2], a1[1]); th2 <- atan2(a2[2], a2[1])
  dth <- ((th2 - th1 + pi) %% (2 * pi)) - pi
  tt <- seq(th1, th1 + dth, length.out = 90)
  lines(rp2[1, 1] + arcr * cos(tt), rp2[1, 2] + arcr * sin(tt),
        col = OUTLINE_INK, lwd = 1.5)
  tm <- th1 + dth / 2
  text(rp2[1, 1] + arcr * 2.05 * cos(tm), rp2[1, 2] + arcr * 2.05 * sin(tm),
       sprintf("CPI = %.0f%s", CPI_k, "°"), cex = 0.82, col = OUTLINE_INK,
       font = 2)
  points(rp2[1, 1], rp2[1, 2], pch = 16, cex = 0.95, col = OUTLINE_RED)
  sb <- signif(rad / 3.2, 1)
  segments(rad * 0.95 - sb, -rad * 0.93, rad * 0.95, -rad * 0.93, lwd = 2.6,
           col = OUTLINE_INK)
  text(rad * 0.95 - sb / 2, -rad * 0.93, sprintf("%g model units", sb), pos = 3,
       cex = 0.62, col = OUTLINE_INK, offset = 0.25)
  mtext("(c) seen down n:  CPI = angle from r to v, both in the plane",
        side = 3, line = 0.2, cex = 0.68, font = 2, col = OUTLINE_INK)

  mtext(sprintf("%s (%s)  --  how CPI and PRA are built on the outline basis",
                sub("_.*$", "", id), sub("^[^_]*_", "", id)),
        outer = TRUE, cex = 0.95, font = 2, line = 0.5)
  cat(sprintf("  %-30s removal %2d of %2d: length %5.1f, PRA %5.1f deg, CPI %5.1f deg\n",
              id, k, nrow(S), L, PRA_k, CPI_k))
}

raw <- read_scar_orientation()
fc <- outline_frame_check(PIPELINE_IDS, raw = raw)

cat("=== outline pipeline figure ===\n")
bad <- fc$ID[!fc$in_frame]
if (length(bad)) {
  cat("  NOT drawn -- outline and scars are not in the same frame:\n")
  for (b in bad) cat(sprintf("    %s\n", b))
}
for (id in fc$ID[fc$in_frame]) pipeline_figure(id, raw = raw)
