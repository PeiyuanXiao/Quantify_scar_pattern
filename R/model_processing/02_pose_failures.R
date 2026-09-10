# R/model_processing/02_pose_failures.R
# -----------------------------------------------------------------------------
# Why did a pose repair get refused? One row of three panels per failing
# specimen, each panel answering one question.
#
#   (a) as delivered            -- how far out of frame it starts
#   (b) best fit, down n_hat    -- where the leftover error sits, per scar, and
#                                  how much of the rim the starts even cover
#   (c) best fit, edge on       -- whether the starts lie ON the rim or off it
#
# Three failure modes show up in these panels, and they call for different
# fixes, which is the point of looking:
#
#   OUTLIERS. A handful of starts are nowhere near the rim, the rest are on it.
#   Dropping them rescues the specimen (EXP52: median residual 3.36% of the
#   diagonal over all 26 scars, 0.43% over the best 90%). Those scars were
#   digitised somewhere other than the periphery -- worth checking the ones
#   panel (b) paints red before re-exporting anything.
#
#   THE STARTS ARE NOT ON THE RIM AT ALL. The error is spread over every scar,
#   not concentrated, and panel (c) shows the starts floating off the plane
#   (EXP08: starts sit a median 5.9 off a plane the outline itself stays within
#   1.5 of; trimming to the best 80% still leaves 1.6%). Either the starts were
#   digitised to a different convention, or the exported curve is not the curve
#   they were placed on. Re-export will not help until that is settled.
#
#   THE RIM IS ONLY HALF USED. The fit is good, but the removals occupy one
#   sector, so sliding that sector round a near-circular loop costs nothing and
#   the pose is not determined (EXP15: median residual 0.87%, yet the largest
#   angular gap between consecutive starts is 203 degrees). That is a property
#   of the core, not a defect in the export -- an outline alone cannot fix it.
#   Exporting the scar vectors as type 110 lines in the same .igs would.
#
# Input : data/raw/outlines/<ID>.igs, data/raw/Scar_orientation_data.xlsx
# Output: figures/outline/pose_failures.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "outline", "_outline_plot.R"))

raw <- read_scar_orientation(apply_pose = FALSE)
fc <- outline_frame_check(raw = read_scar_orientation())
repaired <- read_pose_repairs()$ID
FAILED <- setdiff(fc$ID[!fc$in_frame], repaired)

cat("=== why the refused repairs failed ===\n")
if (!length(FAILED)) {
  cat("  every outline is either in frame or repaired -- nothing to diagnose\n")
  quit(save = "no")
}
cat(sprintf("  %d specimen(s): %s\n\n", length(FAILED), paste(FAILED, collapse = "; ")))

RAMP <- colorRampPalette(c("#1a7f37", "#e8a33d", "#b03a2e"))
resid_col <- function(frac, cap = 0.06)
  RAMP(101)[1 + round(100 * pmin(frac / cap, 1))]

diagnose <- function(id) {
  loop <- read_outline(outline_path(id))
  ob <- outline_basis(outline_path(id), 64L)
  g <- raw[raw$ID == id, , drop = FALSE]
  S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  E <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
  storage.mode(S) <- "double"; storage.mode(E) <- "double"
  fit <- register_starts_to_outline(S, loop)
  Sf <- S %*% t(fit$R) + rep(fit$t, each = nrow(S))
  Ef <- E %*% t(fit$R) + rep(fit$t, each = nrow(E))
  d <- fit$resid
  dg <- fit$diag
  near <- point_to_polyline(Sf, loop)$closest

  B <- ob$plane$basis[1:2, , drop = FALSE]
  uv <- sweep(Sf, 2, ob$centroid_area) %*% t(B)
  th <- atan2(uv[, 2], uv[, 1])
  gap <- max(diff(c(sort(th), sort(th)[1] + 2 * pi))) * 180 / pi
  offs <- abs(as.vector(sweep(Sf, 2, ob$centroid_area) %*% ob$normal))
  loop_off <- abs(as.vector(sweep(loop, 2, ob$centroid_area) %*% ob$normal))

  list(id = id, loop = loop, ob = ob, S = S, E = E, Sf = Sf, Ef = Ef,
       d = d, dg = dg, near = near, gap = gap,
       med_frac = median(d) / dg, max_frac = max(d) / dg,
       off_start = median(offs), off_loop = median(loop_off),
       rival = if (is.na(fit$rival)) Inf else fit$rival / fit$rms)
}

dx <- lapply(FAILED, diagnose)
names(dx) <- FAILED

p <- outline_png("pose_failures.png", width = 12.6,
                 height = 4.0 * length(dx) + 0.9)
on.exit(outline_png_close(p))
# The colour key gets its own layout row rather than a par(fig=) overlay: an
# overlay lands on top of the last row's panels, because a panel's plot region
# reaches all the way down to the outer margin.
nr <- length(dx)
layout(rbind(matrix(seq_len(3 * nr), nr, 3, byrow = TRUE),
             rep(3 * nr + 1L, 3)),
       heights = c(rep(1, nr), 0.9 / 4.0))
par(mar = c(1.0, 1.0, 3.2, 1.0), oma = c(0.4, 0, 2.4, 0))

for (x in dx) {
  cols <- resid_col(x$d / x$dg)
  tag <- sub("_.*$", "", x$id)

  # (a) as delivered
  outline_panel3d(x$ob, x$loop, x$S, x$E, plane = FALSE, normal = FALSE,
                  scale = TRUE,
                  title = sprintf("%s  (a) as delivered", tag),
                  sub = sprintf("starts %.0f%% of the diagonal off the rim",
                                100 * fc$resid_frac[match(x$id, fc$ID)]))

  # (b) best fit, down the normal, coloured by leftover residual
  fl <- outline_panel_flat(x$ob, x$loop, x$Sf, x$Ef, pad = 1.22, fade_all = TRUE)
  p2 <- fl$p2; rad <- fl$rad
  a <- p2(x$Sf); b <- p2(x$near)
  segments(a[, 1], a[, 2], b[, 1], b[, 2], col = cols, lwd = 1.6)
  points(a[, 1], a[, 2], pch = 21, bg = cols, col = "white", cex = 1.15, lwd = 0.6)
  # the arc of rim the starts actually cover, drawn just outside the loop
  th <- sort(atan2(a[, 2], a[, 1]))
  rr <- rad * 0.97
  for (i in seq_along(th)) {
    nxt <- if (i < length(th)) th[i + 1] else th[1] + 2 * pi
    if ((nxt - th[i]) * 180 / pi > 45) next        # leave the big gaps empty
    tt <- seq(th[i], nxt, length.out = 12)
    lines(rr * cos(tt), rr * sin(tt), col = o_alpha(OUTLINE_INK, 0.55), lwd = 3,
          lend = 1)
  }
  mtext(sprintf("(b) after best fit, down n:  residual med %.1f%%, max %.1f%%",
                100 * x$med_frac, 100 * x$max_frac),
        side = 3, line = 1.4, cex = 0.62, font = 2, col = OUTLINE_INK)
  mtext(sprintf("outer band = rim covered by starts; largest gap %.0f%s",
                x$gap, "°"), side = 3, line = 0.3, cex = 0.55, col = "grey30")

  # (c) best fit, edge on: are the starts ON the rim?
  outline_panel3d(x$ob, x$loop, x$Sf, x$Ef, tilt = 84, plane = TRUE,
                  drops = TRUE, footprint = FALSE, normal = FALSE, scale = FALSE,
                  cex_pt = 0.001, fade = 0.35)
  V <- outline_view(x$ob, 84)
  q <- o_pr(x$Sf, V)
  points(q[, 1], q[, 2], pch = 21, bg = cols, col = "white", cex = 1.15, lwd = 0.6)
  mtext("(c) after best fit, edge on", side = 3, line = 1.4, cex = 0.62,
        font = 2, col = OUTLINE_INK)
  mtext(sprintf("start |offset| from plane med %.1f vs the outline's own %.1f",
                x$off_start, x$off_loop),
        side = 3, line = 0.3, cex = 0.55, col = "grey30")

  cat(sprintf("  %-30s residual med %5.2f%%  max %5.2f%%  rim gap %3.0f deg  runner-up %.2fx\n",
              x$id, 100 * x$med_frac, 100 * x$max_frac, x$gap, x$rival))
}

# one shared colour key, in its own layout row
par(mar = c(2.0, 1.0, 0.6, 1.0))
plot(NA, xlim = c(-6, 12), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
xs <- seq(0, 6, length.out = 101)
rect(xs[-101], 0.45, xs[-1], 1, col = RAMP(100), border = NA)
axis(1, at = c(0, 2, 4, 6), labels = c("0%", "2%", "4%", ">6%"), pos = 0.45,
     cex.axis = 0.62, tcl = -0.15, mgp = c(1, 0.22, 0), lwd = 0, lwd.ticks = 0.8)
text(6.4, 0.72, "residual: distance from each start to the outline, as % of the loop diagonal",
     pos = 4, cex = 0.66, col = OUTLINE_INK)

mtext("Refused pose repairs -- what went wrong", outer = TRUE, cex = 1.0,
      font = 2, line = 0.6)
