# R/outline/01_outline_panels.R
# -----------------------------------------------------------------------------
# Every specimen whose outline is in frame, drawn twice: a 3D view of the
# peripheral outline with its removals, and the same thing seen straight down
# the outline normal. One sheet for Discoid, one per Levallois subtype.
#
# This is the data-inspection figure for the outline set -- the one that shows,
# without any statistic in the way, that Levallois preferential cores carry a
# ring of inward preparation removals plus one long removal across the middle,
# and Discoid cores carry the ring alone.
#
# SAMPLE. Whichever outlines currently line up with their scars, decided by
# `outline_frame_check()` (R/utils/iges.R): median start-to-curve distance
# within FRAME_OK_FRAC of the loop diagonal. Nothing is hard-coded, so adding
# or re-exporting an .igs changes the sheets without editing this file. A
# specimen whose frame is wrong is listed and skipped, not drawn.
#
# Input : data/raw/outlines/<ID>.igs, data/raw/Scar_orientation_data.xlsx
# Output: figures/outline/panels_<group>.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "outline", "_outline_plot.R"))

MAX_PER_ROW <- 4L

raw <- read_scar_orientation()
fc <- outline_frame_check(raw = raw)

if (!nrow(fc)) {
  cat("no outlines in ", fs_rel(OUTLINE_DIR()), " -- nothing to draw\n", sep = "")
  quit(save = "no")
}

sp <- unique(raw[, c("ID", "Typology")])
sp <- sp[sp$ID %in% fc$ID, , drop = FALSE]
sp$cls <- peripheral_class(sp$Typology)
sp$subtype <- peripheral_subtype(sp$ID, sp$Typology)
sp <- dplyr::left_join(sp, fc[, c("ID", "resid_frac", "in_frame")], by = "ID")

cat("=== outline panels ===\n")
cat(sprintf("  %d outline(s) on disk, %d in frame\n", nrow(fc), sum(fc$in_frame)))
if (any(!fc$in_frame)) {
  cat("  skipped (outline and scars are not in the same frame):\n")
  for (i in which(!fc$in_frame))
    cat(sprintf("    %-30s %s\n", fc$ID[i],
                if (is.na(fc$resid_frac[i])) fc$error[i]
                else sprintf("start-to-curve %.1f%% of the diagonal",
                             100 * fc$resid_frac[i])))
}
sp <- sp[sp$in_frame & !is.na(sp$cls), , drop = FALSE]
sp <- sp[order(sp$subtype, sp$ID), ]
cat(sprintf("  drawing %d specimen(s) over %d sheet(s)\n\n",
            nrow(sp), dplyr::n_distinct(sp$subtype)))

draw_group <- function(ids, group) {
  n <- length(ids)
  # balance the blocks: 5 specimens go 3 + 2, not 4 + 1 with three empty cells
  nblock <- ceiling(n / MAX_PER_ROW)
  ncol <- ceiling(n / nblock)
  p <- outline_png(sprintf("panels_%s.png", gsub("[^A-Za-z0-9]+", "_", group)),
                   width = 3.3 * ncol, height = 5.9 * nblock)
  on.exit(outline_png_close(p))
  par(mfrow = c(2 * nblock, ncol), mar = c(2.2, 2.4, 2.4, 0.5),
      oma = c(0, 0, 2.2, 0))

  for (b in seq_len(nblock)) {
    idx <- seq((b - 1) * ncol + 1, min(b * ncol, n))
    cache <- lapply(ids[idx], function(id) {
      g <- raw[raw$ID == id, , drop = FALSE]
      S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
      E <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
      storage.mode(S) <- "double"; storage.mode(E) <- "double"
      list(id = id, loop = read_outline(outline_path(id)), S = S, E = E,
           ob = outline_basis(outline_path(id), 64L),
           frac = sp$resid_frac[match(id, sp$ID)])
    })
    for (k in seq_len(ncol)) {
      if (k > length(cache)) { plot.new(); next }
      x <- cache[[k]]
      outline_panel3d(x$ob, x$loop, x$S, x$E, plane = FALSE, normal = FALSE,
                      title = sub("^EXP", "EXP ", sub("_.*$", "", x$id)),
                      sub = sprintf("%d scars  |  starts %.1f%% off the rim",
                                    nrow(x$S), 100 * x$frac))
    }
    for (k in seq_len(ncol)) {
      if (k > length(cache)) { plot.new(); next }
      x <- cache[[k]]
      outline_panel_flat(x$ob, x$loop, x$S, x$E, title = "down the outline normal")
    }
  }
  mtext(sprintf("%s  --  outline (blue), removals start -> end (red), + = outline centre",
                group), outer = TRUE, cex = 0.8, font = 2, line = 0.6)
}

for (grp in unique(sp$subtype)) draw_group(sp$ID[sp$subtype == grp], grp)
