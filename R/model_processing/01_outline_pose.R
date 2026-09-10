# R/model_processing/01_outline_pose.R
# -----------------------------------------------------------------------------
# Does each peripheral outline share a coordinate frame with its scars?
#
# An .igs under data/raw/outlines/ is only usable if the CAD model was in the
# same pose when the scars were digitised and when the curve was exported.
# Nothing in either file records the pose, so the frame has to be tested
# geometrically, and this script is the test. Run it after adding any outline.
#
# THE TEST. The scar START points were digitised ON the peripheral curve. On
# EXP12, whose pose was never disturbed, all 17 sit within 0.52 of it -- median
# 0.18, which is 0.31% of that loop's diagonal. So the frame question has a
# direct answer: measure the distance from every start to the curve and divide
# by the loop diagonal. A specimen in frame lands near a third of a percent; a
# specimen out of frame lands one to two orders of magnitude above that. There
# is no grey zone in the two specimens measured so far (0.31% vs 23.1%), which
# is why FRAME_OK_FRAC is set well above the good case and well below the bad.
#
# The other columns are corroboration, not the test: `centroid_off` and
# `normal_ang` compare the outline's own centre and plane against the ones
# cpi.R derives from the start cloud alone, and both collapse to small values
# exactly when the frame is right.
#
# WHAT TO DO WITH A FAILURE. If the model can be re-exported in the digitising
# pose, do that -- a measured pose always beats a fitted one. If it cannot
# (EXP04: the scars were digitised by someone else and the original pose is
# gone), fit the pose back:
#
#     source(here::here("R", "utils", "utils.R"))
#     fit_pose_repair("EXP04_Levallois preferential")
#
# which registers the starts onto the outline, checks the fit is admissible,
# and writes data/derived/pose_repairs.csv. Re-run this script afterwards: the
# specimen should move into the `repaired` state with a residual near the
# in-frame scale. Never fit a repair for a specimen that already passes.
#
# Output: results/diagnostics/outline_pose.csv, plus the console report.
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

# FRAME_OK_FRAC lives in R/utils/iges.R, not here: the figure scripts under
# R/outline/ apply the same threshold and must keep working after this folder
# is deleted.

ids <- outline_ids()
if (!length(ids)) {
  cat("no outlines in ", fs_rel(OUTLINE_DIR()), " -- nothing to check\n", sep = "")
  quit(save = "no")
}

raw_asis <- read_scar_orientation(apply_pose = FALSE)
repairs  <- read_pose_repairs()
# the shared verdict, on the repaired coordinates
fc <- outline_frame_check(ids)

unreadable <- list()

rows <- lapply(ids, function(id) {
  p <- outline_path(id)
  # One malformed export must not stop the other 25 being checked, so the read
  # is caught and reported as its own state rather than aborting the script.
  loop <- tryCatch(read_outline(p), error = function(e) e)
  if (inherits(loop, "error")) {
    unreadable[[id]] <<- conditionMessage(loop)
    return(NULL)
  }
  ob <- outline_basis(p, K = 64L)
  dg <- sqrt(sum((apply(loop, 2, max) - apply(loop, 2, min))^2))

  g <- raw_asis[raw_asis$ID == id, , drop = FALSE]
  if (!nrow(g)) {
    warning("outline '", id, "' has no scars in the workbook", call. = FALSE)
    return(NULL)
  }
  S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  storage.mode(S) <- "double"

  rep_row <- repairs[repairs$ID == id, , drop = FALSE]
  repaired <- nrow(rep_row) == 1L
  if (repaired) S <- apply_transform(S, pose_transform(rep_row), "point")

  # the verdict itself comes from the shared implementation, so this script and
  # the figure scripts under R/outline/ cannot drift apart on what "in frame"
  # means -- they did, once, and EXP08 landed on opposite sides of the line
  fcr <- fc[match(id, fc$ID), ]
  d <- point_to_polyline(S, loop)$dist

  # the start-cloud basis cpi.R would build, against the outline's
  cen <- colMeans(S)
  r <- sweep(S, 2, cen)
  rn <- sqrt(rowSums(r^2))
  ok <- rn > SCAR_RADIUS_MIN
  e <- eig_desc(orientation_tensor(r[ok, , drop = FALSE] / rn[ok]))

  tibble::tibble(
    ID = id,
    n_scar = nrow(S),
    n_segments = attr(loop, "n_segments"),
    n_lines = attr(loop, "n_lines"),
    worst_gap = attr(loop, "worst_gap"),
    n_bridged = attr(loop, "n_bridged"),
    n_discarded = attr(loop, "n_discarded"),
    discarded_len = if (attr(loop, "n_discarded"))
      max(attr(loop, "discarded_len")) else 0,
    arc_length = ob$arc_length,
    diagonal = dg,
    flatness = ob$flatness,
    repaired = repaired,
    resid_med = median(d),
    resid_trim = fcr$resid_trim,
    resid_max = max(d),
    resid_frac = fcr$resid_frac,
    frame_ok = fcr$in_frame,
    centroid_off = sqrt(sum((cen - ob$centroid_area)^2)) / dg,
    normal_ang = acos(min(abs(sum(e$vec[, 3] * ob$normal)), 1)) * 180 / pi,
    P_gird = 2 * (e$lam[2] - e$lam[3]))
})
tbl <- dplyr::bind_rows(rows)

cat("=== outline / scar coordinate-frame check ===\n")
cat(sprintf("  %d outline%s in %s; in-frame threshold: median start-to-curve <= %.0f%% of the loop diagonal\n",
            nrow(tbl), if (nrow(tbl) == 1L) "" else "s", fs_rel(OUTLINE_DIR()),
            100 * FRAME_OK_FRAC))
cat(sprintf("  %d already carry a stored pose repair\n\n", sum(tbl$repaired)))

report <- tbl[order(tbl$resid_frac), ]
report$state <- ifelse(!report$frame_ok, "FAIL",
                       ifelse(report$repaired, "ok (repaired)", "ok (as exported)"))
for (i in seq_len(nrow(report))) {
  cat(sprintf("  %-30s n=%2d seg=%2d  resid %8.3f (%5.1f%%)  n_hat %5.1f deg  %s\n",
              report$ID[i], report$n_scar[i], report$n_segments[i],
              report$resid_med[i], 100 * report$resid_frac[i],
              report$normal_ang[i], report$state[i]))
}

# structural oddities in the export itself, separate from the frame question
odd <- tbl[tbl$n_bridged > 0 | tbl$n_discarded > 0, , drop = FALSE]
if (nrow(odd)) {
  cat("\n  exports that were not one clean loop:\n")
  for (i in seq_len(nrow(odd))) {
    if (odd$n_bridged[i] > 0)
      cat(sprintf("    %-30s %d gap(s) bridged, largest %.3f (%.2f%% of the diagonal)\n",
                  odd$ID[i], odd$n_bridged[i], odd$worst_gap[i],
                  100 * odd$worst_gap[i] / odd$diagonal[i]))
    if (odd$n_discarded[i] > 0)
      cat(sprintf("    %-30s %d stray curve(s) ignored, longest %.2f (outline is %.1f)\n",
                  odd$ID[i], odd$n_discarded[i], odd$discarded_len[i],
                  odd$arc_length[i]))
  }
}

if (length(unreadable)) {
  cat("\n  outlines that could NOT be read at all:\n")
  for (nm in names(unreadable))
    cat(sprintf("    %-30s %s\n", nm, unreadable[[nm]]))
  cat("  Re-export these; nothing downstream can use them.\n")
}

if (any(!tbl$frame_ok)) {
  cat("\n  These outlines are NOT in their specimen's frame:\n")
  for (id in tbl$ID[!tbl$frame_ok]) {
    cat(sprintf("    %-34s median start-to-curve %.1f%% of the diagonal\n",
                id, 100 * tbl$resid_frac[tbl$ID == id]))
  }
  cat("  Re-export in the digitising pose if that pose is still known.\n")
  cat("  Otherwise fit it back:  fit_pose_repair(\"<ID>\")\n")
} else {
  cat("\n  every outline is in frame\n")
}

if (any(tbl$repaired)) {
  cat("\n  stored repairs (data/derived/pose_repairs.csv):\n")
  print(as.data.frame(repairs[, c("ID", "n_points", "resid_median", "resid_frac",
                                  "n_minima", "cpi_spread", "normal_spread",
                                  "fitted_on")]),
        row.names = FALSE, digits = 4)
  cat("  `n_minima` is how many distinct placements of the scars on the rim fit\n")
  cat("  about as well. More than one is fine: what matters is that the spreads\n")
  cat("  beside it are small, i.e. the measurement does not depend on the choice.\n")
}

if (any(tbl$n_lines > 0)) {
  cat("\n  note: some outlines also carry type 110 line entities. Those are a\n")
  cat("  copy of the workbook's scar vectors and make the frame check exact --\n")
  cat("  worth asking for on every future export.\n")
}

save_result(tbl, "outline_pose.csv", "diagnostics")
