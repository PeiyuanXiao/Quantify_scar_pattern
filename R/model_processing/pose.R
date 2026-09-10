# R/model_processing/pose.R -- the pose-repair store, and how it reaches the
# scar data.
#
# TEMPORARY. This whole folder exists only while the CAD models are being
# processed. When every model has been exported in the pose its scars were
# digitised in, no repair is needed and R/model_processing/ can be deleted
# outright -- R/utils/utils.R guards its source on the file existing, and
# io.R's pose-repair hook is an identity stub without it, so nothing else has
# to change. Deleting the folder also deletes the frame check and the
# invariance check that live beside this file; that is the point.
#
# What this file overrides: io.R defines `apply_pose_repairs()` as the identity
# and calls it from `read_scar_orientation()`. Sourcing this file replaces that
# stub with the real implementation below. That is a deliberate extension
# point, documented at the hook in io.R, not a monkey patch.
#
# THE PROBLEM. The scar coordinates in Scar_orientation_data.xlsx and the
# peripheral outlines in data/raw/outlines/ only line up if the CAD model was
# in the same pose when the scars were digitised and when the outline was
# exported. For some specimens it was not -- the model had been moved between
# the two sessions -- and for a specimen digitised by someone else there is no
# way to go back and confirm which pose was the original.
#
# THE FIX. Because the scar starts were digitised ON the peripheral curve, the
# lost pose can be recovered by registering the start points back onto the
# outline (R/utils/iges.R, `register_starts_to_outline`). The recovered rigid
# transform is stored here, one row per specimen, and applied when the
# workbook is read. data/raw/ is never touched: the workbook keeps the
# coordinates it was delivered with, and the repair is a separate, reviewable,
# version-controlled fact.
#
# WHY THIS IS SAFE FOR THE EXISTING PARAMETERS. Every debitage parameter in
# this project is invariant under a rigid transform. P_gird, Elong and Iso are
# eigenvalues of an orientation tensor; SPI is the length of a mean unit
# vector; CPI and PRA are angles. Rotating and translating a whole specimen
# changes none of them, so switching the repair on cannot move any recorded
# result. That invariance is asserted by 03_pose_invariance.R beside this file
# -- if a future parameter is NOT rigid-invariant, that check is what will
# catch it. (align_svd()'s own output frame is the one thing that is not
# invariant; see that script's header.)
#
# WHAT A REPAIR IS NOT. It is not a licence to align anything that looks off.
# A repair is only admissible when the residual it achieves is comparable to
# the digitising precision of a specimen that was never disturbed, and when the
# minimum it found is clearly better than the next one. Both numbers are stored
# with the transform so the claim can be audited, and both are printed by
# R/model_processing/01_outline_pose.R.
#
# Depends on: io.R (derived_dir, fs_rel)

POSE_COLS <- c("ID",
               "R11", "R12", "R13", "R21", "R22", "R23", "R31", "R32", "R33",
               "t1", "t2", "t3",
               "n_points", "trim", "resid_median", "resid_trim", "resid_rms",
               "resid_max", "resid_frac", "n_minima", "cpi_spread", "normal_spread",
               "centre_spread", "source_outline", "method",
               "fitted_on", "note")

PATH_POSE_REPAIRS <- function() file.path(derived_dir(), "pose_repairs.csv")

# --- when is a repair admissible? --------------------------------------------
#
# 1. THE FIT MUST BE GOOD. The residual is measured against the loop's own
#    diagonal so it is scale-free. The 13 specimens whose pose was never
#    disturbed sit at 0.2-0.6%; EXP04's repair lands at 1.1%. 3% is well above
#    the good case and far below a specimen that is simply out of frame
#    (16-57%).
#
# 2. THE ANSWER MUST NOT DEPEND ON WHICH MINIMUM WAS FOUND. This started as
#    "the runner-up must cost at least 1.4x the best", and that was the wrong
#    test. A peripheral outline is roughly circular, so sliding the scar set
#    around the rim, or flipping the near-planar loop 180 degrees onto itself,
#    costs almost nothing -- across these 26 specimens the runner-up is
#    routinely within 1% of the best. But the outline is only ever used for a
#    CENTRE and a RING PLANE, and those survive both moves: rotating the whole
#    specimen about the ring normal carries r_hat and v_hat round together, so
#    every angle between them is unchanged.
#
#    Measured on the 12 out-of-frame specimens, the two tests disagree in both
#    directions. EXP21's runner-up costs 1.00x -- indistinguishable -- yet its
#    CPI varies by 1.1 deg across all four placements. EXP15's runner-up costs
#    1.75x, comfortably "unique", yet its CPI varies by 15.3 deg. Uniqueness of
#    the pose is simply not the question; agreement of the measurement is.
#
#    So admissibility asks what the competing minima actually produce. If they
#    agree, the pose being non-unique costs nothing and is not a defect to
#    report but a symmetry to note.
POSE_RESID_MAX_FRAC   <- 0.03   # median start-to-curve distance / loop diagonal
POSE_CPI_SPREAD_MAX   <- 5      # deg, spread of the outline-referenced CPI
POSE_NORMAL_SPREAD_MAX <- 10    # deg, spread of angle(start n_hat, outline normal)
POSE_CENTRE_SPREAD_MAX <- 0.05  # spread of |start centroid - outline centre| / diagonal

# Column types of the store, so the empty case binds against a fitted row
# instead of failing on character-vs-numeric.
POSE_CHR_COLS <- c("ID", "source_outline", "method", "fitted_on", "note")
POSE_INT_COLS <- c("n_points", "n_minima")

#' Read the pose-repair store. Returns a correctly typed zero-row tibble when
#' there is none.
read_pose_repairs <- function(path = PATH_POSE_REPAIRS()) {
  if (!file.exists(path)) {
    proto <- lapply(POSE_COLS, function(cc) {
      if (cc %in% POSE_CHR_COLS) character(0)
      else if (cc %in% POSE_INT_COLS) integer(0)
      else numeric(0)
    })
    return(tibble::as_tibble(stats::setNames(proto, POSE_COLS)))
  }
  st <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE)
  # Pin the schema back to what upsert_pose_repair() builds. read_csv guesses,
  # and it guesses `fitted_on` into a Date, which then refuses to bind against
  # the character a new row carries -- so the FIRST repair would write happily
  # and the second would fail.
  for (cc in intersect(POSE_CHR_COLS, names(st))) st[[cc]] <- as.character(st[[cc]])
  for (cc in intersect(POSE_INT_COLS, names(st))) st[[cc]] <- as.integer(st[[cc]])
  st
}

#' The rotation and translation of one store row.
pose_transform <- function(row) {
  list(R = matrix(c(row$R11, row$R21, row$R31,
                    row$R12, row$R22, row$R32,
                    row$R13, row$R23, row$R33), 3, 3),
       t = c(row$t1, row$t2, row$t3))
}

#' Apply a stored repair to a matrix of coordinates.
#'
#' @param X     n x 3
#' @param tf    list(R, t) from pose_transform()
#' @param kind  "point" (rotated and translated) or "vector" (rotated only --
#'              Norm_* is a direction, so a translation must not touch it)
apply_transform <- function(X, tf, kind = c("point", "vector")) {
  kind <- match.arg(kind)
  Y <- X %*% t(tf$R)
  if (kind == "point") Y <- sweep(Y, 2, tf$t, "+")
  dimnames(Y) <- dimnames(X)
  Y
}

#' Apply every stored repair to a stacked scar table.
#'
#' Adds a logical `pose_repaired` column, TRUE for the specimens whose
#' coordinates this function moved. Rows of specimens with no stored repair are
#' returned untouched with `pose_repaired = FALSE`.
apply_pose_repairs <- function(raw, repairs = read_pose_repairs(), verbose = FALSE) {
  raw$pose_repaired <- FALSE
  if (!nrow(repairs)) return(raw)
  pt_sets <- list(c("Start_X", "Start_Y", "Start_Z"),
                  c("End_X", "End_Y", "End_Z"),
                  c("Pos_X", "Pos_Y", "Pos_Z"))
  vec_sets <- list(c("Norm_X", "Norm_Y", "Norm_Z"))
  for (i in seq_len(nrow(repairs))) {
    row <- repairs[i, ]
    sel <- raw$ID == row$ID
    if (!any(sel)) {
      warning("pose repair for '", row$ID, "' matches no scar rows", call. = FALSE)
      next
    }
    tf <- pose_transform(row)
    for (cs in pt_sets) {
      if (all(cs %in% names(raw))) {
        M <- as.matrix(raw[sel, cs])
        ok <- stats::complete.cases(M)
        if (any(ok)) M[ok, ] <- apply_transform(M[ok, , drop = FALSE], tf, "point")
        raw[sel, cs] <- M
      }
    }
    for (cs in vec_sets) {
      if (all(cs %in% names(raw))) {
        M <- as.matrix(raw[sel, cs])
        ok <- stats::complete.cases(M)
        if (any(ok)) M[ok, ] <- apply_transform(M[ok, , drop = FALSE], tf, "vector")
        raw[sel, cs] <- M
      }
    }
    raw$pose_repaired[sel] <- TRUE
    if (verbose)
      cat(sprintf("  pose repair applied to %-32s (%d scars, residual median %.3f)\n",
                  row$ID, sum(sel), row$resid_median))
  }
  raw
}

#' What do the competing minima actually produce?
#'
#' The outline is only ever used for a centre and a ring plane, so this takes
#' every distinct minimum the fit found and reports, for each, the three things
#' downstream reads off: how far the start-cloud centroid ends up from the
#' outline's own centre, how far the start-tensor normal ends up from the
#' outline's plane normal, and the resulting outline-referenced centripetal
#' angle. The SPREAD of those across the minima is what admissibility turns on.
#'
#' @return list(per_minimum = data frame, cpi_spread, normal_spread,
#'   centre_spread) -- spreads are max minus min; centre_spread is a fraction
#'   of the loop diagonal.
pose_ambiguity <- function(fit, S, E, ob, diag) {
  place <- lapply(fit$all, function(f) S %*% t(f$R) + rep(f$t, each = nrow(S)))
  sel <- 1L
  for (j in seq_along(fit$all)[-1L])
    if (all(vapply(sel, function(i)
        sqrt(mean(rowSums((place[[i]] - place[[j]])^2))) >= 0.05 * diag, TRUE)))
      sel <- c(sel, j)

  rows <- lapply(sel, function(k) {
    f <- fit$all[[k]]
    Sf <- place[[k]]
    Ef <- E %*% t(f$R) + rep(f$t, each = nrow(E))
    cen <- colMeans(Sf)
    rh <- sweep(Sf, 2, cen)
    rh <- rh / sqrt(rowSums(rh^2))
    nh <- eig_desc(orientation_tensor(rh))$vec[, 3]
    r <- sweep(Sf, 2, ob$centroid_area)
    r <- r / sqrt(rowSums(r^2))
    v <- Ef - Sf
    v <- v / sqrt(rowSums(v^2))
    cosa <- rowSums(project_to_plane(r, ob$normal) *
                    project_to_plane(v, ob$normal))
    data.frame(
      rms = f$rms,
      centre_off = sqrt(sum((cen - ob$centroid_area)^2)) / diag,
      normal_ang = acos(min(abs(sum(nh * ob$normal)), 1)) * 180 / pi,
      cpi = median(acos(pmin(pmax(cosa, -1), 1)) * 180 / pi, na.rm = TRUE))
  })
  per <- do.call(rbind, rows)
  sp <- function(x) if (length(x) < 2L) 0 else max(x) - min(x)
  list(per_minimum = per, n_minima = nrow(per),
       cpi_spread = sp(per$cpi), normal_spread = sp(per$normal_ang),
       centre_spread = sp(per$centre_off))
}

#' Insert or replace one specimen's repair in the store.
#'
#' @param fit  the list returned by register_starts_to_outline()
#' @param amb  the list returned by pose_ambiguity()
#' @param diag loop diagonal, used to record the residual in relative terms
#' Does a fit clear both gates? Returns the reasons it does not.
pose_admissible <- function(fit, amb, diag, trim = POSE_TRIM) {
  frac <- trimmed_median(fit$resid, trim) / diag
  reasons <- c(
    if (frac > POSE_RESID_MAX_FRAC)
      sprintf("trimmed residual is %.2f%% of the loop diagonal, over the %.0f%% limit",
              100 * frac, 100 * POSE_RESID_MAX_FRAC),
    if (amb$cpi_spread > POSE_CPI_SPREAD_MAX)
      sprintf("CPI varies by %.1f deg across the %d minima (limit %.0f)",
              amb$cpi_spread, amb$n_minima, POSE_CPI_SPREAD_MAX),
    if (amb$normal_spread > POSE_NORMAL_SPREAD_MAX)
      sprintf("the ring normal varies by %.1f deg (limit %.0f)",
              amb$normal_spread, POSE_NORMAL_SPREAD_MAX),
    if (amb$centre_spread > POSE_CENTRE_SPREAD_MAX)
      sprintf("the centre varies by %.1f%% of the diagonal (limit %.0f%%)",
              100 * amb$centre_spread, 100 * POSE_CENTRE_SPREAD_MAX))
  list(ok = !length(reasons), frac = frac, reasons = reasons)
}

#' @param force write the row even when it fails the admissibility thresholds
upsert_pose_repair <- function(id, fit, amb, diag, source_outline,
                               method = "multi-start point-to-curve rigid ICP of scar starts onto the peripheral outline",
                               note = "", force = FALSE, trim = POSE_TRIM,
                               path = PATH_POSE_REPAIRS()) {
  # judged on the trimmed residual, for the reason given at POSE_TRIM: a start
  # whose initiation point is covered on the model is displaced inward and says
  # nothing about the pose
  adm <- pose_admissible(fit, amb, diag, trim)
  frac <- adm$frac
  if (!force && !adm$ok)
    stop("refusing to store: ", paste(adm$reasons, collapse = "; "), call. = FALSE)
  row <- tibble::tibble(
    ID = id,
    R11 = fit$R[1, 1], R12 = fit$R[1, 2], R13 = fit$R[1, 3],
    R21 = fit$R[2, 1], R22 = fit$R[2, 2], R23 = fit$R[2, 3],
    R31 = fit$R[3, 1], R32 = fit$R[3, 2], R33 = fit$R[3, 3],
    t1 = fit$t[1], t2 = fit$t[2], t3 = fit$t[3],
    n_points = as.integer(length(fit$resid)), trim = trim,
    resid_median = fit$median, resid_trim = trimmed_median(fit$resid, trim),
    resid_rms = fit$rms, resid_max = max(fit$resid),
    resid_frac = frac, n_minima = as.integer(amb$n_minima),
    cpi_spread = amb$cpi_spread, normal_spread = amb$normal_spread,
    centre_spread = amb$centre_spread,
    source_outline = source_outline, method = method,
    fitted_on = format(Sys.Date()), note = note)
  store <- read_pose_repairs(path)
  store <- store[store$ID != id, , drop = FALSE]
  store <- dplyr::bind_rows(store, row)
  store <- store[order(store$ID), POSE_COLS]
  readr::write_csv(store, path)
  cat(sprintf("  wrote %s (%d repair%s)\n", fs_rel(path), nrow(store),
              if (nrow(store) == 1L) "" else "s"))
  invisible(store)
}

#' Fit a specimen's lost pose from its outline and put it in the store.
#'
#' This is the whole repair procedure for one specimen: read the outline, take
#' the scar starts AS THE WORKBOOK HOLDS THEM (any existing repair is ignored,
#' so re-running is idempotent), register, and store if the fit is admissible.
#'
#' Run it only for a specimen that fails the frame check in
#' R/model_processing/01_outline_pose.R. A specimen whose pose was never disturbed
#' must be left alone: fitting one anyway would replace measured coordinates
#' with a least-squares approximation of themselves.
#'
#' @param trim  fraction of starts the fit keeps. NULL (the default) means
#'   "as few as possible": the ladder below is tried in order and the first
#'   admissible fit wins. Discounting a start is only justified where that
#'   start is inconsistent with the rest, and trimming by reflex costs real
#'   constraints -- on EXP53 a blanket 15% left so few that the pose stopped
#'   being determined, though it is perfectly well determined by all 14 starts.
#' @param force skip the admissibility thresholds. Records the reason in the
#'   `note` column -- a forced repair is a claim someone has to defend.
POSE_TRIM_LADDER <- c(1.00, 0.95, 0.90, 0.85)

fit_pose_repair <- function(id, note = "", force = FALSE, trim = NULL, ...) {
  p <- outline_path(id)
  if (is.na(p)) stop("no outline at ", file.path(OUTLINE_DIR(), paste0(id, ".igs")),
                     call. = FALSE)
  loop <- read_outline(p)
  raw <- read_scar_orientation(apply_pose = FALSE)
  g <- raw[raw$ID == id, , drop = FALSE]
  if (!nrow(g)) stop("no scars for '", id, "' in the workbook", call. = FALSE)
  S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  E <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
  storage.mode(S) <- "double"
  storage.mode(E) <- "double"

  before <- point_to_polyline(S, loop)$dist
  ob <- outline_basis(p)
  ladder <- if (is.null(trim)) POSE_TRIM_LADDER else trim
  best <- NULL
  for (tr in ladder) {
    fit <- register_starts_to_outline(S, loop, trim = tr, ...)
    amb <- pose_ambiguity(fit, S, E, ob, fit$diag)
    adm <- pose_admissible(fit, amb, fit$diag, tr)
    if (is.null(best) || adm$frac < best$adm$frac)
      best <- list(fit = fit, amb = amb, adm = adm, trim = tr)
    if (adm$ok) { best <- list(fit = fit, amb = amb, adm = adm, trim = tr); break }
  }
  fit <- best$fit; amb <- best$amb; trim <- best$trim

  cat(sprintf("  %s: %d starts, loop diagonal %.2f, fit keeps the best %.0f%%\n",
              id, nrow(S), fit$diag, 100 * trim))
  cat(sprintf("    start-to-curve  before  med %8.3f  max %8.3f\n",
              median(before), max(before)))
  cat(sprintf("    start-to-curve  after   med %8.3f  trimmed %8.3f  max %8.3f  (trimmed = %.2f%% of diagonal)\n",
              fit$median, trimmed_median(fit$resid, trim), max(fit$resid),
              100 * trimmed_median(fit$resid, trim) / fit$diag))
  cat(sprintf("    %d distinct minimum/minima; across them the outline-referenced\n",
              amb$n_minima))
  cat(sprintf("    CPI varies by %.1f deg, the ring normal by %.1f deg, the centre by %.1f%% of the diagonal\n",
              amb$cpi_spread, amb$normal_spread, 100 * amb$centre_spread))
  upsert_pose_repair(id, fit, amb, fit$diag, source_outline = basename(p),
                     note = note, force = force, trim = trim)
  invisible(list(fit = fit, ambiguity = amb))
}
