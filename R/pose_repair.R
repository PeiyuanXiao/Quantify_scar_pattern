# pose_repair.R -- applying the stored pose repairs to the scar workbook.
#
# Some CAD models were re-posed between digitising their scars and exporting
# their peripheral outline. The rigid transform that brings each such specimen
# back into the frame of its outline is stored in data/derived/pose_repairs.csv
# (one row per specimen, with the fit residuals) and applied when the workbook
# is read (read_scar_orientation(), io.R). data/raw/ is never touched. Every
# parameter of the project is invariant under a rigid transform, so a repair
# moves no parameter value; it only lets the outline and the scars be used
# together.

POSE_COLS <- c("ID",
               "R11", "R12", "R13", "R21", "R22", "R23", "R31", "R32", "R33",
               "t1", "t2", "t3",
               "n_points", "trim", "resid_median", "resid_trim", "resid_rms",
               "resid_max", "resid_frac", "n_minima", "cpi_spread", "normal_spread",
               "centre_spread", "source_outline", "method",
               "fitted_on", "note")

PATH_POSE_REPAIRS <- function() file.path(derived_dir(), "pose_repairs.csv")

# column types of the store
POSE_CHR_COLS <- c("ID", "source_outline", "method", "fitted_on", "note")
POSE_INT_COLS <- c("n_points", "n_minima")

# The pose-repair store; a correctly typed zero-row tibble when there is none.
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
  for (cc in intersect(POSE_CHR_COLS, names(st))) st[[cc]] <- as.character(st[[cc]])
  for (cc in intersect(POSE_INT_COLS, names(st))) st[[cc]] <- as.integer(st[[cc]])
  st
}

# The rotation and translation of one store row.
pose_transform <- function(row) {
  list(R = matrix(c(row$R11, row$R21, row$R31,
                    row$R12, row$R22, row$R32,
                    row$R13, row$R23, row$R33), 3, 3),
       t = c(row$t1, row$t2, row$t3))
}

# Apply a transform to n x 3 coordinates: "point" is rotated and translated,
# "vector" (a direction such as Norm_*) only rotated.
apply_transform <- function(X, tf, kind = c("point", "vector")) {
  kind <- match.arg(kind)
  Y <- X %*% t(tf$R)
  if (kind == "point") Y <- sweep(Y, 2, tf$t, "+")
  dimnames(Y) <- dimnames(X)
  Y
}

# Apply every stored repair to a stacked scar table. Adds a logical
# `pose_repaired` column, TRUE for the specimens that were moved.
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
