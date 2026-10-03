# R/model_processing/03_pose_invariance.R
# -----------------------------------------------------------------------------
# The pose repairs must not be able to move a debitage parameter.
#
# A repair (R/model_processing/pose.R) rotates and translates a whole specimen. Every
# parameter this project reports is invariant under exactly that:
#
#   SPI          |mean(v_hat)|                    v_hat rotates, its norm does not
#   ER, IR   eigenvalue ratios of mean(v v^T) eigenvalues are rotation-free
#   gap          lam3/lam2 of mean(r r^T)         same, and r = S - mean(S) is
#                                                 translation-free
#   CPI, PRA     angles between derived vectors   rotations preserve angles
#
# So switching the repairs on cannot change a single recorded number, and the
# port verification and regression checks stay valid. This script asserts that
# rather than trusting the argument: it recomputes every parameter with the
# workbook as delivered and again with a fresh random rigid transform applied
# to each repaired specimen, and requires agreement to machine precision.
#
# ONE THING THAT IS NOT INVARIANT, deliberately reported and deliberately not
# a failure: align_svd()'s own output frame. Its `if (normal[3] < 0)` sign
# convention is tied to the world z axis, so a rigid transform that moves the
# ring normal across the z = 0 plane flips the aligned frame by 180 degrees.
# On EXP04 the stored repair does exactly that -- the aligned coordinates move
# by 86.4. It is contained because nothing in the analysis consumes those
# coordinates: align_svd is kept only for R/verify/01_verify_port.R, which
# reads the workbook with apply_pose = FALSE. The row below exists so that if
# anything ever DOES start reading align_svd's frame per specimen, the pose
# dependence is already on record.
#
# If a future parameter is NOT rigid-invariant -- anything that reads an
# absolute coordinate, a world axis, or a distance to a fixed origin -- this is
# the check that will catch it, and the answer will be to state the frame that
# parameter is defined in, not to loosen the tolerance.
#
# Output: results/verify/pose_invariance.csv, plus the console report.
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

TOL <- 1e-9

repairs <- read_pose_repairs()
raw <- read_scar_orientation()

if (!nrow(repairs)) {
  cat("no pose repairs stored -- nothing to check\n")
  quit(save = "no")
}

# A random rotation, via QR of a Gaussian matrix with the sign fix that makes
# the result uniform on SO(3).
random_rotation <- function() {
  q <- qr(matrix(rnorm(9), 3, 3))
  R <- qr.Q(q)
  R <- R %*% diag(sign(diag(qr.R(q))))
  if (det(R) < 0) R[, 1] <- -R[, 1]
  R
}

# Every scalar the parameter scripts derive from one specimen's scars.
params_of <- function(sp) {
  if (sp$n_kept < 2) return(NULL)
  V <- sp$v_hat
  Tv <- eig_desc(orientation_tensor(V))
  out <- c(SPI = sqrt(sum(colMeans(V)^2)),
           ER = 1 - Tv$lam[2] / Tv$lam[1],
           IR = Tv$lam[3] / Tv$lam[1])
  if (sp$n_good >= 3) {
    U <- sp$r_hat[sp$good, , drop = FALSE]
    W <- V[sp$good, , drop = FALSE]
    e <- eig_desc(orientation_tensor(U))
    n_hat <- e$vec[, 3]
    cosa <- pmin(pmax(rowSums(project_to_plane(W, n_hat) *
                              project_to_plane(U, n_hat)), -1), 1)
    pra <- asin(pmin(pmax(abs(as.vector(W %*% n_hat)), 0), 1)) * 180 / pi
    out <- c(out,
             gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_,
             CPI = median(acos(cosa) * 180 / pi, na.rm = TRUE),
             PRA = median(pra))
  }
  out
}

set.seed(PROJECT_SEED)
rows <- lapply(repairs$ID, function(id) {
  g <- raw[raw$ID == id, , drop = FALSE]
  base <- params_of(derive_scar_vectors(g))

  R <- random_rotation()
  tv <- rnorm(3, sd = 50)
  h <- g
  for (cs in list(c("Start_X", "Start_Y", "Start_Z"), c("End_X", "End_Y", "End_Z"))) {
    M <- as.matrix(h[, cs])
    storage.mode(M) <- "double"
    h[, cs] <- sweep(M %*% t(R), 2, tv, "+")
  }
  moved <- params_of(derive_scar_vectors(h))

  # reported, not required: align_svd's own frame (see the header)
  a1 <- align_svd(g)
  a2 <- align_svd(h)

  tibble::tibble(
    ID = id,
    parameter = c(names(base), "align_svd frame"),
    delivered = c(base, NA_real_),
    rigidly_moved = c(moved, NA_real_),
    abs_diff = c(abs(base - moved),
                 max(abs(a1$S - a2$S), abs(a1$D - a2$D), abs(a1$L - a2$L))),
    required = c(rep(TRUE, length(base)), FALSE))
})
tbl <- dplyr::bind_rows(rows)
tbl$ok <- !tbl$required | tbl$abs_diff <= TOL

cat("=== pose invariance: a rigid transform must not move any parameter ===\n")
cat(sprintf("  %d repaired specimen%s, %d required checks, tolerance %.0e\n\n",
            nrow(repairs), if (nrow(repairs) == 1L) "" else "s",
            sum(tbl$required), TOL))
print(as.data.frame(tbl[, c("ID", "parameter", "delivered", "rigidly_moved",
                            "abs_diff", "required", "ok")]),
      row.names = FALSE, digits = 8)

n_bad <- sum(!tbl$ok)
cat(sprintf("\n  %d of %d required checks pass\n",
            sum(tbl$ok & tbl$required), sum(tbl$required)))
if (any(!tbl$required)) {
  cat("  align_svd's own frame is pose-dependent by design (its normal[3] < 0\n")
  cat("  convention follows the world z axis) and is reported, not required.\n")
  cat("  Nothing in the analysis reads those coordinates.\n")
}
if (n_bad) {
  cat("  FAILED -- a parameter here depends on the specimen's pose. Applying a\n")
  cat("  repair would move it, so the repair cannot be switched on until the\n")
  cat("  frame that parameter is defined in has been stated.\n")
} else {
  cat("  every parameter is rigid-invariant: the repairs cannot move a recorded result\n")
}

save_result(tbl, "pose_invariance.csv", "verify")
if (n_bad) quit(save = "no", status = 1L)
