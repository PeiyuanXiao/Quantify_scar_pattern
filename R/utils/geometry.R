# R/utils/geometry.R -- vector derivation, orientation tensors, align_svd.
#
# The derivation chain shared by every debitage parameter, for one specimen:
#
#   v      = End - Start                the removal vector
#   L      = |v|                        scar length
#   v_hat  = v / L                      unit removal direction (L > SCAR_LEN_MIN)
#   c      = mean(Start)                start-cloud centroid
#   r      = Start - c                  start radius
#   r_hat  = r / |r|                    unit start radius (|r| > SCAR_RADIUS_MIN)
#
# c is the centroid of the RETAINED starts (those that survive the L filter),
# which is what the Python originals did.

unit_rows <- function(M) {
  n <- sqrt(rowSums(M^2))
  out <- matrix(0, nrow(M), ncol(M))
  ok <- n > 0
  out[ok, ] <- M[ok, , drop = FALSE] / n[ok]
  out
}

# Derive v / L / v_hat / c / r / r_hat for the scars of one specimen.
#
# g   data frame of scars for one specimen (Start_*/End_* columns)
#
# Returns a list in which `keep` indexes the scars with a usable direction and
# `good` indexes, WITHIN the kept set, the scars with a defined radius.
derive_scar_vectors <- function(g) {
  S0 <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  E0 <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
  storage.mode(S0) <- "double"
  storage.mode(E0) <- "double"
  v <- E0 - S0
  L <- sqrt(rowSums(v^2))
  keep <- L > SCAR_LEN_MIN

  S <- S0[keep, , drop = FALSE]
  v <- v[keep, , drop = FALSE]
  L <- L[keep]
  v_hat <- if (nrow(v)) v / L else v

  cen <- if (nrow(S)) colMeans(S) else c(NA_real_, NA_real_, NA_real_)
  r <- if (nrow(S)) sweep(S, 2, cen) else S
  rn <- sqrt(rowSums(r^2))
  good <- rn > SCAR_RADIUS_MIN
  r_hat <- matrix(NA_real_, nrow(r), 3)
  if (any(good)) r_hat[good, ] <- r[good, , drop = FALSE] / rn[good]

  list(S = S, v = v, L = L, v_hat = v_hat,
       c = cen, r = r, r_norm = rn, r_hat = r_hat,
       keep = keep, good = good,
       n_scar = length(keep), n_kept = nrow(S), n_good = sum(good))
}

# Split a stacked scar table into one entry per specimen, in file order.
specimen_vectors <- function(raw) {
  ids <- unique(raw$ID)
  out <- lapply(ids, function(sid) {
    g <- raw[raw$ID == sid, , drop = FALSE]
    v <- derive_scar_vectors(g)
    v$ID <- sid
    v$Typology <- as.character(g$Typology[1])
    v$block <- block_of(sid)
    v
  })
  names(out) <- ids
  out
}

# Orientation tensor T = mean_i(u_i u_i^T) of a set of unit row vectors.
orientation_tensor <- function(U) crossprod(U) / nrow(U)

# Eigen-decomposition of a symmetric 3x3, eigenvalues descending.
# Returns lam = c(lam1, lam2, lam3) and vec with columns e1, e2, e3.
eig_desc <- function(TT) {
  e <- eigen(TT, symmetric = TRUE)   # base R already returns decreasing values
  list(lam = as.numeric(e$values), vec = e$vectors)
}

# --- align_svd ---------------------------------------------------------------
# Ported from align_svd.R (H:/SPHARM_analysis/analysis/scripts/r_alignment/) via
# the Python replication in p_block_test.py, now archive/p_block_test.py:74.
# This R form is lifted verbatim from the former bispectrum_plus_startpoint.R
# (later R/bispectrum/02_bispectrum_tests.R, archived 2026-09-29). It is kept
# for R/verify/01_verify_port.R, which checks it against the Python original,
# and for the frame note in R/model_processing/03_pose_invariance.R.
#
# normal -> z, start+end centroid -> origin, main scar axis -> x.

rot_to <- function(a, b) {
  a <- a / sqrt(sum(a^2)); b <- b / sqrt(sum(b^2))
  cc <- sum(a * b)
  if (cc < -1 + 1e-10) {
    perp <- if (abs(a[1]) < 0.9) c(1, 0, 0) else c(0, 1, 0)
    v <- perp - sum(perp * a) * a; v <- v / sqrt(sum(v^2))
    return(2 * outer(v, v) - diag(3))
  }
  if (cc > 1 - 1e-10) return(diag(3))
  v <- c(a[2] * b[3] - a[3] * b[2],
         a[3] * b[1] - a[1] * b[3],
         a[1] * b[2] - a[2] * b[1])
  K <- matrix(c(0, v[3], -v[2], -v[3], 0, v[1], v[2], -v[1], 0), 3, 3)
  diag(3) + K + K %*% K * ((1 - cc) / sum(v^2))
}

align_svd <- function(g) {
  S0 <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  E0 <- as.matrix(g[, c("End_X", "End_Y", "End_Z")])
  storage.mode(S0) <- "double"
  storage.mode(E0) <- "double"
  d <- E0 - S0
  L <- sqrt(rowSums(d^2))
  ok <- L > SCAR_LEN_MIN
  D <- matrix(0, nrow(d), 3)
  D[ok, ] <- d[ok, ] / L[ok]
  normal <- svd(D[ok, , drop = FALSE])$v[, 3]
  normal <- normal / sqrt(sum(normal^2))
  if (normal[3] < 0) normal <- -normal
  R1 <- rot_to(normal, c(0, 0, 1))
  S <- S0 %*% t(R1)
  E <- E0 %*% t(R1)
  Dr <- D %*% t(R1)
  ctr <- colMeans(rbind(S, E))
  S <- sweep(S, 2, ctr)
  main <- svd(Dr[, 1:2])$v[, 1]
  if (sum(main * colMeans(Dr[, 1:2])) < 0) main <- -main
  th <- atan2(main[2], main[1])
  cs <- cos(-th)
  sn <- sin(-th)
  R2 <- matrix(c(cs, sn, 0, -sn, cs, 0, 0, 0, 1), 3, 3)
  list(S = S %*% t(R2), D = Dr %*% t(R2), L = L)
}

# --- the two ring angles, from a centre and a ring plane ----------------------
#
# CPI and PRA are both read off one (centre, normal) pair, and since 2026-09-09
# that pair can come from either of two places -- the start cloud, or the
# specimen's peripheral outline. The formulae do not change with the source, so
# they live here once and cpi.R / pra.R each supply the basis they want.
#
#   r_hat_i = (S_i - centre) / |S_i - centre|
#   CPI_i   = degrees( arccos( unit(v_par_i) . unit(r_par_i) ) )   in-plane
#   PRA_i   = degrees( arcsin( | v_hat_i . n_hat | ) )             out-of-plane
#
# Scars whose start sits on the centre have no defined radius, and scars driven
# exactly along the normal have no in-plane direction; both come back as NA in
# `cpi` rather than as noise.
#
# @param S       scar start points, n x 3
# @param v_hat   unit removal directions, n x 3
# @param centre  the centre radii are measured from
# @param normal  unit normal of the ring plane
ring_angles <- function(S, v_hat, centre, normal) {
  r <- sweep(S, 2, centre)
  rn <- sqrt(rowSums(r^2))
  ok <- rn > SCAR_RADIUS_MIN
  r_hat <- matrix(NA_real_, nrow(r), 3)
  if (any(ok)) r_hat[ok, ] <- r[ok, , drop = FALSE] / rn[ok]
  cosa <- rowSums(project_to_plane(v_hat, normal) *
                  project_to_plane(r_hat, normal))
  list(cpi = acos(pmin(pmax(cosa, -1), 1)) * 180 / pi,
       pra = asin(pmin(pmax(abs(as.vector(v_hat %*% normal)), 0), 1)) * 180 / pi,
       r_defined = ok)
}

# The start-cloud ring basis: the centre and normal CPI/PRA used before
# 2026-09-09, kept because the ideal models have no outline and because
# R/verify/01_verify_port.R checks the ported formula against Python on it.
start_ring_basis <- function(sp) {
  U <- sp$r_hat[sp$good, , drop = FALSE]
  e <- eig_desc(orientation_tensor(U))
  list(centre = sp$c, normal = e$vec[, 3], lam = e$lam,
       gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_)
}

# Project unit row vectors onto the plane with unit normal n, then re-normalise.
#
# Used to strip the out-of-plane component of a removal before its angle to the
# start radius is measured, so the angle reports how centripetal the removal is
# WITHIN the ring plane and nothing else. Rows whose in-plane part vanishes (the
# vector is parallel to n -- a removal driven straight into the plane) have no
# defined projected direction and come back as NA rather than as noise.
project_to_plane <- function(M, n) {
  P <- M - outer(as.vector(M %*% n), n)
  len <- sqrt(rowSums(P^2))
  out <- matrix(NA_real_, nrow(P), 3)
  ok <- !is.na(len) & len > 1e-9
  out[ok, ] <- P[ok, , drop = FALSE] / len[ok]
  out
}
