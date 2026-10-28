# geometry.R -- the vector derivation shared by every parameter, orientation
# tensors, the SVD alignment, the two ring angles and their core summaries.
#
#   v      = End - Start                the removal vector
#   L      = |v|                        scar length
#   v_hat  = v / L                      unit removal direction (L > SCAR_LEN_MIN)
#   c      = mean(Start)                start-cloud centroid of the retained starts
#   r      = Start - c                  start radius
#   r_hat  = r / |r|                    unit start radius (|r| > SCAR_RADIUS_MIN)

unit_rows <- function(M) {
  n <- sqrt(rowSums(M^2))
  out <- matrix(0, nrow(M), ncol(M))
  ok <- n > 0
  out[ok, ] <- M[ok, , drop = FALSE] / n[ok]
  out
}

# v / L / v_hat / c / r / r_hat for the scars of one specimen. `keep` indexes
# the scars with a usable direction; `good` indexes, within the kept set, the
# scars with a defined radius.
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
# normal -> z, start+end centroid -> origin, main scar axis -> x.

cross3 <- function(a, b) {
  c(a[2] * b[3] - a[3] * b[2],
    a[3] * b[1] - a[1] * b[3],
    a[1] * b[2] - a[2] * b[1])
}

rot_to <- function(a, b) {
  a <- a / sqrt(sum(a^2)); b <- b / sqrt(sum(b^2))
  cc <- sum(a * b)
  if (cc < -1 + 1e-10) {
    perp <- if (abs(a[1]) < 0.9) c(1, 0, 0) else c(0, 1, 0)
    v <- perp - sum(perp * a) * a; v <- v / sqrt(sum(v^2))
    return(2 * outer(v, v) - diag(3))
  }
  if (cc > 1 - 1e-10) return(diag(3))
  v <- cross3(a, b)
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
#   r_hat_i = (S_i - centre) / |S_i - centre|
#   CPI_i   = degrees( arccos( unit(v_par_i) . unit(r_par_i) ) )   in-plane
#   PRA_i   = degrees( arcsin( | v_hat_i . n_hat | ) )             out-of-plane
#
# Scars whose start sits on the centre have no defined radius, and scars driven
# exactly along the normal have no in-plane direction; both come back as NA in
# `cpi`.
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

# --- core summaries of the ring angles ----------------------------------------
#
# Gini mean difference: the mean of |x_i - x_j| over all pairs of the values
# (missing values dropped), NA below two values. Equals mean(stats::dist(x)).
gini_md <- function(x) {
  x <- sort(x[!is.na(x)])
  n <- length(x)
  if (n < 2L) return(NA_real_)
  2 * sum((2 * seq_len(n) - n - 1) * x) / (n * (n - 1))
}

# Location and spread of the per-scar CPI and PRA of one core: mean, median,
# Gini mean difference and IQR (stats::IQR, type 7) of each, missing CPI dropped.
ring_angle_summary <- function(cpi, pra) c(
  CPI_mean = mean(cpi, na.rm = TRUE), CPI_median = stats::median(cpi, na.rm = TRUE),
  CPI_GMD = gini_md(cpi), CPI_IQR = stats::IQR(cpi, na.rm = TRUE),
  PRA_mean = mean(pra, na.rm = TRUE), PRA_median = stats::median(pra, na.rm = TRUE),
  PRA_GMD = gini_md(pra), PRA_IQR = stats::IQR(pra, na.rm = TRUE))

# The start-cloud ring basis: the centroid of the starts and the normal of
# their radius tensor.
start_ring_basis <- function(sp) {
  U <- sp$r_hat[sp$good, , drop = FALSE]
  e <- eig_desc(orientation_tensor(U))
  list(centre = sp$c, normal = e$vec[, 3], lam = e$lam,
       gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_)
}

# Project unit row vectors onto the plane with unit normal n and re-normalise.
# Rows whose in-plane part vanishes come back as NA.
project_to_plane <- function(M, n) {
  P <- M - outer(as.vector(M %*% n), n)
  len <- sqrt(rowSums(P^2))
  out <- matrix(NA_real_, nrow(P), 3)
  ok <- !is.na(len) & len > 1e-9
  out[ok, ] <- P[ok, , drop = FALSE] / len[ok]
  out
}
