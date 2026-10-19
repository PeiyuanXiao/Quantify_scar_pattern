# pair_mean.R -- the SP-SPHARM features of a core (base R only): the pair-mean
# spectra of the removal directions and of the start vectors, and the cross
# spectrum of the two.
#
# Pair mean. For every degree l, the mean of the Legendre polynomial
# P_l(u_i . u_j) over the distinct pairs of a set of unit vectors, the
# self-pairs left out:
#
#   rho_l = sqrt((2l + 1) / 2) * 1 / (n (n - 1)) * sum_{i != j} P_l(u_i . u_j),
#   l = 1..6,
#
# with P_l from the three-term recursion
#   (l + 1) P_{l+1}(x) = (2l + 1) x P_l(x) - l P_{l-1}(x),  P_0 = 1, P_1 = x.
#
# Cross spectrum. With v_i the unit direction and u_i the unit start vector of
# scar i (only the scars with both defined; rows aligned):
#
#   same_l = sqrt((2l + 1) / 2) * 1 / n * sum_i P_l(v_i . u_i),
#   diff_l = sqrt((2l + 1) / 2) * 1 / (n (n - 1)) * sum_{i != j} P_l(v_i . u_j),
#
# same_l a mean over single scars (each direction with its own start vector),
# diff_l a mean over pairs of scars (a direction with the start vector of
# another scar), over all n (n - 1) ordered pairs. By the addition theorem the
# direction and start coefficients multiplied degree by degree and summed over
# m are proportional to sum_{i, j} P_l(v_i . u_j); same_l and diff_l are its
# single-scar and pair parts, each averaged.
#
# A core gives two sets of unit vectors: the removal directions v_hat, and the
# start vectors r_hat (each start minus the centroid of all the core's starts,
# normalised; the derivation of derive_scar_vectors()). The 22 features
# (PM_FEATURES), in this order:
#   dir_1..dir_6      directions, degrees 1-6
#   start_2..start_6  starts, degrees 2-6
#   same_1..same_6    cross spectrum, single scars, degrees 1-6
#   diff_2..diff_6    cross spectrum, pairs of scars, degrees 2-6
# Left out, because each contains a term that changes with the scar count:
#   start_1  measured from their own centroid the start vectors sum to nearly
#            zero, so its pair mean is close to -1 / (n - 1)
#   diff_1   sum_{i, j} v_i . u_j = (sum_i v_i) . (sum_j u_j), so
#              diff_1 = -same_1 / (n - 1) + w_1 (sum_i v_i) . (sum_j u_j) / (n (n - 1)),
#            w_1 = sqrt(3 / 2); the first term changes with n.
#            pair_mean_diff1() returns it (for the false-positive check).
# n < 3 gives NA.
#
# Properties:
#   * rho_l and diff_l are U-statistics of order 2, same_l a mean over single
#     scars (Hoeffding 1948): for scars drawn independently from one pattern
#     their expectation does not depend on n.
#   * For directions uniform on the sphere every degree of rho_l has
#     expectation 0; so do same_l and diff_l when the directions and the start
#     vectors are independent and uniform. The terms of each mean are then
#     uncorrelated with Var P_l = 1 / (2l + 1), so the weight sqrt((2l + 1) / 2)
#     gives every degree of a block the same variance under randomness:
#     1 / (n (n - 1)) for rho_l, 1 / (2n) for same_l, 1 / (2n (n - 1)) for diff_l.
#   * The power spectrum. For coefficients a_lm = w_l mean_i Y_lm(u_i)
#     (orthonormal real harmonics, kernel weight w_l) the addition theorem,
#     sum_m Y_lm(x) Y_lm(y) = (2l + 1) / (4 pi) P_l(x . y), gives
#       P_l = sum_m a_lm^2 = w_l^2 (2l + 1) / (4 pi) (1 / n + (n - 1) / n rho_l),
#     rho_l unweighted: the n self-pairs contribute 1 / n, a share that changes
#     with n; the pair mean is the power spectrum without them.
#   * Directions, degree 1: rho_1 = sqrt(3 / 2) (n SPI^2 - 1) / (n - 1).
#
#   pair_mean(U)                                    # n x 3 unit rows -> rho_1..rho_6
#   pair_mean_cross(V, U)                           # aligned rows -> same_1..6, diff_1..6
#   pair_mean_features(scars)                       # one core: Start_X ... End_Z rows
#   pair_mean_features(list(v_hat = V, r_hat = R))  # the output of derive_scar_vectors()
#   pair_mean_diff1(scars)                          # diff_1 of one core, either form

PM_LMAX     <- 6L
PM_W        <- sqrt((2 * (1:6) + 1) / 2)
PM_DIR      <- paste0("dir_", 1:6)
PM_START    <- paste0("start_", 2:6)
PM_SAME     <- paste0("same_", 1:6)
PM_DIFF     <- paste0("diff_", 2:6)
PM_FEATURES <- c(PM_DIR, PM_START, PM_SAME, PM_DIFF)

.PM_LEN_MIN    <- 1e-10   # = SCAR_LEN_MIN
.PM_RADIUS_MIN <- 1e-12   # = SCAR_RADIUS_MIN
.PM_UNIT_TOL   <- 1e-6    # a row of U may differ from length 1 by this much

#' The pair-mean spectrum of a set of unit vectors
#'
#' @param U        n x 3 matrix of unit row vectors.
#' @param lmax     highest degree.
#' @param weighted TRUE multiplies degree l by sqrt((2l + 1) / 2).
#'
#' @return A named vector rho_1..rho_lmax; NA when n < 3.
pair_mean <- function(U, lmax = PM_LMAX, weighted = TRUE) {
  U <- as.matrix(U)
  storage.mode(U) <- "double"
  lmax <- as.integer(lmax)
  if (ncol(U) != 3L)
    stop("U must be n x 3", call. = FALSE)
  if (length(lmax) != 1L || is.na(lmax) || lmax < 1L)
    stop("lmax must be a single integer >= 1", call. = FALSE)
  if (anyNA(U))
    stop("U has missing values", call. = FALSE)
  out <- rep(NA_real_, lmax)
  names(out) <- paste0("rho_", seq_len(lmax))
  n <- nrow(U)
  if (n < 3L) return(out)
  if (any(abs(sqrt(rowSums(U^2)) - 1) > .PM_UNIT_TOL))
    stop("the rows of U must be unit vectors", call. = FALSE)

  G <- tcrossprod(U)
  G[G > 1] <- 1
  G[G < -1] <- -1
  diag(G) <- 1                 # the self-pairs: P_l(1) = 1, removed below as n
  s <- numeric(lmax)
  p0 <- 1
  p1 <- G
  s[1] <- sum(p1)
  if (lmax > 1L) for (l in 1:(lmax - 1L)) {
    p2 <- ((2 * l + 1) * G * p1 - l * p0) / (l + 1)
    s[l + 1L] <- sum(p2)
    p0 <- p1
    p1 <- p2
  }
  out[] <- (s - n) / (n * (n - 1))
  if (weighted) out <- out * sqrt((2 * seq_len(lmax) + 1) / 2)
  out
}

#' The cross spectrum of the directions and the start vectors of a core
#'
#' @param V        n x 3 unit directions, one row per scar.
#' @param U        n x 3 unit start vectors, row i the same scar as row i of V.
#'   Scars with an NA in either row are left out.
#' @param lmax     highest degree.
#' @param weighted TRUE multiplies degree l by sqrt((2l + 1) / 2).
#'
#' @return A list: `same` (same_1..same_lmax), `diff` (diff_1..diff_lmax) and
#'   `n` (scars used); same and diff are NA when n < 3.
pair_mean_cross <- function(V, U, lmax = PM_LMAX, weighted = TRUE) {
  V <- as.matrix(V)
  U <- as.matrix(U)
  storage.mode(V) <- "double"
  storage.mode(U) <- "double"
  lmax <- as.integer(lmax)
  if (ncol(V) != 3L || ncol(U) != 3L)
    stop("V and U must be n x 3", call. = FALSE)
  if (nrow(V) != nrow(U))
    stop("V and U must have one row per scar, in the same order", call. = FALSE)
  if (length(lmax) != 1L || is.na(lmax) || lmax < 1L)
    stop("lmax must be a single integer >= 1", call. = FALSE)
  ok <- stats::complete.cases(V) & stats::complete.cases(U)
  V <- V[ok, , drop = FALSE]
  U <- U[ok, , drop = FALSE]
  n <- nrow(V)
  same <- rep(NA_real_, lmax)
  diff <- rep(NA_real_, lmax)
  names(same) <- paste0("same_", seq_len(lmax))
  names(diff) <- paste0("diff_", seq_len(lmax))
  if (n < 3L) return(list(same = same, diff = diff, n = n))
  if (any(abs(sqrt(rowSums(V^2)) - 1) > .PM_UNIT_TOL) ||
      any(abs(sqrt(rowSums(U^2)) - 1) > .PM_UNIT_TOL))
    stop("the rows of V and U must be unit vectors", call. = FALSE)

  C <- tcrossprod(V, U)        # C[i, j] = v_i . u_j
  C[C > 1] <- 1
  C[C < -1] <- -1
  p0 <- 1
  p1 <- C
  same[1] <- mean(diag(p1))
  diff[1] <- (sum(p1) - sum(diag(p1))) / (n * (n - 1))
  if (lmax > 1L) for (l in 1:(lmax - 1L)) {
    p2 <- ((2 * l + 1) * C * p1 - l * p0) / (l + 1)
    same[l + 1L] <- mean(diag(p2))
    diff[l + 1L] <- (sum(p2) - sum(diag(p2))) / (n * (n - 1))
    p0 <- p1
    p1 <- p2
  }
  if (weighted) {
    w <- sqrt((2 * seq_len(lmax) + 1) / 2)
    same <- same * w
    diff <- diff * w
  }
  list(same = same, diff = diff, n = n)
}

#' The 22 SP-SPHARM features of a core
#'
#' @param core One core, in either of two forms:
#'   * a data frame (or matrix) of its scars with columns Start_X, Start_Y,
#'     Start_Z, End_X, End_Y, End_Z -- the form the scar workbook arrives in;
#'   * a list with `v_hat` (unit directions) and `r_hat` (unit start vectors),
#'     one row per scar in the same order -- the output of
#'     derive_scar_vectors(). Rows of r_hat that are NA (no defined radius) are
#'     left out of the start and cross features.
#'
#' @return A named vector of length 22 (PM_FEATURES): dir_1..dir_6,
#'   start_2..start_6, same_1..same_6, diff_2..diff_6.
pair_mean_features <- function(core) {
  vec <- .pm_vectors(core)
  R <- vec$r_hat[stats::complete.cases(vec$r_hat), , drop = FALSE]
  cr <- pair_mean_cross(vec$v_hat, vec$r_hat)
  out <- c(pair_mean(vec$v_hat), pair_mean(R)[-1], cr$same, cr$diff[-1])
  names(out) <- PM_FEATURES
  out
}

#' diff_1 of a core: the degree-1 cross term over pairs of scars, left out of
#' PM_FEATURES (it contains -same_1 / (n - 1))
#'
#' @param core One core, in either form of pair_mean_features().
#' @return diff_1 (weighted); NA when fewer than 3 scars have both vectors.
pair_mean_diff1 <- function(core) {
  vec <- .pm_vectors(core)
  pair_mean_cross(vec$v_hat, vec$r_hat, lmax = 1L)$diff[[1]]
}

# ---- the unit vectors of a core --------------------------------------------------
# v_hat and r_hat, one row per kept scar, rows aligned; r_hat is NA where the
# radius is not defined. The derivation chain of derive_scar_vectors()
# (geometry.R), restated in base R so this file stands alone.
.pm_vectors <- function(core) {
  if (is.list(core) && !is.data.frame(core)) {
    if (is.null(core$v_hat) || is.null(core$r_hat))
      stop("a list core needs v_hat and r_hat", call. = FALSE)
    V <- as.matrix(core$v_hat)
    R <- as.matrix(core$r_hat)
    storage.mode(V) <- "double"
    storage.mode(R) <- "double"
    if (ncol(V) != 3L || ncol(R) != 3L)
      stop("v_hat and r_hat must be n x 3", call. = FALSE)
    if (nrow(V) != nrow(R))
      stop("v_hat and r_hat must have one row per scar", call. = FALSE)
    return(list(v_hat = V, r_hat = R))
  }

  if (!is.data.frame(core) && !is.matrix(core))
    stop("core must be a scar table (Start_X ... End_Z) or a list(v_hat, r_hat)",
         call. = FALSE)
  need <- c("Start_X", "Start_Y", "Start_Z", "End_X", "End_Y", "End_Z")
  miss <- setdiff(need, colnames(core))
  if (length(miss))
    stop("scar table lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  S <- as.matrix(core[, need[1:3], drop = FALSE])
  v <- as.matrix(core[, need[4:6], drop = FALSE])
  storage.mode(S) <- "double"
  storage.mode(v) <- "double"
  v <- v - S

  L <- sqrt(rowSums(v^2))
  keep <- L > .PM_LEN_MIN
  S <- S[keep, , drop = FALSE]
  V <- v[keep, , drop = FALSE] / L[keep]

  r <- sweep(S, 2, colMeans(S))
  rn <- sqrt(rowSums(r^2))
  good <- rn > .PM_RADIUS_MIN
  R <- matrix(NA_real_, nrow(r), 3L)
  R[good, ] <- r[good, , drop = FALSE] / rn[good]
  list(v_hat = V, r_hat = R)
}