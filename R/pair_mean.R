# pair_mean.R -- the pair-mean spectrum of a set of unit vectors (base R only):
# for every degree l, the mean of the Legendre polynomial P_l(u_i . u_j) over
# the distinct pairs of vectors, the self-pairs left out.
#
#   rho_l = sqrt((2l + 1) / 2) * 1 / (n (n - 1)) * sum_{i != j} P_l(u_i . u_j),
#   l = 1..6,
#
# with P_l from the three-term recursion
#   (l + 1) P_{l+1}(x) = (2l + 1) x P_l(x) - l P_{l-1}(x),  P_0 = 1, P_1 = x.
#
# A core gives two sets of unit vectors: the removal directions v_hat, and the
# start vectors r_hat (each start minus the centroid of all the core's starts,
# normalised; the derivation of derive_scar_vectors()). The 11 features are
# dir_1..dir_6 (directions, degrees 1-6) and start_2..start_6 (starts, degrees
# 2-6). Start degree 1 is left out: measured from their own centroid the start
# vectors sum to nearly zero, so its pair mean is close to -1 / (n - 1) and
# records mainly the scar count. n < 3 gives NA.
#
# Properties:
#   * rho_l is a U-statistic of order 2 (Hoeffding 1948): for vectors drawn
#     independently from one pattern its expectation does not depend on n.
#   * For directions uniform on the sphere every degree has expectation 0.
#     Distinct pairs are then uncorrelated and Var P_l(u_i . u_j) = 1 / (2l + 1),
#     so the unweighted pair mean has variance 2 / ((2l + 1) n (n - 1)); the
#     weight sqrt((2l + 1) / 2) makes the variance 1 / (n (n - 1)) at every
#     degree.
#   * The power spectrum. For coefficients a_lm = w_l mean_i Y_lm(u_i)
#     (orthonormal real harmonics, kernel weight w_l) the addition theorem,
#     sum_m Y_lm(x) Y_lm(y) = (2l + 1) / (4 pi) P_l(x . y), gives
#       P_l = sum_m a_lm^2 = w_l^2 (2l + 1) / (4 pi) (1 / n + (n - 1) / n rho_l),
#     rho_l unweighted: the n self-pairs contribute 1 / n, a share that changes
#     with n; the pair mean is the power spectrum without them.
#   * Directions, degree 1: rho_1 = sqrt(3 / 2) (n SPI^2 - 1) / (n - 1).
#
#   pair_mean(U)                                    # n x 3 unit rows -> rho_1..rho_6
#   pair_mean_features(scars)                       # one core: Start_X ... End_Z rows
#   pair_mean_features(list(v_hat = V, r_hat = R))  # the output of derive_scar_vectors()

PM_LMAX     <- 6L
PM_W        <- sqrt((2 * (1:6) + 1) / 2)
PM_FEATURES <- c(paste0("dir_", 1:6), paste0("start_", 2:6))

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

#' The 11 pair-mean features of a core
#'
#' @param core One core, in either of two forms:
#'   * a data frame (or matrix) of its scars with columns Start_X, Start_Y,
#'     Start_Z, End_X, End_Y, End_Z -- the form the scar workbook arrives in;
#'   * a list with `v_hat` (unit directions) and `r_hat` (unit start vectors),
#'     one row per scar -- the output of derive_scar_vectors(). Rows of r_hat
#'     that are NA (no defined radius) are left out.
#'
#' @return A named vector of length 11: dir_1..dir_6, start_2..start_6.
pair_mean_features <- function(core) {
  vec <- .pm_vectors(core)
  out <- c(pair_mean(vec$v_hat), pair_mean(vec$r_hat)[-1])
  names(out) <- PM_FEATURES
  out
}

# ---- the unit vectors of a core --------------------------------------------------
# The derivation chain of derive_scar_vectors() (geometry.R), restated in base
# R so this file stands alone.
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
    return(list(v_hat = V, r_hat = R[stats::complete.cases(R), , drop = FALSE]))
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
  list(v_hat = V, r_hat = r[good, , drop = FALSE] / rn[good])
}