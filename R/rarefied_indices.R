# rarefied_indices.R -- the rarefied indices: SPI, ER and IR read m scars at a
# time (base R only).
#
# Every combination of m scars on a core is taken (m = 3 by default), each index
# is computed on every combination, and each is averaged over the combinations.
# Every scar enters the computation; m is only the number each computation
# uses. For scars drawn independently from one pattern the mean over all
# m-subsets is the U-statistic of order m, whose expectation does not depend on
# the scar count n. If C(n, m) > max_comb, max_comb distinct combinations are
# drawn at random under a fixed seed, and the random stream of the caller is
# restored. n == m gives the raw values; n < m gives NA.
#
#   rarefied_indices(scars)          # one core: Start_X ... End_Z rows
#   do.call(rbind, lapply(split(scar_table, scar_table$ID), rarefied_indices))

RAREFIED_SEED <- 2226L        # = PROJECT_SEED

.RAREFIED_LEN_MIN <- 1e-10    # = SCAR_LEN_MIN

#' The rarefied indices of a core: SPI, ER and IR averaged over its
#' combinations of m scars
#'
#' @param core One core, in any of three forms:
#'   * a data frame (or matrix) of its scars with columns Start_X, Start_Y,
#'     Start_Z, End_X, End_Y, End_Z -- the form the scar workbook arrives in;
#'   * a list with `S` (n x 3 start points) and `V` (n x 3 removal vectors,
#'     any length) -- the form the gradient generator returns;
#'   * a list with `v_hat` (n x 3 unit vectors, one row per scar), used as
#'     given -- the output of derive_scar_vectors(), or vectors simulated
#'     directly.
#' @param m        scars per combination; 3 (the default) gives rarefied SPI,
#'   rarefied ER and rarefied IR.
#' @param max_comb largest number of combinations used. Above it, max_comb
#'   distinct combinations are drawn at random.
#' @param seed     seed for that draw. The caller's random stream is restored
#'   afterwards. NULL draws from the current stream instead (for simulations
#'   that set their own seed once).
#'
#' @return A one-row data frame: `rarefied_SPI`, `rarefied_ER`, `rarefied_IR`
#'   (the mean of each index over the combinations), `n_scar` (scars used), `n_comb`
#'   (combinations averaged) and `enumerated` (TRUE if every combination was
#'   used, NA when n < m). Rows of several cores bind with rbind().
rarefied_indices <- function(core, m = 3L, max_comb = 2000L, seed = RAREFIED_SEED) {
  m <- as.integer(m)
  max_comb <- as.integer(max_comb)
  if (length(m) != 1L || is.na(m) || m < 3L)
    stop("m must be a single integer >= 3", call. = FALSE)
  if (length(max_comb) != 1L || is.na(max_comb) || max_comb < 1L)
    stop("max_comb must be a single integer >= 1", call. = FALSE)

  vec <- .rarefied_vectors(core)
  n <- nrow(vec$v_hat)

  if (n < m)
    return(.rarefied_row(rep(NA_real_, 3L), n, 0L, NA))

  if (!is.null(seed)) {
    .rarefied_seed_on(seed)
    on.exit(.rarefied_seed_off(), add = TRUE)
  }
  cmb <- .rarefied_combinations(n, m, max_comb)
  val <- .rarefied_on_combinations(vec$v_hat, cmb$idx)

  out <- colMeans(val, na.rm = TRUE)
  out[is.nan(out)] <- NA_real_
  .rarefied_row(out, n, nrow(cmb$idx), cmb$enumerated)
}

# one row, built directly: data.frame() is too slow for the simulations that
# call this function hundreds of thousands of times
.rarefied_row <- function(v, n, n_comb, enumerated)
  structure(list(rarefied_SPI = unname(v[1]), rarefied_ER = unname(v[2]),
                 rarefied_IR = unname(v[3]),
                 n_scar = as.integer(n), n_comb = as.integer(n_comb),
                 enumerated = as.logical(enumerated)),
            class = "data.frame", row.names = 1L)

# ---- the per-scar vectors ------------------------------------------------------
# The derivation chain of derive_scar_vectors() (geometry.R), restated in
# base R so this file stands alone.
.rarefied_vectors <- function(core) {
  if (is.list(core) && !is.data.frame(core) && !is.null(core$v_hat)) {
    V <- as.matrix(core$v_hat)
    storage.mode(V) <- "double"
    if (ncol(V) != 3L)
      stop("v_hat must be n x 3", call. = FALSE)
    return(list(v_hat = V))
  }

  if (is.data.frame(core) || is.matrix(core)) {
    need <- c("Start_X", "Start_Y", "Start_Z", "End_X", "End_Y", "End_Z")
    miss <- setdiff(need, colnames(core))
    if (length(miss))
      stop("scar table lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
    S <- as.matrix(core[, need[1:3], drop = FALSE])
    v <- as.matrix(core[, need[4:6], drop = FALSE])
    storage.mode(S) <- "double"
    storage.mode(v) <- "double"
    v <- v - S
  } else if (is.list(core) && !is.null(core$S) && !is.null(core$V)) {
    S <- as.matrix(core$S)
    v <- as.matrix(core$V)
    storage.mode(S) <- "double"
    storage.mode(v) <- "double"
  } else {
    stop("core must be a scar table (Start_X ... End_Z), a list(S, V), ",
         "or a list(v_hat)", call. = FALSE)
  }

  L <- sqrt(rowSums(v^2))
  keep <- L > .RAREFIED_LEN_MIN
  list(v_hat = v[keep, , drop = FALSE] / L[keep])
}

# ---- which combinations --------------------------------------------------------
# Returns idx, a K x m matrix of scar indices (one combination per row, sorted
# within the row), and whether it is the full enumeration.
#
# Three regimes, all uniform over combinations and all without repetition:
#   C(n, m) <= max_comb        every combination
#   C(n, m) <= 20 * max_comb   list them all, then keep max_comb of the rows
#   larger                     draw random m-subsets until max_comb distinct
# The middle regime exists because rejection sampling slows down when nearly
# every combination is wanted; the last because listing C(40, 5) = 658,008
# rows to keep 2,000 is wasteful.
.rarefied_combn_cache <- new.env(parent = emptyenv())

.rarefied_all_combinations <- function(n, m) {
  key <- paste(n, m)
  if (is.null(.rarefied_combn_cache[[key]]))
    .rarefied_combn_cache[[key]] <- t(utils::combn(n, m))
  .rarefied_combn_cache[[key]]
}

.rarefied_combinations <- function(n, m, max_comb) {
  total <- choose(n, m)
  if (total <= max_comb)
    return(list(idx = .rarefied_all_combinations(n, m), enumerated = TRUE))

  if (total <= 20 * max_comb) {
    all <- .rarefied_all_combinations(n, m)
    rows <- sort(sample.int(nrow(all), max_comb))
    return(list(idx = all[rows, , drop = FALSE], enumerated = FALSE))
  }

  idx <- matrix(integer(0), 0L, m)
  keys <- character(0)
  while (nrow(idx) < max_comb) {
    k <- max_comb - nrow(idx) + 16L
    draw <- .rarefied_random_subsets(k, n, m)
    dkey <- do.call(paste, c(as.data.frame(draw), sep = "."))
    fresh <- !duplicated(dkey) & !(dkey %in% keys)
    idx <- rbind(idx, draw[fresh, , drop = FALSE])
    keys <- c(keys, dkey[fresh])
  }
  list(idx = idx[seq_len(max_comb), , drop = FALSE], enumerated = FALSE)
}

# k independent uniform m-subsets of 1..n, one per row, sorted within the row:
# each row is the first m entries of a random permutation of 1..n.
.rarefied_random_subsets <- function(k, n, m) {
  row <- rep(seq_len(k), times = n)
  col <- rep(seq_len(n), each = k)
  perm <- matrix(col[order(row, stats::runif(k * n))], k, n, byrow = TRUE)
  sel <- as.vector(perm[, seq_len(m), drop = FALSE])
  matrix(sel[order(rep(seq_len(k), m), sel)], k, m, byrow = TRUE)
}

# ---- the three indices on every combination at once ------------------------------
# V     n x 3 unit directions
# idx   K x m scar indices
# Returns a K x 3 matrix, one row per combination.
.rarefied_on_combinations <- function(V, idx) {
  K <- nrow(idx)
  m <- ncol(idx)
  pick <- function(M, j) matrix(M[idx, j], K, m)

  # directions: SPI from the resultant, ER and IR from T_K
  x <- pick(V, 1L); y <- pick(V, 2L); z <- pick(V, 3L)
  spi <- sqrt(rowMeans(x)^2 + rowMeans(y)^2 + rowMeans(z)^2)
  lam <- .sym3_eigenvalues(rowMeans(x * x), rowMeans(y * y), rowMeans(z * z),
                           rowMeans(x * y), rowMeans(x * z), rowMeans(y * z))
  lam <- pmax(lam, 0)                      # as spharmlithic::compute_EI
  ok1 <- lam[, 1] > 1e-10
  er <- ifelse(ok1, 1 - lam[, 2] / lam[, 1], NA_real_)
  ir <- ifelse(ok1, lam[, 3] / lam[, 1], NA_real_)

  cbind(SPI = spi, ER = er, IR = ir)
}

# Eigenvalues, descending, of many symmetric 3 x 3 matrices at once, one per
# element of the six input vectors (Smith 1961, the trigonometric solution of
# the characteristic cubic). The arccos loses digits when two eigenvalues
# nearly coincide (|det(B)/2| near 1), so those few matrices go to eigen()
# instead; everywhere else the two agree to rounding error. Returns a K x 3
# matrix.
.sym3_eigenvalues <- function(a11, a22, a33, a12, a13, a23) {
  q  <- (a11 + a22 + a33) / 3
  p2 <- (a11 - q)^2 + (a22 - q)^2 + (a33 - q)^2 +
        2 * (a12^2 + a13^2 + a23^2)
  p  <- sqrt(p2 / 6)
  flat <- !(p > 0)                          # all three eigenvalues equal to q
  p[flat] <- 1
  b11 <- (a11 - q) / p; b22 <- (a22 - q) / p; b33 <- (a33 - q) / p
  b12 <- a12 / p;       b13 <- a13 / p;       b23 <- a23 / p
  detb <- b11 * (b22 * b33 - b23 * b23) -
          b12 * (b12 * b33 - b23 * b13) +
          b13 * (b12 * b23 - b22 * b13)
  r <- pmin(pmax(detb / 2, -1), 1)
  phi <- acos(r) / 3
  l1 <- q + 2 * p * cos(phi)
  l3 <- q + 2 * p * cos(phi + 2 * pi / 3)
  l2 <- 3 * q - l1 - l3
  l1[flat] <- q[flat]; l2[flat] <- q[flat]; l3[flat] <- q[flat]
  out <- cbind(l1, l2, l3)

  near <- which(!flat & abs(r) > 1 - 1e-6)
  for (i in near) {
    A <- matrix(c(a11[i], a12[i], a13[i],
                  a12[i], a22[i], a23[i],
                  a13[i], a23[i], a33[i]), 3L, 3L)
    out[i, ] <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  }
  out
}

# ---- the seed, without side effects ------------------------------------------------
.rarefied_rng <- new.env(parent = emptyenv())

.rarefied_seed_on <- function(seed) {
  .rarefied_rng$had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (.rarefied_rng$had) .rarefied_rng$old <- get(".Random.seed", envir = globalenv())
  set.seed(seed)
}

.rarefied_seed_off <- function() {
  if (isTRUE(.rarefied_rng$had)) {
    assign(".Random.seed", .rarefied_rng$old, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }
}

