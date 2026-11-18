# outlines.R -- reading the peripheral outlines of the cores
# (data/raw/outlines.csv) and relating scar starts to them.
#
# data/raw/outlines.csv holds one closed outline per core, one row per point:
# ID (the core ID of the scar workbook), point (order along the periphery,
# from 1), X, Y, Z. The outlines are in the same coordinate system as the scar
# coordinates of Scar_orientation_data.xlsx, and the first point is not
# repeated at the end. Every quantity fed from here is scale-free or compared
# only with the same core's own scars.

OUTLINES_CSV <- function() raw_path("outlines.csv")

#' Read every outline of data/raw/outlines.csv.
#'
#' @param path  the outline table
#' @return a list named by core ID (in file order); each element is the N x 3
#'   matrix of that core's outline points (X, Y, Z) in their order along the
#'   outline, the first point not repeated. Read once per file and session.
read_outlines <- function(path = OUTLINES_CSV()) {
  key <- normalizePath(path, winslash = "/", mustWork = FALSE)
  if (is.null(.outline_cache[[key]])) {
    if (!file.exists(path)) stop("outlines.csv not found at ", path, call. = FALSE)
    d <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE,
                         col_types = readr::cols(ID = "c", point = "i",
                                                 X = "d", Y = "d", Z = "d"))
    ids <- unique(d$ID)
    out <- lapply(split(d, factor(d$ID, levels = ids)), function(g) {
      g <- g[order(g$point), ]
      if (!identical(g$point, seq_len(nrow(g))))
        stop("outline ", g$ID[1], ": points are not numbered 1..N", call. = FALSE)
      P <- cbind(g$X, g$Y, g$Z)
      storage.mode(P) <- "double"
      P
    })
    .outline_cache[[key]] <- out
  }
  .outline_cache[[key]]
}

.outline_cache <- new.env(parent = emptyenv())   # filled on first use

#' IDs of every core that has an outline.
outline_ids <- function() sort(names(read_outlines()))

#' One core's outline as a closed polyline: the points of read_outlines() with
#' the first point repeated as the last, which is what the polyline routines
#' below expect of a loop.
outline_loop <- function(id, outlines = read_outlines()) {
  P <- outlines[[id]]
  if (is.null(P)) stop("no outline for ", id, " in outlines.csv", call. = FALSE)
  rbind(P, P[1L, , drop = FALSE])
}

# A start cloud sits this close to its own outline when the scars and the
# outline share a coordinate frame, as a fraction of the loop diagonal. The 26
# EXP peripheral cores land at 0.2-0.6 %; 3 % leaves a wide margin.
FRAME_OK_FRAC <- 0.03

# The fraction of starts the residual statistic keeps.
#
# Not every scar start CAN sit on the peripheral curve. Where a removal is
# isolated on the model, its true initiation point is covered by the scars
# around it, so the digitised start is displaced inward. Those scars are
# perfectly good data -- they keep their vector, and every parameter still uses
# all of them -- but they must not drag the frame test, so it summarises the
# best START_TRIM of the starts rather than all of them.
#
# 0.85 is set from the worst case in the sample: EXP08 needs 4 of its 28 starts
# discounted.
START_TRIM <- 0.85

# median of the best `trim` fraction of x
trimmed_median <- function(x, trim = START_TRIM)
  median(sort(x)[seq_len(max(3L, round(trim * length(x))))])

#' Is each outline in the coordinate frame of its core's scars?
#'
#' Measures the distance from every scar start to the outline curve, which is
#' the test because the starts were digitised ON that curve: it asks whether
#' the scar coordinates on hand line up with the outline on hand.
#'
#' The verdict is taken on the TRIMMED median (see START_TRIM): a start whose
#' initiation point is covered on the model is displaced inward. `resid_med`
#' over all starts is reported beside it, and the gap between the two is
#' itself worth reading -- it counts how many of a core's removals are
#' isolated enough to have lost their start.
#'
#' A core without an outline comes back with `resid_frac = NA` and
#' `in_frame = FALSE` rather than aborting: one missing outline must not stop
#' the rest.
#'
#' @param ids  cores to test; defaults to every core in outlines.csv
#' @return tibble(ID, n_scar, resid_med, resid_trim, diagonal, resid_frac,
#'   in_frame, error) -- `resid_frac` is the trimmed median over the diagonal
outline_frame_check <- function(ids = outline_ids(),
                                raw = read_scar_orientation()) {
  dplyr::bind_rows(lapply(ids, function(id) {
    loop <- tryCatch(outline_loop(id), error = function(e) e)
    g <- raw[raw$ID == id, , drop = FALSE]
    if (inherits(loop, "error") || !nrow(g))
      return(tibble::tibble(
        ID = id, n_scar = nrow(g), resid_med = NA_real_, resid_trim = NA_real_,
        diagonal = NA_real_, resid_frac = NA_real_, in_frame = FALSE,
        error = if (inherits(loop, "error")) conditionMessage(loop)
                else "no scars in the workbook"))
    S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
    storage.mode(S) <- "double"
    d <- point_to_polyline(S, loop)$dist
    dg <- sqrt(sum((apply(loop, 2, max) - apply(loop, 2, min))^2))
    tr <- trimmed_median(d)
    tibble::tibble(ID = id, n_scar = nrow(S), resid_med = median(d),
                   resid_trim = tr, diagonal = dg, resid_frac = tr / dg,
                   in_frame = tr / dg <= FRAME_OK_FRAC,
                   error = NA_character_)
  }))
}

#' The cores whose outline and scars agree, ready to be analysed together.
outline_usable_ids <- function(...) {
  fc <- outline_frame_check(...)
  fc$ID[fc$in_frame]
}

# --- outline geometry --------------------------------------------------------

#' Resample a closed polyline at K equal arc-length landmarks.
#'
#' The duplicated closing point is dropped, so the K landmarks are distinct and
#' the spacing is uniform all the way round. Set `closed = TRUE` to get the
#' first landmark repeated at the end, which is what the polyline routines
#' expect of a loop.
#'
#' Coincident consecutive samples (segment joins, and flat spots in a
#' densely evaluated B-spline) would make the arc-length axis non-monotonic,
#' so they are dropped before interpolating rather than left for approx() to
#' average away.
resample_arclength <- function(P, K, closed = FALSE) {
  d <- sqrt(rowSums(diff(P)^2))
  keep <- c(TRUE, d > 0)
  P <- P[keep, , drop = FALSE]
  s <- c(0, cumsum(sqrt(rowSums(diff(P)^2))))
  target <- seq(0, s[length(s)], length.out = K + 1L)[seq_len(K)]
  out <- vapply(1:3, function(j) approx(s, P[, j], xout = target)$y, numeric(K))
  if (closed) out <- rbind(out, out[1, , drop = FALSE])
  out
}

#' Total length of a polyline.
polyline_length <- function(P) sum(sqrt(rowSums(diff(P)^2)))

#' Total-least-squares plane through a point set.
#'
#' The basis is forced RIGHT-handed (e1 x e2 = normal). SVD gives an
#' orthonormal frame but not an oriented one -- roughly half of these outlines
#' came back with det = -1 -- and a left-handed frame silently mirrors anything
#' that draws or reasons with e1/e2 against the normal (it made the normal
#' arrow point away from the camera in the figures). Nothing numeric here
#' depends on the handedness: polygon_centroid() flips the signed area and the
#' e2 component together, so its result is unchanged.
#'
#' @return list(centroid, normal, sv, basis) with `basis` rows e1, e2, normal.
fit_plane <- function(X) {
  c0 <- colMeans(X)
  sv <- svd(sweep(X, 2, c0))
  B <- t(sv$v)
  n <- B[3, ]
  cr <- cross3(B[1, ], B[2, ])
  if (sum(cr * n) < 0) B[2, ] <- -B[2, ]
  list(centroid = c0, normal = n, sv = sv$d, basis = B)
}

#' Centroid of the region a closed loop encloses, in 3D.
#'
#' Equal-arc-length sampling gives the centroid of the CURVE, which long
#' straight stretches pull towards themselves. The centre of a flaking surface
#' is the centroid of the enclosed AREA, so that is what this returns: the loop
#' is projected onto its own best-fit plane, the polygon centroid is taken
#' there, and the result is lifted back.
polygon_centroid <- function(P, pl = fit_plane(P)) {
  uv <- sweep(P, 2, pl$centroid) %*% t(pl$basis[1:2, , drop = FALSE])
  n <- nrow(uv)
  if (all(abs(uv[n, ] - uv[1, ]) < 1e-12)) uv <- uv[-n, , drop = FALSE]
  x <- uv[, 1]; y <- uv[, 2]
  x1 <- c(x[-1], x[1]); y1 <- c(y[-1], y[1])
  cr <- x * y1 - x1 * y
  A <- sum(cr) / 2
  cx <- sum((x + x1) * cr) / (6 * A)
  cy <- sum((y + y1) * cr) / (6 * A)
  as.vector(pl$centroid + cx * pl$basis[1, ] + cy * pl$basis[2, ])
}

#' Shortest distance from each row of P to a polyline through Q.
#'
#' @return list(dist, closest) -- exact point-to-segment projection, so the
#'   number does not depend on how finely the outline was sampled.
point_to_polyline <- function(P, Q) {
  A <- Q[-nrow(Q), , drop = FALSE]
  B <- Q[-1, , drop = FALSE]
  AB <- B - A
  L2 <- pmax(rowSums(AB^2), 1e-300)
  dist <- numeric(nrow(P))
  closest <- matrix(NA_real_, nrow(P), 3)
  for (i in seq_len(nrow(P))) {
    w <- sweep(-A, 2, -P[i, ])                    # P[i,] - A, row-wise
    tt <- pmin(pmax(rowSums(w * AB) / L2, 0), 1)
    proj <- A + tt * AB
    dd <- sqrt(rowSums(sweep(proj, 2, P[i, ])^2))
    k <- which.min(dd)
    dist[i] <- dd[k]
    closest[i, ] <- proj[k, ]
  }
  list(dist = dist, closest = closest)
}

#' The per-core basis an outline supplies: centre and ring plane.
#'
#' `centroid_area` is the recommended centre (see polygon_centroid);
#' `centroid_curve` is kept for comparison. `flatness` is sv3/sv2 of the loop:
#' the larger it is, the more the single plane is an approximation.
#'
#' @param id  core ID in outlines.csv
#' @param K   number of equal arc-length landmarks the plane is fitted to
outline_basis <- function(id, K = 64L) {
  loop <- outline_loop(id)
  L <- resample_arclength(loop, K)
  pl <- fit_plane(L)
  ca <- polygon_centroid(loop, pl)
  off <- as.vector(sweep(loop, 2, pl$centroid) %*% pl$normal)
  list(loop = loop, landmarks = L, plane = pl,
       centroid_curve = pl$centroid, centroid_area = ca,
       normal = pl$normal,
       arc_length = polyline_length(loop),
       flatness = pl$sv[3] / pl$sv[2],
       rms_out_of_plane = sqrt(mean(off^2)))
}
