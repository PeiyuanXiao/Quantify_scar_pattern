# R/utils/iges.R -- reading peripheral outline curves out of IGES files, and
# registering scar starts onto them.
#
# WHAT THESE FILES ARE. One .igs per specimen under data/raw/outlines/, named
# <ID>.igs, exported from PTC Creo. Each holds the peripheral outline of the
# flaking surface: the closed curve the scar start points were digitised on.
# The curve arrives as a chain of OPEN rational B-spline segments (IGES type
# 126) that must be strung head-to-tail, not as one closed curve -- and the
# segments do not all share a degree, so the evaluator cannot assume cubic.
# Some exports also carry the scar vectors as type 110 lines; where they do,
# they are an exact copy of the workbook rows and are used only as a
# coordinate-frame check, never as a source of scar data.
#
# THE FRAME PROBLEM. The workbook and the .igs only agree if the CAD model was
# in the same pose at digitising time and at export time. When it was not, the
# outline is unusable until the scar cloud is registered back onto it; see
# R/model_processing/pose.R for the store of recovered transforms and
# `register_starts_to_outline()` below for how one is fitted.
#
# UNITS. The IGES global section of every file so far declares unit flag 10
# (CM) while the stated maximum coordinate disagrees with the actual
# coordinates by three orders of magnitude, so the declared unit is not
# trustworthy. It does not matter: every quantity these functions feed
# (normals, centroids in specimen coordinates, angles) is either scale-free or
# is compared only against the same specimen's own scars, which carry the same
# unit. Nothing here converts units, and nothing should report an absolute
# length from an .igs without settling the question first.
#
# Depends on: io.R (raw_path)

# --- section-level reading ---------------------------------------------------

# IGES is a fixed 80-column record format: columns 1-72 carry content, column
# 73 the section letter, columns 74-80 the sequence number.
.iges_sections <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- formatC(lines, width = -80)          # pad short records
  split(lines, substr(lines, 73, 73))
}

# Split an IGES free-format parameter string. Hollerith strings (`12HSOME_TEXT`)
# may contain the delimiter, so they are consumed by declared length.
.iges_split <- function(text, pd = ",", rd = ";") {
  ch <- strsplit(text, "", fixed = TRUE)[[1]]
  out <- character(0)
  buf <- ""
  i <- 1L
  n <- length(ch)
  while (i <= n) {
    c1 <- ch[i]
    if (c1 == pd || c1 == rd) {
      out <- c(out, buf)
      buf <- ""
      i <- i + 1L
      if (c1 == rd) break
      next
    }
    if (c1 == "H" && grepl("^[0-9]+$", trimws(buf))) {
      len <- as.integer(trimws(buf))
      out <- c(out, paste(ch[(i + 1L):(i + len)], collapse = ""))
      buf <- ""
      i <- i + 1L + len
      if (i <= n && (ch[i] == pd || ch[i] == rd)) i <- i + 1L
      next
    }
    buf <- paste0(buf, c1)
    i <- i + 1L
  }
  if (nzchar(trimws(buf))) out <- c(out, buf)
  out
}

# IGES writes doubles in Fortran D-exponent form (1.5D-2).
.iges_num <- function(s) as.numeric(sub("[dD]", "E", trimws(s)))

#' Read one IGES file into its global parameters and its entities.
#'
#' @return list(global = character vector, entities = list). Each entity is a
#'   list with `de` (directory entry number), `type`, `label` and the type's
#'   own fields: lines carry `A`/`B`, B-splines carry `degree`, `knots`,
#'   `weights`, `cps`, `t0`, `t1`.
read_iges <- function(path) {
  sec <- .iges_sections(path)
  global <- .iges_split(paste(substr(sec[["G"]], 1, 72), collapse = ""))

  # directory entries come in pairs of records; DE numbers are odd
  D <- sec[["D"]]
  de_type <- integer(0); de_num <- integer(0); de_label <- character(0)
  for (k in seq(1L, length(D), by = 2L)) {
    de_type  <- c(de_type, as.integer(trimws(substr(D[k], 1, 8))))
    de_num   <- c(de_num, as.integer(trimws(substr(D[k], 74, 80))))
    de_label <- c(de_label, trimws(substr(D[k + 1L], 57, 64)))
  }

  # parameter records are keyed by the DE number in columns 65-72
  P <- sec[["P"]]
  p_key <- as.integer(trimws(substr(P, 65, 72)))
  p_txt <- substr(P, 1, 64)

  entities <- list()
  for (j in seq_along(de_num)) {
    par <- .iges_split(paste(p_txt[p_key == de_num[j]], collapse = ""))
    ent <- list(de = de_num[j], type = de_type[j], label = de_label[j])
    if (de_type[j] == 110L) {
      v <- .iges_num(par[2:7])
      ent$A <- v[1:3]
      ent$B <- v[4:6]
    } else if (de_type[j] == 126L) {
      K <- as.integer(.iges_num(par[2]))          # upper index of the sum
      M <- as.integer(.iges_num(par[3]))          # degree
      i <- 8L
      nk <- K + M + 2L
      ent$degree  <- M
      ent$knots   <- .iges_num(par[i:(i + nk - 1L)]);            i <- i + nk
      ent$weights <- .iges_num(par[i:(i + K)]);                  i <- i + K + 1L
      ent$cps     <- matrix(.iges_num(par[i:(i + 3L * (K + 1L) - 1L)]),
                            ncol = 3, byrow = TRUE);             i <- i + 3L * (K + 1L)
      ent$t0 <- .iges_num(par[i])
      ent$t1 <- .iges_num(par[i + 1L])
    } else {
      next                                        # nothing else is read
    }
    entities[[length(entities) + 1L]] <- ent
  }
  list(global = global, entities = entities)
}

# --- curve evaluation --------------------------------------------------------

# Cox-de Boor basis values N_{k,degree}(t), k = 1..n, by the iterative
# triangular scheme. `degree` is read per segment: these exports mix cubic and
# quadratic segments in the same file.
.bspline_basis <- function(t, degree, knots, n) {
  m <- length(knots) - 1L
  N <- numeric(m)
  hit <- which(knots[-length(knots)] <= t & t < knots[-1L])
  if (length(hit)) {
    N[hit[1L]] <- 1
  } else if (t >= knots[length(knots)]) {         # closed right end
    last <- max(which(knots[-length(knots)] < knots[-1L]))
    N[last] <- 1
  }
  for (d in seq_len(degree)) {
    Nn <- numeric(m)
    for (k in seq_len(m - d)) {
      a <- 0
      d1 <- knots[k + d] - knots[k]
      if (d1 > 0) a <- a + (t - knots[k]) / d1 * N[k]
      d2 <- knots[k + d + 1L] - knots[k + 1L]
      if (d2 > 0) a <- a + (knots[k + d + 1L] - t) / d2 * N[k + 1L]
      Nn[k] <- a
    }
    N <- Nn
  }
  N[seq_len(n)]
}

#' Sample one entity as a polyline.
#'
#' @param ent  an entity from read_iges()
#' @param n    number of samples (lines are returned as their two endpoints)
iges_polyline <- function(ent, n = 300L) {
  if (ent$type == 110L) return(rbind(ent$A, ent$B))
  ts <- seq(ent$t0, ent$t1, length.out = n)
  ncp <- nrow(ent$cps)
  out <- matrix(NA_real_, n, 3)
  for (j in seq_len(n)) {
    b <- .bspline_basis(ts[j], ent$degree, ent$knots, ncp) * ent$weights
    s <- sum(b)
    out[j, ] <- if (s > 0) as.vector(b %*% ent$cps) / s else ent$cps[ncp, ]
  }
  out
}

# --- assembling the closed loop ----------------------------------------------

# The largest endpoint gap that may be bridged with a straight chord, as a
# fraction of the pooled bounding-box diagonal. Most exports chain at exactly
# 0; EXP53's periphery has one 0.571 gap on a 106.4 diagonal (0.54 %), a sliver
# the export dropped rather than a missing stretch of outline. 1 % leaves room
# for that without letting a real hole through, and every bridge that is
# actually used is recorded in the `bridged` attribute and printed by
# R/model_processing/01_outline_pose.R.
OUTLINE_GAP_FRAC <- 0.01

#' String open segments head-to-tail into connected components.
#'
#' Segments are stored in no particular order and in either orientation, so a
#' component is grown from BOTH ends: at each step the nearest free endpoint is
#' attached to whichever end of the chain it is closer to. Growing forward only
#' would split a perfectly good loop the moment its first segment happened to
#' start mid-chain.
#'
#' @param segs  list of point matrices
#' @param tol   absolute distance under which two endpoints count as joined
#' @return list of components, each a matrix with attributes `n_segments`,
#'   `closing` (distance from its last point back to its first) and `bridged`
#'   (the non-zero gaps that were closed to build it)
chain_components <- function(segs, tol = 0) {
  rest <- seq_along(segs)
  out <- list()
  while (length(rest)) {
    cur <- rest[1L]
    rest <- rest[-1L]
    loop <- segs[[cur]]
    n_seg <- 1L
    bridged <- numeric(0)
    while (length(rest)) {
      head <- loop[1L, ]
      tail <- loop[nrow(loop), ]
      # distance from each free endpoint of each remaining segment to each end
      cand <- lapply(rest, function(i) {
        s <- segs[[i]]
        c(sqrt(sum((s[1L, ] - tail)^2)),            # append as-is
          sqrt(sum((s[nrow(s), ] - tail)^2)),       # append reversed
          sqrt(sum((s[nrow(s), ] - head)^2)),       # prepend as-is
          sqrt(sum((s[1L, ] - head)^2)))            # prepend reversed
      })
      D <- do.call(rbind, cand)
      k <- which.min(apply(D, 1, min))
      mode <- which.min(D[k, ])
      gap <- D[k, mode]
      if (gap > tol) break
      s <- segs[[rest[k]]]
      if (mode == 2L || mode == 4L) s <- s[nrow(s):1L, , drop = FALSE]
      loop <- if (mode <= 2L) rbind(loop, s[-1L, , drop = FALSE])
              else rbind(s[-nrow(s), , drop = FALSE], loop)
      if (gap > 0) bridged <- c(bridged, gap)
      n_seg <- n_seg + 1L
      rest <- rest[-k]
    }
    attr(loop, "n_segments") <- n_seg
    attr(loop, "closing") <- sqrt(sum((loop[nrow(loop), ] - loop[1L, ])^2))
    attr(loop, "bridged") <- bridged
    out[[length(out) + 1L]] <- loop
  }
  out
}

#' Read a specimen's peripheral outline as one closed polyline.
#'
#' Not every export is one tidy loop. Two things happen in practice and both
#' are handled here rather than left to fail:
#'
#'   * a stray extra curve, well away from the periphery (EXP15 carries a
#'     closed 4.5-long loop 55 units off the outline). The periphery is taken
#'     as the LONGEST closed component and the strays are reported, not used.
#'   * one small gap where the export dropped a sliver (EXP53, 0.571 on a
#'     106.4 diagonal). Gaps up to OUTLINE_GAP_FRAC of the diagonal are bridged
#'     with a straight chord and recorded; anything larger still fails, because
#'     a real missing stretch of periphery must not be invented.
#'
#' @param path       .igs file
#' @param n_per_seg  samples per B-spline segment before chaining
#' @return matrix of points, first row repeated as the last. Attributes:
#'   `n_segments`, `worst_gap` (largest bridged gap, 0 when it chained exactly),
#'   `n_bridged`, `n_discarded` and `discarded_len` (the stray components),
#'   `n_lines` and `lines` (type 110 entities, when the export carries them).
read_outline <- function(path, n_per_seg = 300L, gap_frac = OUTLINE_GAP_FRAC) {
  ig <- read_iges(path)
  types <- vapply(ig$entities, function(e) e$type, 0L)
  curves <- ig$entities[types == 126L]
  if (!length(curves)) stop("no B-spline curve in ", basename(path), call. = FALSE)
  segs <- lapply(curves, iges_polyline, n = n_per_seg)

  allP <- do.call(rbind, segs)
  tol <- gap_frac * sqrt(sum((apply(allP, 2, max) - apply(allP, 2, min))^2))

  # chain_components always takes the globally nearest free endpoint, so an
  # exact join wins over a bridge wherever one exists; `tol` only ever comes
  # into play where nothing fits exactly
  comps <- chain_components(segs, tol = tol)

  closed <- vapply(comps, function(p) attr(p, "closing") <= tol, TRUE)
  if (!any(closed)) {
    gaps <- vapply(comps, function(p) attr(p, "closing"), 0)
    stop(sprintf("%s: no closed outline. %d component(s), smallest closing gap %.4g, tolerance %.4g",
                 basename(path), length(comps), min(gaps), tol), call. = FALSE)
  }
  lens <- vapply(comps, polyline_length, 0)
  lens[!closed] <- -Inf
  k <- which.max(lens)
  loop <- comps[[k]]

  bridged <- attr(loop, "bridged")
  closing <- attr(loop, "closing")
  n_seg <- attr(loop, "n_segments")
  if (closing > 0) {
    bridged <- c(bridged, closing)
    loop <- rbind(loop, loop[1L, , drop = FALSE])  # close it with a chord
  }

  attr(loop, "n_segments") <- n_seg
  attr(loop, "worst_gap") <- if (length(bridged)) max(bridged) else 0
  attr(loop, "n_bridged") <- length(bridged)
  attr(loop, "n_discarded") <- length(comps) - 1L
  attr(loop, "discarded_len") <- vapply(comps[-k], polyline_length, 0)
  attr(loop, "n_lines") <- sum(types == 110L)
  attr(loop, "lines") <- lapply(ig$entities[types == 110L],
                                function(e) rbind(e$A, e$B))
  loop
}

OUTLINE_DIR <- function() raw_path("outlines")

# A start cloud sits this close to its own outline when the two share a
# coordinate frame, as a fraction of the loop diagonal. Measured over all 26
# EXP peripheral specimens the answer is binary: in frame lands at 0.2-0.6 %,
# out of frame at 16.7-56.6 %, nothing between. 3 % is well clear of both.
FRAME_OK_FRAC <- 0.03

# The fraction of starts the residual statistic keeps.
#
# Not every scar start CAN sit on the peripheral curve. Where a removal is
# isolated on the model, its true initiation point is covered by the scars
# around it, so the digitised start is displaced inward by an amount that says
# nothing about the pose. Those scars are perfectly good data -- they keep
# their vector, and every parameter still uses all of them -- but they must not
# drag the pose fit or the frame test, so both summarise the best POSE_TRIM of
# the starts rather than all of them.
#
# 0.85 is set from the worst case in the sample: EXP08 needs 4 of its 28 starts
# discounted. It does not blunt the frame test, because the separation it has
# to resolve is two orders of magnitude wide.
POSE_TRIM <- 0.85

# median of the best `trim` fraction of x
trimmed_median <- function(x, trim = POSE_TRIM)
  median(sort(x)[seq_len(max(3L, round(trim * length(x))))])

# Specimens that legitimately share another specimen's outline, declared in
# data/raw/outlines/_shared.csv (columns ID, outline, why).
#
# This exists for one real case: the bifacial and unifacial discoid ideal
# models are the SAME solid, differing only in which scars were placed on it,
# so one exported curve serves both. Sharing is recorded here rather than by
# copying the .igs, so the reason travels with the fact and the two never drift
# apart. It is not a general licence -- two specimens that merely look alike
# must each have their own curve.
outline_aliases <- function() {
  p <- file.path(OUTLINE_DIR(), "_shared.csv")
  if (!file.exists(p))
    return(stats::setNames(character(0), character(0)))
  a <- readr::read_csv(p, show_col_types = FALSE, progress = FALSE)
  stats::setNames(as.character(a$outline), as.character(a$ID))
}

#' Path to a specimen's outline, or NA when it has none.
outline_path <- function(id, aliases = outline_aliases()) {
  p <- file.path(OUTLINE_DIR(), paste0(id, ".igs"))
  hit <- file.exists(p)
  al <- !hit & id %in% names(aliases)
  p[al] <- file.path(OUTLINE_DIR(), aliases[id[al]])
  ok <- hit | (al & file.exists(p))
  ifelse(ok, p, NA_character_)
}

#' IDs of every specimen that has an outline, including the shared ones.
outline_ids <- function() {
  d <- OUTLINE_DIR()
  if (!dir.exists(d)) return(character(0))
  own <- sub("\\.igs$", "", list.files(d, pattern = "\\.igs$"))
  al <- outline_aliases()
  sort(unique(c(own, names(al)[file.exists(file.path(d, al))])))
}

#' Is each outline in its specimen's coordinate frame?
#'
#' Measures the distance from every scar start to the outline curve, which is
#' the test because the starts were digitised ON that curve. Reads the workbook
#' through `read_scar_orientation()`, so a stored pose repair is already
#' applied where there is one and this needs no knowledge of the (temporary)
#' repair machinery -- it simply asks whether the coordinates on hand line up
#' with the outline on hand.
#'
#' The verdict is taken on the TRIMMED median (see POSE_TRIM): a start whose
#' initiation point is covered on the model is displaced inward and carries no
#' information about the pose. `resid_med` over all starts is reported beside
#' it, and the gap between the two is itself worth reading -- it counts how
#' many of a core's removals are isolated enough to have lost their start.
#'
#' Unreadable outlines come back with `resid_frac = NA` and `in_frame = FALSE`
#' rather than aborting: one malformed export must not stop the rest.
#'
#' @param ids  specimens to test; defaults to every outline on disk
#' @return tibble(ID, n_scar, resid_med, resid_trim, diagonal, resid_frac,
#'   in_frame, error) -- `resid_frac` is the trimmed median over the diagonal
outline_frame_check <- function(ids = outline_ids(),
                                raw = read_scar_orientation()) {
  dplyr::bind_rows(lapply(ids, function(id) {
    loop <- tryCatch(read_outline(outline_path(id)), error = function(e) e)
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

#' The specimens whose outline and scars agree, ready to be analysed together.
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
  cr <- c(B[1, 2] * B[2, 3] - B[1, 3] * B[2, 2],
          B[1, 3] * B[2, 1] - B[1, 1] * B[2, 3],
          B[1, 1] * B[2, 2] - B[1, 2] * B[2, 1])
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

#' The per-specimen basis an outline supplies: centre and ring plane.
#'
#' `centroid_area` is the recommended centre (see polygon_centroid);
#' `centroid_curve` is kept for comparison. `flatness` is sv3/sv2 of the loop:
#' the larger it is, the more the single plane is an approximation.
outline_basis <- function(path, K = 64L) {
  loop <- read_outline(path)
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

# --- registering scar starts onto an outline ---------------------------------
#
# The scar starts were digitised ON the peripheral curve -- on EXP12, whose
# pose was never disturbed, all 17 sit within 0.52 of it (median 0.18, loop
# diagonal 59.3). That fact is what makes a lost pose recoverable AND makes the
# recovery testable: the right transform is the one that drives the
# start-to-curve distance back to that scale, and a fit that stalls an order of
# magnitude above it has not found the pose.

#' Rotation matrix of `ang` radians about `axis`.
rot_about <- function(axis, ang) {
  a <- axis / sqrt(sum(axis^2))
  K <- matrix(c(0, a[3], -a[2], -a[3], 0, a[1], a[2], -a[1], 0), 3, 3)
  diag(3) + sin(ang) * K + (1 - cos(ang)) * (K %*% K)
}

#' Rigid R, t minimising sum w |R p + t - q|^2. No reflection, no scale.
kabsch <- function(P, Q, w = rep(1, nrow(P))) {
  w <- w / sum(w)
  pm <- colSums(P * w)
  qm <- colSums(Q * w)
  H <- t(sweep(P, 2, pm) * w) %*% sweep(Q, 2, qm)
  s <- svd(H)
  D <- diag(c(1, 1, sign(det(s$v %*% t(s$u)))))
  R <- s$v %*% D %*% t(s$u)
  list(R = R, t = as.vector(qm - R %*% pm))
}

# right-handed principal frame; right-handedness keeps every composed start a
# rotation rather than a reflection
.principal_frame <- function(X) {
  c0 <- colMeans(X)
  V <- t(svd(sweep(X, 2, c0))$v)
  V[3, ] <- c(V[1, 2] * V[2, 3] - V[1, 3] * V[2, 2],
              V[1, 3] * V[2, 1] - V[1, 1] * V[2, 3],
              V[1, 1] * V[2, 2] - V[1, 2] * V[2, 1])
  list(centroid = c0, basis = V)
}

.icp <- function(P, loop, R, t, iters, trim, tol = 1e-10) {
  prev <- Inf
  cost <- NA_real_
  for (it in seq_len(iters)) {
    X <- P %*% t(R) + rep(t, each = nrow(P))
    nn <- point_to_polyline(X, loop)
    w <- rep(1, nrow(P))
    if (trim < 1) {
      keep <- order(nn$dist)[seq_len(max(3L, round(trim * nrow(P))))]
      w <- rep(0, nrow(P)); w[keep] <- 1
    }
    st <- kabsch(X, nn$closest, w)
    R <- st$R %*% R
    t <- as.vector(st$R %*% t + st$t)
    cost <- sqrt(sum(w * nn$dist^2) / sum(w))
    if (abs(prev - cost) < tol) break
    prev <- cost
  }
  list(R = R, t = t, cost = cost)
}

#' Recover a lost pose: register scar start points onto a peripheral outline.
#'
#' Multi-start point-to-curve ICP. Each start lays the scar cloud's best-fit
#' plane on the outline's (both normal signs) and then scans the in-plane
#' rotation, because ICP only ever finds the minimum it was started next to.
#'
#' @param S         scar start points, n x 3, in the workbook's coordinates
#' @param loop      closed outline polyline from read_outline()
#' @param n_angles  in-plane rotations scanned per normal sign
#' @param trim      fraction of best-matching points the fit keeps (1 = all)
#' @param keep      how many coarse starts are run to convergence
#' @param icp_points  the loop is resampled to this many points for the fit.
#'   Closest points are found by exact point-to-SEGMENT projection, so a
#'   coarser loop costs only the chord error of a smooth curve (spacing^2/8R,
#'   here under 1e-4) while making the search tractable. The reported residual
#'   is always recomputed against the full-resolution loop.
#' @return list(R, t, resid, rms, median, rival, n_distinct, all). Apply as
#'   `x_repaired = R %*% x + t`. `rival` is the cost of the nearest distinct
#'   minimum: when it is not comfortably above the best cost the pose is
#'   ambiguous and should not be trusted -- a near-planar outline can be
#'   flipped 180 degrees about an in-plane axis onto itself.
register_starts_to_outline <- function(S, loop, n_angles = 72L, trim = 1,
                                       keep = 10L, iters = 200L,
                                       icp_points = 1500L) {
  loop_fit <- if (nrow(loop) > icp_points)
    resample_arclength(loop, icp_points, closed = TRUE) else loop
  fS <- .principal_frame(S)
  fL <- .principal_frame(loop_fit)
  inits <- list()
  for (sgn in c(1, -1)) {
    # flipping e2 and e3 together keeps the target frame right-handed
    Btar <- rbind(fL$basis[1, ], sgn * fL$basis[2, ], sgn * fL$basis[3, ])
    Rb <- t(Btar) %*% fS$basis
    for (ang in seq(0, 2 * pi, length.out = n_angles + 1L)[seq_len(n_angles)]) {
      R0 <- rot_about(fL$basis[3, ], ang) %*% Rb
      inits[[length(inits) + 1L]] <- list(R = R0,
                                          t = as.vector(fL$centroid - R0 %*% fS$centroid))
    }
  }
  coarse <- lapply(inits, function(i) .icp(S, loop_fit, i$R, i$t, iters = 12L, trim = trim))
  ord <- order(vapply(coarse, function(c) c$cost, 0))
  fits <- lapply(ord[seq_len(min(keep, length(ord)))], function(k) {
    f <- .icp(S, loop_fit, coarse[[k]]$R, coarse[[k]]$t, iters = iters, trim = trim)
    d <- point_to_polyline(S %*% t(f$R) + rep(f$t, each = nrow(S)), loop)$dist
    list(R = f$R, t = f$t, resid = d, rms = sqrt(mean(d^2)), median = median(d))
  })
  fits <- fits[order(vapply(fits, function(f) f$rms, 0))]
  best <- fits[[1L]]

  # Distinct minima. Two poses count as the same solution when they put the
  # scars in the same place, not when their matrices are close: ICP converges
  # to slightly different matrices from different starts, and on EXP04 a
  # neighbour 4 degrees away is the same placement, while the answer that
  # matters -- a near-planar loop flipped 180 degrees onto itself -- moves
  # every point by tens of units. So distinctness is measured as the RMS
  # displacement of the start points between the two poses, relative to the
  # loop's diagonal.
  diag_len <- sqrt(sum((apply(loop, 2, max) - apply(loop, 2, min))^2))
  place <- lapply(fits, function(f) S %*% t(f$R) + rep(f$t, each = nrow(S)))
  same <- function(i, j) {
    sqrt(mean(rowSums((place[[i]] - place[[j]])^2))) < 0.05 * diag_len
  }
  distinct <- 1L
  for (j in seq_along(fits)[-1L]) {
    if (all(vapply(distinct, function(i) !same(i, j), TRUE)))
      distinct <- c(distinct, j)
  }
  rival <- if (length(distinct) > 1L) fits[[distinct[2L]]]$rms else NA_real_

  c(best, list(rival = rival, n_distinct = length(distinct),
               diag = diag_len, all = fits))
}
