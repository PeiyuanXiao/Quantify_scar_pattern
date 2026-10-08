# shuidonggou.R -- reading the Shuidonggou locality 12 core vectors (Cao et al.
# 2025, Archaeometry 67:1515-1530), the platform frame of a microblade core,
# and the dolomite-against-chert test.
#
# One TPS file per core and scar class (scar_data/<ID>-<class>.tps: b = body,
# p = platform, f = microblade), landmarks in (start, end) pairs, and
# SDG12_Specimens.csv. The file name is the authority for the core ID.

SDG12_RAW_DIR  <- function() raw_path("Shuidonggou 12 core vectors")
SDG12_SCAR_DIR <- function() file.path(SDG12_RAW_DIR(), "scar_data")
SDG12_META     <- function() file.path(SDG12_RAW_DIR(), "SDG12_Specimens.csv")

CLASS_NAME <- c(p = "platform", f = "microblade", b = "body")

# Dolomite (37 cores) and chert (19) are compared; the metamorphic core
# (L1-151) and the quartzite core without scar files stay out of every
# material comparison.
MAT_ORDER <- c("dolomite", "chert")
mat_group <- function(x) ifelse(x %in% MAT_ORDER, x, NA_character_)

# One TPS file: "LM=k", k lines of x y z, "ID=...". Landmarks come in pairs,
# (start, end) of one scar, the start being the point of percussion.
read_tps_scars <- function(path) {
  x  <- trimws(readLines(path, warn = FALSE))
  x  <- x[nzchar(x)]
  i  <- grep("^LM=", x)
  if (length(i) != 1L) stop(basename(path), ": expected one LM= line")
  k  <- as.integer(sub("^LM=", "", x[i]))
  if (k %% 2L != 0L) stop(basename(path), ": odd number of landmarks")
  M  <- do.call(rbind, lapply(strsplit(x[i + seq_len(k)], "[[:space:]]+"), as.numeric))
  if (nrow(M) != k || ncol(M) != 3L || anyNA(M)) stop(basename(path), ": bad coordinates")
  id <- sub("^ID=", "", x[grep("^ID=", x)][1])
  s  <- seq(1L, k, 2L); e <- s + 1L
  data.frame(scar = seq_along(s),
             Start_X = M[s, 1], Start_Y = M[s, 2], Start_Z = M[s, 3],
             End_X = M[e, 1], End_Y = M[e, 2], End_Z = M[e, 3],
             id_line = id, stringsAsFactors = FALSE)
}

read_sdg12_meta <- function() {
  m <- utils::read.csv(SDG12_META(), check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       stringsAsFactors = FALSE)
  names(m) <- c("row", "core", "raw_material", "cortex_area", "surface", "cortex_pct",
                "volume", "spi_published", "SDI", "angle", "blade_length", "num_scar",
                "num_blade_scar")
  m$material <- mat_group(m$raw_material)
  m
}

S_COLS <- c("Start_X", "Start_Y", "Start_Z")
E_COLS <- c("End_X", "End_Y", "End_Z")
pts_start <- function(g) { M <- as.matrix(g[, S_COLS]); storage.mode(M) <- "double"; M }
pts_end   <- function(g) { M <- as.matrix(g[, E_COLS]); storage.mode(M) <- "double"; M }
unit_dirs <- function(g) { v <- pts_end(g) - pts_start(g); v / sqrt(rowSums(v^2)) }

cross3 <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
                           a[1] * b[2] - a[2] * b[1])
deg <- function(r) r * 180 / pi

# --- the platform frame ---------------------------------------------------------
# The plane fitted (least squares) to the start and end points of the platform
# scars (at least 2 scars). Normal oriented away from the core body; quality as
# the rms distance of the points to the plane and the planarity ratio (smallest
# / middle singular value). A frame with planarity above PLANARITY_MAX is not
# used: its points do not lie on one surface.
PLANARITY_MAX <- 0.5

platform_frame <- function(g) {
  p <- g[g$class == "p", , drop = FALSE]
  if (nrow(p) < 2L) return(NULL)
  Q  <- rbind(pts_start(p), pts_end(p))
  cq <- colMeans(Q)
  sv <- svd(sweep(Q, 2, cq))
  n  <- sv$v[, 3]
  rest <- g[g$class != "p", , drop = FALSE]
  body <- rbind(pts_start(rest), pts_end(rest))
  s <- sign(sum((cq - colMeans(body)) * n))
  if (s == 0) s <- 1
  n <- n * s
  f <- g[g$class == "f", , drop = FALSE]
  f_side <- if (nrow(f)) sign(-sum(colMeans(unit_dirs(f)) * n)) else NA_real_
  list(centre = cq, normal = n, e1 = sv$v[, 1], e2 = cross3(n, sv$v[, 1]),
       rms_off = sqrt(mean((sweep(Q, 2, cq) %*% n)^2)),
       planarity = sv$d[3] / sv$d[2],
       usable = (sv$d[3] / sv$d[2]) <= PLANARITY_MAX,
       agrees_with_microblades = f_side == 1)
}

# signed angle of unit rows U to the plane with unit normal n, degrees:
# + = towards the side n points to, - = away
signed_plunge <- function(U, n) deg(asin(pmin(1, pmax(-1, as.vector(U %*% n)))))

# Two materials, one value per core: Welch t (means reported) and a label
# permutation of the difference in means (N_PERM, seed SEED_S12 + 1).
welch_mat <- function(d, v, reading) {
  d <- d[!is.na(d[[v]]) & !is.na(d$material), ]
  x <- d[[v]][d$material == "dolomite"]; y <- d[[v]][d$material == "chert"]
  if (length(x) < 2L || length(y) < 2L) return(NULL)
  tt <- stats::t.test(x, y, var.equal = FALSE)
  set.seed(SEED_S12 + 1L)
  obs <- mean(x) - mean(y); z <- d[[v]]; k <- length(x)
  perm <- vapply(seq_len(N_PERM), function(i) {
    j <- sample.int(length(z), k); mean(z[j]) - mean(z[-j]) }, 1)
  tibble::tibble(reading = reading, variable = v, n_dolomite = length(x), n_chert = length(y),
                 mean_dolomite = mean(x), mean_chert = mean(y),
                 median_dolomite = stats::median(x), median_chert = stats::median(y),
                 diff = obs, ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2],
                 t = unname(tt$statistic), df = unname(tt$parameter), p_welch = tt$p.value,
                 p_perm = (1 + sum(abs(perm) >= abs(obs) - 1e-12)) / (N_PERM + 1))
}
