# shuidonggou12/R/00_common.R
# -----------------------------------------------------------------------------
# Shared layer of the Shuidonggou locality 12 (SDG12) study. Everything this
# folder produces lives under shuidonggou12/; nothing under R/, results/ or
# figures/ of the main project is written to. What is READ from the main
# project:
#
#   R/utils/utils.R                 settings (PROJECT_SEED, N_PERM), palette,
#                                   geometry
#   R/null_model/bispec_common.R    the closed-form bispectrum, core_features(),
#                                   null_fit(), mahal2(); sources null_common.R,
#                                   which sources scar_baseline()
#   R/rarefied/rarefied_indices.R   rarefied indices
#   results/baseline/               the random intervals of SPI / ER / IR
#   results/null_model/bispec_null_fits.rds
#                                   the bispectrum random baseline, n = 3..60
#
# NAMING. "SDG12" here is Shuidonggou locality 12 (Cao et al. 2025,
# Archaeometry 67:1515-1530), NOT the Sandinggai sample that the main project
# calls "SDG". Every file of this folder is prefixed sdg12_.
#
# The data are data/raw/Shuidonggou 12 core vectors/: one TPS file per core and
# scar class (scar_data/<ID>-<class>.tps) and SDG12_Specimens.csv (raw
# material, cortex, surface, volume, SDI and the published scar pattern index
# of each core).
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
})

source(here::here("R", "null_model", "bispec_common.R"))   # + utils, null_common
source(here::here("R", "rarefied", "rarefied_indices.R"))

SDG12_RAW_DIR  <- here::here("data", "raw", "Shuidonggou 12 core vectors")
SDG12_SCAR_DIR <- file.path(SDG12_RAW_DIR, "scar_data")
SDG12_META     <- file.path(SDG12_RAW_DIR, "SDG12_Specimens.csv")

sdg12_dir <- function(...) {
  p <- here::here("shuidonggou12", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}
S12_RES <- function(f) sdg12_dir("results", f)
S12_FIG <- function(f) sdg12_dir("figures", f)

s12_write <- function(df, f) {
  readr::write_csv(df, S12_RES(f))
  cat(sprintf("  wrote %s\n", fs_rel(S12_RES(f))))
  invisible(df)
}
s12_figure <- function(plot, f, width = 7, height = 4.6, dpi = 600) {
  ggplot2::ggsave(S12_FIG(f), plot, width = width, height = height, dpi = dpi)
  cat(sprintf("  wrote %s\n", fs_rel(S12_FIG(f))))
  invisible(S12_FIG(f))
}

# Seeds: this folder's block of streams is PROJECT_SEED + 600000, clear of every
# block of the main project (R/rarefied 100000-400000 and 700000,
# R/null_model < 4000) and of
# liang_bua/ (500000 + ...). Offsets are written beside each set.seed().
SEED_S12 <- PROJECT_SEED + 600000L

# --- the scar classes ---------------------------------------------------------------
# scar_data/readme.txt: "-b" scars on the core body, "-p" scars on the core
# platform, "-f" microblade scars.
CLASS_NAME  <- c(p = "platform", f = "microblade", b = "body")
CLASS_ORDER <- c("platform", "microblade", "body")

# --- raw material -------------------------------------------------------------------
# Cao et al. compare dolomite and chert cores. SDG12_Specimens.csv lists 19 chert,
# 37 dolomite, one "Metamorphic Rocks" core (L1-151) and one quartzite core
# (L4-4894, which has no scar file). The paper's mean volumes (dolomite 4511.2,
# chert 1318.2 mm3) come back exactly with the 37 dolomite cores, so L1-151 was
# not counted as dolomite there; it is read here as a core but stays out of
# every material comparison (02 shows the count).
MAT_ORDER  <- c("dolomite", "chert")
MAT_COLORS <- c(dolomite = "#2a78d6", chert = "#eb6834")   # validated pair (dataviz)
MAT_SHAPES <- c(dolomite = 16, chert = 17)
mat_group  <- function(x) ifelse(x %in% MAT_ORDER, x, NA_character_)
mat_factor <- function(x) factor(as.character(x), levels = MAT_ORDER)

# --- reading the TPS files -------------------------------------------------------------
# Each file: "LM=k", then k lines of x y z, then "ID=...". Landmarks come in
# pairs, (start, end) of one scar: the start is the point of percussion (the
# scar's percussion axis was digitised start then end in MorphoDig, Cao et al.:
# 1520). The start convention is checked in 04 (platform scars struck from the
# working face start at the face). The file name is the authority for the core
# ID: five files (of two cores) carry the ID of another core in their ID line
# (01 lists them), and the published scar counts match the file names, not the
# ID lines.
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
  m <- utils::read.csv(SDG12_META, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       stringsAsFactors = FALSE)
  names(m) <- c("row", "core", "raw_material", "cortex_area", "surface", "cortex_pct",
                "volume", "spi_published", "SDI", "angle", "blade_length", "num_scar",
                "num_blade_scar")
  m$material <- mat_group(m$raw_material)
  m
}

# the scar table and the core table of the study: written by 01
read_s12_scars <- function() readr::read_csv(S12_RES("sdg12_scars.csv"), show_col_types = FALSE)
read_s12_cores <- function() readr::read_csv(S12_RES("sdg12_cores.csv"), show_col_types = FALSE)

S_COLS <- c("Start_X", "Start_Y", "Start_Z")
E_COLS <- c("End_X", "End_Y", "End_Z")
pts_start <- function(g) { M <- as.matrix(g[, S_COLS]); storage.mode(M) <- "double"; M }
pts_end   <- function(g) { M <- as.matrix(g[, E_COLS]); storage.mode(M) <- "double"; M }
unit_dirs <- function(g) { v <- pts_end(g) - pts_start(g); v / sqrt(rowSums(v^2)) }

cross3 <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
                           a[1] * b[2] - a[2] * b[1])
deg <- function(r) r * 180 / pi

# --- the platform frame ---------------------------------------------------------------
# The platform plays here the part the peripheral outline plays in the main
# project: CPI and PRA are read against an outline plane; on a microblade core
# the plane every removal is struck from, or towards, is the platform. Cao et
# al. read the plunge of the body scars against "the best fit plane of core
# platform" (Fig. 3C). Their platform surface patch is not in the data, so the
# plane is fitted to what the data hold on the platform: the start and end
# points of the platform scars (least squares; at least 2 scars = 4 points).
#
#   centre   centroid of those points
#   normal   their smallest principal axis, oriented AWAY from the core body
#            (from the centroid of every non-platform scar point towards the
#            platform); a removal with a positive component along it runs up
#            towards the platform
#   quality  rms distance of the points to the plane (mm), and the planarity
#            ratio = smallest / middle singular value
#
# A frame is not used when the ratio exceeds PLANARITY_MAX: the platform points
# are then nearly as thick as they are wide, i.e. they do not lie on one
# surface (L1-148, platform scars at both ends of an opposed-platform core).
# The microblades of the platform are the microblade scars that run away from
# it (negative component along the normal): a core worked from two opposed
# platforms (01 lists them) has microblades from the other end too.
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
# + = towards the side n points to (up, towards the platform), - = away
signed_plunge <- function(U, n) deg(asin(pmin(1, pmax(-1, as.vector(U %*% n)))))

# --- the planar random interval ----------------------------------------------------------
# Platform scars lie in the platform by construction, so "no organisation" for
# them is a direction uniform in that plane, not on the sphere. Their SPI and
# ER are read in the plane (directions projected into it and renormalised)
# against R_PLANAR random cores of the same scar count with directions uniform
# on the circle; same 2.5 / 97.5% bounds as the main project. Seeds
# SEED_S12 + 3000 + n. (Under that null n * SPI^2 -> chisq(2) / 2.)
R_PLANAR <- 20000L
planar_par <- function(U2) {          # U2: n x 2 unit rows
  spi <- sqrt(sum(colMeans(U2)^2))
  TT  <- crossprod(U2) / nrow(U2)
  ev  <- eigen(TT, symmetric = TRUE, only.values = TRUE)$values
  c(SPI = spi, ER = 1 - ev[2] / ev[1])
}
planar_null <- function(n) {
  set.seed(SEED_S12 + 3000L + n)
  th <- matrix(stats::runif(n * R_PLANAR, 0, 2 * pi), n, R_PLANAR)
  cx <- colMeans(cos(th)); sx <- colMeans(sin(th))
  a  <- colMeans(cos(th)^2); b <- colMeans(sin(th)^2); cc <- colMeans(cos(th) * sin(th))
  tr <- a + b; dt <- sqrt(pmax(0, (a - b)^2 + 4 * cc^2))
  l1 <- (tr + dt) / 2; l2 <- (tr - dt) / 2
  list(SPI = sqrt(cx^2 + sx^2), ER = 1 - l2 / l1)
}
.planar_cache <- new.env(parent = emptyenv())
planar_baseline <- function(parameter, value, n) {
  key <- as.character(n)
  if (is.null(.planar_cache[[key]])) .planar_cache[[key]] <- planar_null(n)
  z <- .planar_cache[[key]][[parameter]]
  q <- stats::quantile(z, c(0.025, 0.5, 0.975), names = FALSE)
  list(lower05 = q[1], median = q[2], upper95 = q[3], percentile = 100 * mean(z < value),
       verdict = if (value > q[3]) "above" else if (value < q[1]) "below" else "indistinguishable")
}

# --- three-start values of the working face ---------------------------------------------
# The angular extent of the working face: the start points of the microblades
# of the platform, as polar angles about the platform centre in the platform
# plane. The span of a set of angles is 360 minus the largest gap between them.
# The span of all starts grows with the number of microblades, so it is read
# the way the rarefied indices read SPI, ER and IR: on every combination of 3
# starts, averaged (the "three-start value"; every combination is enumerated,
# at most C(25, 3) = 2300 here). R_start, the length of the mean unit start
# radius, is read the same way: 1 = every start at one point of the periphery,
# low = starts all round it.
span_of <- function(th) {
  s <- sort(th %% (2 * pi))
  360 - deg(max(diff(c(s, s[1] + 2 * pi))))
}
three_start_values <- function(th) {
  if (length(th) < 3L) return(c(span3 = NA_real_, Rstart3 = NA_real_))
  cmb <- utils::combn(length(th), 3L)
  sp <- apply(cmb, 2, function(i) span_of(th[i]))
  rr <- apply(cmb, 2, function(i) sqrt(mean(cos(th[i]))^2 + mean(sin(th[i]))^2))
  c(span3 = mean(sp), Rstart3 = mean(rr))
}

# --- tests -----------------------------------------------------------------------------------
# Two materials, one value per core: Welch t (means reported, as the framework
# compares groups), and a label permutation of the difference in means
# (N_PERM, seed SEED_S12 + 1) as a check that does not lean on normality.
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
