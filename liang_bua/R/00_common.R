# liang_bua/R/00_common.R
# -----------------------------------------------------------------------------
# Shared layer of the Liang Bua study. Everything this folder produces lives
# under liang_bua/; nothing under R/, results/ or figures/ of the main project
# is written to. What is READ from the main project:
#
#   R/utils/utils.R                 settings (PROJECT_SEED, N_PERM), palette,
#                                   geometry (derive_scar_vectors), io
#   R/null_model/bispec_common.R    the closed-form bispectrum, core_features(),
#                                   null_fit(), mahal2(); sources null_common.R,
#                                   which sources scar_baseline()
#   R/rarefied/rarefied_indices.R   rarefied indices
#   results/baseline/               the random intervals of SPI / ER / IR
#   results/null_model/bispec_null_fits.rds
#                                   the bispectrum random baseline, n = 3..60
#
# The scar data are data/raw/Liang Bua core vectors/: one Rhino "What" dump per
# core (Lin et al. 2024, JAS 167:105998) and "Liang Bua core data.csv".
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
})

source(here::here("R", "null_model", "bispec_common.R"))   # + utils, null_common
source(here::here("R", "rarefied", "rarefied_indices.R"))

LB_RAW_DIR <- here::here("data", "raw", "Liang Bua core vectors")
LB_META    <- file.path(LB_RAW_DIR, "Liang Bua core data.csv")

lb_dir <- function(...) {
  p <- here::here("liang_bua", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}
LB_RES <- function(f) lb_dir("results", f)
LB_FIG <- function(f) lb_dir("figures", f)

lb_write <- function(df, f) {
  readr::write_csv(df, LB_RES(f))
  cat(sprintf("  wrote %s\n", fs_rel(LB_RES(f))))
  invisible(df)
}
lb_figure <- function(plot, f, width = 7, height = 4.6, dpi = 600) {
  ggplot2::ggsave(LB_FIG(f), plot, width = width, height = height, dpi = dpi)
  cat(sprintf("  wrote %s\n", fs_rel(LB_FIG(f))))
  invisible(LB_FIG(f))
}

# --- the two hominin groups ---------------------------------------------------
# Lin et al. (2024): 21 multiplatform cores, 10 from Pleistocene units
# associated with Homo floresiensis and 11 from Holocene units associated with
# modern humans. The metadata file gives only the context code. Context 1E
# holds 10 cores and 8A/8B/8C 11; the paper puts the BALP core (BW009, 1E) in
# the H. floresiensis layer and both UABI cores (168, BW024; 8A, 8B) in the
# modern human assemblage, so 1E = H. floresiensis and 8* = H. sapiens.
GROUP_OF_CONTEXT <- function(ctx)
  ifelse(ctx == "1E", "H. floresiensis",
         ifelse(grepl("^8", ctx), "H. sapiens", NA_character_))
GROUP_ORDER  <- c("H. floresiensis", "H. sapiens")
GROUP_COLORS <- c("H. floresiensis" = "#2a78d6", "H. sapiens" = "#eb6834")   # validated pair (dataviz)
GROUP_SHAPES <- c("H. floresiensis" = 16, "H. sapiens" = 17)
group_factor <- function(x) factor(as.character(x), levels = GROUP_ORDER)

# --- the Rhino "What" dumps -----------------------------------------------------
# Every object in a file is a two-point curve named "LINE": an ON_NurbsCurve of
# order 2 (control points CV[0], CV[1]) or an ON_PolylineCurve (point[0],
# point[1]). The first point is read as the start of the scar (the point of
# percussion), the second as its end. One row per object, in file order.
.num3 <- function(s) {
  a <- regexpr("(", s, fixed = TRUE)
  b <- regexpr(")", s, fixed = TRUE)
  as.numeric(strsplit(substr(s, a + 1L, b - 1L), ",", fixed = TRUE)[[1]][1:3])
}

parse_rhino_lines <- function(path) {
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  x <- gsub(intToUtf8(0xFEFF), "", x, fixed = TRUE)
  starts <- grep("Rhino object:", x, fixed = TRUE)
  ends   <- c(starts[-1] - 1L, length(x))
  rows <- lapply(seq_along(starts), function(k) {
    b <- x[starts[k]:ends[k]]
    kind <- if (any(grepl("ON_PolylineCurve", b, fixed = TRUE))) "polyline"
            else if (any(grepl("ON_NurbsCurve", b, fixed = TRUE))) "nurbs_line"
            else NA_character_
    pts <- if (identical(kind, "polyline")) grep("point[", b, fixed = TRUE, value = TRUE)
           else grep("CV[", b, fixed = TRUE, value = TRUE)
    if (length(pts) != 2L)
      stop(sprintf("%s, object %d: %d points, expected 2", basename(path), k, length(pts)))
    if (identical(kind, "nurbs_line") &&
        !any(grepl("order = 2 cv_count = 2", b, fixed = TRUE)))
      stop(sprintf("%s, object %d: a NURBS curve that is not a straight line",
                   basename(path), k))
    s <- .num3(pts[1]); e <- .num3(pts[2])
    data.frame(object = k, kind = kind,
               layer = as.integer(sub("^.*layer index: *", "",
                                      grep("layer index", b, value = TRUE)[1])),
               rhino_id = sub("^.*id: *", "", grep("^ *id:", b, value = TRUE)[1]),
               Start_X = s[1], Start_Y = s[2], Start_Z = s[3],
               End_X = e[1], End_Y = e[2], End_Z = e[3])
  })
  do.call(rbind, rows)
}

# metadata, one row per core, with the file each core's vectors are in
read_lb_meta <- function() {
  m <- utils::read.csv(LB_META, stringsAsFactors = FALSE, check.names = FALSE)
  m$Object_ID <- trimws(as.character(m$Object_ID))
  files <- list.files(LB_RAW_DIR, pattern = "^LBA[0-9]+_.*[.]txt$")
  lab   <- sub("[.]txt$", "", files)
  num   <- as.integer(substr(lab, 4L, regexpr("_", lab, fixed = TRUE) - 1L))
  obj   <- sub("^LBA[0-9]+_", "", lab)
  i <- match(m$ID, num)
  if (anyNA(i) || any(obj[i] != m$Object_ID))
    stop("Liang Bua core data.csv and the vector files do not match one to one")
  m$core  <- lab[i]
  m$file  <- files[i]
  m$group <- GROUP_OF_CONTEXT(m$Context)
  m
}

# the scar table of the study: written by 01_read_vectors.R
read_lb_scars <- function() readr::read_csv(LB_RES("lb_scars.csv"), show_col_types = FALSE)

# unit directions of one core, from its rows of the scar table
lb_vhat <- function(g) derive_scar_vectors(as.data.frame(g))$v_hat

# --- the analysis sample ---------------------------------------------------------
# Lin et al. (2024) analysed the Liang Bua cores with a 5 mm scar size cut-off.
# Their numbers come back exactly (02_lin2024_replication.R) when a scar is a
# NURBS line object of the file and its start-to-end length is >= 5 mm; the
# single polyline object of every file is a reference line, not a scar. The
# same sample is used throughout so that every result here stands on the data
# the paper used. The project's own convention (no physical length cut-off,
# R/utils/filters.R) is run as a check: LB_SENSITIVITY below.
LB_CUTOFF_MM <- 5

LB_SENSITIVITY <- list(
  lin2024    = list(label = "Lin et al. sample: lines >= 5 mm", cutoff = 5, polyline = FALSE),
  all_lines  = list(label = "every line, no length cut-off",    cutoff = 0, polyline = FALSE),
  with_poly  = list(label = "lines >= 5 mm plus the polyline",   cutoff = 5, polyline = TRUE))

# rows of the scar table that enter the analysis
lb_select <- function(scars, cutoff = LB_CUTOFF_MM, polyline = FALSE) {
  keep <- scars$L >= cutoff & (scars$kind == "nurbs_line" | (polyline & scars$kind == "polyline"))
  scars[keep, , drop = FALSE]
}

# Seeds: this folder's block of streams is PROJECT_SEED + 500000, clear of every
# block of the main project (R/rarefied uses 100000-400000 and 700000,
# R/null_model < 4000).
SEED_LB <- PROJECT_SEED + 500000L
