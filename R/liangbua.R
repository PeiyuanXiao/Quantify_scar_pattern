# liangbua.R -- reading the Liang Bua core vectors (Lin et al. 2024, JAS
# 167:105998): one Rhino "What" dump per core and "Liang Bua core data.csv".
#
# Every object in a dump is a two-point curve: an order-2 ON_NurbsCurve (a
# scar, first point = point of percussion) or the one ON_PolylineCurve of the
# file (a reference line, not a scar). The analysis sample is that of Lin et
# al.: NURBS lines with a start-to-end length of at least 5 mm.

LB_RAW_DIR <- function() raw_path("Liang Bua core vectors")
LB_META    <- function() file.path(LB_RAW_DIR(), "Liang Bua core data.csv")

# Context 1E holds the 10 Pleistocene cores (H. floresiensis), 8A/8B/8C the 11
# Holocene cores (H. sapiens).
GROUP_OF_CONTEXT <- function(ctx)
  ifelse(ctx == "1E", "H. floresiensis",
         ifelse(grepl("^8", ctx), "H. sapiens", NA_character_))
GROUP_ORDER <- c("H. floresiensis", "H. sapiens")
group_factor <- function(x) factor(as.character(x), levels = GROUP_ORDER)

.num3 <- function(s) {
  a <- regexpr("(", s, fixed = TRUE)
  b <- regexpr(")", s, fixed = TRUE)
  as.numeric(strsplit(substr(s, a + 1L, b - 1L), ",", fixed = TRUE)[[1]][1:3])
}

# one row per object of a dump, in file order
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

# metadata, one row per core, with the file each core is in
read_lb_meta <- function() {
  m <- utils::read.csv(LB_META(), stringsAsFactors = FALSE, check.names = FALSE)
  m$Object_ID <- trimws(as.character(m$Object_ID))
  files <- list.files(LB_RAW_DIR(), pattern = "^LBA[0-9]+_.*[.]txt$")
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

# unit directions of one core, from its rows of the scar table
liangbua_vhat <- function(g) derive_scar_vectors(as.data.frame(g))$v_hat

LB_CUTOFF_MM <- 5

# rows of the scar table that enter the analysis
liangbua_select <- function(scars, cutoff = LB_CUTOFF_MM, polyline = FALSE) {
  keep <- scars$L >= cutoff & (scars$kind == "nurbs_line" | (polyline & scars$kind == "polyline"))
  scars[keep, , drop = FALSE]
}

