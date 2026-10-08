# liangbua_vectors.R -- read the 21 Rhino dumps of the Liang Bua cores into one
# scar table (one row per object: the NURBS lines and the one reference
# polyline of each file) and one core table (metadata, counts, the polyline,
# the Z range of the scar end points).
#
# Input : data/raw/Liang Bua core vectors/
# Output: results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "liangbua_vectors"

meta <- read_lb_meta()
stopifnot(nrow(meta) == 21L, !anyNA(meta$group),
          sum(meta$group == "H. floresiensis") == 10L,
          sum(meta$group == "H. sapiens") == 11L)

scars <- dplyr::bind_rows(lapply(seq_len(nrow(meta)), function(i) {
  d <- parse_rhino_lines(file.path(LB_RAW_DIR(), meta$file[i]))
  data.frame(core = meta$core[i], d, stringsAsFactors = FALSE)
}))
scars$L <- sqrt((scars$End_X - scars$Start_X)^2 + (scars$End_Y - scars$Start_Y)^2 +
                (scars$End_Z - scars$Start_Z)^2)
scars$scar      <- scars$kind == "nurbs_line"
scars$in_sample <- scars$scar & scars$L >= LB_CUTOFF_MM

per_file <- table(scars$core, scars$kind)
if (any(per_file[, "polyline"] != 1L))
  stop("a file does not hold exactly one polyline")
if (any(scars$L <= SCAR_LEN_MIN)) stop("a zero-length line")

core_tab <- dplyr::bind_rows(lapply(meta$core, function(cc) {
  g  <- scars[scars$core == cc, ]
  ln <- g[g$scar, ]
  pl <- g[!g$scar, ]
  pts <- rbind(as.matrix(ln[, c("Start_X", "Start_Y", "Start_Z")]),
               as.matrix(ln[, c("End_X", "End_Y", "End_Z")]))
  tibble::tibble(core = cc,
                 n_objects = nrow(g), n_lines = nrow(ln),
                 n_sample = sum(ln$in_sample), n_lt5 = sum(ln$L < LB_CUTOFF_MM),
                 line_L_median = stats::median(ln$L), line_L_max = max(ln$L),
                 polyline_L = pl$L, polyline_longest = pl$L > max(ln$L),
                 polyline_x_span = max(abs(c(pl$Start_X, pl$End_X))),
                 polyline_start_at_origin = abs(pl$Start_X) < 0.05 & abs(pl$Start_Y) < 0.05,
                 z_mean = mean(pts[, 3]), z_min = min(pts[, 3]), z_max = max(pts[, 3]))
}))
cores <- meta %>%
  select(ID, core, Object_ID, Context, group, Type, delaTorre2011, Vol, SA, Platform_n) %>%
  left_join(core_tab, by = "core")

save_result(scars, "lb_scars.csv", OUT)
save_result(cores, "lb_cores.csv", OUT)
