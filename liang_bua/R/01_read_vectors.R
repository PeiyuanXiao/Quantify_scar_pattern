# liang_bua/R/01_read_vectors.R
# -----------------------------------------------------------------------------
# Read the 21 Rhino "What" dumps into one scar table and one core table.
#
# Every object in a file is a two-point curve. Each file holds exactly one
# ON_PolylineCurve and a set of order-2 ON_NurbsCurve lines. The polyline is
# not a scar: it lies in the X = 0 plane, starts at X = Y = 0 in most files and
# is longer than every line of its file in 20 of 21, i.e. it is the reference
# the file was posed on; and 02 shows that Lin et al. (2024) left it out.
#
# FRAME. Lin et al. moved each core so that the least-squares plane of the
# whole model lies on Z = 0. The scar end points do straddle Z = 0 on every core
# (mean Z of all points, per core, is written as z_mean), consistent with the
# vectors being delivered in that frame. That plane is used only by the plunge
# reading of 03; SPI, ER, IR and the bispectrum do not depend on the frame.
#
# Output: liang_bua/results/lb_scars.csv   one row per object
#         liang_bua/results/lb_cores.csv   one row per core
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))

meta <- read_lb_meta()
stopifnot(nrow(meta) == 21L, !anyNA(meta$group),
          sum(meta$group == "H. floresiensis") == 10L,
          sum(meta$group == "H. sapiens") == 11L)

scars <- dplyr::bind_rows(lapply(seq_len(nrow(meta)), function(i) {
  d <- parse_rhino_lines(file.path(LB_RAW_DIR, meta$file[i]))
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

lb_write(scars, "lb_scars.csv")
lb_write(cores, "lb_cores.csv")

cat("\n=== 01  Liang Bua vectors ===\n")
cat(sprintf("  %d files, %d objects: %d lines + %d polylines\n", nrow(meta), nrow(scars),
            sum(scars$scar), sum(!scars$scar)))
cat(sprintf("  lines >= %g mm (the analysis sample): %d; shorter: %d\n", LB_CUTOFF_MM,
            sum(scars$in_sample), sum(scars$scar & !scars$in_sample)))
cat(sprintf("  polyline longest object of its file: %d of 21; starts at X = Y = 0: %d of 21\n",
            sum(cores$polyline_longest), sum(cores$polyline_start_at_origin)))
cat(sprintf("  mean Z of the scar end points per core: %.1f to %.1f (frame: core plane on Z = 0)\n",
            min(cores$z_mean), max(cores$z_mean)))
print(as.data.frame(cores %>% group_by(group) %>%
  summarise(cores = n(), scars = sum(n_sample),
            n_median = median(n_sample), n_min = min(n_sample), n_max = max(n_sample),
            .groups = "drop")), row.names = FALSE)
