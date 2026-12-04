# fig_sandinggai.R -- Figure 4: CPI and PRA of the peripherally exploited cores
# from Sandinggai (fig-sandinggai of the manuscript).
#
#   Double column, 190 mm wide like every figure of the paper, with the shared
#   theme and helpers of R/palette.R. Laid out as fig_angles.R, without box
#   plots or tests: no groups are compared.
#   Top: a key of the core types recorded by Li et al. (2022), then two scatter
#   panels, one point per core:
#     a  CPI mean against CPI GMD, with a dashed line at 30 deg: the GMD of
#        removals spread evenly between aiming at the centre and running along the
#        edge on a circular outline (CPI uniform on 90-180 deg; manuscript
#        Section 3.1.3),
#     b  PRA mean against PRA GMD,
#   each core value computed from its scars (GMD = gini_md()). Points in COL_SDG,
#   one shape per type (square, diamond, circle), opacity 0.8; the four specimens
#   drawn below are ringed in black and numbered.
#   Axes: the range of the core values, 6% of it added on x and 9% on y (y of a
#   widened to take the 30 deg line if needed).
#   Bottom: four cores classified as centripetal in plan view (R/plan_views.R),
#   numbered as in the panels, with their type, number of scars, and mean / GMD
#   of CPI and PRA; then the PRA colour bar and the line key of the plan views.
#
# Input : results/scar_angles/sdg_cpi_pra_per_scar.csv; the core values are
#         checked against results/angle_summary/cpi_pra_descriptive.csv (block
#         SDG); figures/figure_assets/cpi_specimens.csv and cpi_<specimen>.png
#         (the plan views, drawn by analysis/scripts/fig_cpi_specimens.py)
# Output: figures/fig_sandinggai.png (600 dpi);
#         results/fig_sandinggai/fig_sandinggai_values.csv (the core values drawn,
#         with the number of each specimen shown)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

FIGURE <- "fig_sandinggai"                                         # rows of cpi_specimens.csv
TYPES  <- c("Unifacial_centripetal", "Bifacial_centripetal", "Core_on_flake")
LABELS <- c(Unifacial_centripetal = "Unifacial centripetal",
            Bifacial_centripetal = "Bifacial centripetal", Core_on_flake = "Core-on-flake")
SHAPE  <- c(Unifacial_centripetal = 15, Bifacial_centripetal = 18, Core_on_flake = 16)
MEAS   <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
AX_TITLE <- c(CPI_mean = "CPI mean (°)", CPI_GMD = "CPI GMD (°)",
              PRA_mean = "PRA mean (°)", PRA_GMD = "PRA GMD (°)")
PANELS <- list(a = c(x = "CPI_mean", y = "CPI_GMD"), b = c(x = "PRA_mean", y = "PRA_GMD"))
GMD_EVEN <- 30            # CPI GMD of CPI uniform on 90-180 deg: (180 - 90) / 3
TOL <- 1e-9

# ---- style: R/palette.R (make_theme_fig, row_letter) as every figure ---------------
FONT    <- "Arial"
FS_KEY  <- 7.5            # key of the types
FS_NOTE <- 6.5            # note on the 30 deg line, specimen numbers
COL_REF <- "#9E9E9E"; COL_NOTE <- "#6E6E6E"; LW_REF <- 0.5     # the 30 deg line
# points: the diameter each shape is drawn at, mm (a square and a diamond look as
# large as a circle at a smaller and a larger size)
PT_CORE <- c(Unifacial_centripetal = 1.6, Bifacial_centripetal = 2.2, Core_on_flake = 1.8)
A_CORE  <- 0.8
PT_RING <- 3.0; LW_RING <- 0.7            # ring round a specimen (diameter mm, line pt)
X_PAD <- 0.06; Y_PAD <- 0.09               # shares of the range of the core values
NUM_DX <- 1.6; NUM_DY <- 1.1               # specimen number from its point, mm

# ---- geometry, mm (as fig_angles.R) -------------------------------------------------
FIG_W   <- 190
KEY_H   <- 4              # line of the type key
KEY_X0  <- 9              # left end of the type key
TITLE_H <- 5              # line of a panel letter
PANEL_H <- 56             # height of the scatter frames
GAP_AB  <- 6              # between frame a and the axis of b
SPEC_L  <- 3              # left edge of the first plan view
SPEC_R  <- 1.5            # right margin after the last plan view
SPEC_TOP_GAP <- 4         # from the bottom of the panels to the specimen titles
KEY_GAP <- 2              # from the scale bars to the PRA key

# ---- helpers (shared definitions in R/palette.R and R/plan_views.R) ---------------
theme_fig <- make_theme_fig()
rel <- function(...) here::here("results", ...)

# ---- data ----------------------------------------------------------------------
scar <- utils::read.csv(rel("scar_angles", "sdg_cpi_pra_per_scar.csv"))
stopifnot(all(scar$block == "SDG"), !anyNA(scar[c("CPI", "PRA")]),
          !anyDuplicated(scar[c("ID", "scar")]))
desc <- utils::read.csv(rel("angle_summary", "cpi_pra_descriptive.csv"))
desc <- desc[desc$assemblage == "SDG", ]
stopifnot(!anyDuplicated(desc$ID), setequal(desc$ID, scar$ID), all(desc$type %in% TYPES))

# core values; must equal those of angle_summary.R
core <- do.call(rbind, lapply(split(scar, scar$ID), function(x) data.frame(
  ID = x$ID[1], type = x$core_type[1], n_scar = nrow(x), n_cpi = nrow(x),
  CPI_mean = mean(x$CPI), CPI_GMD = gini_md(x$CPI),
  PRA_mean = mean(x$PRA), PRA_GMD = gini_md(x$PRA))))
chk <- desc[match(core$ID, desc$ID), ]
d_chk <- abs(unname(as.matrix(chk[MEAS])) - unname(as.matrix(core[MEAS])))
stopifnot(!anyNA(chk$ID), all(chk$type == core$type), all(chk$n_scar == core$n_scar),
          all(chk$n_cpi == core$n_cpi), !anyNA(d_chk), max(d_chk) < TOL)
cat(sprintf("\nCore values (CPI/PRA mean and GMD) of %d cores equal cpi_pra_descriptive.csv: max |difference| %.2e deg\n",
            nrow(core), max(d_chk)))
core$type <- factor(core$type, TYPES)
n_type <- as.integer(table(core$type))
cat("\nCores per type\n"); print(stats::setNames(n_type, LABELS[TYPES]))

# the specimens of the plan views, numbered in their order
views <- read_plan_views(FIGURE, core)
core$spec <- match(core$ID, views$ID)                              # NA: not shown below
views <- cbind(views[c("order", "ID", "specimen", "file", "width_mm", "height_mm", "dpi", "mm_per_mm", "img")],
               core[match(views$ID, core$ID), c("type", "n_scar", MEAS)])
stopifnot(all(grepl("centripetal", views$type)))                   # cores classified as centripetal
cat("\nSpecimens drawn in plan view\n")
print(views[c("order", "specimen", "type", "n_scar", MEAS, "mm_per_mm")], row.names = FALSE, digits = 4)

core <- core[order(core$type, core$ID), ]
save_result(transform(core[c("ID", "type", "n_scar", "spec", MEAS)], type = as.character(type)),
            "fig_sandinggai_values.csv", "fig_sandinggai")

# ---- axis ranges -------------------------------------------------------------------
pad_range <- function(v, s) { r <- range(v); r + c(-1, 1) * s * diff(r) }
LIM <- c(lapply(stats::setNames(MEAS[c(1, 3)], MEAS[c(1, 3)]), function(m) pad_range(core[[m]], X_PAD)),
         lapply(stats::setNames(MEAS[c(2, 4)], MEAS[c(2, 4)]), function(m) pad_range(core[[m]], Y_PAD)))
LIM$CPI_GMD <- range(LIM$CPI_GMD, GMD_EVEN - 2, GMD_EVEN + 4)
brk <- scales::breaks_pretty(n = 5)
cat("\nAxes (deg)\n")
print(data.frame(measure = MEAS, lo = vapply(LIM[MEAS], `[`, 1, 1), hi = vapply(LIM[MEAS], `[`, 1, 2),
                 breaks = vapply(MEAS, function(m) { b <- brk(LIM[[m]])
                   paste(b[b >= LIM[[m]][1] & b <= LIM[[m]][2]], collapse = ", ") }, "")),
      row.names = FALSE, digits = 5)
cat(sprintf("\nCores with CPI GMD above %d deg: %d of %d\n", GMD_EVEN, sum(core$CPI_GMD > GMD_EVEN), nrow(core)))

# ---- panels ------------------------------------------------------------------------
scatter_panel <- function(xm, ym, W, ref = FALSE) {
  sp <- core[!is.na(core$spec), ]
  dx <- NUM_DX * diff(LIM[[xm]]) / W
  dy <- NUM_DY * diff(LIM[[ym]]) / PANEL_H
  g <- ggplot(core, aes(.data[[xm]], .data[[ym]]))
  if (ref) g <- g +
    geom_hline(yintercept = GMD_EVEN, colour = COL_REF, linewidth = pt(LW_REF), linetype = "32") +
    annotate("text", x = LIM[[xm]][2] - 0.02 * diff(LIM[[xm]]), y = GMD_EVEN + 0.012 * diff(LIM[[ym]]),
             label = "even spread from edge to centre", hjust = 1, vjust = 0, family = FONT,
             size = fs(FS_NOTE), colour = COL_NOTE)
  g +
    geom_point(aes(shape = type, size = type), colour = COL_SDG, stroke = 0, alpha = A_CORE) +
    geom_point(data = sp, shape = 21, fill = NA, colour = "black",
               size = size21(PT_RING, stroke_of(LW_RING)), stroke = stroke_of(LW_RING)) +
    geom_text(data = sp, aes(x = .data[[xm]] + dx, y = .data[[ym]] + dy, label = spec),
              hjust = 0, vjust = 0, family = FONT, fontface = "bold", size = fs(FS_NOTE)) +
    scale_shape_manual(values = SHAPE) +
    scale_size_manual(values = size16(PT_CORE)) +
    scale_x_continuous(limits = LIM[[xm]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    scale_y_continuous(limits = LIM[[ym]], breaks = brk, labels = num_lab, expand = expansion(0)) +
    labs(x = AX_TITLE[[xm]], y = AX_TITLE[[ym]]) +
    theme_fig
}

# ---- assemble the top: key, letters and scatter panels ---------------------------
build_top <- function(W) {
  cells <- list(
    plot_spacer(),                             # the key of the types, drawn by draw_figure()
    row_letter("a"), row_letter("b"),
    scatter_panel(PANELS$a[["x"]], PANELS$a[["y"]], W, ref = TRUE),
    scatter_panel(PANELS$b[["x"]], PANELS$b[["y"]], W))
  design <- c(area(1, 1, 1, 3), area(2, 1), area(2, 3), area(3, 1), area(3, 3))
  wrap_plots(cells, design = design, widths = unit(c(W, GAP_AB, W), "mm"),
             heights = unit(c(KEY_H, TITLE_H, PANEL_H), "mm"))
}
W0 <- 70
d0 <- fig_size(build_top(W0), FIG_W)
W <- W0 + (FIG_W - d0[["w"]]) / 2
top <- build_top(W)
d1 <- fig_size(top, FIG_W)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
TOP_H <- d1[["h"]]

# ---- the specimen row and the key: positions, mm (as fig_angles.R) ---------------
SPEC_W <- views$width_mm[1]
stopifnot(all(views$width_mm == SPEC_W))
n_spec <- nrow(views)
spec_gap <- (FIG_W - SPEC_L - SPEC_R - n_spec * SPEC_W) / (n_spec - 1)
spec_x0 <- SPEC_L + (seq_len(n_spec) - 1) * (SPEC_W + spec_gap)
spec_title <- sprintf("%d  %s", views$order, gsub("_", "-", sub("^SDG_", "", views$specimen)))
spec_detail <- lapply(seq_len(n_spec), function(k) c(
  sprintf("%s, %d scars", LABELS[[as.character(views$type[k])]], views$n_scar[k]),
  sprintf("CPI %.0f° / %.0f°   PRA %.0f° / %.0f°",
          views$CPI_mean[k], views$CPI_GMD[k], views$PRA_mean[k], views$PRA_GMD[k])))
probe <- function(y_top) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = FIG_W, height = 200, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  pushViewport(viewport(x = 0, y = 0, width = unit(FIG_W, "mm"), height = unit(200, "mm"),
                        just = c("left", "bottom")))
  y_spec <- draw_plan_views(views, spec_x0, y_top, spec_title, spec_detail, font = FONT)
  y_key <- draw_plan_key(y_spec - KEY_GAP, x_bar = KEY_BAR_X, x_lines = KEY_LINES_X, font = FONT)
  c(spec = y_spec, key = y_key)
}
KEY_BAR_X <- spec_x0[1] + 24; KEY_LINES_X <- spec_x0[3] + 8
pr <- probe(200)
BOT_H <- SPEC_TOP_GAP + (200 - pr[["key"]])
FIG_H <- TOP_H + BOT_H
cat(sprintf("\nFigure %.0f x %.1f mm: top %.1f mm (scatter frames %.1f x %.0f mm), specimens and key %.1f mm;\n  plan views %.0f x %.0f mm, %.1f mm apart\n",
            FIG_W, FIG_H, TOP_H, W, PANEL_H, BOT_H, SPEC_W, views$height_mm[1], spec_gap))

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, y = 0, width = unit(FIG_W, "mm"), height = unit(FIG_H, "mm"),
                        just = c("left", "bottom")))
  pushViewport(viewport(x = 0, y = unit(FIG_H, "mm"), width = unit(FIG_W, "mm"),
                        height = unit(TOP_H, "mm"), just = c("left", "top")))
  grid.draw(patchworkGrob(top))
  popViewport()
  draw_point_key(x0 = KEY_X0, y = FIG_H - KEY_H / 2,
                 labels = sprintf("%s (n = %d)", LABELS[TYPES], n_type),
                 col = COL_SDG, pch = SHAPE[TYPES], d = PT_CORE[TYPES], alpha = A_CORE,
                 font = FONT, fs = FS_KEY)
  y_spec <- draw_plan_views(views, spec_x0, BOT_H - SPEC_TOP_GAP, spec_title, spec_detail, font = FONT)
  draw_plan_key(y_spec - KEY_GAP, x_bar = KEY_BAR_X, x_lines = KEY_LINES_X, font = FONT)
  popViewport()
}
save_figure(draw_figure, "fig_sandinggai.png", width = FIG_W, height = FIG_H, units = "mm")
