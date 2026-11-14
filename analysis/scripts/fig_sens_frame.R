# fig_sens_frame.R -- supplementary figure (S8.4): the CPI mean of each core
# when the reference frame of CPI (centre and plane) is changed
# (sens_reference_frame.R).
#
#   a  change of each core's CPI mean from the baseline (deg). x = setting:
#      centre moved 5, 10, 20% of the mean outline radius, plane tilted 5 and
#      10 deg, centre redefined as a1 (mean of the 64 landmarks), a2 (mean of the
#      outline vertices) and b (centroid of the scar starts). Three box plots per
#      setting, side by side: experimental Levallois, experimental Discoid,
#      Sandinggai peripheral cores. Random settings pool all cores x all 200
#      replicates; the redefined centres have one value per core. Boxes: quartiles,
#      whiskers to the most extreme value within 1.5 IQR, points beyond. y = 0 line.
#   b  the 18 Sandinggai peripheral cores, one column each, ordered by their
#      baseline CPI mean: the baseline (filled dot), the 2.5-97.5% range over the
#      200 replicates of the 10% centre shift (bar), and the values under the
#      centres a1, a2 and b (open circle, open triangle, cross). SDG_L3_804 and
#      SDG_L4_2165 are marked (shaded column, bold label). Dashed line at 90 deg.
#
# Input : results/sens_reference_frame/frame_cpi_mean_reps.csv,
#         frame_core_detail.csv (class of every core)
# Output: figures/sensitivity/fig_sens_frame.png (600 dpi);
#         results/fig_sens_frame/fig_sens_frame_boxes.csv (the box statistics of a),
#         results/fig_sens_frame/fig_sens_frame_sdg.csv (the values of b)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "fig_sens_frame"

# ---- style (fig_scarcount.R, fig_sensitivity_summary.R) ---------------------------
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5
ZERO_COL <- "grey70"; LW_ZERO <- 0.5
LW_BOX <- 0.4; PT_OUT <- 0.5; BOX_W <- 0.72; LIGHT <- 0.6
REF90_COL <- "grey55"; LT_REF <- "44"
RANGE_COL <- "grey62"; LW_RANGE <- 1.4
PT_DOT <- 1.5; PT_SYM <- 1.5
MARK_FILL <- "grey93"
FIG_W <- 190; FIG_H <- 138; TITLE_H <- 5; H_A <- 0.95   # heights a : b
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME)
lighten <- function(col, s) grDevices::colorRampPalette(c(col, "white"))(101)[round(100 * s) + 1]

CLASSES <- c("EXP Levallois", "EXP Discoid", "SDG peripheral")
CLASS_COL <- c(`EXP Levallois` = unname(PAL_TYPE[["Levallois"]]), `EXP Discoid` = unname(PAL_TYPE[["Discoid"]]),
               `SDG peripheral` = "grey40")
SETTINGS <- c("shift_5", "shift_10", "shift_20", "tilt_5", "tilt_10",
              "centre_landmarks_a1", "centre_vertices_a2", "centre_starts_b")
SET_LAB <- c(shift_5 = "Centre\nmoved 5%", shift_10 = "Centre\nmoved 10%", shift_20 = "Centre\nmoved 20%",
             tilt_5 = "Plane\ntilted 5°", tilt_10 = "Plane\ntilted 10°",
             centre_landmarks_a1 = "Centre a1", centre_vertices_a2 = "Centre a2", centre_starts_b = "Centre b")
B_SHIFT <- "shift_10"
MARKED <- c("SDG_L3_804", "SDG_L4_2165")
ALT <- c(centre_landmarks_a1 = "a1", centre_vertices_a2 = "a2", centre_starts_b = "b")
ALT_SHAPE <- c(a1 = 1, a2 = 2, b = 4)

rd_csv <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)
w   <- readr::read_csv(here::here("results", "sens_reference_frame", "frame_cpi_mean_reps.csv"),
                       show_col_types = FALSE, name_repair = "minimal")
det <- rd_csv("sens_reference_frame", "frame_core_detail.csv")
ids <- names(w)[-(1:2)]
cls <- unique(det[, c("ID", "class")])
cls <- cls$class[match(ids, cls$ID)]
stopifnot(length(ids) == 44L, !anyNA(cls), setequal(unique(cls), CLASSES),
          setequal(unique(w$setting), c("baseline", SETTINGS)), sum(w$setting == "baseline") == 1L,
          all(MARKED %in% ids[cls == "SDG peripheral"]))
base <- unlist(w[w$setting == "baseline", ids])

# ---- a: change from the baseline, all cores x replicates ---------------------------
long <- do.call(rbind, lapply(SETTINGS, function(s) {
  m <- as.matrix(w[w$setting == s, ids])
  ch <- sweep(m, 2, base)
  data.frame(setting = s, class = rep(cls, each = nrow(m)), change = as.vector(ch))
}))
box_stats <- do.call(rbind, lapply(SETTINGS, function(s) do.call(rbind, lapply(CLASSES, function(cl) {
  x <- long$change[long$setting == s & long$class == cl]
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)   # type 7, as stat_boxplot()
  iqr <- q[3] - q[1]
  inside <- x[x >= q[1] - 1.5 * iqr & x <= q[3] + 1.5 * iqr]
  data.frame(setting = s, class = cl, cores = sum(cls == cl), values = length(x), q25 = q[1], median = q[2],
             q75 = q[3], whisker_lo = min(inside), whisker_hi = max(inside), outliers = length(x) - length(inside),
             min = min(x), max = max(x))
}))))
rownames(box_stats) <- NULL
stopifnot(nrow(box_stats) == 24L, !anyNA(box_stats))
save_result(box_stats, "fig_sens_frame_boxes.csv", OUT)

long$setting <- factor(long$setting, levels = SETTINGS)
long$class <- factor(long$class, levels = CLASSES)
n_cl <- table(factor(cls, levels = CLASSES))
CLASS_LAB <- c(`EXP Levallois` = sprintf("Experimental Levallois (%d)", n_cl[["EXP Levallois"]]),
               `EXP Discoid` = sprintf("Experimental Discoid (%d)", n_cl[["EXP Discoid"]]),
               `SDG peripheral` = sprintf("Sandinggai peripheral (%d)", n_cl[["SDG peripheral"]]))
sep_x <- c(3.5, 5.5)                                     # shift | tilt | redefined centre
pa <- ggplot(long, aes(setting, change, colour = class, fill = class)) +
  geom_vline(xintercept = sep_x, colour = "grey88", linewidth = pt(0.4)) +
  geom_hline(yintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO)) +
  geom_boxplot(width = BOX_W, position = position_dodge(width = 0.8), linewidth = pt(LW_BOX),
               outlier.shape = 16, outlier.size = size16(PT_OUT), outlier.stroke = 0, outlier.alpha = 0.6,
               staplewidth = 0) +
  scale_colour_manual(values = CLASS_COL, labels = CLASS_LAB, name = NULL) +
  scale_fill_manual(values = vapply(CLASS_COL, lighten, "", s = LIGHT), labels = CLASS_LAB, name = NULL) +
  scale_x_discrete(labels = SET_LAB) +
  scale_y_continuous(breaks = seq(-40, 20, 10), labels = num_lab, expand = expansion(mult = 0.03)) +
  labs(x = NULL, y = "Change of the CPI mean (°)") +
  theme_fig +
  theme(legend.position = "bottom", legend.text = element_text(size = FS_LEG),
        legend.key.width = unit(4, "mm"), legend.key.height = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-1, 0, 0, 0),
        axis.text.x = element_text(size = FS_TICK, colour = "black", lineheight = 0.9))

# ---- b: the 18 Sandinggai peripheral cores -----------------------------------------
sdg <- ids[cls == "SDG peripheral"]
m10 <- as.matrix(w[w$setting == B_SHIFT, sdg])
sv <- data.frame(ID = sdg, baseline = base[sdg],
                 shift10_q025 = apply(m10, 2, stats::quantile, 0.025, names = FALSE),
                 shift10_q975 = apply(m10, 2, stats::quantile, 0.975, names = FALSE),
                 a1 = unlist(w[w$setting == "centre_landmarks_a1", sdg]),
                 a2 = unlist(w[w$setting == "centre_vertices_a2", sdg]),
                 b  = unlist(w[w$setting == "centre_starts_b", sdg]),
                 marked = sdg %in% MARKED, row.names = NULL)
sv <- sv[order(sv$baseline), ]
rownames(sv) <- NULL
stopifnot(nrow(sv) == 18L, sum(m10[, 1] > 0) == 200L)
save_result(sv, "fig_sens_frame_sdg.csv", OUT)

sv$x <- seq_len(nrow(sv))
alt <- do.call(rbind, lapply(names(ALT_SHAPE), function(k) data.frame(x = sv$x, y = sv[[k]], what = k)))
alt$what <- factor(alt$what, levels = names(ALT_SHAPE))
lab_b <- parse(text = ifelse(sv$marked, sprintf('bold("%s")', sv$ID), sprintf('"%s"', sv$ID)))
y_lo_b <- min(85, floor(min(sv$shift10_q025, sv$a1, sv$a2, sv$b) / 5) * 5 - 5)
ALT_LAB <- c(a1 = "Centre a1", a2 = "Centre a2", b = "Centre b")   # defined in the caption
pb <- ggplot() +
  geom_rect(data = sv[sv$marked, ], aes(xmin = x - 0.5, xmax = x + 0.5), ymin = -Inf, ymax = Inf,
            fill = MARK_FILL, colour = NA) +
  geom_hline(yintercept = 90, colour = REF90_COL, linewidth = pt(0.5), linetype = LT_REF) +
  annotate("text", x = nrow(sv) + 0.45, y = 90, label = "90°", colour = REF90_COL, family = FONT,
           size = fs(FS_LEG), hjust = 1, vjust = -0.4) +
  geom_linerange(data = sv, aes(x = x, ymin = shift10_q025, ymax = shift10_q975, linetype = "range"),
                 colour = RANGE_COL, linewidth = pt(LW_RANGE)) +
  geom_point(data = sv, aes(x, baseline, fill = "Baseline"), shape = 21,
             colour = COL_DARK, size = size21(PT_DOT, 0), stroke = 0) +
  geom_point(data = alt, aes(x, y, shape = what), colour = COL_DARK, size = size16(PT_SYM),
             stroke = stroke_of(0.5)) +
  scale_fill_manual(values = COL_DARK, name = NULL, guide = guide_legend(order = 1)) +
  scale_linetype_manual(values = c(range = "solid"), labels = "Centre moved 10%: 2.5–97.5% range",
                        name = NULL, guide = guide_legend(order = 2, override.aes = list(linewidth = pt(LW_RANGE)))) +
  scale_shape_manual(values = ALT_SHAPE, labels = ALT_LAB, name = NULL, guide = guide_legend(order = 3)) +
  scale_x_continuous(breaks = sv$x, labels = lab_b, expand = expansion(add = 0.3)) +
  scale_y_continuous(limits = c(y_lo_b, NA), breaks = seq(90, 180, 15), labels = num_lab,
                     expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = "CPI mean (°)") +
  theme_fig +
  theme(axis.text.x = element_text(size = FS_TICK, colour = "black", angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "bottom", legend.text = element_text(size = FS_LEG),
        legend.key.width = unit(4, "mm"), legend.key.height = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-1, 0, 0, 0),
        legend.spacing.x = unit(1, "mm"))

fig <- wrap_plots(row_letter("a", "Change of each core's CPI mean from the baseline", title_dx = 4), pa,
                  row_letter("b", "Sandinggai peripheral cores", title_dx = 4), pb,
                  ncol = 1, heights = unit(c(TITLE_H, H_A, TITLE_H, 1), c("mm", "null", "mm", "null")))
save_figure(fig, "fig_sens_frame.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
