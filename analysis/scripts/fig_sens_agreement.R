# fig_sens_agreement.R -- supplementary figure (S8.0): how often each claim of
# the main text survives each perturbation, drawn as a table (geom_tile +
# geom_text).
#
# Columns (claims of the main text):
#   1 CPI mean: no difference between experimental Levallois and Discoid cores
#   2 CPI GMD: no difference          3 PRA mean: no difference
#   4 PRA GMD: Levallois higher
#   5 Sandinggai: every peripheral core centripetal (all 18 CPI means > 90 deg)
# Rows, in four groups: scar length threshold T = 0 (main analysis), 5, 10 mm
# (sens_scar_length.R); direction recording error sigma = 5-20 deg
# (sens_angle_jitter.R); truncated starts f = 0.1-0.5 (sens_start_truncation.R);
# reference frame: centre moved 5, 10, 20%, plane tilted 5, 10 deg, centre =
# landmark mean (a1), outline vertex mean (a2), scar-start centroid (b)
# (sens_reference_frame.R).
#
# A cell agrees with the main text when: columns 1-3, Welch p >= 0.05;
# column 4, p < 0.05 and Levallois minus Discoid > 0; column 5, the smallest
# CPI mean of the 18 Sandinggai peripheral cores > 90 deg.
#   random settings (sigma, f, shift, tilt): the share of replicates that agree
#   fixed settings (T, a1, a2, b): a tick or a cross, with p below (column 5:
#     the smallest CPI mean)
#   not applicable: a dash (the truncation analysis does not use Sandinggai)
# Exact from the result files, except where only quantiles are stored:
#   column 4 under sigma and tilt: pct_p_lt_05 counts p < 0.05, but the sign of
#     the difference is not stored per replicate. The 2.5% quantile of the
#     difference (type 7, h = 1 + 0.025 (n - 1)) is > 0, so at most floor(h)
#     replicates can have a difference <= 0: the share lies in
#     [pct - 100 floor(h) / n, pct].
#   column 5 under sigma: only quantiles of the per-replicate minimum are
#     stored; its 2.5% quantile is > 90, so the share lies in
#     [100 - 100 floor(h) / n, 100].
#   These cells are drawn as ranges; the script stops if a range spans two
#   colour classes.
# PRA does not depend on the scar starts or the centre: under truncation and
# under a moved centre the PRA columns are those of the main analysis (checked).
# Colour classes: >= 95% or tick, light green; 50-95%, light yellow; < 50% or
# cross, light red; dash, white. R/palette.R has no light fills of this kind,
# so they are defined here (see CELL_FILL).
#
# Input : results/sens_scar_length/angles_levdisc.csv, angles_sdg_ranges.csv;
#         results/sens_angle_jitter/jitter_levdisc.csv, jitter_sdg_ranges.csv;
#         results/sens_start_truncation/trunc_levdisc.csv;
#         results/sens_reference_frame/frame_levdisc.csv, frame_cpi_mean_reps.csv,
#         frame_core_detail.csv
# Output: figures/sensitivity/fig_sens_agreement.png (600 dpi);
#         results/fig_sens_agreement/fig_sens_agreement_values.csv (every cell)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(ggplot2))
OUT <- "fig_sens_agreement"

# ---- style (fig_scarcount.R, fig_sensitivity_summary.R) ---------------------------
FONT <- "Arial"; FS_HEAD <- 6.5; FS_ROW <- 7; FS_GROUP <- 7.5; FS_MAIN <- 7.5; FS_SUB <- 5.5
# light fills, not in R/palette.R: soft enough for dark text (COL_DARK) on top
CELL_FILL <- c(agree = "#DDEFD6",     # >= 95% or tick
               partial = "#FAF0C8",   # 50-95%
               disagree = "#F5D3CE",  # < 50% or cross
               na = "#FFFFFF")        # dash
GRID_COL <- "white"; RULE_COL <- "grey60"; LW_RULE <- 0.4
FIG_W <- 190
LABEL_W <- 44                         # row-label column, mm
COL_W <- (FIG_W - LABEL_W) / 5        # data columns, mm
HEAD_H <- 13; ROW_H <- 7.2; GROUP_H <- 5.6; GAP_H <- 1.2   # mm
TILE_PAD <- 0.5                       # white gap around each cell, mm

COLS <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD", "SDG")
COL_HEAD <- c("CPI mean:\nno difference\n(Levallois vs Discoid)", "CPI GMD:\nno difference",
              "PRA mean:\nno difference", "PRA GMD:\nLevallois higher",
              "Sandinggai: every core\ncentripetal\n(CPI mean > 90°)")
SDG_CPI_MIN <- 90

rd_csv <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)
len  <- rd_csv("sens_scar_length", "angles_levdisc.csv")
lsdg <- rd_csv("sens_scar_length", "angles_sdg_ranges.csv")
jit  <- rd_csv("sens_angle_jitter", "jitter_levdisc.csv")
jsdg <- rd_csv("sens_angle_jitter", "jitter_sdg_ranges.csv")
trc  <- rd_csv("sens_start_truncation", "trunc_levdisc.csv")
frm  <- rd_csv("sens_reference_frame", "frame_levdisc.csv")
reps <- readr::read_csv(here::here("results", "sens_reference_frame", "frame_cpi_mean_reps.csv"),
                        show_col_types = FALSE, name_repair = "minimal")
det  <- rd_csv("sens_reference_frame", "frame_core_detail.csv")
sdg_ids <- unique(det$ID[det$class == "SDG peripheral"])
stopifnot(length(sdg_ids) == 18L, all(sdg_ids %in% names(reps)))

# ---- cell builders -------------------------------------------------------------------
# k: the replicates that can lie below a type-7 2.5% quantile of n values
n_below_q025 <- function(n) floor(1 + 0.025 * (n - 1))
cls_of <- function(x) ifelse(x >= 95, "agree", ifelse(x >= 50, "partial", "disagree"))
pct_txt <- function(x) ifelse(abs(x - round(x)) < 1e-9, sprintf("%d%%", as.integer(round(x))), sprintf("%.1f%%", x))
p_txt <- function(p) paste0("p ", fp(p))            # "p = 0.096", "p < 0.001"

cell_random <- function(lo, hi = lo) {
  stopifnot(lo <= hi, lo >= 0, hi <= 100, cls_of(lo) == cls_of(hi))
  data.frame(kind = "random", agree_lo = lo, agree_hi = hi, exact = lo == hi,
             main = if (lo == hi) pct_txt(lo) else paste0(sub("%$", "", pct_txt(lo)), "–", pct_txt(hi)),
             sub = "", fill = cls_of(lo))
}
cell_fixed <- function(ok, sub) data.frame(kind = "fixed", agree_lo = 100 * ok, agree_hi = 100 * ok, exact = TRUE,
                                           main = if (ok) "✓" else "✗", sub = sub,
                                           fill = if (ok) "agree" else "disagree")
cell_na <- function() data.frame(kind = "na", agree_lo = NA_real_, agree_hi = NA_real_, exact = TRUE,
                                 main = "—", sub = "", fill = "na")

# columns 1-4 of a fixed setting from one row per measure (p, diff)
fixed_ld <- function(d) {
  d <- d[match(SENS_MEAS, d$measure), ]
  rbind(cell_fixed(d$p[1] >= 0.05, p_txt(d$p[1])), cell_fixed(d$p[2] >= 0.05, p_txt(d$p[2])),
        cell_fixed(d$p[3] >= 0.05, p_txt(d$p[3])), cell_fixed(d$p[4] < 0.05 && d$diff[4] > 0, p_txt(d$p[4])))
}
# columns 1-4 of a random setting from the levdisc summaries (pct_p_lt_05, diff quantiles)
random_ld <- function(d, pra_fixed = FALSE) {
  d <- d[match(SENS_MEAS, d$measure), ]
  n <- unique(d$replicates); stopifnot(length(n) == 1L, n > 1)
  out <- rbind(cell_random(100 - d$pct_p_lt_05[1]), cell_random(100 - d$pct_p_lt_05[2]),
               cell_random(100 - d$pct_p_lt_05[3]))
  pg <- d$pct_p_lt_05[4]
  if (pra_fixed || pg == 0) {
    # PRA unchanged by this perturbation (every replicate = the main analysis), or no replicate significant
    c4 <- cell_random(pg)
  } else {
    stopifnot(d$diff_q025[4] > 0)
    c4 <- cell_random(max(0, pg - 100 * n_below_q025(n) / n), pg)
  }
  rbind(out, c4)
}
row_cells <- function(group, row, ld, c5) {
  x <- rbind(ld, c5)
  data.frame(group = group, row = row, column = COLS, x)
}

ms <- function(d) d[match(SENS_MEAS, d$measure), ]
base_ld <- ms(frm[frm$setting == "baseline", ])

# ---- scar length threshold (fixed) ------------------------------------------------
cells <- list()
for (t in sort(unique(len$T))) {
  d <- ms(len[len$T == t, ])
  m <- lsdg$min[lsdg$T == t & lsdg$quantity == "CPI_mean"]
  stopifnot(length(m) == 1L)
  cells[[length(cells) + 1]] <- row_cells(
    "Scar length threshold", if (t == 0) "T = 0 mm (main analysis)" else sprintf("T = %g mm", t),
    fixed_ld(d), cell_fixed(m > SDG_CPI_MIN, sprintf("min %s°", f(m, 1))))
}
# T = 0 is the main analysis: its tests are those of the baseline
stopifnot(isTRUE(all.equal(ms(len[len$T == 0, ])$p, base_ld$p_median)))

# ---- direction recording error (random) -------------------------------------------
for (s in sort(unique(jit$sigma[jit$sigma > 0]))) {
  d <- jit[jit$sigma == s, ]
  js <- jsdg[jsdg$sigma == s & jsdg$measure == "CPI_mean", ]
  n <- unique(d$replicates)
  stopifnot(nrow(js) == 1L, js$min_q025 > SDG_CPI_MIN)
  cells[[length(cells) + 1]] <- row_cells("Direction recording error", sprintf("σ = %g°", s),
                                          random_ld(d), cell_random(100 - 100 * n_below_q025(n) / n, 100))
}

# ---- truncated starting points (random; PRA unchanged; no Sandinggai) -------------
for (fv in sort(unique(trc$f[trc$f > 0]))) {
  d <- ms(trc[trc$f == fv, ])
  stopifnot(all(d$diff_q025[3:4] == d$diff_q975[3:4]), isTRUE(all.equal(d$diff_median[3:4], base_ld$diff_median[3:4])),
            isTRUE(all.equal(d$p_median[3:4], base_ld$p_median[3:4])))
  cells[[length(cells) + 1]] <- row_cells("Truncated starting points", sprintf("f = %g", fv),
                                          random_ld(d, pra_fixed = TRUE), cell_na())
}

# ---- reference frame ----------------------------------------------------------------
sdg_min <- function(s) {                       # per replicate: smallest CPI mean of the 18 cores
  m <- as.matrix(reps[reps$setting == s, sdg_ids])
  apply(m, 1, min)
}
for (s in c("shift_5", "shift_10", "shift_20", "tilt_5", "tilt_10")) {
  d <- ms(frm[frm$setting == s, ])
  shift <- startsWith(s, "shift_")
  if (shift) stopifnot(all(d$p_min[3:4] == d$p_max[3:4]), isTRUE(all.equal(d$p_median[3:4], base_ld$p_median[3:4])))
  mn <- sdg_min(s)
  stopifnot(length(mn) == unique(d$replicates))
  lab <- if (shift) sprintf("Centre moved %s%%", sub("shift_", "", s)) else sprintf("Plane tilted %s°", sub("tilt_", "", s))
  cells[[length(cells) + 1]] <- row_cells("Reference frame", lab, random_ld(d, pra_fixed = shift),
                                          cell_random(100 * mean(mn > SDG_CPI_MIN)))
}
for (s in c("centre_landmarks_a1", "centre_vertices_a2", "centre_starts_b")) {
  d <- ms(frm[frm$setting == s, ])
  d$p <- d$p_median; d$diff <- d$diff_median
  stopifnot(all(d$replicates == 1L), isTRUE(all.equal(d$p[3:4], base_ld$p_median[3:4])))
  mn <- sdg_min(s)
  lab <- c(centre_landmarks_a1 = "Centre = landmark mean", centre_vertices_a2 = "Centre = outline vertex mean",
           centre_starts_b = "Centre = scar-start centroid")[[s]]
  cells[[length(cells) + 1]] <- row_cells("Reference frame", lab, fixed_ld(d),
                                          cell_fixed(mn > SDG_CPI_MIN, sprintf("min %s°", f(mn, 1))))
}
vals <- do.call(rbind, cells)
rownames(vals) <- NULL
GROUPS <- c("Scar length threshold", "Direction recording error", "Truncated starting points", "Reference frame")
stopifnot(nrow(vals) == 5L * 19L, identical(unique(vals$group), GROUPS),
          all(table(vals$group)[GROUPS] == 5L * c(3, 4, 4, 8)))
save_result(vals, "fig_sens_agreement_values.csv", OUT)

# ---- layout (data units = mm, y downwards from the top) ---------------------------
rows <- unique(vals[, c("group", "row")])
y <- HEAD_H; yr <- numeric(nrow(rows)); grp_y <- c(); rule_y <- c()
for (g in GROUPS) {
  if (g != GROUPS[1]) { rule_y <- c(rule_y, y + GAP_H / 2); y <- y + GAP_H }
  grp_y[g] <- y + GROUP_H / 2; y <- y + GROUP_H
  for (i in which(rows$group == g)) { yr[i] <- y + ROW_H / 2; y <- y + ROW_H }
}
FIG_H <- ceiling(y + 1)
rows$y <- yr
vals$y <- rows$y[match(paste(vals$group, vals$row), paste(rows$group, rows$row))]
vals$x <- LABEL_W + COL_W * (match(vals$column, COLS) - 0.5)
two <- vals$sub != ""
vals$y_main <- ifelse(two, vals$y - 1.3, vals$y)
vals$y_sub <- vals$y + 1.9
head_df <- data.frame(x = LABEL_W + COL_W * (seq_along(COLS) - 0.5), y = HEAD_H / 2, label = COL_HEAD)

fig <- ggplot() +
  geom_tile(data = vals, aes(x, y, fill = fill), width = COL_W - 2 * TILE_PAD, height = ROW_H - 2 * TILE_PAD,
            colour = NA) +
  geom_text(data = vals, aes(x, y_main, label = main), family = FONT, size = fs(FS_MAIN), colour = COL_DARK) +
  geom_text(data = vals[two, ], aes(x, y_sub, label = sub), family = FONT, size = fs(FS_SUB), colour = COL_DARK) +
  geom_text(data = head_df, aes(x, y, label = label), family = FONT, size = fs(FS_HEAD), lineheight = 0.95,
            colour = "black") +
  geom_segment(aes(x = 0, xend = FIG_W, y = HEAD_H, yend = HEAD_H), colour = RULE_COL, linewidth = pt(LW_RULE)) +
  geom_segment(data = data.frame(y = rule_y), aes(x = 0, xend = FIG_W, y = y, yend = y),
               colour = RULE_COL, linewidth = pt(LW_RULE * 0.6)) +
  annotate("text", x = 1, y = grp_y, label = names(grp_y), family = FONT, fontface = "bold",
           size = fs(FS_GROUP), hjust = 0, colour = "black") +
  geom_text(data = rows, aes(x = 4, y = y, label = row), family = FONT, size = fs(FS_ROW), hjust = 0,
            colour = "black") +
  scale_fill_manual(values = CELL_FILL, guide = "none") +
  scale_x_continuous(limits = c(0, FIG_W), expand = c(0, 0)) +
  scale_y_reverse(limits = c(FIG_H, 0), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA))
save_figure(fig, "fig_sens_agreement.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
cat(sprintf("  figure height %d mm\n", FIG_H))
