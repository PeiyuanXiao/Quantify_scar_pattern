# fig_sens_length.R -- supplementary figure (S8.1): the scar-length threshold T.
#
#   a  Levallois minus Discoid, experimental peripheral cores: the difference of
#      the core CPI mean, CPI GMD, PRA mean and PRA GMD (deg) with its Welch 95%
#      confidence interval, one small panel per summary; x = T (0, 5, 10 mm),
#      point and error bar in the colour of T; y = 0 reference line.
#   b  Liang Bua, signed Cohen's d (H. floresiensis minus H. sapiens) with its
#      group-stratified bootstrap 95% interval, rows top to bottom: scar count,
#      raw IR, raw ER, rarefied IR, rarefied ER; one row per T inside each
#      variable (colour of T). Rarefied indices at k = 3; at T = 0 and 5 mm the
#      values at k = 4-6 are overlaid as smaller points in a lighter shade of the
#      same colour (at T = 10 mm every core allows only k = 3). d = 0 line.
# The main analysis is T = 0 for the experimental cores and T = 5 mm for
# Liang Bua (sens_scar_length.R).
#
# Input : results/sens_scar_length/angles_levdisc.csv, lb.csv
# Output: figures/sensitivity/fig_sens_length.png (600 dpi);
#         results/fig_sens_length/fig_sens_length_values.csv (the values drawn)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "fig_sens_length"

# ---- style (fig_scarcount.R, fig_sensitivity_summary.R) ---------------------------
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5
ZERO_COL <- "grey70"; LW_ZERO <- 0.5               # y = 0 / d = 0, as fig_scarcount.R b
LW_BAR <- 0.6                                      # error bars, pt
PT_DOT <- 1.5; PT_SMALL <- 0.9                     # point diameters, mm
LIGHT <- 0.55                                      # share of the way to white of k = 4-6
FIG_W <- 190; FIG_H <- 78; TITLE_H <- 5; W_A <- 0.82   # widths a : b
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME)

T_LEV <- c(0, 5, 10)
T_COL <- c(`0` = unname(PAL_TYPE[["Unidirectional"]]), `5` = unname(PAL_TYPE[["Bidirectional"]]),
           `10` = unname(PAL_TYPE[["Levallois"]]))
T_LAB <- c(`0` = "T = 0 mm", `5` = "T = 5 mm", `10` = "T = 10 mm")
lighten <- function(col, s) grDevices::colorRampPalette(c(col, "white"))(101)[round(100 * s) + 1]
T_COL_LIGHT <- vapply(T_COL, lighten, "", s = LIGHT)

MEAS_LAB <- c(CPI_mean = "CPI mean", CPI_GMD = "CPI GMD", PRA_mean = "PRA mean", PRA_GMD = "PRA GMD")
LB_VARS <- c("n", "IR", "ER", "rarefied_IR", "rarefied_ER")       # top to bottom
LB_LAB  <- c(n = "Scar count", IR = "Raw IR", ER = "Raw ER",
             rarefied_IR = "Rarefied IR", rarefied_ER = "Rarefied ER")
ROW_STEP <- 4; T_STEP <- 0.9                                         # y positions in b

rd_csv <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)
ang <- rd_csv("sens_scar_length", "angles_levdisc.csv")
lb  <- rd_csv("sens_scar_length", "lb.csv")
stopifnot(identical(sort(unique(ang$T)), T_LEV), identical(sort(unique(lb$T)), T_LEV),
          setequal(unique(ang$measure), SENS_MEAS), nrow(ang) == 12L)

# ---- the values drawn ------------------------------------------------------------
va <- data.frame(panel = "a", quantity = ang$measure, T = ang$T, k = NA_integer_,
                 est = ang$diff, lo = ang$ci_lo, hi = ang$ci_hi)
lb$base <- sub("_k[0-9]$", "", lb$variable)
lb$k <- NA_integer_
has_k <- grepl("_k[0-9]$", lb$variable)
lb$k[has_k] <- as.integer(sub("^.*_k", "", lb$variable[has_k]))
vb <- data.frame(panel = "b", quantity = lb$base, T = lb$T, k = lb$k,
                 est = lb$d, lo = lb$d_ci_lo, hi = lb$d_ci_hi)
vb <- vb[vb$quantity %in% LB_VARS, ]
vals <- rbind(va, vb)
vals <- vals[order(vals$panel, match(vals$quantity, c(SENS_MEAS, LB_VARS)), vals$T, vals$k), ]
rownames(vals) <- NULL
# every core allows k = 3; k = 4-6 only where the threshold leaves >= 6 scars on every core
stopifnot(!anyNA(vals$est), !anyNA(vals$lo), !anyNA(vals$hi), all(vals$lo <= vals$est & vals$est <= vals$hi),
          all(vb$k[vb$quantity %in% c("rarefied_IR", "rarefied_ER") & vb$T == 10] == 3L),
          all(vapply(c(0, 5), function(t) setequal(vb$k[vb$quantity == "rarefied_IR" & vb$T == t], 3:6), TRUE)))
save_result(vals, "fig_sens_length_values.csv", OUT)

# ---- a: Levallois - Discoid --------------------------------------------------------
da <- va
da$measure <- factor(da$quantity, levels = SENS_MEAS, labels = MEAS_LAB[SENS_MEAS])
da$Tf <- factor(da$T, levels = T_LEV)
lim_a <- range(c(da$lo, da$hi, 0))
pa <- ggplot(da, aes(T, est, colour = Tf)) +
  geom_hline(yintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 1.6, linewidth = pt(LW_BAR)) +
  geom_point(shape = 16, size = size16(PT_DOT), stroke = 0) +
  facet_wrap(~ measure, nrow = 2) +
  scale_colour_manual(values = T_COL, guide = "none") +
  scale_x_continuous(breaks = T_LEV, labels = num_lab, expand = expansion(add = 2.2)) +
  scale_y_continuous(labels = num_lab, breaks = seq(-10, 15, 5),
                     expand = expansion(mult = 0.06)) +
  coord_cartesian(ylim = lim_a) +
  labs(x = expression("Scar length threshold "*italic(T)*" (mm)"),
       y = "Levallois − Discoid (°)") +
  theme_fig +
  theme(strip.background = element_blank(), strip.text = element_text(size = FS_TICK, margin = margin(0.5, 0, 0.8, 0, "mm")),
        panel.spacing = unit(2, "mm"))

# ---- b: Liang Bua d ----------------------------------------------------------------
vb$v <- match(vb$quantity, LB_VARS)
vb$y <- (length(LB_VARS) - vb$v) * ROW_STEP + (2 - match(vb$T, T_LEV)) * T_STEP   # T = 0 on top
vb$Tf <- factor(vb$T, levels = T_LEV)
main_b <- vb[is.na(vb$k) | vb$k == 3L, ]
main_b$key <- "main"
extra_b <- vb[!is.na(vb$k) & vb$k > 3L, ]
extra_b$key <- "extra"
extra_b$col <- T_COL_LIGHT[as.character(extra_b$T)]
lab_y <- (length(LB_VARS) - seq_along(LB_VARS)) * ROW_STEP
lab_txt <- ifelse(LB_VARS %in% c("rarefied_IR", "rarefied_ER"), paste0(LB_LAB[LB_VARS], ", k = 3"), LB_LAB[LB_VARS])
sep_y <- (length(LB_VARS) - seq_len(length(LB_VARS) - 1)) * ROW_STEP - ROW_STEP / 2
pb <- ggplot() +
  geom_hline(yintercept = sep_y, colour = "grey90", linewidth = pt(0.4)) +
  geom_vline(xintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO)) +
  geom_errorbar(data = main_b, aes(xmin = lo, xmax = hi, y = y, colour = Tf), orientation = "y",
                width = 0.55, linewidth = pt(LW_BAR)) +
  geom_point(data = extra_b, aes(est, y, size = key), colour = extra_b$col, shape = 16, stroke = 0) +
  geom_point(data = main_b, aes(est, y, colour = Tf, size = key), shape = 16, stroke = 0) +
  scale_colour_manual(values = T_COL, labels = T_LAB, name = NULL,
                      guide = guide_legend(order = 1, override.aes = list(size = size16(PT_DOT)))) +
  scale_size_manual(values = c(main = size16(PT_DOT), extra = size16(PT_SMALL)),
                    breaks = c("main", "extra"),
                    labels = c("Raw value, or rarefied index with k = 3", "Rarefied index, k = 4–6"),
                    name = NULL,
                    guide = guide_legend(order = 2, override.aes = list(colour = c("grey35", lighten("grey35", LIGHT))))) +
  scale_y_continuous(breaks = lab_y, labels = lab_txt, expand = expansion(add = 1.4)) +
  scale_x_continuous(labels = num_lab, breaks = seq(-3, 3, 1), expand = expansion(mult = 0.04)) +
  labs(x = expression("Cohen's "*italic(d)*" ("*italic("H. floresiensis")*" − "*italic("H. sapiens")*")"),
       y = NULL) +
  theme_fig +
  theme(axis.ticks.y = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = FS_LEG), legend.key.width = unit(3, "mm"),
        legend.key.height = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(1, "mm"))

# ---- assemble ----------------------------------------------------------------------
fig <- wrap_plots(row_letter("a", "Levallois − Discoid, experimental cores", title_dx = 4),
                  row_letter("b", "Liang Bua", title_dx = 4),
                  pa, pb, nrow = 2, byrow = TRUE,
                  widths = c(W_A, 1), heights = unit(c(TITLE_H, 1), c("mm", "null")),
                  guides = "collect") &
  theme(legend.position = "bottom")
save_figure(fig, "fig_sens_length.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
