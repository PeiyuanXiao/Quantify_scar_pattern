# liang_bua/R/07_figures.R
# -----------------------------------------------------------------------------
# The figures of the Liang Bua study. PNG, 600 dpi, project theme
# (theme_spharm), all text in English, no explanatory text inside the image:
# the captions are in liang_bua/README.md. Group colours are a validated
# two-hue pair (blue, orange), always doubled by shape.
#
#   fig_lb_scar_count.png   a: raw IR against scar count, with the random band
#                           b: ER and IR, raw value and rarefied index,
#                              by group; random level and organised end marked
#   fig_lb_plunge.png       a: IR against plunge IQR on the core plane
#                           b: plunge IQR by group
#   fig_lb_bispectrum.png   D^2 / bound against scar count; filled = organised
#                           by SPI / ER / IR
#   fig_lb_exp_pca.png      bispectrum PCA of the 58 EXP cores, Liang Bua
#                           projected
#   fig_lb_design_power.png share of p < 0.05 per test and design (06)
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

par <- readr::read_csv(LB_RES("lb_parameters.csv"), show_col_types = FALSE) %>%
  mutate(group = group_factor(group))
bis <- readr::read_csv(LB_RES("lb_bispectrum_cores.csv"), show_col_types = FALSE) %>%
  mutate(group = group_factor(group))
COL_INK <- "grey25"

sc_group <- list(
  scale_colour_manual(values = GROUP_COLORS, name = NULL),
  scale_shape_manual(values = GROUP_SHAPES, name = NULL))
theme_lb <- function() theme_spharm() +
  theme(legend.position = "top", legend.text = element_text(face = "italic"))

# --- 1. scar count -------------------------------------------------------------------------
bt <- utils::read.csv(here::here("results", "baseline", "baseline_table.csv"),
                      comment.char = "#") %>%
  filter(parameter == "IR", n >= min(par$n) - 1, n <= max(par$n) + 1)
p1a <- ggplot() +
  geom_ribbon(data = bt, aes(n, ymin = null_lower05, ymax = null_upper95),
              fill = "grey88") +
  geom_line(data = bt, aes(n, null_median), colour = COL_GUIDE, linewidth = 0.5,
            linetype = "dashed") +
  geom_point(data = par, aes(n, IR, colour = group, shape = group), size = 2.6) +
  scale_x_continuous(breaks = seq(6, 20, 2)) +
  labs(x = "Number of scars", y = "IR") +
  sc_group + theme_lb()

# b: raw value and rarefied index of ER and IR, by group. The rarefied panels
# carry the random level of the rarefied indices (the mean of random cores of
# 3 scars, rarefied_random_level()); every panel carries an arrow beside its y
# axis pointing to the organised end (up for ER, down for IR).
PANELS <- c("ER, raw", "rarefied ER", "IR, raw", "rarefied IR")
long <- dplyr::bind_rows(
  par %>% transmute(group, reading = "raw", ER, IR),
  par %>% transmute(group, reading = "rarefied", ER = rarefied_ER, IR = rarefied_IR)) %>%
  tidyr::pivot_longer(c(ER, IR), names_to = "parameter") %>%
  mutate(panel = factor(ifelse(reading == "raw", paste0(parameter, ", raw"),
                               paste("rarefied", parameter)), levels = PANELS))
mci <- long %>% group_by(panel, group) %>%
  summarise(m = mean(value), se = stats::sd(value) / sqrt(dplyr::n()),
            k = dplyr::n(), .groups = "drop") %>%
  mutate(lo = m - stats::qt(0.975, k - 1) * se, hi = m + stats::qt(0.975, k - 1) * se)
rl <- rarefied_random_level()
ref <- tibble::tibble(panel = factor(c("rarefied ER", "rarefied IR"), levels = PANELS),
                      y = c(rl[["ER"]], rl[["IR"]]))
arrows <- dplyr::bind_rows(lapply(PANELS, function(pn) {
  prm <- sub("^rarefied ", "", sub(", raw$", "", pn))
  yr <- range(c(long$value[long$panel == pn], mci$lo[mci$panel == pn],
                mci$hi[mci$panel == pn], ref$y[ref$panel == pn]))
  organised_arrow(prm, yr[1], yr[2], x = 0.42) %>% mutate(panel = factor(pn, levels = PANELS))
}))
set.seed(SEED_LB + 2L)
p1b <- ggplot(long, aes(group, value, colour = group, shape = group)) +
  geom_hline(data = ref, aes(yintercept = y), colour = COL_GUIDE, linewidth = 0.5,
             linetype = "dashed") +
  geom_text(data = ref, aes(x = 2.6, y = y), label = "random", inherit.aes = FALSE,
            hjust = 1, vjust = -0.5, size = 2.7, colour = "grey40") +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.9,
             alpha = 0.75) +
  geom_errorbar(data = mci, aes(group, ymin = lo, ymax = hi), inherit.aes = FALSE,
                width = 0, linewidth = 0.6, colour = COL_INK,
                position = position_nudge(x = 0.3)) +
  geom_point(data = mci, aes(group, m), inherit.aes = FALSE, size = 2.2,
             colour = COL_INK, position = position_nudge(x = 0.3)) +
  organised_arrow_layers(arrows) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_x_discrete(expand = ggplot2::expansion(add = c(0.8, 0.6))) +
  labs(x = NULL, y = NULL) +
  sc_group + theme_lb() +
  theme(legend.position = "none", axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line.x = element_blank())
fig1 <- (p1a | p1b) + plot_layout(widths = c(1, 2.4)) +
  plot_annotation(tag_levels = "a")
lb_figure(fig1, "fig_lb_scar_count.png", width = 11, height = 4.2)

# --- 2. plunge -----------------------------------------------------------------------------------
p2a <- ggplot(par, aes(plunge_IQR, IR, colour = group, shape = group)) +
  geom_point(size = 2.6) +
  labs(x = "Plunge IQR on the core plane (deg)", y = "IR") +
  sc_group + theme_lb()
p2b <- ggplot(par, aes(group, plunge_IQR, colour = group, shape = group)) +
  geom_point(position = position_jitter(width = 0.1, height = 0), size = 2.4) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, colour = COL_INK,
               linewidth = 0.3) +
  labs(x = NULL, y = "Plunge IQR on the core plane (deg)") +
  sc_group + theme_lb() +
  theme(legend.position = "none", axis.text.x = element_text(face = "italic"))
fig2 <- (p2a | p2b) + plot_layout(widths = c(1.4, 1)) + plot_annotation(tag_levels = "a")
lb_figure(fig2, "fig_lb_plunge.png", width = 8, height = 3.8)

# --- 3. bispectrum verdicts -------------------------------------------------------------------------
bis$parameters <- factor(ifelse(bis$organised, "Organised by SPI, ER or IR",
                                "Not judged by SPI, ER or IR"),
                         levels = c("Organised by SPI, ER or IR",
                                    "Not judged by SPI, ER or IR"))
fig3 <- ggplot(bis, aes(n, D2 / bound)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = COL_GUIDE, linewidth = 0.5) +
  geom_point(data = bis[!bis$organised, ], aes(colour = group, shape = group),
             fill = "white", size = 2.8, stroke = 0.9, show.legend = FALSE) +
  geom_point(data = bis[bis$organised, ], aes(colour = group, shape = group, fill = group),
             size = 2.8, stroke = 0.9) +
  scale_shape_manual(values = c("H. floresiensis" = 21, "H. sapiens" = 24), name = NULL) +
  scale_colour_manual(values = GROUP_COLORS, name = NULL) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_y_log10() +
  scale_x_continuous(breaks = seq(6, 20, 2)) +
  labs(x = "Number of scars",
       y = expression(italic(D)^2*" / 97.5% bound of random cores")) +
  theme_lb()
lb_figure(fig3, "fig_lb_bispectrum.png", width = 6, height = 4.4)

# --- 4. bispectrum space: EXP cores, Liang Bua projected ------------------------------------------
ez  <- readr::read_csv(NULL_DIR("bispec_zlog_features.csv"), show_col_types = FALSE)
lbz <- readr::read_csv(LB_RES("lb_bispectrum_features.csv"), show_col_types = FALSE)
pc  <- stats::prcomp(as.matrix(ez[, FEATURES]), center = TRUE, scale. = FALSE)
ve  <- 100 * pc$sdev^2 / sum(pc$sdev^2)
e_sc <- tibble::tibble(PC1 = pc$x[, 1], PC2 = pc$x[, 2], type = ez$Typology)
l_sc <- tibble::as_tibble(predict(pc, as.matrix(lbz[, FEATURES]))[, 1:2]) %>%
  mutate(group = group_factor(lbz$group))
orig <- tibble::as_tibble(predict(pc, matrix(0, 1, length(FEATURES),
                                             dimnames = list(NULL, FEATURES)))[, 1:2, drop = FALSE])
e_cen <- e_sc %>% group_by(type) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2))
fig4 <- ggplot() +
  geom_point(data = e_sc, aes(PC1, PC2), colour = "grey70", size = 1.6) +
  geom_point(data = orig, aes(PC1, PC2), shape = 3, size = 3, colour = COL_INK) +
  ggrepel::geom_label_repel(data = e_cen, aes(PC1, PC2, label = type), size = 3,
                            colour = COL_INK, fill = "white", label.size = 0,
                            label.padding = 0.12, seed = 1, min.segment.length = 0,
                            box.padding = 0.6) +
  geom_point(data = l_sc, aes(PC1, PC2, colour = group, shape = group), size = 2.6) +
  labs(x = sprintf("PC1 (%.0f%%)", ve[1]), y = sprintf("PC2 (%.0f%%)", ve[2])) +
  sc_group + theme_lb()
lb_figure(fig4, "fig_lb_exp_pca.png", width = 7, height = 4.6)

# --- 5. what the Liang Bua design can detect ------------------------------------------------------
if (file.exists(LB_RES("design_power.csv"))) {
  dp <- readr::read_csv(LB_RES("design_power.csv"), show_col_types = FALSE)
  test_lv <- rev(unique(dp$test))
  dp <- dp %>% mutate(test = factor(test, levels = test_lv),
                      design = factor(paste0(design, ifelse(kind == "null", " (null)", "")),
                                      levels = unique(paste0(design,
                                                             ifelse(kind == "null", " (null)", "")))))
  fig5 <- ggplot(dp, aes(rate, test)) +
    geom_vline(xintercept = 0.05, linetype = "dashed", colour = COL_GUIDE, linewidth = 0.4) +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0, linewidth = 0.5,
                  colour = "#2a78d6", orientation = "y") +
    geom_point(size = 2, colour = "#2a78d6") +
    facet_wrap(~ design, nrow = 1) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0.05, 0.5, 1),
                       labels = c("0.05", "0.5", "1")) +
    labs(x = "Share of replicates with p < 0.05", y = NULL) +
    theme_spharm() + theme(strip.text = element_text(size = 8.5))
  lb_figure(fig5, "fig_lb_design_power.png", width = 13, height = 3.6)
} else {
  cat("  design_power.csv not found: run 06_design_power.R for the last figure\n")
}
