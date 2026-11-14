# sens_spi_weighting.R -- sensitivity (supplementary S8.5): the length-weighted
# SPI against the unit-vector SPI of the text.
#
# Sample: the 58 EXP cores (filter_exp(), five types) and the 49 Sandinggai
# cores (sdg_sample(), the seven types of the original study). Every core whole,
# never split.
#   unit-vector SPI (the text):           |sum_i v_hat_i| / n
#   length-weighted SPI (Clarkson et al. 2006): |sum_i v_i| / sum_i |v_i|,
#     v_i = End - Start at its recorded length
# Both on the scars kept by derive_scar_vectors() (L > SCAR_LEN_MIN), in the
# analysis frame (read_scar_orientation(), pose repairs applied; the repairs are
# rigid, so lengths do not change).
# Check: the unit-vector SPI equals SPI of results/fabric/fabric.csv.
#
# Input : data/raw/Scar_orientation_data.xlsx, SDG_core_metric.xlsx;
#         results/fabric/fabric.csv
# Output: results/sens_spi_weighting/spi_cores.csv, spi_correlations.csv,
#         spi_type_summary.csv, spi_kendall.csv, spi_diff_summary.csv,
#         spi_diff_top5.csv; figures/sens_spi_weighting/fig_sens_spi_weighting.png
#         (600 dpi)
# Seed  : none (no random step)

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "sens_spi_weighting"

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
sdg   <- sdg_sample()
stopifnot(nrow(meta) == 58L, nrow(sdg) == 49L, all(sdg$ID %in% names(specs)))

spi_pair <- function(sp) {
  c(n = sp$n_kept,
    SPI_unit = sqrt(sum(colSums(sp$v_hat)^2)) / nrow(sp$v_hat),
    SPI_weighted = sqrt(sum(colSums(sp$v)^2)) / sum(sp$L))
}
cores <- rbind(
  data.frame(assemblage = "EXP", ID = meta$ID, type = as.character(meta$Typology),
             t(vapply(meta$ID, function(i) spi_pair(specs[[i]]), numeric(3)))),
  data.frame(assemblage = "SDG", ID = sdg$ID, type = sdg$core_type,
             t(vapply(sdg$ID, function(i) spi_pair(specs[[i]]), numeric(3)))))
rownames(cores) <- NULL
cores$diff <- cores$SPI_weighted - cores$SPI_unit

fabric <- sens_read("fabric", "fabric.csv")
fb <- fabric[match(cores$ID, fabric$ID), ]
sens_check(sens_near(cores$SPI_unit, fb$SPI) && identical(as.integer(cores$n), as.integer(fb$n_used)),
      "unit-vector SPI = fabric.csv SPI for all 107 cores (58 EXP + 49 SDG)")
save_result(cores, "spi_cores.csv", OUT)

TYPES <- list(EXP = TYPOLOGY_ORDER, SDG = SDG_TYPE_ORDER)

# ---- correlations ----------------------------------------------------------------------
cor_row <- function(a, g, d) {
  ok <- nrow(d) >= 3L
  data.frame(assemblage = a, group = g, n = nrow(d),
             pearson = if (ok) stats::cor(d$SPI_unit, d$SPI_weighted) else NA_real_,
             spearman = if (ok) stats::cor(d$SPI_unit, d$SPI_weighted, method = "spearman") else NA_real_)
}
cors <- do.call(rbind, lapply(names(TYPES), function(a) {
  d <- cores[cores$assemblage == a, ]
  rbind(cor_row(a, "all", d),
        do.call(rbind, lapply(TYPES[[a]], function(ty) cor_row(a, ty, d[d$type == ty, ]))))
}))
save_result(cors, "spi_correlations.csv", OUT)
print(cors, digits = 3, row.names = FALSE)

# ---- type means, medians, ranks ------------------------------------------------------
type_sum <- do.call(rbind, lapply(names(TYPES), function(a) {
  d <- cores[cores$assemblage == a, ]
  s <- do.call(rbind, lapply(TYPES[[a]], function(ty) {
    x <- d[d$type == ty, ]
    data.frame(assemblage = a, type = ty, n = nrow(x),
               mean_unit = mean(x$SPI_unit), mean_weighted = mean(x$SPI_weighted),
               median_unit = stats::median(x$SPI_unit), median_weighted = stats::median(x$SPI_weighted))
  }))
  # rank 1 = highest SPI
  s$rank_mean_unit       <- rank(-s$mean_unit)
  s$rank_mean_weighted   <- rank(-s$mean_weighted)
  s$rank_median_unit     <- rank(-s$median_unit)
  s$rank_median_weighted <- rank(-s$median_weighted)
  s
}))
save_result(type_sum, "spi_type_summary.csv", OUT)
print(type_sum, digits = 3, row.names = FALSE)

kend <- do.call(rbind, lapply(names(TYPES), function(a) {
  s <- type_sum[type_sum$assemblage == a, ]
  data.frame(assemblage = a, types = nrow(s),
             tau_means = stats::cor(s$mean_unit, s$mean_weighted, method = "kendall"),
             tau_medians = stats::cor(s$median_unit, s$median_weighted, method = "kendall"),
             same_order_means = identical(order(-s$mean_unit), order(-s$mean_weighted)),
             same_order_medians = identical(order(-s$median_unit), order(-s$median_weighted)))
}))
save_result(kend, "spi_kendall.csv", OUT)
print(kend, digits = 3, row.names = FALSE)

# ---- weighted minus unit ----------------------------------------------------------------
diff_sum <- do.call(rbind, lapply(c("EXP", "SDG", "all"), function(a) {
  x <- if (a == "all") cores$diff else cores$diff[cores$assemblage == a]
  data.frame(assemblage = a, n = length(x), median = stats::median(x), min = min(x), max = max(x),
             median_abs = stats::median(abs(x)), n_weighted_higher = sum(x > 0))
}))
save_result(diff_sum, "spi_diff_summary.csv", OUT)
print(diff_sum, digits = 3, row.names = FALSE)
top5 <- cores[order(-abs(cores$diff)), ][1:5, ]
save_result(top5, "spi_diff_top5.csv", OUT)
print(top5, digits = 3, row.names = FALSE)

# ---- figure -------------------------------------------------------------------------
#   a  weighted against unit-vector SPI, one point per core, coloured by type,
#      1:1 line; EXP and Sandinggai in two panels
#   b  the two SPIs side by side for every type (box: quartiles, whiskers 1.5
#      IQR); open = unit-vector, grey = length-weighted
# style of fig_scarcount.R and fig_archaeo.R: Arial, ticks 6.5 pt, titles
# 7.5 pt, panel letters 10 pt bold, frame grey30 0.5 pt
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5; LW_ZERO <- 0.4
PT_DOT <- 1.6                 # point diameter, mm
TITLE_H <- 5                  # line of a panel letter, mm
FIG_W <- 190; FIG_H <- 170
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME) +
  theme(plot.title = element_text(size = FS_TITLE, hjust = 0.5, margin = margin(b = 1.5, unit = "mm")))
PAL_SDG <-c(Unifacial_unidirection = "#20265B", Unifacial_centripetal = "#B49A58",
             Bifacial_adjacent = "#226A68", Bifacial_independent = "#7E9AB3",
             Bifacial_centripetal = "#8A6D2B", Multifacial = "#8D2934", Core_on_flake = "#7A7A7A")
SDG_LAB <- c(Unifacial_unidirection = "Unifacial unidir.", Unifacial_centripetal = "Unifacial centrip.",
             Bifacial_adjacent = "Bifacial adjacent", Bifacial_independent = "Bifacial indep.",
             Bifacial_centripetal = "Bifacial centrip.", Multifacial = "Multifacial", Core_on_flake = "Core on flake")
ASM_LAB <- c(EXP = "Experimental cores (n = 58)", SDG = "Sandinggai cores (n = 49)")

scatter <- function(a, pal, lab) {
  d <- cores[cores$assemblage == a, ]
  d$type <- factor(d$type, levels = names(pal))
  ggplot(d, aes(SPI_unit, SPI_weighted, colour = type)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = pt(LW_ZERO), linetype = "22") +
    geom_point(shape = 16, size = size16(PT_DOT), stroke = 0, alpha = 0.9) +
    scale_colour_manual(values = pal, labels = lab, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab, expand = expansion(0.02)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab, expand = expansion(0.02)) +
    coord_equal() +
    labs(title = ASM_LAB[[a]], x = "Unit-vector SPI", y = "Length-weighted SPI") +
    theme_fig +
    theme(legend.position = "right", legend.text = element_text(size = FS_LEG),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))
}
pa1 <- scatter("EXP", PAL_TYPE, stats::setNames(TYPOLOGY_ORDER, TYPOLOGY_ORDER))
pa2 <- scatter("SDG", PAL_SDG, SDG_LAB)

long <- rbind(data.frame(cores[, c("assemblage", "type")], version = "Unit-vector", SPI = cores$SPI_unit),
              data.frame(cores[, c("assemblage", "type")], version = "Length-weighted", SPI = cores$SPI_weighted))
long$version <- factor(long$version, levels = c("Unit-vector", "Length-weighted"))
box <- function(a, lab) {
  d <- long[long$assemblage == a, ]
  d$type <- factor(d$type, levels = names(lab))
  ggplot(d, aes(type, SPI, fill = version)) +
    geom_boxplot(width = 0.65, outlier.size = 0.5, outlier.stroke = 0, linewidth = pt(0.4),
                 position = position_dodge(width = 0.75)) +
    scale_fill_manual(values = c("Unit-vector" = "white", "Length-weighted" = "grey62"), name = NULL) +
    scale_x_discrete(labels = lab) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab) +
    labs(title = ASM_LAB[[a]], x = NULL, y = "SPI") +
    theme_fig +
    theme(legend.position = "bottom", legend.text = element_text(size = FS_LEG),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
          axis.text.x = element_text(size = FS_TICK, angle = 30, hjust = 1))
}
pb1 <- box("EXP", stats::setNames(TYPOLOGY_ORDER, TYPOLOGY_ORDER))
pb2 <- box("SDG", SDG_LAB)

fig <- wrap_plots(row_letter("a"), pa1, pa2, row_letter("b"), pb1, pb2,
                  design = c(area(1, 1, 1, 2), area(2, 1), area(2, 2), area(3, 1, 3, 2), area(4, 1), area(4, 2)),
                  heights = unit(c(TITLE_H, 1, TITLE_H, 1), c("mm", "null", "mm", "null")),
                  widths = c(1, 1.15), guides = "keep")
save_figure(fig, "fig_sens_spi_weighting.png", sub = OUT, width = FIG_W, height = FIG_H, units = "mm")
