# fig_sens_spi.R -- supplementary figure (S8.5): length-weighted against
# unit-vector SPI, one point per core, coloured by type, dashed 1:1 line;
# experimental cores (left) and Sandinggai cores (right), two panels of the same
# size, each with its legend underneath. Panel a of fig_sens_spi_weighting.png
# (sens_spi_weighting.R, which still writes the two-panel version) drawn from
# the saved per-core values, so the analysis is not rerun; colours, labels and
# style as there.
#
# Input : results/sens_spi_weighting/spi_cores.csv
# Output: figures/sensitivity/fig_sens_spi.png (600 dpi);
#         results/fig_sens_spi/fig_sens_spi_values.csv (the points drawn)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
OUT <- "fig_sens_spi"

# ---- style (sens_spi_weighting.R) --------------------------------------------------
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5; LW_ZERO <- 0.4
PT_DOT <- 1.6
FIG_W <- 190; FIG_H <- 108
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME) +
  theme(plot.title = element_text(size = FS_TITLE, hjust = 0.5, margin = margin(b = 1.5, unit = "mm")))
PAL_SDG <- c(Unifacial_unidirection = "#20265B", Unifacial_centripetal = "#B49A58",
             Bifacial_adjacent = "#226A68", Bifacial_independent = "#7E9AB3",
             Bifacial_centripetal = "#8A6D2B", Multifacial = "#8D2934", Core_on_flake = "#7A7A7A")
SDG_LAB <- c(Unifacial_unidirection = "Unifacial unidir.", Unifacial_centripetal = "Unifacial centrip.",
             Bifacial_adjacent = "Bifacial adjacent", Bifacial_independent = "Bifacial indep.",
             Bifacial_centripetal = "Bifacial centrip.", Multifacial = "Multifacial", Core_on_flake = "Core on flake")

cores <- readr::read_csv(here::here("results", "sens_spi_weighting", "spi_cores.csv"), show_col_types = FALSE)
stopifnot(setequal(unique(cores$assemblage), c("EXP", "SDG")),
          all(cores$type[cores$assemblage == "EXP"] %in% TYPOLOGY_ORDER),
          all(cores$type[cores$assemblage == "SDG"] %in% names(PAL_SDG)), !anyNA(cores$SPI_weighted))
n_a <- table(cores$assemblage)
ASM_LAB <- c(EXP = sprintf("Experimental cores (n = %d)", n_a[["EXP"]]),
             SDG = sprintf("Sandinggai cores (n = %d)", n_a[["SDG"]]))
save_result(cores[, c("assemblage", "ID", "type", "n", "SPI_unit", "SPI_weighted")], "fig_sens_spi_values.csv", OUT)

scatter <- function(a, pal, lab) {
  d <- cores[cores$assemblage == a, ]
  d$type <- factor(d$type, levels = names(pal))
  ggplot(d, aes(SPI_unit, SPI_weighted, colour = type)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = pt(LW_ZERO), linetype = "22") +
    geom_point(shape = 16, size = size16(PT_DOT), stroke = 0, alpha = 0.9) +
    scale_colour_manual(values = pal, labels = lab, name = NULL, drop = FALSE,
                        guide = guide_legend(nrow = 3, byrow = TRUE)) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab, expand = expansion(0.02)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = num_lab, expand = expansion(0.02)) +
    coord_equal() +
    labs(title = ASM_LAB[[a]], x = "Unit-vector SPI", y = "Length-weighted SPI") +
    theme_fig +
    theme(legend.position = "bottom", legend.justification = "center", legend.text = element_text(size = FS_LEG),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(1, 0, 0, 0, "mm"))
}
pa <- scatter("EXP", PAL_TYPE, stats::setNames(TYPOLOGY_ORDER, TYPOLOGY_ORDER))
pb <- scatter("SDG", PAL_SDG, SDG_LAB)
# two plots in one row: patchwork aligns the panels, coord_equal gives both the same size
fig <- wrap_plots(pa, pb, nrow = 1, widths = c(1, 1), guides = "keep")
save_figure(fig, "fig_sens_spi.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
