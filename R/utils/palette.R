# R/utils/palette.R -- typology order, colours and the publication theme.
# Single source of truth.

TYPOLOGY_ORDER <- c("Unidirectional", "Bidirectional",
                    "Levallois", "Discoid", "Multiplatform")

TYPOLOGY_COLORS <- c("Levallois"      = "#4A6E8A",
                     "Discoid"        = "#802520",
                     "Unidirectional" = "#BA8530",
                     "Multiplatform"  = "#8A7A68",
                     "Bidirectional"  = "#788C4A")

# --- the peripheral sample and its subtypes ----------------------------------
# CPI and PRA are defined only on the peripheral cores, and there the
# Levallois subtypes are kept apart rather than merged.

CLASS_ORDER <- c("Discoid", "Levallois")

SUBTYPE_ORDER <- c("Discoid",
                   "Levallois preferential", "Levallois Nubian",
                   "Levallois convergent", "Levallois recurrent",
                   "Levallois laminar")

# neutral grey for guides
COL_GUIDE <- "#9A9A9A"

typology_factor <- function(x) factor(as.character(x), levels = TYPOLOGY_ORDER)
class_factor    <- function(x) factor(as.character(x), levels = CLASS_ORDER)
subtype_factor  <- function(x) factor(as.character(x), levels = SUBTYPE_ORDER)

# --- publication theme -------------------------------------------------------
# Plain axes, no panel box, no background grid, no decorative text. Figures
# carry data and axis labels; everything explanatory belongs in the caption the
# manuscript supplies, not in the image.

theme_spharm <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.line        = ggplot2::element_line(linewidth = 0.4, colour = "grey20"),
      axis.ticks       = ggplot2::element_line(linewidth = 0.4, colour = "grey20"),
      axis.ticks.length = grid::unit(2.6, "pt"),
      axis.text        = ggplot2::element_text(colour = "grey15"),
      axis.title       = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(face = "bold", hjust = 0,
                                               size = base_size,
                                               margin = ggplot2::margin(b = 4)),
      legend.key       = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      legend.title     = ggplot2::element_text(size = base_size - 1),
      legend.text      = ggplot2::element_text(size = base_size - 1),
      plot.tag         = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.margin      = ggplot2::margin(6, 8, 6, 8))
}

# --- the organised end of SPI, ER and IR -------------------------------------
# SPI and ER are higher, IR lower, when the scars are organised. Every figure
# that draws a rarefied index marks that end with an arrow beside its y axis.
ORGANISED_UP <- c(SPI = TRUE, ER = TRUE, IR = FALSE)
ORGANISED_LABEL <- "more organised"

# Where the arrow of one panel stands: at `x` (just inside the y axis), over
# the upper (SPI, ER) or lower (IR) part of the panel's y range lo..hi. Add
# the facet columns of the panel to the returned row before plotting it.
organised_arrow <- function(param, lo, hi, x, from = 0.55, to = 0.95) {
  span <- hi - lo
  up <- ORGANISED_UP[[param]]
  y0 <- if (up) lo + from * span else hi - from * span
  y1 <- if (up) lo + to * span else hi - to * span
  data.frame(parameter = param, x = x, y = y0, yend = y1, ymid = (y0 + y1) / 2,
             stringsAsFactors = FALSE)
}

# The two layers that draw rows of organised_arrow(): the arrow and, to its
# right, the label read along it.
organised_arrow_layers <- function(arrows, colour = "grey35", size = 2.7) list(
  ggplot2::geom_segment(data = arrows,
                        ggplot2::aes(x = x, xend = x, y = y, yend = yend),
                        inherit.aes = FALSE, colour = colour, linewidth = 0.45,
                        arrow = grid::arrow(length = grid::unit(4.5, "pt"),
                                            type = "closed")),
  ggplot2::geom_text(data = arrows, ggplot2::aes(x = x, y = ymid),
                     label = ORGANISED_LABEL, inherit.aes = FALSE, angle = 90,
                     vjust = 1.6, size = size, colour = colour))
