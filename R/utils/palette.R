# R/utils/palette.R -- typology order, colours and the publication theme.
# Single source of truth.
#
# The five typology colours are the values every script in the project used
# before the restructure. Nothing here changes them.

TYPOLOGY_ORDER <- c("Unidirectional", "Bidirectional",
                    "Levallois", "Discoid", "Multiplatform")

TYPOLOGY_COLORS <- c("Levallois"      = "#4A6E8A",
                     "Discoid"        = "#802520",
                     "Unidirectional" = "#BA8530",
                     "Multiplatform"  = "#8A7A68",
                     "Bidirectional"  = "#788C4A")

# --- the two reduction strategies -------------------------------------------
# P_gird exists to separate peripheral reduction (removals initiated all round
# the circumference) from platform-driven reduction. Levallois and Discoid are
# peripheral; the other three are worked from one or more platforms.

GROUP_ORDER  <- c("Peripheral", "Polarity")
GROUP_COLORS <- c(Peripheral = "#3F6B7D", Polarity = "#A9762E")

# --- the peripheral sample and its subtypes ----------------------------------
# CPI and PRA are defined only on the peripheral cores, and there Levallois
# subtypes are kept apart rather than merged. Discoid keeps its own red; the
# five Levallois subtypes are shades of the Levallois blue, so the two-class
# identity survives at a glance.

CLASS_ORDER  <- c("Discoid", "Levallois")
CLASS_COLORS <- c(Discoid = "#802520", Levallois = "#4A6E8A")

SUBTYPE_ORDER <- c("Discoid",
                   "Levallois preferential", "Levallois Nubian",
                   "Levallois convergent", "Levallois recurrent",
                   "Levallois laminar")

SUBTYPE_COLORS <- c(
  stats::setNames("#802520", "Discoid"),
  stats::setNames(grDevices::colorRampPalette(
    c("#93B3C8", "#4A6E8A", "#27404F"))(5), SUBTYPE_ORDER[-1]))

# --- specimen blocks ---------------------------------------------------------

BLOCK_ORDER  <- c("IM", "EXP", "SDG")
BLOCK_SHAPES <- c(IM = 17L, EXP = 16L, SDG = 15L)

# The archaeological specimens carry no type label, and the point of reading
# them is that no type is assumed. They therefore get a neutral dark grey --
# deliberately NOT one of the five typology colours and not one of the
# Levallois blues, so a reader cannot mistake an SDG series for a type.
SDG_COLOR <- "#4D4D4D"

# neutral greys used for guides, gates and out-of-domain points
COL_GUIDE <- "#9A9A9A"
COL_GATE  <- "#B03A2E"
COL_NA    <- "#D8D4CC"

typology_factor <- function(x) factor(as.character(x), levels = TYPOLOGY_ORDER)
class_factor    <- function(x) factor(as.character(x), levels = CLASS_ORDER)
subtype_factor  <- function(x) factor(as.character(x), levels = SUBTYPE_ORDER)
group_factor    <- function(x) factor(as.character(x), levels = GROUP_ORDER)

scale_fill_typology <- function(...)
  ggplot2::scale_fill_manual(values = TYPOLOGY_COLORS, limits = TYPOLOGY_ORDER,
                             drop = FALSE, ...)

scale_colour_typology <- function(...)
  ggplot2::scale_colour_manual(values = TYPOLOGY_COLORS, limits = TYPOLOGY_ORDER,
                               drop = FALSE, ...)

scale_color_typology <- scale_colour_typology

scale_fill_subtype <- function(...)
  ggplot2::scale_fill_manual(values = SUBTYPE_COLORS, limits = SUBTYPE_ORDER,
                             drop = FALSE, ...)

scale_colour_subtype <- function(...)
  ggplot2::scale_colour_manual(values = SUBTYPE_COLORS, limits = SUBTYPE_ORDER,
                               drop = FALSE, ...)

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

# --- individual specimens ----------------------------------------------------
# Where colour identifies a SPECIMEN rather than a type (the per-scar discoid
# figure), a colour-blind-safe qualitative set is used instead of the typology
# palette, so the two encodings can never be confused.
SPECIMEN_COLORS <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
                     "#E69F00", "#56B4E9", "#7A5195", "#4D4D4D")

specimen_palette <- function(n) {
  if (n <= length(SPECIMEN_COLORS)) return(SPECIMEN_COLORS[seq_len(n)])
  grDevices::colorRampPalette(SPECIMEN_COLORS)(n)
}

scale_colour_specimen <- function(ids, ...) {
  ids <- levels(factor(ids))
  ggplot2::scale_colour_manual(
    values = stats::setNames(specimen_palette(length(ids)), ids), ...)
}

scale_fill_specimen <- function(ids, ...) {
  ids <- levels(factor(ids))
  ggplot2::scale_fill_manual(
    values = stats::setNames(specimen_palette(length(ids)), ids), ...)
}
