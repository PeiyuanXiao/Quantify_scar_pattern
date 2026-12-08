# palette.R -- the colours shared by every figure. Constants only; greys stay
# with each figure script.

# core types, in the order of TYPOLOGY_ORDER
PAL_TYPE   <- c(Unidirectional = "#20265B", Bidirectional = "#226A68",
                Levallois = "#8D2934", Discoid = "#B49A58", Multiplatform = "#7E9AB3")
PAL_GROUP  <- c(more = "#B49A58", fewer = "#226A68")   # two-group comparisons: more scars, fewer scars
COL_ACCENT <- "#D62728"                                 # the nominal 5% line
COL_DARK   <- "#333333"                                 # lines and marks without a category
COL_SDG    <- "#226A68"                                 # Sandinggai cores (Fig. 4)
RAMP_PRA   <- c("#8BA2B5", "#94838C", "#9D575F")       # scar PRA at 0, 45 and 90 deg: the bar of Fig. 1 and
                                                       # the plan views of Figs 3 and 4 (linear in RGB)

# colour ramps of the bubbles of Figure 2b (interpolated in Lab)
# lo of GRR: 25% of the way from white to the green of PAL_TYPE,
# colorRampPalette(c("white", "#226A68"), space = "Lab")
RAMP_RSTAR  <- c(lo = "#C7D8D7", hi = "#226A68")        # GRR = 1 and GRR = 3
RAMP_CHANGE <- c(lo = "#FFFFFF", hi = "#B49A58")        # 0 and 180 deg

# ---- shared figure unit converters, formatters, and layout helpers -----------
pt <- function(x) x / 0.75 / ggplot2::.pt         # line width in pt -> linewidth
fs <- function(x) x / ggplot2::.pt                # font size in pt -> text size
mm <- function(x) grid::unit(x, "mm")
stroke_of <- function(x) x / 0.75 / (ggplot2::.stroke / 2)   # outline in pt -> stroke
size16 <- function(d) d / 0.75                    # shape 16, stroke 0: diameter d mm
size21 <- function(d, s)                          # shape 21: outer diameter d mm, stroke s
  ((d * ggplot2::.pt - 0.75 * s * ggplot2::.stroke / 2) / 0.75 - s * ggplot2::.stroke / 2) /
    ggplot2::.pt

num_lab <- function(x) {                          # 0.5 not 0.50; true minus sign
  s <- format(x, trim = TRUE, drop0trailing = TRUE)
  s <- sub("^-", "\u2212", s)
  s[is.na(x)] <- NA
  s
}

deg_lab <- function(x) {
  s <- num_lab(x)
  ifelse(is.na(s), NA, paste0(s, "\u00b0"))
}

# fixed decimals, so 0.50 prints as "0.50"
f <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
# a share as a percentage
pc <- function(x, digits = 1) formatC(100 * x, format = "f", digits = digits)
# a p value: "< 0.001" below the floor, "= 0.018" above it
fp <- function(p, digits = 3) {
  floor_p <- 10^(-digits)
  ifelse(p < floor_p, paste0("< ", formatC(floor_p, format = "f", digits = digits)),
         paste0("= ", formatC(p, format = "f", digits = digits)))
}
# a range "a–b"
rg <- function(x, digits = 1, fun = f) paste0(fun(min(x), digits), "\u2013", fun(max(x), digits))

# two significant digits, trailing zeros kept (0.020, 0.00087), true minus sign
sig2 <- function(x) {
  s <- formatC(signif(x, 2), digits = 2, format = "fg", flag = "#")
  sub("^-", "\u2212", sub("[.]$", "", trimws(s)))
}

# Base ggplot2 theme shared across multi-panel figures
make_theme_fig <- function(font = "Arial", fs_title = 7.5, fs_tick = 6.5,
                           frame_col = "grey30", lw_frame = 0.5) {
  ggplot2::theme_bw(base_size = fs_title, base_family = font) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = frame_col, linewidth = pt(lw_frame)),
      axis.ticks = ggplot2::element_line(colour = frame_col, linewidth = pt(lw_frame)),
      axis.ticks.length = grid::unit(1, "mm"),
      axis.text = ggplot2::element_text(size = fs_tick, colour = "black"),
      axis.title = ggplot2::element_text(size = fs_title),
      plot.margin = ggplot2::margin(1, 1.5, 1, 1, unit = "mm"),
      legend.position = "none"
    )
}

# A panel letter alone on its line, or followed by a row title
row_letter <- function(letter, title = NULL, m_left = 1, title_base = 1,
                       title_dx = 5, font = "Arial", fs_letter = 10, fs_title = 7.5) {
  g <- grid::textGrob(letter, mm(m_left), mm(title_base), just = c("left", "bottom"),
                      gp = grid::gpar(fontfamily = font, fontsize = fs_letter, fontface = "bold"))
  if (!is.null(title)) {
    g <- grid::gTree(children = grid::gList(
      g,
      grid::textGrob(title, mm(m_left + title_dx), mm(title_base), just = c("left", "bottom"),
                     gp = grid::gpar(fontfamily = font, fontsize = fs_title))
    ))
  }
  patchwork::wrap_elements(full = g, clip = FALSE) +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
}

# x and y of k text lines stacked in a corner of the panel (tl, tr, bl, br)
corner_xy <- function(corner, k, step, inset = 1.5) {
  left <- substr(corner, 2, 2) == "l"
  x <- if (left) mm(inset) else grid::unit(1, "npc") - mm(inset)
  y <- if (substr(corner, 1, 1) == "t")
    grid::unit(1, "npc") - mm(inset + step * (seq_len(k) - 0.5))
  else
    mm(inset + step * (rev(seq_len(k)) - 0.5))
  list(x = x, y = y, hjust = if (left) "left" else "right")
}

# Total width and height (mm) of an assembled patchwork figure, measured with ragg
fig_size <- function(fig, fig_w = 190) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = fig_w, height = fig_w, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- patchwork::patchworkGrob(fig)
  c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}