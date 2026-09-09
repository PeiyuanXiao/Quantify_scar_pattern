# R/utils/plotting.R -- the figure shared by the unconditional parameters.
#
# The three fabric parameters (SPI, Elong, Iso, all from fabric.R) draw the
# same thing: the parameter over the EXP sample by core type, with the ideal
# models beside it as anchors. p_gird.R, cpi.R and pra.R each need a figure of
# their own and build it in place; fabric.R also builds its combined three-panel
# plate in place.
#
# Publication style: no titles, no subtitles, no annotation text. Panels are
# tagged a/b; everything else belongs in the manuscript caption.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# tbl         one row per specimen; needs ID, block, Typology and `value`
# value       name of the numeric column to draw
# label       y-axis label (string or expression)
# hline       optional numeric reference line
# domain_col  optional logical column; FALSE points are drawn hollow
param_figure <- function(tbl, value, label, hline = NULL, domain_col = NULL) {

  tbl <- as.data.frame(tbl)
  tbl$.value <- tbl[[value]]
  tbl$.in_domain <- if (is.null(domain_col)) TRUE else {
    d <- tbl[[domain_col]]
    ifelse(is.na(d), FALSE, d)
  }

  exp_tbl <- filter_exp(tbl[!is.na(tbl$.value), , drop = FALSE])
  im_tbl  <- tbl[tbl$block == "IM" & !is.na(tbl$.value), , drop = FALSE]
  im_tbl  <- im_tbl[order(im_tbl$.value), , drop = FALSE]
  im_tbl$ID <- factor(im_tbl$ID, levels = im_tbl$ID)
  im_tbl$.x0 <- min(c(im_tbl$.value, hline), na.rm = TRUE)

  p_exp <- ggplot(exp_tbl, aes(Typology, .value)) +
    geom_boxplot(aes(fill = Typology), width = 0.6, alpha = 0.30,
                 outlier.shape = NA, colour = "grey30", linewidth = 0.4) +
    geom_jitter(aes(colour = Typology, shape = .in_domain),
                width = 0.12, height = 0, size = 1.7, stroke = 0.7) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    scale_fill_typology(guide = "none") +
    scale_colour_typology(guide = "none") +
    labs(x = NULL, y = label) +
    theme_spharm() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))

  p_im <- ggplot(im_tbl, aes(.value, ID)) +
    geom_segment(aes(x = .x0, xend = .value, y = ID, yend = ID),
                 colour = "grey85", linewidth = 0.4) +
    geom_point(aes(shape = .in_domain), size = 1.9, colour = "grey15",
               fill = "white", stroke = 0.7) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    labs(x = label, y = NULL) +
    theme_spharm() +
    theme(axis.text.y = element_text(size = 7.5))

  if (!is.null(hline)) {
    p_exp <- p_exp + geom_hline(yintercept = hline, linetype = "dashed",
                                colour = COL_GATE, linewidth = 0.4)
    p_im  <- p_im  + geom_vline(xintercept = hline, linetype = "dashed",
                                colour = COL_GATE, linewidth = 0.4)
  }

  p_exp + p_im +
    patchwork::plot_layout(widths = c(1, 1.05)) +
    patchwork::plot_annotation(tag_levels = "a")
}
