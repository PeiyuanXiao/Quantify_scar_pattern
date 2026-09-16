# R/null_model/20_fig_param_matrix.R
# -----------------------------------------------------------------------------
# fig_param_matrix.png -- what each parameter registers, per core type, at a
# glance, and where it registers nothing.
#
# THREE PANELS, one visual language.
#   Experimental cores   rows = the six parameters, columns = the five EXP types
#   Ideal models         the same grid, plus the biface model, which has no EXP
#                        column; the same encoding, so no second key is needed
#   SDG                  NOT a pattern by type -- SDG has no type labels -- so it
#                        is a strip of verdict proportions, labelled as the
#                        unclassified pool it is
#
# THE ENCODING
#   fill             share of cores clearing the baseline on the SIGNAL side,
#                    continuous 0..1, with the count printed ("14/21")
#   hatched grey     NOT COMPUTED. CPI and PRA exist only on peripheral cores.
#                    "Not computed" and "indistinguishable" are different
#                    statements, so they must never share a look: an
#                    indistinguishable cell is a pale fill with "0/6" in it, a
#                    not-computed cell is hatched and says so
#   corner triangle  cores that departed on the WRONG side -- SPI, Elong or
#                    P_gird below baseline, Iso above. They are counted in the
#                    denominator but not the numerator, so without a mark of
#                    their own they would vanish into the pale end of the scale
#                    beside genuinely random cores. The triangle points the way
#                    the value departed and carries the count. PRA is judged
#                    two-sided and has no wrong side.
#
# The biface EXP core (one specimen, not one of the five types) is left out of
# the experimental panel; the biface ideal model stays in its own panel.
#
# Input : results/verdicts/verdicts.csv
# Output: figures/verdicts/fig_param_matrix.png
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

t0 <- proc.time()[["elapsed"]]
quiet <- function(expr) invisible(utils::capture.output(
  suppressMessages(suppressWarnings(expr)), type = "output"))

ver <- readr::read_csv(here::here("results", "verdicts", "verdicts.csv"),
                       show_col_types = FALSE)
ver$wrong <- (ver$signal_side == "above" & ver$verdict == "below") |
             (ver$signal_side == "below" & ver$verdict == "above")

WRONG_DIR <- c(SPI = "below", Elong = "below", Iso = "above", P_gird = "below",
               CPI = "below", PRA = NA)
COL_LOW   <- "#F3EFE6"
COL_HIGH  <- "#27404F"
COL_WRONG <- "#B03A2E"
COL_NA    <- "grey88"
H <- 0.44                                           # half the side of a cell
Y_LABELS <- parse(text = c("SPI", "Elong", "Iso", "P[gird]", "CPI", "PRA"))

# ---- geometry helpers --------------------------------------------------------

# diagonal hatching clipped to a rectangle: lines x' - y' = c in the unit square
hatch <- function(xmin, xmax, ymin, ymax, spacing = 0.14) {
  cs <- seq(-1 + spacing, 1 - spacing, by = spacing)
  w <- xmax - xmin; h <- ymax - ymin
  data.frame(x    = xmin + ifelse(cs >= 0, cs, 0) * w,
             y    = ymin + ifelse(cs >= 0, 0, -cs) * h,
             xend = xmin + ifelse(cs >= 0, 1, 1 + cs) * w,
             yend = ymin + ifelse(cs >= 0, 1 - cs, 1) * h)
}

# a small triangle in the top-right corner, pointing the way the value departed
corner_triangle <- function(x, y, dir, s = 0.17) {
  r <- x + H - 0.03; t <- y + H - 0.03
  if (identical(dir, "above")) data.frame(px = c(r - s, r, r - s / 2), py = c(t - s, t - s, t))
  else                         data.frame(px = c(r - s, r, r - s / 2), py = c(t, t, t - s))
}

# ---- one matrix panel --------------------------------------------------------

cell_table <- function(d, types) {
  s <- d %>% group_by(parameter, type) %>%
    summarise(n_spec = dplyr::n(), n_signal = sum(is_signal),
              n_wrong = sum(wrong), .groups = "drop")
  tidyr::expand_grid(parameter = PARAMS, type = types) %>%
    left_join(s, by = c("parameter", "type")) %>%
    mutate(computed = !is.na(n_spec),
           share = n_signal / n_spec,
           x = match(type, types), y = 7 - match(parameter, PARAMS),
           wrong_dir = unname(WRONG_DIR[parameter]))
}

matrix_panel <- function(d, types, title, show_y) {
  cl <- cell_table(d, types)
  type_n <- d %>% filter(parameter == "SPI") %>% count(type)
  xlab <- sprintf("%s\n(%d)", types, type_n$n[match(types, type_n$type)])
  comp <- cl[cl$computed, ]
  nc   <- cl[!cl$computed, ]
  wr   <- comp[comp$n_wrong > 0 & !is.na(comp$wrong_dir), ]

  p <- ggplot() +
    geom_rect(data = comp, aes(xmin = x - H, xmax = x + H, ymin = y - H, ymax = y + H,
                               fill = share), colour = "grey70", linewidth = 0.3) +
    geom_text(data = comp, aes(x, y, label = sprintf("%d/%d", n_signal, n_spec),
                               colour = share > 0.55), size = 3.4, fontface = "bold") +
    scale_fill_gradient(low = COL_LOW, high = COL_HIGH, limits = c(0, 1), guide = "none") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none")

  if (nrow(nc)) {
    hat <- dplyr::bind_rows(lapply(seq_len(nrow(nc)), function(i)
      hatch(nc$x[i] - H, nc$x[i] + H, nc$y[i] - H, nc$y[i] + H)))
    p <- p +
      geom_rect(data = nc, aes(xmin = x - H, xmax = x + H, ymin = y - H, ymax = y + H),
                fill = COL_NA, colour = "grey70", linewidth = 0.3) +
      geom_segment(data = hat, aes(x = x, y = y, xend = xend, yend = yend),
                   colour = "grey66", linewidth = 0.35) +
      geom_rect(data = nc, aes(xmin = x - 0.40, xmax = x + 0.40, ymin = y - 0.11, ymax = y + 0.11),
                fill = COL_NA, colour = NA) +
      geom_text(data = nc, aes(x, y, label = "not computed"), size = 2.35,
                colour = "grey30", fontface = "italic")
  }
  if (nrow(wr)) {
    tri <- dplyr::bind_rows(lapply(seq_len(nrow(wr)), function(i)
      cbind(corner_triangle(wr$x[i], wr$y[i], wr$wrong_dir[i]), id = i)))
    p <- p +
      geom_polygon(data = tri, aes(px, py, group = id), fill = COL_WRONG) +
      geom_text(data = wr, aes(x = x + H - 0.24, y = y + H - 0.115, label = n_wrong),
                hjust = 1, size = 2.6, colour = COL_WRONG, fontface = "bold")
  }

  p +
    scale_x_continuous(breaks = seq_along(types), labels = xlab, position = "top",
                       expand = expansion(add = 0.04)) +
    scale_y_continuous(breaks = 6:1, labels = if (show_y) Y_LABELS else NULL,
                       expand = expansion(add = 0.04)) +
    coord_equal() +
    labs(title = title, x = NULL, y = NULL) +
    theme_spharm(base_size = 10) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = element_text(size = 8.5, lineheight = 0.9),
          axis.text.y = element_text(size = 10.5),
          plot.title = element_text(size = 10.5, face = "bold", hjust = 0))
}

exp_d <- ver %>% filter(assemblage == "EXP", type %in% TYPOLOGY_ORDER)
im_d  <- ver %>% filter(assemblage == "IM")
IM_TYPES <- c(TYPOLOGY_ORDER, "Biface")

p_exp <- matrix_panel(exp_d, TYPOLOGY_ORDER, "Experimental cores", show_y = TRUE)
p_im  <- matrix_panel(im_d, intersect(IM_TYPES, unique(im_d$type)),
                      "Ideal models", show_y = FALSE)

# ---- SDG strip ----------------------------------------------------------------
# One bar per parameter: signal | indistinguishable | wrong side, as shares of
# the 55 cores. CPI and PRA are hatched, as in the matrices.

W0 <- 0.56; W1 <- 3.44; W <- W1 - W0
sdg <- ver %>% filter(assemblage == "SDG") %>%
  group_by(parameter) %>%
  summarise(n = dplyr::n(), p_sig = mean(is_signal), p_wrong = mean(wrong),
            p_ind = mean(verdict == "indistinguishable"), .groups = "drop")
sdg_cells <- tibble::tibble(parameter = PARAMS, y = 6:1) %>%
  left_join(sdg, by = "parameter") %>% mutate(computed = !is.na(n))
seg <- sdg_cells %>% filter(computed) %>%
  transmute(parameter, y,
            a0 = W0, a1 = W0 + p_sig * W,
            b0 = W0 + p_sig * W, b1 = W0 + (p_sig + p_ind) * W,
            c0 = W0 + (p_sig + p_ind) * W, c1 = W1, p_sig, p_ind, p_wrong, n)
nc_s <- sdg_cells %>% filter(!computed)
hat_s <- dplyr::bind_rows(lapply(seq_len(nrow(nc_s)), function(i)
  hatch(W0, W1, nc_s$y[i] - H, nc_s$y[i] + H, spacing = 0.07)))
n_sdg <- max(sdg$n)

p_sdg <- ggplot() +
  geom_rect(data = seg, aes(xmin = a0, xmax = a1, ymin = y - H, ymax = y + H),
            fill = COL_HIGH) +
  geom_rect(data = seg, aes(xmin = b0, xmax = b1, ymin = y - H, ymax = y + H),
            fill = COL_LOW) +
  geom_rect(data = seg[seg$p_wrong > 0, ], aes(xmin = c0, xmax = c1, ymin = y - H, ymax = y + H),
            fill = COL_WRONG) +
  geom_rect(data = seg, aes(xmin = W0, xmax = W1, ymin = y - H, ymax = y + H),
            fill = NA, colour = "grey70", linewidth = 0.3) +
  geom_text(data = seg[seg$p_sig >= 0.12, ], aes(x = (a0 + a1) / 2, y = y,
            label = sprintf("%.0f%%", 100 * p_sig)), colour = "white", size = 3.2,
            fontface = "bold") +
  # the full word only fits where the light segment is wide
  geom_text(data = seg, aes(x = (b0 + b1) / 2, y = y,
            label = ifelse(p_ind >= 0.55,
                           sprintf("%.0f%% indistinguishable", 100 * p_ind),
                           sprintf("%.0f%% indist.", 100 * p_ind))),
            colour = "grey20", size = 2.9) +
  geom_rect(data = nc_s, aes(xmin = W0, xmax = W1, ymin = y - H, ymax = y + H),
            fill = COL_NA, colour = "grey70", linewidth = 0.3) +
  geom_segment(data = hat_s, aes(x = x, y = y, xend = xend, yend = yend),
               colour = "grey66", linewidth = 0.35) +
  geom_rect(data = nc_s, aes(xmin = 2 - 0.55, xmax = 2 + 0.55, ymin = y - 0.11, ymax = y + 0.11),
            fill = COL_NA, colour = NA) +
  geom_text(data = nc_s, aes(x = 2, y = y, label = "not computed"), size = 2.35,
            colour = "grey30", fontface = "italic") +
  scale_x_continuous(limits = c(0.5, 3.5), breaks = 2,
                     labels = sprintf("share of %d cores", n_sdg), position = "top",
                     expand = expansion(add = 0.04)) +
  scale_y_continuous(breaks = 6:1, labels = NULL, expand = expansion(add = 0.04)) +
  coord_equal() +
  labs(title = "SDG: unclassified pool, not by type", x = NULL, y = NULL) +
  theme_spharm(base_size = 10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(size = 8.5),
        plot.title = element_text(size = 10.5, face = "bold", hjust = 0))

# ---- key --------------------------------------------------------------------
# Drawn, not generated, so the three marks sit side by side exactly as they
# appear in the panels.

ramp <- tibble::tibble(i = 0:10, x = 0.3 + i * 0.22, share = i / 10)
key_tri <- corner_triangle(9.05 - H + 0.03, 0.5 - H + 0.03 + 0.17 - 0.03, "below")
key_hat <- hatch(5.35, 6.05, 0.22, 0.78, spacing = 0.2)
p_key <- ggplot() +
  geom_rect(data = ramp, aes(xmin = x, xmax = x + 0.22, ymin = 0.3, ymax = 0.7, fill = share)) +
  scale_fill_gradient(low = COL_LOW, high = COL_HIGH, limits = c(0, 1), guide = "none") +
  annotate("text", x = c(0.3, 1.4, 2.72), y = 0.12, label = c("0", "0.5", "1"), size = 2.8) +
  annotate("text", x = 0.3, y = 0.95, hjust = 0, size = 3,
           label = "fill: share of cores clearing the baseline on the signal side") +
  annotate("rect", xmin = 5.35, xmax = 6.05, ymin = 0.22, ymax = 0.78, fill = COL_NA) +
  geom_segment(data = key_hat, aes(x = x, y = y, xend = xend, yend = yend),
               colour = "grey66", linewidth = 0.35) +
  annotate("text", x = 6.2, y = 0.5, hjust = 0, size = 3,
           label = "not computed (CPI and PRA exist only\non peripheral cores)") +
  geom_polygon(data = key_tri, aes(px, py), fill = COL_WRONG) +
  annotate("text", x = 9.25, y = 0.5, hjust = 0, size = 3,
           label = "cores departing on the WRONG side: SPI, Elong or P_gird\nbelow baseline, Iso above; points the way, carries the count") +
  scale_x_continuous(limits = c(0, 15.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
  theme_void()

top <- p_exp + p_im + p_sdg + patchwork::plot_layout(widths = c(5, 6, 3))
fig <- top / p_key + patchwork::plot_layout(heights = c(1, 0.16))
quiet(save_figure(fig, "fig_param_matrix.png", "verdicts", width = 14.5, height = 6.6))

cat(sprintf("  20 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
