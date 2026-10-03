# R/null_model/24_fig_response_matrix.R
# -----------------------------------------------------------------------------
# fig_response_matrix.png -- which parameter registers which gradient.
#
# R* = (range of the parameter's median across the gradient)
#      / (width of its 95% null band at that n)
#
# That is the response in units of random noise. Below 1 the whole gradient
# moves the parameter by less than one core's worth of random scatter, and the
# cell is unusable however clean the trend looks.
#
# ROWS ARE SPI, ER AND IR ONLY, the three read against a random band. The
# two angles are shown as values along their gradients in the strip figure
# (23) and nowhere judged. All five gradients stay as columns: the
# radial and plunge gradients still show what they do to the three direction
# parameters.
#
# n IS FIXED AT 20 for every cell. If n moved along with the gradient, a
# parameter's response and its baseline drift would be confounded. Medians are
# over the n = 20 draws at each step.
#
# MONOTONICITY. Spearman rho between the parameter's step medians and gradient
# position is computed for every cell and written to the CSV, not drawn. A cell
# with R* >= 1 and |rho| <= 0.9 responds but cannot ORDER the gradient -- two
# very different patterns give it the same value -- and is flagged.
# rho is also given over all individual draws (rho_draws), which folds in the
# scatter and is the stricter reading.
#
# Output: results/gradients/response_matrix.csv
#         figures/gradients/fig_response_matrix.png
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_plot_common.R"))

t0 <- proc.time()[["elapsed"]]

cur <- SIM$curves %>% filter(n == N_MATRIX)
d20 <- SIM$draws20

rm_tbl <- dplyr::bind_rows(lapply(FAMILY_ORDER, function(fam) {
  dplyr::bind_rows(lapply(NULL_PARAMS, function(par) {
    c1 <- cur %>% filter(family == fam, parameter == par) %>% arrange(step)
    dd <- d20[d20$family == fam, ]
    w  <- band_at(par, N_MATRIX)$width
    rng <- max(c1$median, na.rm = TRUE) - min(c1$median, na.rm = TRUE)
    rho_s <- suppressWarnings(stats::cor(c1$median, c1$step, method = "spearman"))
    rho_d <- suppressWarnings(stats::cor(dd[[par]], dd$step, method = "spearman",
                                         use = "complete.obs"))
    tibble::tibble(
      gradient = fam, gradient_label = GRADIENTS[[fam]]$label,
      target = GRADIENTS[[fam]]$target, parameter = par,
      is_target = par == GRADIENTS[[fam]]$target, n = N_MATRIX,
      value_min = min(c1$median, na.rm = TRUE), value_max = max(c1$median, na.rm = TRUE),
      value_range = rng, null_width95 = w, R_star = rng / w,
      rho_steps = rho_s, rho_draws = rho_d,
      monotone = abs(rho_s) > 0.9, usable = rng / w >= 1,
      responds_but_unordered = rng / w >= 1 & abs(rho_s) <= 0.9)
  }))
}))
readr::write_csv(rm_tbl, GRAD_DIR("response_matrix.csv"))

# ---- figure -------------------------------------------------------------------

R_MAX <- max(rm_tbl$R_star)
pd <- rm_tbl %>%
  mutate(gx = match(gradient, FAMILY_ORDER),
         gy = length(NULL_PARAMS) + 1 - match(parameter, NULL_PARAMS),
         lab = sprintf("%.1f", R_star), dark = R_star > 0.5 * R_MAX)

col_lab <- vapply(FAMILY_ORDER, function(f)
  sprintf("%s\n(%s)", GRADIENTS[[f]]$label, PAR_NAME[[GRADIENTS[[f]]$target]]),
  character(1))

# grey and flat below R* = 1, a blue ramp above it: "unusable" and "usable"
# should not share a hue
fill_scale <- scale_fill_gradientn(
  colours = c("#F3F1EC", "#E4E1DA", "#CFDCE5", "#27404F"),
  values  = scales::rescale(c(0, 0.999, 1, R_MAX), from = c(0, R_MAX)),
  limits = c(0, R_MAX),
  breaks = sort(unique(c(0, 1, pretty(c(0, R_MAX), 4)))),
  name = "R* = response range / null 95% band width, n = 20\n(below 1: the gradient moves the parameter less than random scatter does)")

p <- ggplot(pd) +
  geom_tile(aes(gx, gy, fill = R_star), colour = "white", linewidth = 1) +
  geom_tile(data = pd[pd$is_target, ], aes(gx, gy), fill = NA,
            colour = "grey10", linewidth = 1.1, width = 0.94, height = 0.94) +
  geom_text(aes(gx, gy, label = lab, colour = dark), size = 4.1, fontface = "bold") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  fill_scale +
  scale_x_continuous(breaks = seq_along(FAMILY_ORDER), labels = col_lab, position = "top",
                     expand = expansion(add = 0.02)) +
  scale_y_continuous(breaks = rev(seq_along(NULL_PARAMS)), labels = parse(text = PAR_LAB[NULL_PARAMS] %>%
                                                    sub("~\\(degree\\)", "", .)),
                     expand = expansion(add = 0.02)) +
  coord_equal() +
  labs(x = "gradient (its target parameter)", y = NULL) +
  theme_spharm(base_size = 10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(size = 9, lineheight = 0.9),
        axis.text.y = element_text(size = 11),
        legend.position = "bottom", legend.title = element_text(size = 8.5),
        legend.key.width = grid::unit(1.6, "cm")) +
  guides(fill = guide_colourbar(title.position = "top"))

quiet(save_figure(p, "fig_response_matrix.png", "gradients", width = 7.2, height = 5.2))
cat(sprintf("  24 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
