# R/null_model/25_fig_detectability.R
# -----------------------------------------------------------------------------
# fig_detectability.png -- what a parameter can and cannot produce at a given
# scar count, and where the random level sits.
#
# THE AXES ARE THE READER'S. A reader holds a scar count and a computed value,
# so x = scars per core and y = the parameter's own value. Two things are drawn
# on those axes, and nothing else:
#
#   tint   the values the parameter reaches anywhere on its own gradient at that
#          n -- from the fully organised end to the fully disorganised one,
#          median over the realisations at each position.
#   line   the baseline bound at that n, the same curve as the red line in
#          fig_baseline_reference.png. This figure stays separate from that one.
#
# THE BLANK REGION IS THE POINT. Outside the tint, no position on the gradient
# produces that value at that n: with 3 to 5 scars no amount of dispersion
# brings Elong below about 0.6, and no amount of filling lifts Iso above about
# 0.05. That is a restriction on what the parameter can attain, not a shift in
# its baseline -- a handful of vectors cannot span a three-dimensional
# structure -- and it is why Elong and Iso should not be read on a single
# specimen below about ten scars.
#
# NO TRANSLATION BACK TO THE GRADIENT. An earlier version filled by gradient
# position, so a value could be read back as "about a quarter of the removals
# reversed". That is well defined only inside the controlled models; a real core
# sits on none of these gradients, so the figure no longer claims it.
#
# FOUR PANELS. CPI and PRA are left out: their value IS the gradient position
# (CPI is the angle, PRA is the plunge), so there is nothing to invert. Their
# two constants (90 deg, 30 deg) carry them in fig_cpi_pra_width.png.
#
# Nothing is simulated here: the tint comes off the stored gradient curves.
#
# Output: figures/gradients/fig_detectability.png
#         results/gradients/subsample_vs_independent.csv   (unchanged)
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_plot_common.R"))

t0 <- proc.time()[["elapsed"]]

cv <- SIM$curves

# ==============================================================================
# the agreement check -- subsampling against fresh generation, all six
# ==============================================================================

both <- cv %>%
  select(family, step, x, n, method, parameter, median) %>%
  tidyr::pivot_wider(names_from = method, values_from = median) %>%
  mutate(width = mapply(function(p, k) band_at(p, k)$width, parameter, n),
         rel_diff = (subsample - independent) / width)

# where the margin changes sign along the gradient, per n, by linear
# interpolation between steps; NA where it does not cross
crossing <- function(m, xd) {
  s <- which(diff(sign(m)) != 0)
  if (!length(s)) return(NA_real_)
  i <- s[1]
  xd[i] + (0 - m[i]) * (xd[i + 1] - xd[i]) / (m[i + 1] - m[i])
}

agree <- dplyr::bind_rows(lapply(PARAMS, function(par) {
  fam <- FAMILY_OF[[par]]
  d <- both %>% filter(family == fam, parameter == par)
  shifts <- dplyr::bind_rows(lapply(sort(unique(d$n)), function(k) {
    e <- d %>% filter(n == k) %>% arrange(step)
    xd <- disp_x(fam, e$x)
    tibble::tibble(n = k,
                   cross_sub = crossing(margin_at(par, e$subsample, k), xd),
                   cross_ind = crossing(margin_at(par, e$independent, k), xd))
  })) %>% mutate(shift = abs(cross_sub - cross_ind))
  tibble::tibble(
    scope = "target parameter on its own gradient", gradient = fam, parameter = par,
    max_abs_rel_diff = max(abs(d$rel_diff), na.rm = TRUE),
    median_abs_rel_diff = stats::median(abs(d$rel_diff), na.rm = TRUE),
    n_at_max_rel_diff = d$n[which.max(abs(d$rel_diff))],
    max_contour_shift = if (all(is.na(shifts$shift))) NA_real_ else max(shifts$shift, na.rm = TRUE),
    n_at_max_shift = if (all(is.na(shifts$shift))) NA_real_ else shifts$n[which.max(shifts$shift)],
    contour_units = GRADIENTS[[fam]]$axis_label)
}))
agree <- dplyr::bind_rows(agree, tibble::tibble(
  scope = "all 36 gradient x parameter cells, all n", gradient = "all", parameter = "all",
  max_abs_rel_diff = max(abs(both$rel_diff), na.rm = TRUE),
  median_abs_rel_diff = stats::median(abs(both$rel_diff), na.rm = TRUE),
  n_at_max_rel_diff = both$n[which.max(abs(both$rel_diff))],
  max_contour_shift = NA_real_, n_at_max_shift = NA_real_, contour_units = NA_character_))
readr::write_csv(agree, GRAD_DIR("subsample_vs_independent.csv"))

# ==============================================================================
# the attainable range, per parameter and scar count
# ==============================================================================

RATIO4 <- c("SPI", "Elong", "Iso", "P_gird")

reach <- dplyr::bind_rows(lapply(RATIO4, function(par) {
  cv %>%
    filter(method == "subsample", parameter == par, family == FAMILY_OF[[par]]) %>%
    group_by(n) %>%
    summarise(lo = min(median), hi = max(median), .groups = "drop") %>%
    mutate(parameter = par)
}))

# ==============================================================================
# the panels
# ==============================================================================

NBREAK <- c(3, 5, 10, 15, 20, 25, 30, 35, 40)
COL_REACH <- "#7FA3B8"

panel <- function(par) {
  fam <- FAMILY_OF[[par]]
  d <- reach %>% filter(parameter == par)
  up <- SIGNAL[[par]] == "above"

  bn <- seq(3, 40, by = 0.25)
  bb <- band_at(par, bn)
  bd <- tibble::tibble(n = bn, bound = if (up) bb$upper else bb$lower)

  # the label sits inside the region a value has to reach to mean anything,
  # at the wide end of the panel
  y_lab <- if (up) (bd$bound[bd$n == 30] + PAR_LIMITS[[par]][2]) / 2 else
    (PAR_LIMITS[[par]][1] + bd$bound[bd$n == 30]) / 2

  ggplot(d) +
    geom_rect(aes(xmin = n - 0.5, xmax = n + 0.5, ymin = lo, ymax = hi),
              fill = COL_REACH, alpha = 0.30) +
    geom_line(data = bd, aes(n, bound), colour = COL_BOUND, linewidth = 0.75) +
    annotate("text", x = 39, y = y_lab, label = "past the\nbaseline bound", hjust = 1,
             size = 2.9, colour = COL_BOUND, fontface = "bold", lineheight = 0.95) +
    scale_x_continuous(breaks = NBREAK, minor_breaks = 3:40,
                       limits = c(2.5, 40.5), expand = expansion(0)) +
    scale_y_continuous(limits = PAR_LIMITS[[par]], breaks = seq(0, 1, 0.25),
                       minor_breaks = seq(0, 1, 0.125), expand = expansion(0)) +
    labs(x = "scars per core, n", y = parse(text = PAR_LAB[[par]]),
         title = sprintf("%s, on the %s gradient", par, tolower(GRADIENTS[[fam]]$label))) +
    theme_spharm(base_size = 9.5) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0),
          panel.grid.major = element_line(colour = "grey88", linewidth = 0.3),
          panel.grid.minor = element_line(colour = "grey94", linewidth = 0.2),
          panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4))
}

cap <- paste(
  "Tint: the values the parameter reaches anywhere on its own gradient at that scar count, from the organised end to the disorganised one.",
  "Blank: values no position on that gradient produces at that n -- too few vectors to make the pattern, whatever the knapper did.",
  "Red line: the baseline bound at that n; a value past it is one an unorganised core of that size would not have produced.",
  sep = "\n")

fig <- wrap_plots(lapply(RATIO4, panel), nrow = 2) +
  plot_annotation(tag_levels = "a", caption = cap,
                  theme = theme(plot.caption = element_text(size = 8.4, hjust = 0,
                                                            colour = "grey20",
                                                            lineheight = 1.15)))
quiet(save_figure(fig, "fig_detectability.png", "gradients", width = 10.4, height = 7.6))

cat(sprintf("  25 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
