# R/null_model/04_figures.R
# -----------------------------------------------------------------------------
# TASK E -- every observed specimen laid over the null band AT ITS OWN SCAR
# COUNT.
#
# The overlay is the figure that decides the interpretation. A parameter value
# is only evidence of knapping intent if it sits outside the range the same
# parameter takes on a specimen of the same size with no organisation at all.
# Because the null moves with n, a specimen can only be judged against the band
# at its own n, which is why the x axis is the scar count and not the core type.
#
# The band quantiles are simulated on a grid (n = 3 .. 200) and read off at each
# specimen's own count by linear interpolation in log n, which is the scale the
# width actually decays on. Specimens beyond the grid are clamped to its ends.
#
# The x axis is log n, the scale the band width decays on. The minimum-scar-
# count lines and the power figure this script used to draw were dropped from
# the paper and deleted with their inputs (2026-09-15).
#
# Input : results/null_model/null_quantiles.csv
#         results/params/{fabric,p_gird,cpi,pra}.csv
# Output: figures/null_model/fig_null_bands.png
#         results/null_model/observed_vs_null.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(tidyr)
})

qs   <- readr::read_csv(NULL_DIR("null_quantiles.csv"), show_col_types = FALSE)

.rd <- function(...) readr::read_csv(here::here("results", ...),
                                     show_col_types = FALSE)
fabric <- .rd("params", "fabric.csv")
pgird  <- .rd("params", "p_gird.csv")
cpi    <- .rd("params", "cpi.csv")
pra    <- .rd("params", "pra.csv")

# ==============================================================================
# 1. The observed specimens, one row per (specimen, parameter)
# ==============================================================================
# `core_type` is the merged typology for EXP, the model name class for IM and
# "SDG (unclassified)" for the archaeological block, which carries no typology
# column in the source workbook.

obs_rows <- function(tbl, par, n_col = "n_used") {
  d <- tbl[!is.na(tbl[[par]]) & !is.na(tbl[[n_col]]), ]
  tibble::tibble(ID = d$ID, block = d$block, parameter = par,
                 n = d[[n_col]], value = d[[par]],
                 core_type = dplyr::case_when(
                   d$block == "SDG" ~ "SDG (unclassified)",
                   d$block == "IM"  ~ "Ideal model",
                   TRUE ~ merge_levallois(d$Typology)))
}

obs <- dplyr::bind_rows(
  obs_rows(fabric, "SPI"), obs_rows(fabric, "Elong"), obs_rows(fabric, "Iso"),
  obs_rows(pgird, "P_gird"), obs_rows(cpi, "CPI"), obs_rows(pra, "PRA"))
obs <- obs[obs$core_type != "Biface", ]

# --- read the null band off at each specimen's own n --------------------------

band_at <- function(par, nvec, nulltype = "isotropic") {
  d <- qs[qs$null == nulltype & qs$parameter == par, ]
  d <- d[order(d$n), ]
  at <- function(col) stats::approx(log(d$n), d[[col]], xout = log(nvec),
                                    rule = 2)$y
  tibble::tibble(q025 = at("q025"), q250 = at("q250"), q500 = at("q500"),
                 q750 = at("q750"), q975 = at("q975"))
}

obs <- dplyr::bind_rows(lapply(split(obs, obs$parameter), function(d) {
  dplyr::bind_cols(d, band_at(d$parameter[1], d$n))
}))

# Which end of the parameter is the ORGANISED end. Iso is the only one whose
# organised end is the low end; PRA has no organised end, so it is judged
# two-sided.
ORG_HIGH <- c(SPI = TRUE, Elong = TRUE, Iso = FALSE, P_gird = TRUE,
              CPI = TRUE, PRA = NA)

obs <- obs %>%
  mutate(inside_95 = value >= q025 & value <= q975,
         separable = dplyr::case_when(
           is.na(ORG_HIGH[parameter]) ~ !inside_95,
           ORG_HIGH[parameter] ~ value > q975,
           TRUE ~ value < q025),
         at_or_below_random = dplyr::case_when(
           is.na(ORG_HIGH[parameter]) ~ NA,
           ORG_HIGH[parameter] ~ value <= q500,
           TRUE ~ value >= q500))

# the inward-constrained band, for CPI and PRA only
obs_in <- obs[obs$parameter %in% c("CPI", "PRA"), c("ID", "block", "parameter",
                                                    "n", "value", "core_type")]
obs_in <- dplyr::bind_rows(lapply(split(obs_in, obs_in$parameter), function(d) {
  b <- band_at(d$parameter[1], d$n, "inward")
  dplyr::bind_cols(d, b) %>%
    mutate(inside_95_inward = value >= q025 & value <= q975,
           separable_inward = value > q975,
           at_or_below_random_inward = value <= q500)
}))
obs <- dplyr::left_join(
  obs, obs_in[, c("ID", "parameter", "inside_95_inward", "separable_inward",
                  "at_or_below_random_inward")],
  by = c("ID", "parameter"))

readr::write_csv(obs, NULL_DIR("observed_vs_null.csv"))
cat(sprintf("  wrote %s\n", fs_rel(NULL_DIR("observed_vs_null.csv"))))

# --- the counts the brief asks for -------------------------------------------

cat("\n=== Task E: observed specimens against their own null band (95% central) ===\n")
tally <- obs %>%
  group_by(parameter, block) %>%
  summarise(n_spec = dplyr::n(),
            inside_band = sum(inside_95),
            pct_inside = 100 * mean(inside_95),
            separable = sum(separable),
            at_or_below_random = sum(at_or_below_random, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(factor(parameter, levels = PARAMS), block)
print(as.data.frame(tally), row.names = FALSE, digits = 3)

cat("\n  CPI / PRA against the CONSTRAINED (inward-hemisphere) null instead:\n")
obs %>%
  filter(parameter %in% c("CPI", "PRA")) %>%
  group_by(parameter, block) %>%
  summarise(n_spec = dplyr::n(),
            inside_isotropic = sum(inside_95),
            inside_inward = sum(inside_95_inward),
            separable_inward = sum(separable_inward), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

# Which specimens, by name. The full per-specimen table with each one's own
# band edges is observed_vs_null.csv; this is the roll-call, one line per
# parameter, so it stays readable in a terminal.
cat("\n  EXP and IM specimens INSIDE their own 95% null band:\n")
ins <- obs[obs$inside_95 & obs$block != "SDG", ]
for (p in PARAMS) {
  d <- ins[ins$parameter == p, ]
  cat(sprintf("    %-6s %2d: %s\n", p, nrow(d),
              if (nrow(d)) paste(sort(d$ID), collapse = ", ") else "-"))
}

# ==============================================================================
# 2. fig_null_bands.png
# ==============================================================================

CORE_COLS <- c(TYPOLOGY_COLORS,
               `SDG (unclassified)` = "#9A9A9A",
               `Ideal model` = "#1A1A1A")
CORE_ORDER <- c(TYPOLOGY_ORDER, "SDG (unclassified)", "Ideal model")
CORE_BLOCK <- c(rep("EXP", length(TYPOLOGY_ORDER)), "SDG", "IM")
obs$core_type <- factor(obs$core_type, levels = CORE_ORDER)

# CPI and PRA exist only on the peripheral cores, so their panels contain fewer
# core types than the others and patchwork will not collapse six legends into
# one unless every panel's point layer carries every level. This scaffold of
# NA-coordinate rows is appended to each panel's data: it draws nothing and
# makes all six guides identical.
LEG_SCAFFOLD <- tibble::tibble(
  ID = NA_character_, block = CORE_BLOCK, parameter = NA_character_,
  n = NA_real_, value = NA_real_,
  core_type = factor(CORE_ORDER, levels = CORE_ORDER))

LAB <- list(
  SPI    = expression(SPI == group("|", bar(hat(bolditalic(v))), "|")),
  Elong  = expression(E == 1 - lambda[2] / lambda[1]),
  Iso    = expression(Iso == lambda[3] / lambda[1]),
  P_gird = expression(P[gird] == 2 * (lambda[2] - lambda[3])),
  CPI    = expression(CPI ~ (degree)),
  PRA    = expression(PRA ~ (degree)))

band_panel <- function(par) {
  b  <- qs[qs$null == "isotropic" & qs$parameter == par, ] %>% arrange(n)
  bi <- qs[qs$null == "inward"    & qs$parameter == par, ] %>% arrange(n)
  o  <- obs[obs$parameter == par, ]
  asym <- PAR_ASYMPTOTE[[par]]

  p <- ggplot() +
    geom_ribbon(data = b, aes(n, ymin = q025, ymax = q975),
                fill = "#4A6E8A", alpha = 0.16) +
    geom_ribbon(data = b, aes(n, ymin = q250, ymax = q750),
                fill = "#4A6E8A", alpha = 0.28) +
    geom_line(data = b, aes(n, q500), colour = "#2E4656", linewidth = 0.5)

  # The constrained null, outline only, so it reads as a second floor rather
  # than a second band. Drawn for CPI alone: the inward constraint is purely
  # azimuthal, so PRA's constrained null is provably IDENTICAL to its isotropic
  # one (01_analytic_anchors.R checks this), and plotting two coincident bands
  # would look like a rendering fault rather than a result. The identity is
  # reported in the console and in observed_vs_null.csv instead.
  if (nrow(bi) && par == "CPI") {
    p <- p +
      geom_line(data = bi, aes(n, q025), colour = "#7A5195",
                linewidth = 0.4, linetype = "dotted") +
      geom_line(data = bi, aes(n, q975), colour = "#7A5195",
                linewidth = 0.4, linetype = "dotted") +
      geom_line(data = bi, aes(n, q500), colour = "#7A5195", linewidth = 0.5)
  }

  p <- p +
    geom_hline(yintercept = asym, linetype = "dashed",
               colour = COL_GUIDE, linewidth = 0.4)

  # One point layer, not three. Three layers give each panel a legend whose key
  # glyphs depend on which blocks that panel happens to contain, and patchwork
  # then cannot collapse them into one.
  o <- o[order(factor(o$block, levels = c("SDG", "EXP", "IM"))), ]
  o <- dplyr::bind_rows(o[, names(LEG_SCAFFOLD)], LEG_SCAFFOLD)
  p +
    geom_point(data = o, aes(n, value, colour = core_type, shape = block,
                             size = block, alpha = block), na.rm = TRUE) +
    scale_colour_manual(values = CORE_COLS, limits = CORE_ORDER, drop = FALSE,
                        name = NULL) +
    scale_shape_manual(values = c(EXP = 16, IM = 17, SDG = 15),
                       limits = c("EXP", "IM", "SDG"), drop = FALSE,
                       guide = "none") +
    scale_size_manual(values = c(EXP = 1.7, IM = 2.1, SDG = 1.0),
                      limits = c("EXP", "IM", "SDG"), drop = FALSE,
                      guide = "none") +
    scale_alpha_manual(values = c(EXP = 1, IM = 1, SDG = 0.55),
                       limits = c("EXP", "IM", "SDG"), drop = FALSE,
                       guide = "none") +
    scale_x_log10(breaks = c(3, 5, 10, 20, 40, 80, 160),
                  labels = c(3, 5, 10, 20, 40, 80, 160)) +
    # the y axis is the parameter's whole theoretical range, so that the width
    # of the band can be read against it
    scale_y_continuous(limits = c(0, PAR_RANGE[[par]]),
                       breaks = if (PAR_RANGE[[par]] == 1) seq(0, 1, 0.25)
                                else scales::breaks_pretty(5)) +
    labs(x = "scars per specimen, n", y = LAB[[par]]) +
    theme_spharm(base_size = 10)
}

fig_bands <- wrap_plots(lapply(PARAMS, band_panel), nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.margin = margin(t = -2)) &
  guides(colour = guide_legend(
    nrow = 1, override.aes = list(size = 2.4, shape = 16, alpha = 1)))

save_figure(fig_bands, "fig_null_bands.png", "null_model",
            width = 13.2, height = 7.4)
