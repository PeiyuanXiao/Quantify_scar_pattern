# R/debitage_params/theta_0.R
# -----------------------------------------------------------------------------
# theta_0 -- inclination of the removals relative to the start-point ring plane.
#
#   r_hat_i = (S_i - mean(S)) / |S_i - mean(S)|
#   Tp      = mean_i( r_hat_i r_hat_i^T ),  eig(Tp) = lam1 >= lam2 >= lam3
#   n_hat   = eigenvector of lam3                     the ring normal
#   theta_i = degrees( arcsin( | v_hat_i . n_hat | ) )  0 .. 90
#   theta_0 = median_i( theta_i )
#
#   theta =  0  the removal runs IN the ring plane (parallel debitage)
#   theta = 90  the removal is driven straight INTO the plane
#
# alpha_inplane measures direction WITHIN the ring plane; theta_0 measures the
# component perpendicular to it. Since alpha_inplane has the out-of-plane part
# projected out (see R/debitage_params/alpha_inplane.R), the two angles are a
# near-independent decomposition of the same removal direction rather than two
# views of one angle.
#
# Archaeological question: is the flaking surface invaded at a low angle
# (Levallois-style surface preparation and preferential removal) or attacked
# steeply from the edge (discoid-style alternating removals)?
#
# UNIT OF DISPLAY: the individual scar. A Levallois core carries two
# populations of removals -- shaping/preparation removals that come into the
# plane steeply (large theta) and the production removals that run along it
# (small theta) -- and a per-core median hides that split. The per-scar theta
# values are therefore written out and drawn as distributions; theta_0 itself
# stays the per-core median.
#
# SAMPLE. As for alpha_inplane: peripheral reduction only, so EXP Discoid +
# Levallois plus the ideal models of the same two classes. The Levallois
# subtypes are kept apart, not merged.
#
# CONDITIONAL, doubly:
#   * P_gird >= PGIRD_MIN (0.5) -- without a ring there is no ring plane.
#   * gap = lam3/lam2 <= GAP_MAX (0.7) -- above it lam2 and lam3 are not
#     separated and the normal is free to rotate within the plane, so the
#     reading is unstable even where a ring exists. `qc_ok` combines both.
#
# Ported from: ring_stats() in alpha_theta_map.py:83; the same normal is fitted
#              and bootstrapped in diagnostics/plane_viz.py.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/theta_0.csv          one row per specimen
#         results/params/theta_0_per_scar.csv one row per scar
#         figures/params/theta_0.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggridges)
  library(forcats)
})

CONARD_PARALLEL <- 30   # Conard 2004 table 1, parallel removals
CONARD_INCLINED <- 45   # Conard 2004 table 1, inclined removals

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# per-scar theta plus the ring fit it is measured against
theta_of <- function(sp) {
  if (sp$n_good < 3) return(NULL)
  U <- sp$r_hat[sp$good, , drop = FALSE]
  V <- sp$v_hat[sp$good, , drop = FALSE]
  e <- eig_desc(orientation_tensor(U))
  n_hat <- e$vec[, 3]                          # eigenvector of the smallest lam
  sin_t <- pmin(pmax(abs(as.vector(V %*% n_hat)), 0), 1)
  list(theta = asin(sin_t) * 180 / pi,
       L = sp$L[sp$good],
       P_gird = 2 * (e$lam[2] - e$lam[3]),
       gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_)
}

fits <- lapply(specs, theta_of)

all_tbl <- bind_rows(lapply(names(specs), function(sid) {
  sp <- specs[[sid]]; f <- fits[[sid]]
  tibble::tibble(ID = sid, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_good,
                 theta_0 = if (is.null(f)) NA_real_ else median(f$theta),
                 P_gird = if (is.null(f)) NA_real_ else f$P_gird,
                 gap = if (is.null(f)) NA_real_ else f$gap)
}))

# the peripheral sample -- everything else is dropped here
tbl <- filter_peripheral(all_tbl)
tbl$in_domain <- tbl$P_gird >= PGIRD_MIN
tbl$qc_ok <- tbl$in_domain & tbl$gap <= GAP_MAX

# one row per scar, for the same sample
scar_tbl <- bind_rows(lapply(seq_len(nrow(tbl)), function(i) {
  f <- fits[[tbl$ID[i]]]
  tibble::tibble(ID = tbl$ID[i], block = tbl$block[i],
                 cls = tbl$cls[i], subtype = tbl$subtype[i],
                 scar = seq_along(f$theta), theta = f$theta, L = f$L,
                 in_domain = tbl$in_domain[i])
}))

cat("=== theta_0 -- inclination to the start-ring plane, degrees ===\n")
cat(sprintf("  peripheral sample only: %d specimens (EXP %d, ideal models %d), %d scars\n",
            nrow(tbl), sum(tbl$block == "EXP"), sum(tbl$block == "IM"),
            nrow(scar_tbl)))
cat(sprintf("  %d of the %d specimens in the file are not peripheral and were dropped\n",
            nrow(all_tbl) - nrow(tbl), nrow(all_tbl)))
cat(sprintf("  in domain (P_gird >= %.1f): %d, of which %d also pass gap <= %.1f\n",
            PGIRD_MIN, sum(tbl$in_domain, na.rm = TRUE),
            sum(tbl$qc_ok, na.rm = TRUE), GAP_MAX))

save_result(tbl, "theta_0.csv", "params")
save_result(scar_tbl, "theta_0_per_scar.csv", "params")

im <- tbl[tbl$block == "IM", ]
cat("\n  ideal-model anchors:\n")
print(as.data.frame(im[order(im$theta_0),
                       c("ID", "cls", "subtype", "n_used", "theta_0", "P_gird", "gap")]),
      row.names = FALSE, digits = 4)

exp_tbl <- tbl[tbl$block == "EXP" & tbl$in_domain %in% TRUE, ]
cat(sprintf("\n  EXP in domain, per-core theta_0 by subtype (n = %d):\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(subtype) %>%
  summarise(n = n(),
            median = median(theta_0),
            IQR = IQR(theta_0), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

exp_scar <- scar_tbl[scar_tbl$block == "EXP" & scar_tbl$in_domain %in% TRUE, ]
cat(sprintf("\n  the same sample scar by scar (n = %d scars); the split the median hides:\n",
            nrow(exp_scar)))
exp_scar %>%
  group_by(subtype) %>%
  summarise(n_scar = n(),
            median = median(theta),
            IQR = IQR(theta),
            pct_parallel = 100 * mean(theta < CONARD_PARALLEL),
            pct_inclined = 100 * mean(theta >= CONARD_INCLINED),
            .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

# ---- figure -----------------------------------------------------------------
# (a) every scar as a density along theta, one ridge per subtype, with the
#     individual scars drawn beneath it -- a bimodal ridge is a core carrying
#     both preparation and production removals.
# (b) the per-core parameter itself on the same axis.

p_a <- ggplot(exp_scar, aes(x = theta, y = fct_rev(subtype))) +
  ggridges::geom_density_ridges(
    aes(fill = subtype, colour = subtype),
    scale = 1.25, rel_min_height = 0.01, alpha = 0.32, linewidth = 0.45,
    bandwidth = 4.5,
    jittered_points = TRUE, point_size = 0.55, point_alpha = 0.45,
    point_shape = 16,
    position = ggridges::position_points_jitter(height = 0.045, yoffset = -0.055)) +
  scale_fill_subtype(guide = "none") +
  scale_colour_subtype(guide = "none") +
  scale_x_continuous(limits = c(0, 90), breaks = seq(0, 90, 15),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_discrete(labels = function(x) sub("^Levallois ", "L. ", x),
                   expand = expansion(add = c(0.25, 1.15))) +
  labs(x = expression(theta ~ "per scar" ~ (degree)), y = NULL) +
  theme_spharm()

p_b <- ggplot(exp_tbl, aes(x = theta_0, y = fct_rev(subtype))) +
  stat_summary(aes(colour = subtype), fun = median,
               fun.min = median, fun.max = median,
               geom = "errorbar", width = 0.45, linewidth = 0.6,
               orientation = "y") +
  geom_point(aes(colour = subtype), size = 2.1,
             position = position_jitter(height = 0.09, width = 0)) +
  geom_point(data = im[im$in_domain %in% TRUE, ],
             aes(x = theta_0, y = fct_rev(subtype), shape = "Ideal model"),
             size = 2.3, stroke = 0.7, colour = "grey20",
             position = position_nudge(y = 0.30)) +
  scale_colour_subtype(guide = "none") +
  scale_shape_manual(values = c(`Ideal model` = 2), name = NULL) +
  scale_x_continuous(limits = c(0, 90), breaks = seq(0, 90, 15)) +
  scale_y_discrete(expand = expansion(add = c(0.25, 1.15))) +
  labs(x = expression(theta[0] ~ "per core" ~ (degree)), y = NULL) +
  theme_spharm() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(t = -4))

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(1.35, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig, "theta_0.png", "params", width = 9.2, height = 4.6)
