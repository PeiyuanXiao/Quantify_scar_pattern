# R/debitage_params/pra.R
# -----------------------------------------------------------------------------
# PRA (Peripheral Removal Angle) -- inclination of the removals relative to the
# plane of the core's peripheral outline.
#
#   n_hat   = normal of the outline's own best-fit plane
#   PRA_i   = degrees( arcsin( | v_hat_i . n_hat | ) )  0 .. 90
#   PRA     = median_i( PRA_i )
#
# WHERE n_hat COMES FROM. Changed 2026-09-09, with CPI and for the same reason:
# the plane is now read off the specimen's peripheral outline
# (data/raw/outlines/<ID>.igs) rather than fitted to the scar start cloud that
# PRA then measures against. See R/debitage_params/cpi.R for the argument and
# the numbers. `PRA_start`, the old value, is written alongside and is what
# R/verify/01_verify_port.R checks against the frozen Python reference.
#
# The old basis needed BOTH a ring (P_gird) and a well-separated normal
# (gap = lam3/lam2) before n_hat was trustworthy. An outline plane needs
# neither, so neither restricted the sample from then on. The P_gird gate was
# retired outright on 2026-09-17 (see R/utils/filters.R); `gap` is still
# reported beside the parameter, and nothing acts on it.
#
#   PRA =  0  the removal runs IN the ring plane (parallel debitage)
#   PRA = 90  the removal is driven straight INTO the plane
#
# CPI measures direction WITHIN the ring plane; PRA measures the component
# perpendicular to it. Since CPI has the out-of-plane part projected out (see
# R/debitage_params/cpi.R), the two angles are a near-independent decomposition
# of the same removal direction rather than two views of one angle.
#
# Archaeological question: is the flaking surface invaded at a low angle
# (Levallois-style surface preparation and preferential removal) or attacked
# steeply from the edge (discoid-style alternating removals)?
#
# UNIT OF DISPLAY: the individual scar. A Levallois core carries two
# populations of removals -- shaping/preparation removals that come into the
# plane steeply (large PRA) and the production removals that run along it
# (small PRA) -- and a per-core median hides that split. The per-scar values
# are therefore written out and drawn as distributions; the parameter PRA
# itself stays the per-core median.
#
# SAMPLE. As for CPI: peripheral reduction only, so EXP Discoid + Levallois
# plus the ideal models of the same two classes. The Levallois subtypes are
# kept apart, not merged.
#
# CONDITIONAL ON NOTHING. Both old conditions are now reported only:
#   * P_gird -- a continuous reading of how far the starts girdle the core,
#     carried beside PRA and never thresholded.
#   * gap = lam3/lam2, against GAP_MAX (0.7) -- above it lam2 and lam3 are not
#     separated, so the START-CLOUD normal is free to rotate within its own
#     plane. That normal is not what PRA measures against any more, so this is
#     a note on the old basis rather than a condition on the new one.
#
# NAME. PRA was called `theta_0` until 2026-09-08. The archived reference
# outputs still carry the old column name (`theta0` there).
#
# Ported from: ring_stats() in alpha_theta_map.py:83; the same normal is fitted
#              and bootstrapped in diagnostics/plane_viz.py.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/pra.csv          one row per specimen
#         results/params/pra_per_scar.csv one row per scar
#         figures/params/pra.png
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
frames <- outline_frame_check(raw = raw)     # which outlines are usable

# per-scar PRA on both bases: the outline plane is the parameter, the
# start-cloud plane is kept for the anchors and for the port check
pra_of <- function(sid, sp) {
  if (sp$n_good < 3) return(NULL)
  sb <- start_ring_basis(sp)
  a_start <- ring_angles(sp$S[sp$good, , drop = FALSE],
                         sp$v_hat[sp$good, , drop = FALSE],
                         sb$centre, sb$normal)
  in_frame <- isTRUE(frames$in_frame[match(sid, frames$ID)])
  a_out <- if (in_frame) {
    ob <- outline_basis(outline_path(sid), 64L)
    ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  } else NULL
  list(start = a_start, out = a_out, in_frame = in_frame,
       L = sp$L, L_good = sp$L[sp$good], P_gird = sb$P_gird, gap = sb$gap)
}

fits <- lapply(names(specs), function(sid) pra_of(sid, specs[[sid]]))
names(fits) <- names(specs)

all_tbl <- bind_rows(lapply(names(specs), function(sid) {
  sp <- specs[[sid]]; f <- fits[[sid]]
  has <- !is.null(f) && f$in_frame
  tibble::tibble(ID = sid, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar,
                 n_used = if (has) sp$n_kept else if (is.null(f)) NA_integer_ else sp$n_good,
                 has_outline = has,
                 PRA = if (has) median(f$out$pra) else NA_real_,
                 PRA_start = if (is.null(f)) NA_real_ else median(f$start$pra),
                 P_gird = if (is.null(f)) NA_real_ else f$P_gird,
                 gap = if (is.null(f)) NA_real_ else f$gap)
}))

# the peripheral sample -- everything else is dropped here
tbl <- filter_peripheral(all_tbl)
tbl$gap_ok <- tbl$gap <= GAP_MAX   # reported, not applied; see the header

# one row per scar, for the specimens the outline basis covers
scar_tbl <- bind_rows(lapply(which(tbl$has_outline), function(i) {
  f <- fits[[tbl$ID[i]]]
  tibble::tibble(ID = tbl$ID[i], block = tbl$block[i],
                 cls = tbl$cls[i], subtype = tbl$subtype[i],
                 scar = seq_along(f$out$pra), PRA = f$out$pra, L = f$L)
}))

cat("=== PRA -- inclination to the outline plane, degrees ===\n")
cat("  basis: the specimen's peripheral outline (changed 2026-09-09; the old\n")
cat("  start-cloud value is kept beside it as PRA_start)\n")
cat(sprintf("  peripheral sample: %d specimens (EXP %d, ideal models %d)\n",
            nrow(tbl), sum(tbl$block == "EXP"), sum(tbl$block == "IM")))
cat(sprintf("  with an outline in frame: %d specimens, %d scars -- these carry PRA\n",
            sum(tbl$has_outline), nrow(scar_tbl)))
if (any(!tbl$has_outline))
  cat(sprintf("  without an outline: %d (%s) -- PRA is NA, PRA_start still reported\n",
              sum(!tbl$has_outline),
              paste(tbl$ID[!tbl$has_outline], collapse = ", ")))
cat(sprintf("  %d of the %d specimens in the file are not peripheral and were dropped\n",
            nrow(all_tbl) - nrow(tbl), nrow(all_tbl)))
cat(sprintf("  P_gird over the sample: %.3f - %.3f; gap <= %.1f holds for %d of %d --\n",
            min(tbl$P_gird, na.rm = TRUE), max(tbl$P_gird, na.rm = TRUE),
            GAP_MAX, sum(tbl$gap_ok, na.rm = TRUE), nrow(tbl)))
cat("  both reported, neither applied: the outline plane needs no ring\n")

save_result(tbl, "pra.csv", "params")
save_result(scar_tbl, "pra_per_scar.csv", "params")

im <- tbl[tbl$block == "IM", ]
cat("\n  ideal-model anchors (PRA on the outline basis, PRA_start on the old one):\n")
print(as.data.frame(im[order(im$PRA),
                       c("ID", "cls", "subtype", "n_used", "PRA", "PRA_start", "gap")]),
      row.names = FALSE, digits = 4)

exp_tbl <- tbl[tbl$block == "EXP" & tbl$has_outline, ]
cat(sprintf("\n  EXP with an outline, per-core PRA by subtype (n = %d):\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(subtype) %>%
  summarise(n = n(),
            median = median(PRA),
            IQR = IQR(PRA), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

# nothing restricts the parameter, so this is the whole EXP sample
exp_scar <- scar_tbl[scar_tbl$block == "EXP", ]
cat(sprintf("\n  the same sample scar by scar (n = %d scars); the split the median hides:\n",
            nrow(exp_scar)))
exp_scar %>%
  group_by(subtype) %>%
  summarise(n_scar = n(),
            median = median(PRA),
            IQR = IQR(PRA),
            pct_parallel = 100 * mean(PRA < CONARD_PARALLEL),
            pct_inclined = 100 * mean(PRA >= CONARD_INCLINED),
            .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

# ---- figure -----------------------------------------------------------------
# (a) every scar as a density along PRA, one ridge per subtype, with the
#     individual scars drawn beneath it -- a bimodal ridge is a core carrying
#     both preparation and production removals.
# (b) the per-core parameter itself on the same axis.

p_a <- ggplot(exp_scar, aes(x = PRA, y = fct_rev(subtype))) +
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
  labs(x = expression(PRA ~ "per scar" ~ (degree)), y = NULL) +
  theme_spharm()

p_b <- ggplot(exp_tbl, aes(x = PRA, y = fct_rev(subtype))) +
  stat_summary(aes(colour = subtype), fun = median,
               fun.min = median, fun.max = median,
               geom = "errorbar", width = 0.45, linewidth = 0.6,
               orientation = "y") +
  geom_point(aes(colour = subtype), size = 2.1,
             position = position_jitter(height = 0.09, width = 0)) +

  geom_point(data = im,
             aes(x = PRA, y = fct_rev(subtype), shape = "Ideal model"),
             size = 2.3, stroke = 0.7, colour = "grey20",
             position = position_nudge(y = 0.30)) +
  scale_colour_subtype(guide = "none") +
  scale_shape_manual(values = c(`Ideal model` = 2), name = NULL) +
  scale_x_continuous(limits = c(0, 90), breaks = seq(0, 90, 15)) +
  scale_y_discrete(expand = expansion(add = c(0.25, 1.15))) +
  labs(x = expression(PRA ~ "per core" ~ (degree)), y = NULL) +
  theme_spharm() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(t = -4))

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(1.35, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig, "pra.png", "params", width = 9.2, height = 4.6)
