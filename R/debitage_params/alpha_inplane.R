# R/debitage_params/alpha_inplane.R
# -----------------------------------------------------------------------------
# alpha_inplane -- how centripetal the removals are, measured IN the ring plane.
#
#   c         = mean(S)                                start-cloud centroid
#   r_hat_i   = (S_i - c) / |S_i - c|                   unit start radius
#   v_hat_i   = (E_i - S_i) / |E_i - S_i|               unit removal direction
#   Tp        = mean_i( r_hat_i r_hat_i^T ),  eig -> lam1 >= lam2 >= lam3
#   n_hat     = eigenvector of lam3                     the ring normal
#
#   v_par_i   = unit( v_hat_i - (v_hat_i . n_hat) n_hat )   in-plane direction
#   r_par_i   = unit( r_hat_i - (r_hat_i . n_hat) n_hat )   in-plane radius
#   alpha_i   = degrees( arccos( v_par_i . r_par_i ) )      0 .. 180
#   alpha_inplane = median_i( alpha_i )
#
#   180  fully centripetal (the removal aims at the centre of the ring)
#    90  fully chordal     (the removal runs along the edge)
#     0  centrifugal
#
# WHY THE PROJECTION. The earlier definition took the angle between the raw
# v_hat and r_hat. Decomposing v_hat along n_hat gives
#
#     cos(alpha_raw) = cos(theta) * cos(alpha_inplane)
#
# so a perfectly centripetal removal that also dives into the ring plane scores
# alpha_raw = 180 - theta, not 180. The ideal discoid models demonstrate it
# exactly: alpha_raw = 151.46 with theta_0 = 28.47, and the per-scar identity
# |alpha_raw - (180 - theta)| holds to 0.086 deg over all 16 scars. The raw
# angle therefore mixes two different things -- how centripetal the removal is
# and how steeply it comes in -- and the second of those is already the job of
# theta_0 (R/debitage_params/theta_0.R). Projecting into the plane first leaves
# alpha_inplane reporting centripetality and nothing else, and makes the two
# angles close to independent (Spearman with theta_0 over the 26 EXP peripheral
# cores: -0.599 before the projection, +0.325 after).
#
# Both vectors are projected, not just v_hat: on a perfect ring r_hat already
# lies in the plane, but on a real core it does not, and the residual is the
# irregularity of the start ring rather than anything about the removal.
#
# Archaeological question: were the removals aimed at the centre of the flaking
# surface? That is the defining gesture of centripetal (discoid and Levallois
# preferential) reduction.
#
# SAMPLE. Peripheral reduction only: off the peripheral cores the start-cloud
# centroid sits inside a platform, r_hat carries no craft meaning, and the angle
# is not interpretable. The other three core types are dropped BEFORE anything
# is computed. The sample is EXP Discoid + Levallois plus the ideal models of
# the same two classes as anchors. Within it the Levallois subtypes are kept
# apart, not merged -- the subtype is read from the specimen ID, because the
# Typology column folds Nubian into preferential.
#
# CONDITIONING. P_gird >= PGIRD_MIN is carried per specimen as `in_domain`.
# `theta_max` is reported as well: as a scar's theta approaches 90 deg its
# in-plane component vanishes and its projected direction becomes
# ill-conditioned. Scars with no in-plane component at all are counted in
# `n_undef` and excluded from the median rather than contributing noise.
#
# Ported from: the CEILING block of alpha_validity.py (now
#              archive/alpha_validity.py:277-286), whose `alpha_inplane` column
#              in archive/alpha_validity/anchor_ceiling.csv is the reference
#              this port is verified against. The unprojected form it replaces
#              came from ring_stats() in alpha_theta_map.py:83.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/alpha_inplane.csv          one row per specimen
#         results/params/alpha_inplane_per_scar.csv one row per scar
#         figures/params/alpha_inplane.png
#         figures/params/alpha_inplane_discoid_per_scar.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(forcats)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# per-scar in-plane alpha, plus the ring fit that supplies n_hat and the gate
alpha_of <- function(sp) {
  if (sp$n_good < 3) return(NULL)
  U <- sp$r_hat[sp$good, , drop = FALSE]          # r_hat, defined radii only
  V <- sp$v_hat[sp$good, , drop = FALSE]          # matching v_hat
  e <- eig_desc(orientation_tensor(U))
  n_hat <- e$vec[, 3]                             # eigenvector of the smallest lam

  Vp <- project_to_plane(V, n_hat)
  Up <- project_to_plane(U, n_hat)
  cosa  <- pmin(pmax(rowSums(Vp * Up), -1), 1)
  alpha <- acos(cosa) * 180 / pi

  theta <- asin(pmin(pmax(abs(as.vector(V %*% n_hat)), 0), 1)) * 180 / pi

  list(alpha = alpha, theta = theta, L = sp$L[sp$good],
       P_gird = 2 * (e$lam[2] - e$lam[3]),
       gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_)
}

fits <- lapply(specs, alpha_of)

all_tbl <- bind_rows(lapply(names(specs), function(sid) {
  sp <- specs[[sid]]; f <- fits[[sid]]
  tibble::tibble(
    ID = sid, block = sp$block, Typology = sp$Typology,
    n_scar = sp$n_scar, n_used = sp$n_good,
    alpha_inplane = if (is.null(f)) NA_real_ else median(f$alpha, na.rm = TRUE),
    alpha_IQR = if (is.null(f)) NA_real_ else IQR(f$alpha, na.rm = TRUE),
    n_undef = if (is.null(f)) NA_integer_ else sum(is.na(f$alpha)),
    theta_max = if (is.null(f)) NA_real_ else max(f$theta),
    P_gird = if (is.null(f)) NA_real_ else f$P_gird,
    gap = if (is.null(f)) NA_real_ else f$gap)
}))

# the peripheral sample -- everything else is dropped here, before any statistic
tbl <- filter_peripheral(all_tbl)
tbl$in_domain <- tbl$P_gird >= PGIRD_MIN

# one row per scar, for the same sample
scar_tbl <- bind_rows(lapply(seq_len(nrow(tbl)), function(i) {
  f <- fits[[tbl$ID[i]]]
  tibble::tibble(ID = tbl$ID[i], block = tbl$block[i],
                 cls = tbl$cls[i], subtype = tbl$subtype[i],
                 scar = seq_along(f$alpha), alpha_inplane = f$alpha,
                 theta = f$theta, L = f$L,
                 in_domain = tbl$in_domain[i])
}))

cat("=== alpha_inplane -- centripetality measured in the ring plane, degrees ===\n")
cat(sprintf("  peripheral sample only: %d specimens (EXP %d, ideal models %d), %d scars\n",
            nrow(tbl), sum(tbl$block == "EXP"), sum(tbl$block == "IM"),
            nrow(scar_tbl)))
cat(sprintf("  %d of the %d specimens in the file are not peripheral and were dropped\n",
            nrow(all_tbl) - nrow(tbl), nrow(all_tbl)))
cat(sprintf("  in domain (P_gird >= %.1f): %d of %d\n",
            PGIRD_MIN, sum(tbl$in_domain, na.rm = TRUE), nrow(tbl)))
cat(sprintf("  scars with no in-plane component: %d of %d; steepest removal in the sample: theta = %.1f deg\n",
            sum(tbl$n_undef, na.rm = TRUE), nrow(scar_tbl), max(tbl$theta_max, na.rm = TRUE)))

save_result(tbl, "alpha_inplane.csv", "params")
save_result(scar_tbl, "alpha_inplane_per_scar.csv", "params")

im <- tbl[tbl$block == "IM", ]
cat("\n  ideal-model anchors (these should sit at 180 -- they are centripetal by construction):\n")
print(as.data.frame(im[order(im$cls, im$ID),
                       c("ID", "cls", "subtype", "n_used", "alpha_inplane", "P_gird")]),
      row.names = FALSE, digits = 5)

exp_tbl <- tbl[tbl$block == "EXP", ]

cat(sprintf("\n  EXP by subtype (n = %d), Levallois unmerged:\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(subtype) %>%
  summarise(n = n(),
            median = median(alpha_inplane, na.rm = TRUE),
            IQR = IQR(alpha_inplane, na.rm = TRUE),
            n_in_domain = sum(in_domain, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 5)

cat("\n  two-class contrast, Levallois pooled, ungated:\n")
exp_tbl %>%
  group_by(cls) %>%
  summarise(n = n(),
            median = median(alpha_inplane, na.rm = TRUE),
            IQR = IQR(alpha_inplane, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 5)

mw <- wilcox.test(alpha_inplane ~ cls, data = exp_tbl)
cat(sprintf("  Discoid vs Levallois, Mann-Whitney: W = %.0f, p = %.4g\n",
            mw$statistic, mw$p.value))

# ---- figure 1: the peripheral sample ----------------------------------------
# n is 2 for three of the Levallois subtypes, so the subtype panel shows every
# specimen with a median bar rather than a box.

p_a <- ggplot(exp_tbl, aes(subtype, alpha_inplane)) +
  stat_summary(aes(colour = subtype), fun = median,
               fun.min = median, fun.max = median,
               geom = "errorbar", width = 0.5, linewidth = 0.6) +
  geom_jitter(aes(colour = subtype, shape = in_domain),
              width = 0.11, height = 0, size = 2.1, stroke = 0.7) +
  geom_point(data = im, aes(subtype, alpha_inplane, shape = "Ideal model"),
             size = 2.3, stroke = 0.7, colour = "grey20",
             position = position_nudge(x = 0.30)) +
  scale_colour_subtype(guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1, `Ideal model` = 2),
                     breaks = c("FALSE", "Ideal model"),
                     labels = c(`FALSE` = expression(P[gird] < 0.5),
                                `Ideal model` = "Ideal model"),
                     name = NULL) +
  scale_x_discrete(labels = function(x) sub("^Levallois ", "L. ", x)) +
  labs(x = NULL, y = expression(alpha[inplane] ~ (degree))) +
  theme_spharm() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom", legend.margin = margin(t = -4))

p_b <- ggplot(exp_tbl, aes(cls, alpha_inplane)) +
  geom_boxplot(aes(fill = cls), width = 0.55, alpha = 0.30,
               outlier.shape = NA, colour = "grey30", linewidth = 0.4) +
  geom_jitter(aes(colour = cls), width = 0.11, height = 0, size = 2.1) +
  scale_fill_manual(values = CLASS_COLORS, guide = "none") +
  scale_colour_manual(values = CLASS_COLORS, guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_spharm()

rng <- range(c(exp_tbl$alpha_inplane, im$alpha_inplane), na.rm = TRUE)
rng <- c(floor(rng[1] / 5) * 5, min(180, ceiling(rng[2] / 5) * 5))
p_a <- p_a + scale_y_continuous(limits = rng)
p_b <- p_b + scale_y_continuous(limits = rng)

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(2, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig, "alpha_inplane.png", "params", width = 9, height = 4.5)

# ---- figure 2: the EXP discoid cores, scar by scar --------------------------
# Discoid reduction is held to alternate the direction of successive removals in
# order to keep the flaking surface convex, which should leave BOTH centripetal
# and chordal removals on the same core. A per-core median cannot show that, so
# here the unit is the individual scar, the sample is the five EXP Discoid cores
# only, and colour identifies the specimen (a colour-blind-safe set, not the
# typology palette -- nothing in this figure encodes type).
#
# (a) every scar, one row per core, with the core's alpha_inplane as the bar --
#     the bar IS the median of the points beside it.
# (b) the same scars as an empirical CDF per core: a single steep rise is one
#     population of removals, a step or a long shallow tail is two.

disc <- scar_tbl[scar_tbl$block == "EXP" & scar_tbl$cls == "Discoid", ]
disc <- disc[!is.na(disc$alpha_inplane), ]
disc$specimen <- factor(sub("_.*$", "", disc$ID))

cat(sprintf("\n=== EXP Discoid, scar by scar (%d scars over %d cores) ===\n",
            nrow(disc), dplyr::n_distinct(disc$ID)))
disc %>%
  group_by(specimen) %>%
  # note: do not name any output column `alpha_inplane` here -- summarise()
  # evaluates sequentially and later expressions would read the new scalar
  # instead of the column
  summarise(n_scar = n(),
            min = min(alpha_inplane),
            max = max(alpha_inplane),
            median = median(alpha_inplane),
            alpha_IQR = IQR(alpha_inplane),
            theta_max = max(theta), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)
cat(sprintf("  pooled: n = %d, median = %.1f, IQR = %.1f, range %.1f - %.1f\n",
            nrow(disc), median(disc$alpha_inplane), IQR(disc$alpha_inplane),
            min(disc$alpha_inplane), max(disc$alpha_inplane)))

ALPHA_CHORDAL <- 90     # alpha = 90 is a removal driven along the edge
disc_lim <- c(floor(min(disc$alpha_inplane) / 15) * 15, 180)
show_chordal <- disc_lim[1] <= ALPHA_CHORDAL

p_scar <- ggplot(disc, aes(alpha_inplane, fct_rev(specimen))) +
  stat_summary(aes(colour = specimen), fun = median,
               fun.min = median, fun.max = median,
               geom = "errorbar", width = 0.55, linewidth = 0.7,
               orientation = "y") +
  geom_point(aes(colour = specimen), size = 1.9, alpha = 0.85,
             position = position_jitter(height = 0.13, width = 0)) +
  scale_colour_specimen(disc$specimen, guide = "none") +
  scale_x_continuous(limits = disc_lim, breaks = seq(90, 180, 15)) +
  labs(x = expression(alpha[inplane] ~ "per scar" ~ (degree)), y = NULL) +
  theme_spharm()

p_ecdf <- ggplot(disc, aes(alpha_inplane, colour = specimen)) +
  stat_ecdf(geom = "step", linewidth = 0.7) +
  scale_colour_specimen(disc$specimen, name = NULL) +
  scale_x_continuous(limits = disc_lim, breaks = seq(90, 180, 15)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = expression(alpha[inplane] ~ "per scar" ~ (degree)),
       y = "cumulative share of scars") +
  theme_spharm()

if (show_chordal) {
  p_scar  <- p_scar  + geom_vline(xintercept = ALPHA_CHORDAL, linetype = "dashed",
                                  colour = COL_GATE, linewidth = 0.4)
  p_ecdf  <- p_ecdf  + geom_vline(xintercept = ALPHA_CHORDAL, linetype = "dashed",
                                  colour = COL_GATE, linewidth = 0.4)
}

fig_disc <- p_scar + p_ecdf +
  patchwork::plot_layout(widths = c(1, 1.05), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")
save_figure(fig_disc, "alpha_inplane_discoid_per_scar.png", "params",
            width = 9, height = 4.4)
