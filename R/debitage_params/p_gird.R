# R/debitage_params/p_gird.R
# -----------------------------------------------------------------------------
# P_gird -- girdle (ring) strength of the flaking start points.
#
#   c       = mean_i(S_i)                        start-cloud centroid
#   r_hat_i = (S_i - c) / |S_i - c|              unit start radius
#   Tp      = mean_i( r_hat_i r_hat_i^T )        start orientation tensor
#   eig(Tp) = lam1 >= lam2 >= lam3,  sum = 1
#   P_gird  = 2 * (lam2 - lam3)                  0 .. 1
#
# P_gird is the girdle term of Vollmer's closed triple (P_clus, P_gird, P_rand).
# It is 1 when the start points lie on a great circle, and falls towards 0 both
# for a single tight cluster (one platform) and for a random cloud. Being an
# eigenvalue contrast of a tensor it is invariant under any SO(3) rotation, so
# it cannot be contaminated by an ill-conditioned reference axis.
#
# Archaeological question: was the core struck from all around its periphery
# (a ring of start points -- discoid and Levallois reduction) or from one or
# two platforms? It is also the gate that decides where alpha_inplane and theta_0
# are defined at all: PGIRD_MIN = 0.5.
#
# Ported from: vollmer_pgird() in psi_pd_test.py:84 and start_stats() in
#              param_matrix.py:103 (identical definitions). An R form of the
#              same eigen-contrast already existed as pgr_from_starts() in the
#              former bispectrum_plus_startpoint.R, which computes the full
#              Vollmer triple on align_svd-aligned starts; because the triple is
#              rotation-invariant the two agree.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/p_gird.csv, figures/params/p_gird.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

pgird_of <- function(sp) {
  na <- c(lam1 = NA_real_, lam2 = NA_real_, lam3 = NA_real_,
          P_gird = NA_real_, gap = NA_real_)
  if (sp$n_good < 3) return(na)
  U <- sp$r_hat[sp$good, , drop = FALSE]
  e <- eig_desc(orientation_tensor(U))
  c(lam1 = e$lam[1], lam2 = e$lam[2], lam3 = e$lam[3],
    P_gird = 2 * (e$lam[2] - e$lam[3]),
    gap = if (e$lam[2] > 1e-12) e$lam[3] / e$lam[2] else NA_real_)
}

tbl <- bind_rows(lapply(specs, function(sp) {
  v <- pgird_of(sp)
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_good,
                 lam1 = v[["lam1"]], lam2 = v[["lam2"]], lam3 = v[["lam3"]],
                 P_gird = v[["P_gird"]], gap = v[["gap"]],
                 ring = v[["P_gird"]] >= PGIRD_MIN)
}))

cat("=== P_gird -- start-point girdle strength 2*(lam2 - lam3) ===\n")
cat(sprintf("  %d specimens; %d scars read, %d without a usable radius\n",
            nrow(tbl), sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))

save_result(tbl, "p_gird.csv", "params")

im <- tbl[tbl$block == "IM", ]
cat(sprintf("\n  ideal-model range: %.4f (%s) .. %.4f (%s)\n",
            min(im$P_gird, na.rm = TRUE),
            im$ID[which.min(im$P_gird)],
            max(im$P_gird, na.rm = TRUE),
            im$ID[which.max(im$P_gird)]))

exp_tbl <- filter_exp(tbl)
exp_tbl$group <- group_factor(reduction_group(exp_tbl$Typology))

cat("\n  EXP by core type (median [IQR]):\n")
exp_tbl %>%
  group_by(group, Typology) %>%
  summarise(n = n(),
            median = median(P_gird),
            IQR = IQR(P_gird),
            n_above_gate = sum(ring, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

cat("\n  the two reduction strategies pooled:\n")
exp_tbl %>%
  group_by(group) %>%
  summarise(n = n(),
            median = median(P_gird),
            IQR = IQR(P_gird),
            n_above_gate = sum(ring, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

mw <- wilcox.test(P_gird ~ group, data = exp_tbl)
cat(sprintf("  Peripheral vs Polarity, Mann-Whitney: W = %.0f, p = %.4g\n",
            mw$statistic, mw$p.value))

kw <- kruskal.test(P_gird ~ Typology, data = exp_tbl)
cat(sprintf("\n  Kruskal-Wallis P_gird ~ Typology (all five types): chi2 = %.4f, df = %d, p = %.4g\n",
            kw$statistic, kw$parameter, kw$p.value))

# ---- figure -----------------------------------------------------------------
# The point of P_gird is the peripheral / platform-driven contrast, so the
# figure is built around it: the five types split into the two strategies, and
# the two strategies pooled with the ideal models on the same axis.

im_tbl <- tbl[tbl$block == "IM" & !is.na(tbl$P_gird), ]
im_tbl$group <- group_factor(ifelse(
  !is.na(peripheral_class(im_tbl$Typology)), "Peripheral",
  ifelse(grepl("biface", tolower(im_tbl$Typology)), NA_character_, "Polarity")))
im_tbl <- im_tbl[!is.na(im_tbl$group), ]

p_a <- ggplot(exp_tbl, aes(Typology, P_gird)) +
  geom_hline(yintercept = PGIRD_MIN, linetype = "dashed",
             colour = COL_GATE, linewidth = 0.4) +
  geom_boxplot(aes(fill = Typology), width = 0.6, alpha = 0.30,
               outlier.shape = NA, colour = "grey30", linewidth = 0.4) +
  geom_jitter(aes(colour = Typology), width = 0.12, height = 0, size = 1.7) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_fill_typology(guide = "none") +
  scale_colour_typology(guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = expression(P[gird] == 2 * (lambda[2] - lambda[3]))) +
  theme_spharm() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

p_b <- ggplot(exp_tbl, aes(group, P_gird)) +
  geom_hline(yintercept = PGIRD_MIN, linetype = "dashed",
             colour = COL_GATE, linewidth = 0.4) +
  geom_violin(aes(fill = group), alpha = 0.22, colour = NA, width = 0.85) +
  geom_boxplot(width = 0.16, outlier.shape = NA,
               colour = "grey25", linewidth = 0.4, fill = "white") +
  geom_jitter(aes(colour = group), width = 0.09, height = 0, size = 1.7) +
  geom_point(data = im_tbl, aes(group, P_gird, shape = "Ideal model"),
             size = 2.3, stroke = 0.7, colour = "grey20",
             position = position_nudge(x = 0.30)) +
  scale_fill_manual(values = GROUP_COLORS, guide = "none") +
  scale_colour_manual(values = GROUP_COLORS, guide = "none") +
  scale_shape_manual(values = c(`Ideal model` = 2), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.62, 0.78))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = NULL) +
  theme_spharm() +
  theme(legend.position = "bottom",
        legend.margin = margin(t = -4))

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(1.7, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig, "p_gird.png", "params", width = 9, height = 4.3)
