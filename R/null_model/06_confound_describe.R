# R/null_model/06_confound_describe.R
# -----------------------------------------------------------------------------
# TASK 1 -- is scar count confounded with core type, and if so how strongly in
# the parameters' own units?
#
# THE SDG PROBLEM, STATED UP FRONT. The brief asks for scar count by core type
# "per assemblage" and for the SDG core-type PERMANOVA (R2 = 0.168, p = 0.038)
# to be re-tested. SDG CARRIES NO CORE-TYPE LABEL ANYWHERE IN THIS PROJECT: the
# Archeaogical_model sheet of Scar_orientation_data.xlsx has no Typology column
# (the Ideal_model and Exp_model sheets do), SPHARM_direction.csv has the column
# but every SDG row is blank, and nothing under results/ carries one. The cited
# SDG result therefore cannot be reproduced here, let alone re-tested. The
# nearest grouping the IDs do supply is the excavation layer (L2/L3/L4), and
# PERMANOVA on that gives R2 = 0.037, p = 0.42 -- not the cited number, so it is
# not what was meant. What IS reported for SDG below is everything that needs no
# type label: the scar-count distribution, and the null displacement between the
# SDG and EXP scar counts.
#
# EXP is analysed in full. Its five types are the sample the framework
# PERMANOVA uses (n = 58, R2 = 0.5567).
#
# THE HEADLINE NUMBER. For each pair of types, the difference in null MEDIAN
# that the two types' median scar counts alone would produce, read off the
# saved null curves. Beside it, the observed median difference, and their ratio
# -- the share of the observed gap that scar count alone would generate on
# completely unorganised cores. A ratio near or above 1 means the contrast is
# not evidence about knapping.
#
# ALSO CHECKED (briefly, as asked): whether scar count and a scar-density index
# are the same confound wearing two hats.
#
# Input : results/params/*.csv, results/null_model/null_{quantiles,replicates}
#         data/raw/Scar_orientation_data.xlsx  (for the SDI proxy only)
# Output: results/null_model/confound_tables.csv   every table below, stacked
#         figures/null_model/fig_confound.png
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "confound_common.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

t0 <- proc.time()[["elapsed"]]
set.seed(CONF_SEED)

obs <- observed_long()
tables <- list()
add_table <- function(name, df) tables[[length(tables) + 1L]] <<-
  dplyr::bind_cols(tibble::tibble(table = name), tibble::as_tibble(df))

# ==============================================================================
# 1a. Scar count by core type
# ==============================================================================
# One row per specimen: the fabric scar count, which is the count SPI, Elong and
# Iso are read off and the one the sample tables report.

spec <- obs[obs$parameter == "SPI", c("ID", "block", "core_type", "n")]
exp_s <- spec[spec$block == "EXP" & !is.na(spec$core_type), ]
exp_s$core_type <- typology_factor(exp_s$core_type)
sdg_s <- spec[spec$block == "SDG", ]

n_by_type <- exp_s %>%
  group_by(core_type) %>%
  summarise(n_cores = dplyr::n(), median_n = stats::median(n),
            IQR_n = stats::IQR(n), min_n = min(n), max_n = max(n),
            .groups = "drop") %>%
  arrange(core_type)

sdg_row <- tibble::tibble(core_type = "SDG (no type label)",
                          n_cores = nrow(sdg_s), median_n = stats::median(sdg_s$n),
                          IQR_n = stats::IQR(sdg_s$n),
                          min_n = min(sdg_s$n), max_n = max(sdg_s$n))
add_table("scar_count_by_type",
          dplyr::bind_rows(mutate(n_by_type, core_type = as.character(core_type)),
                           sdg_row))

kw <- kw_eps2(exp_s$n, exp_s$core_type)
add_table("scar_count_kruskal",
          tibble::tibble(assemblage = "EXP", H = kw[["H"]], df = kw[["df"]],
                         p = kw[["p"]], epsilon2 = kw[["eps2"]],
                         n_cores = nrow(exp_s), k_types = nlevels(exp_s$core_type)))

.dunn_obj <- NULL
quiet(.dunn_obj <- FSA::dunnTest(n ~ core_type, data = exp_s, method = "holm"))
dunn <- .dunn_obj$res
names(dunn) <- c("pair", "Z", "p_unadj", "p_holm")
add_table("scar_count_dunn", dunn)

# ==============================================================================
# 1b. What the scar-count difference alone does to each parameter
# ==============================================================================
# For every pair of types and every parameter: the null median at type A's
# median scar count minus the null median at type B's, i.e. the gap two
# completely unorganised assemblages would show purely because one was worked
# more. `share_of_observed` is |null displacement| / |observed difference|.

PAIRS <- utils::combn(levels(exp_s$core_type), 2, simplify = FALSE)

med_n_of <- function(par, type) {
  d <- obs[obs$parameter == par & obs$block == "EXP" &
             !is.na(obs$core_type) & obs$core_type == type, ]
  if (!nrow(d)) return(c(n = NA_real_, v = NA_real_))
  c(n = stats::median(d$n), v = stats::median(d$value))
}

displ <- dplyr::bind_rows(lapply(PARAMS, function(par) {
  dplyr::bind_rows(lapply(PAIRS, function(pr) {
    a <- med_n_of(par, pr[1]); b <- med_n_of(par, pr[2])
    if (anyNA(c(a, b))) return(NULL)
    dn <- null_q(par, a[["n"]]) - null_q(par, b[["n"]])
    dv <- a[["v"]] - b[["v"]]
    tibble::tibble(parameter = par, pair = paste(pr[1], "-", pr[2]),
                   median_n_A = a[["n"]], median_n_B = b[["n"]],
                   null_median_A = null_q(par, a[["n"]]),
                   null_median_B = null_q(par, b[["n"]]),
                   null_displacement = dn,
                   observed_difference = dv,
                   share_of_observed = if (abs(dv) > 1e-9) abs(dn) / abs(dv)
                                       else NA_real_)
  }))
}))
add_table("null_displacement_by_pair", displ)

# the same thing between the two assemblages, which is where the null run left it
between <- tibble::tibble(
  parameter = PARAMS,
  median_n_EXP = stats::median(exp_s$n),
  median_n_SDG = stats::median(sdg_s$n),
  null_median_EXP = vapply(PARAMS, function(p) null_q(p, stats::median(exp_s$n)), 0),
  null_median_SDG = vapply(PARAMS, function(p) null_q(p, stats::median(sdg_s$n)), 0))
between$null_displacement <- between$null_median_SDG - between$null_median_EXP
add_table("null_displacement_EXP_vs_SDG", between)

# ==============================================================================
# 1c. Is scar count the same confound as reduction intensity?
# ==============================================================================
# There is no scar-density index in this project, so one is built as a PROXY and
# labelled as such: SDI = n_scar / A, where A is the area of the convex hull of
# the scar START POINTS projected into their own best-fit plane -- the flaking
# surface the scars were actually digitised on. It is a proxy, not the published
# SDI, and it shares its numerator with n by construction.
#
# That shared numerator is exactly why the interesting quantity is not
# cor(n, SDI) but cor(n, A): if the hull area barely varies, SDI is n in
# disguise and the two confounds are one. If A varies as much as n does, they
# are separable. Both correlations are reported.

hull_area <- function(S) {
  if (nrow(S) < 3) return(NA_real_)
  cen <- colMeans(S)
  P <- sweep(S, 2, cen)
  e <- svd(P)$v[, 1:2]                    # the start cloud's own best-fit plane
  xy <- P %*% e
  h <- grDevices::chull(xy)
  if (length(h) < 3) return(NA_real_)
  x <- xy[h, 1]; y <- xy[h, 2]
  abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
}

specs <- specimen_vectors(read_scar_orientation())
sdi <- dplyr::bind_rows(lapply(specs, function(sp) {
  tibble::tibble(ID = sp$ID, block = sp$block, n_scar = sp$n_kept,
                 hull_area = if (sp$n_kept >= 3) hull_area(sp$S) else NA_real_)
}))
sdi$SDI_proxy <- sdi$n_scar / sdi$hull_area

sdi_cor <- dplyr::bind_rows(lapply(c("EXP", "SDG"), function(b) {
  d <- sdi[sdi$block == b & is.finite(sdi$SDI_proxy), ]
  cs <- function(x, y) {
    ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman"))
    c(rho = as.numeric(ct$estimate), p = ct$p.value)
  }
  a <- cs(d$n_scar, d$SDI_proxy); b2 <- cs(d$n_scar, d$hull_area)
  tibble::tibble(assemblage = b, n_spec = nrow(d),
                 rho_n_vs_SDIproxy = a[["rho"]], p_n_vs_SDIproxy = a[["p"]],
                 rho_n_vs_hullarea = b2[["rho"]], p_n_vs_hullarea = b2[["p"]],
                 cv_hull_area = stats::sd(d$hull_area) / mean(d$hull_area),
                 cv_n = stats::sd(d$n_scar) / mean(d$n_scar))
}))
add_table("sdi_proxy_correlation", sdi_cor)

# ==============================================================================
# 2. Write and draw
# ==============================================================================

conf <- dplyr::bind_rows(tables)
readr::write_csv(conf, NULL_DIR("confound_tables.csv"))

# --- fig_confound.png ---------------------------------------------------------
# (a) scar count by core type, both assemblages on one axis
# (b) SPI against n with the null band behind it. SPI is the representative
#     parameter because it is the one the null run quantified the between-
#     assemblage displacement on, so the two figures are on the same footing.

box_dat <- dplyr::bind_rows(
  transmute(exp_s, grp = as.character(core_type), assemblage = "EXP", n),
  transmute(sdg_s, grp = "SDG", assemblage = "SDG", n))
GRP_ORDER <- c(TYPOLOGY_ORDER, "SDG")
box_dat$grp <- factor(box_dat$grp, levels = GRP_ORDER)
BOX_COLS <- c(TYPOLOGY_COLORS, SDG = "#9A9A9A")

p_a <- ggplot(box_dat, aes(grp, n)) +
  geom_boxplot(aes(fill = grp), width = 0.62, alpha = 0.30,
               outlier.shape = NA, colour = "grey30", linewidth = 0.4) +
  geom_jitter(aes(colour = grp), width = 0.13, height = 0, size = 1.7,
              alpha = 0.85) +
  scale_fill_manual(values = BOX_COLS, guide = "none") +
  scale_colour_manual(values = BOX_COLS, guide = "none") +
  facet_grid(~ assemblage, scales = "free_x", space = "free_x") +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = NULL, y = "scars per core, n") +
  theme_spharm(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

REP_PAR <- "SPI"
bnd <- readr::read_csv(NULL_DIR("null_quantiles.csv"), show_col_types = FALSE)
bnd <- bnd[bnd$null == "isotropic" & bnd$parameter == REP_PAR, ] %>% arrange(n)
o <- obs[obs$parameter == REP_PAR, ]
o$grp <- factor(ifelse(o$block == "SDG", "SDG", o$core_type), levels = GRP_ORDER)
o <- o[!is.na(o$grp) & o$block != "IM", ]
med <- o %>% group_by(grp) %>%
  summarise(n = stats::median(n), value = stats::median(value), .groups = "drop")

p_b <- ggplot() +
  geom_ribbon(data = bnd, aes(n, ymin = q025, ymax = q975),
              fill = "#4A6E8A", alpha = 0.16) +
  geom_ribbon(data = bnd, aes(n, ymin = q250, ymax = q750),
              fill = "#4A6E8A", alpha = 0.28) +
  geom_line(data = bnd, aes(n, q500), colour = "#2E4656", linewidth = 0.5) +
  geom_point(data = o, aes(n, value, colour = grp), size = 1.7, alpha = 0.85) +
  # the group medians, which is where the displacement in 1b is read
  geom_point(data = med, aes(n, value, fill = grp), shape = 23, size = 3.4,
             stroke = 0.6, colour = "grey15") +
  scale_colour_manual(values = BOX_COLS, name = NULL) +
  scale_fill_manual(values = BOX_COLS, guide = "none") +
  scale_x_log10(breaks = c(3, 5, 10, 20, 40), labels = c(3, 5, 10, 20, 40)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "scars per core, n",
       y = expression(SPI == group("|", bar(hat(bolditalic(v))), "|"))) +
  theme_spharm(base_size = 10) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.2)))

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "a")
quiet(save_figure(fig, "fig_confound.png", "null_model",
                  width = 11.5, height = 4.8))

cat(sprintf("  06 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
