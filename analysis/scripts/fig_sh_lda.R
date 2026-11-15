# fig_sh_lda.R -- linear discriminant analysis (LDA) of the five core types of
# the 58 EXP cores, from the 22 SP-SPHARM features (dir_1..dir_6, start_2..start_6,
# same_1..same_6, diff_2..diff_6; R/pair_mean.R): directions, starts and their
# cross spectrum. Each axis is oriented so that the feature most correlated with
# it correlates positively.
#
#   One row of two panels: a, LD1 against LD2;  b, LD3 against LD4.
#   MASS::lda with priors equal to the type proportions; five types give four
#   discriminant axes. The scores are in units of the pooled within-type spread,
#   so all four axes have the same unit. Each panel takes a compact range from
#   its own cores and ellipses (PAD beyond them, share of the range), and one LD
#   unit has the same length in mm on all four axes, so distances can be compared
#   within and between the panels. The two panels have the same y span (the larger
#   of the two, each centred on its own data) and therefore the same height; the
#   x span follows from each panel's own range, and the figure is FIG_W wide.
#   One dot per core coloured by core type (PAL_TYPE), the 50% ellipse of each
#   type (normal theory, as stat_ellipse(type = "norm", level = 0.5): the region
#   expected to hold half of the type's cores; no outline), the type mean as a
#   larger open circle; dashed lines at 0. Axis titles carry each axis's share of
#   the between-type separation (squared singular values). The axes are fitted to
#   separate the types, so the plot looks more separated than new cores would be:
#   resubstitution and leave-one-out accuracy are written to a table.
#   Check: the ellipses equal those of ggplot2::stat_ellipse.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: figures/fig_sh_lda.png (600 dpi);
#         results/fig_sh_lda/fig_sh_lda_values.csv (the core scores drawn),
#         fig_sh_lda_ellipses.csv (the ellipses drawn),
#         fig_sh_lda_axes.csv (singular value, share of the separation and type
#         R^2 of each axis), fig_sh_lda_loadings.csv (the correlation of every
#         feature with each axis), fig_sh_lda_accuracy.csv (resubstitution and
#         leave-one-out accuracy)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "fig_sh_lda"
K_AXES <- 4L
PLANES <- list(c(1L, 2L), c(3L, 4L))
ELL_LEVEL <- 0.5          # share of a type's cores inside its ellipse
ELL_SEG   <- 100L         # segments of an ellipse

# ---- style (as fig_shuidonggou.R) --------------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels
FS_TITLE  <- 7.5          # axis titles
FS_LEG    <- 6.5          # legend
FS_LETTER <- 10
FRAME_COL <- "grey30"
ZERO_COL  <- "grey70"     # dashed lines at 0
ELL_ALPHA <- 0.10         # fill of the ellipses (no outline)
# line widths, pt
LW_FRAME <- 0.5; LW_ZERO <- 0.4
# points: outer diameter, mm; outline, pt
PT_CORE <- 1.6; A_CORE <- 0.85; ST_CORE <- 0.3
PT_KEY  <- 2.0            # the type dots in the legend
PT_MEAN <- 2.8; ST_MEAN <- 0.9
PAD <- 0.04               # room beyond the cores and ellipses, share of the panel's range
# the legend writes Discoidal; the data and TYPOLOGY_ORDER keep "Discoid"
TYPE_LAB <- stats::setNames(sub("^Discoid$", "Discoidal", TYPOLOGY_ORDER), TYPOLOGY_ORDER)

# ---- geometry, mm ---------------------------------------------------------------
FIG_W <- 190              # fixed; the height follows from the equal-unit panels
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter
PANEL_GAP <- 6            # right margin of the left panel, before the axis of the right one

# ---- helpers (shared definitions in R/palette.R) ------------------------------
size21_pt <- function(d, s) size21(d, stroke_of(s))

theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME) +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.text = element_text(size = FS_LEG), legend.title = element_blank(),
        legend.key = element_blank(), legend.key.size = unit(3, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"), legend.spacing.x = unit(4, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(1, 0, 0, 0, unit = "mm"))

# the normal-theory ellipse of the points (x, y) holding a share `level` of
# them: the computation of ggplot2::stat_ellipse(type = "norm")
ellipse_of <- function(x, y, level = ELL_LEVEL, segments = ELL_SEG) {
  v <- stats::cov.wt(cbind(x, y))
  radius <- sqrt(2 * stats::qf(level, 2, length(x) - 1))
  ang <- (0:segments) * 2 * pi / segments
  E <- t(v$center + radius * t(cbind(cos(ang), sin(ang)) %*% chol(v$cov)))
  data.frame(x = E[, 1], y = E[, 2])
}

# LDA scores, shares of the separation, feature correlations and accuracy;
# flip = TRUE orients each axis so that its most correlated feature correlates
# positively
lda_view <- function(X, grouping, flip) {
  fit <- MASS::lda(X, grouping = grouping)
  S <- stats::predict(fit, X)$x
  stopifnot(ncol(S) == K_AXES)
  R <- stats::cor(X, S)
  if (flip) {
    S <- sweep(S, 2, sign(R[cbind(apply(abs(R), 2, which.max), seq_len(K_AXES))]), "*")
    R <- stats::cor(X, S)
  }
  list(S = S, svd = fit$svd, pct = 100 * fit$svd^2 / sum(fit$svd^2), R = R,
       resub = as.character(stats::predict(fit, X)$class),
       loo = as.character(MASS::lda(X, grouping = grouping, CV = TRUE)$class))
}

# ---- the 58 EXP cores and the 22 SP-SPHARM features ----------------------------------------
specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)),
          identical(names(PAL_TYPE), TYPOLOGY_ORDER))
typ <- factor(as.character(meta$Typology), levels = TYPOLOGY_ORDER)

X_pm <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
                 numeric(length(PM_FEATURES))))
stopifnot(!anyNA(X_pm))

SETS <- list(
  pm = list(label = sprintf("SP-SPHARM: directions, starts and cross spectrum (%d features)",
                    length(PM_FEATURES)), letters = c("a", "b"),
            view = lda_view(X_pm, typ, flip = TRUE)))

# ---- tables ----------------------------------------------------------------------------
n_of <- unname(vapply(ids, function(i) specs[[i]]$n_kept, 1L))
vals <- do.call(rbind, lapply(names(SETS), function(s) {
  v <- SETS[[s]]$view
  data.frame(set = s, ID = ids, type = as.character(typ), n = n_of, v$S, class_resub = v$resub,
             class_loo = v$loo, row.names = NULL)
}))
axes <- do.call(rbind, lapply(names(SETS), function(s) {
  v <- SETS[[s]]$view
  data.frame(set = s, axis = colnames(v$S), singular_value = v$svd, pct_separation = v$pct,
             type_R2 = vapply(seq_len(K_AXES), function(k) summary(stats::lm(v$S[, k] ~ typ))$r.squared, 1))
}))
loadings <- do.call(rbind, lapply(names(SETS), function(s) {
  R <- SETS[[s]]$view$R
  data.frame(set = s, axis = rep(colnames(R), each = nrow(R)), feature = rep(rownames(R), ncol(R)),
             correlation = as.vector(R))
}))
acc <- do.call(rbind, lapply(names(SETS), function(s) {
  v <- SETS[[s]]$view
  data.frame(set = s, type = c(TYPOLOGY_ORDER, "all"), cores = c(as.integer(table(typ)), length(typ)),
             resubstitution = c(tapply(v$resub == typ, typ, mean), mean(v$resub == typ)),
             leave_one_out = c(tapply(v$loo == typ, typ, mean), mean(v$loo == typ)))
}))

# ---- ellipses ------------------------------------------------------------------------
ell <- do.call(rbind, lapply(names(SETS), function(s) do.call(rbind, lapply(1:2, function(k) {
  S <- SETS[[s]]$view$S; kx <- PLANES[[k]][1]; ky <- PLANES[[k]][2]
  do.call(rbind, lapply(TYPOLOGY_ORDER, function(ty) {
    e <- ellipse_of(S[typ == ty, kx], S[typ == ty, ky])
    data.frame(set = s, panel = SETS[[s]]$letters[k], x_axis = colnames(S)[kx], y_axis = colnames(S)[ky],
               type = ty, point = seq_len(nrow(e)), x = e$x, y = e$y)
  }))
}))))
# check against ggplot2::stat_ellipse
for (s in names(SETS)) for (k in 1:2) {
  S <- SETS[[s]]$view$S; kx <- PLANES[[k]][1]; ky <- PLANES[[k]][2]
  ref <- ggplot2::layer_data(ggplot(data.frame(x = S[, kx], y = S[, ky], type = typ),
                                    aes(x, y, group = type)) +
                               stat_ellipse(type = "norm", level = ELL_LEVEL, segments = ELL_SEG))
  mine <- ell[ell$set == s & ell$panel == SETS[[s]]$letters[k], ]
  stopifnot(nrow(ref) == nrow(mine), all(ref$group == match(mine$type, TYPOLOGY_ORDER)),
            max(abs(ref$x - mine$x), abs(ref$y - mine$y)) < 1e-9)
}

save_result(vals, "fig_sh_lda_values.csv", OUT)
save_result(ell, "fig_sh_lda_ellipses.csv", OUT)
save_result(axes, "fig_sh_lda_axes.csv", OUT)
save_result(loadings, "fig_sh_lda_loadings.csv", OUT)
save_result(acc, "fig_sh_lda_accuracy.csv", OUT)

# ---- a compact range for each panel, the same unit length on all axes ----------------------
# range of the cores and ellipses on LD axis k (in the panel that shows it)
axis_range <- function(s, k) {
  p <- which(vapply(PLANES, function(pl) k %in% pl, TRUE))
  e <- ell[ell$set == s & ell$panel == SETS[[s]]$letters[p], if (k == PLANES[[p]][1]) "x" else "y"]
  range(SETS[[s]]$view$S[, k], e)
}
EXT <- lapply(seq_len(K_AXES), axis_range, s = "pm")        # LD1..LD4
SPAN <- vapply(EXT, function(r) diff(r) * (1 + 2 * PAD), 1) # padded span of each axis, LD units
# both panels get the larger y span, so they are equally high; x spans stay their own
SPAN_Y <- max(SPAN[c(2, 4)])
SPAN_X <- SPAN[c(1, 3)]
LIM_SPAN <- c(SPAN_X[1], SPAN_Y, SPAN_X[2], SPAN_Y)         # span drawn on LD1..LD4
LIMS <- Map(function(r, w) mean(r) + c(-1, 1) * w / 2, EXT, LIM_SPAN)

# ---- panels ----------------------------------------------------------------------------
KEY_TYPE <- guide_legend(order = 1, nrow = 1, override.aes = list(
  shape = 21, alpha = 1, size = size21_pt(PT_KEY, ST_CORE), stroke = stroke_of(ST_CORE)))
KEY_MEAN <- guide_legend(order = 2, override.aes = list(
  shape = 21, fill = "white", colour = COL_DARK, alpha = 1,
  size = size21_pt(PT_MEAN, ST_MEAN), stroke = stroke_of(ST_MEAN)))

plot_plane <- function(s, k) {
  v <- SETS[[s]]$view
  kx <- PLANES[[k]][1]; ky <- PLANES[[k]][2]
  d <- data.frame(type = typ, x = v$S[, kx], y = v$S[, ky])
  e <- ell[ell$set == s & ell$panel == SETS[[s]]$letters[k], ]
  e$type <- factor(e$type, levels = TYPOLOGY_ORDER)
  cen <- stats::aggregate(cbind(x, y) ~ type, d, mean)
  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO), linetype = "dashed") +
    geom_vline(xintercept = 0, colour = ZERO_COL, linewidth = pt(LW_ZERO), linetype = "dashed") +
    geom_polygon(data = e, aes(group = type, fill = type), alpha = ELL_ALPHA, colour = NA, show.legend = FALSE) +
    geom_point(aes(fill = type, colour = type), shape = 21, size = size21_pt(PT_CORE, ST_CORE),
               stroke = stroke_of(ST_CORE), alpha = A_CORE) +
    geom_point(data = cen, aes(colour = type), shape = 21, fill = "white",
               size = size21_pt(PT_MEAN, ST_MEAN), stroke = stroke_of(ST_MEAN), show.legend = FALSE) +
    # the key of the type means: a layer without data, drawn only in the legend
    geom_point(data = data.frame(x = NA_real_, y = NA_real_, k = "Type mean"), aes(x, y, alpha = k),
               na.rm = TRUE) +
    scale_fill_manual(values = PAL_TYPE, labels = TYPE_LAB, drop = FALSE) +
    scale_colour_manual(values = PAL_TYPE, labels = TYPE_LAB, drop = FALSE) +
    scale_alpha_manual(values = 1) +
    guides(fill = KEY_TYPE, colour = guide_legend(order = 1, nrow = 1), alpha = KEY_MEAN) +
    scale_x_continuous(limits = LIMS[[kx]], breaks = scales::breaks_pretty(n = 5), labels = num_lab,
                       expand = expansion(0)) +
    scale_y_continuous(limits = LIMS[[ky]], breaks = scales::breaks_pretty(n = 5), labels = num_lab,
                       expand = expansion(0)) +
    labs(x = sprintf("LD%d (%.1f%%)", kx, v$pct[kx]), y = sprintf("LD%d (%.1f%%)", ky, v$pct[ky])) +
    theme_fig +
    theme(plot.margin = margin(1, if (k == 1) PANEL_GAP else 1.5, 1, 1, unit = "mm"))
}

# ---- assemble ------------------------------------------------------------------
cells <- list(row_letter("a"), row_letter("b"), plot_plane("pm", 1), plot_plane("pm", 2))
design <- c(area(1, 1), area(1, 2), area(2, 1), area(2, 2))
# one row of two panels, U mm per LD unit in x and y: panel k is U * SPAN_X[k] wide and
# U * SPAN_Y high
build <- function(U) wrap_plots(cells, design = design, widths = unit(U * SPAN_X, "mm"),
                                heights = unit(c(TITLE_H, U * SPAN_Y), "mm"), guides = "collect") &
  theme(legend.position = "bottom")
# the U that fills FIG_W: everything but the panels has a fixed size
U0 <- 4
d0 <- fig_size(build(U0), FIG_W)
U <- (FIG_W - (d0[["w"]] - U0 * sum(SPAN_X))) / sum(SPAN_X)
fig <- build(U)
d1 <- fig_size(fig, FIG_W)
stopifnot(abs(d1[["w"]] - FIG_W) < 0.01)
FIG_H <- d1[["h"]]

for (s in names(SETS)) {
  v <- SETS[[s]]$view
  cat(sprintf("\nLDA, %s (58 EXP cores, five types)\n", SETS[[s]]$label))
  print(data.frame(axis = colnames(v$S), pct = round(v$pct, 1),
                   type_R2 = round(axes$type_R2[axes$set == s], 2),
                   strongest = vapply(seq_len(K_AXES), function(k) {
                     o <- order(-abs(v$R[, k]))[1:3]
                     paste(sprintf("%s %+.2f", rownames(v$R)[o], v$R[o, k]), collapse = ", ")
                   }, "")), row.names = FALSE)
  a <- acc[acc$set == s, -1]
  print(transform(a, resubstitution = round(resubstitution, 2), leave_one_out = round(leave_one_out, 2)),
        row.names = FALSE)
}
cat(sprintf("Axis ranges drawn (LD units): %s\n",
            paste(sprintf("LD%d [%.2f, %.2f]", seq_len(K_AXES), vapply(LIMS, `[`, 1, 1), vapply(LIMS, `[`, 1, 2)),
                  collapse = "; ")))
cat(sprintf("%.3f mm per LD unit; panels %.1f x %.1f mm (a) and %.1f x %.1f mm (b); figure %.0f x %.1f mm\n",
            U, U * SPAN_X[1], U * SPAN_Y, U * SPAN_X[2], U * SPAN_Y, FIG_W, FIG_H))

save_figure(fig, "fig_sh_lda.png", width = FIG_W, height = FIG_H, units = "mm")
