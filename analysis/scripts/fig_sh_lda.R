# fig_sh_lda.R -- linear discriminant analysis (LDA) of the five core types of
# the 58 EXP cores, in two representations of the scar pattern:
#
#   a, b  the SP-SPHARM features (22: dir_1..dir_6, start_2..start_6,
#         same_1..same_6, diff_2..diff_6; R/pair_mean.R): directions, starts and
#         their cross spectrum. Each axis is oriented so that the feature most
#         correlated with it correlates positively.
#   c, d  the published form (Xiao et al., 2026, Fig. 7c): the production
#         power spectrum of the directions, P_1..P_6 of SPHARM_direction.csv,
#         as isometric log-ratios -- columns without variance dropped, zeros
#         replaced multiplicatively, compositions::ilr() -- with the grouping
#         factor of the published script (levels in alphabetical order) and
#         the axis signs MASS gives, so c reads as the published panel.
#   a, c  LD1 against LD2;  b, d  LD3 against LD4.
#   MASS::lda with priors equal to the type proportions; five types give four
#   discriminant axes. The scores are in units of the pooled within-type
#   spread. All eight axes span the same range, so the four panels are square
#   and share one scale. One dot per core coloured by core type (PAL_TYPE), the
#   50% ellipse of each type (normal theory, as stat_ellipse(type = "norm",
#   level = 0.5): the region expected to hold half of the type's cores; no
#   outline), the type mean as a larger open circle; dashed lines at 0. Axis
#   titles carry each axis's share of the between-type separation (squared
#   singular values). The axes are fitted to separate the types, so the plot
#   looks more separated than new cores would be: resubstitution and
#   leave-one-out accuracy are written beside it.
#   Checks: the ellipses equal those of ggplot2::stat_ellipse; the LD1 and LD2
#   shares of c, d equal the published 66.5% and 23.8%.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/SPHARM_direction.csv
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
LD_PUBLISHED <- c(66.5, 23.8)   # Xiao et al. (2026), Fig. 7c: shares of LD1 and LD2, %

# ---- style (as fig_shuidonggou.R) --------------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels
FS_TITLE  <- 7.5          # axis titles, row titles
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
PAD <- 0.04               # room beyond the cores and ellipses, share of the common range

# ---- geometry, mm ---------------------------------------------------------------
FIG_W <- 190              # the height follows from the square panels
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter
TITLE_DX <- 5             # panel letter to the row title
PANEL_GAP <- 6            # right margin of the left panels, before the axis of the right ones

# ---- helpers (as fig_shuidonggou.R) ---------------------------------------------------
pt <- function(x) x / 0.75 / ggplot2::.pt         # line width in pt -> linewidth
mm <- function(x) unit(x, "mm")
stroke_of <- function(x) x / 0.75 / (ggplot2::.stroke / 2)   # outline in pt -> stroke
size21 <- function(d, s)                          # shape 21: outer diameter d mm, outline s pt
  ((d * ggplot2::.pt - 0.75 * stroke_of(s) * ggplot2::.stroke / 2) / 0.75 -
     stroke_of(s) * ggplot2::.stroke / 2) / ggplot2::.pt
num_lab <- function(x) {                          # 0.5 not 0.50; true minus sign
  s <- format(x, trim = TRUE, drop0trailing = TRUE)
  s <- sub("^-", "\u2212", s)
  s[is.na(x)] <- NA
  s
}

theme_fig <- theme_bw(base_size = FS_TITLE, base_family = FONT) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, colour = FRAME_COL, linewidth = pt(LW_FRAME)),
        axis.ticks = element_line(colour = FRAME_COL, linewidth = pt(LW_FRAME)),
        axis.ticks.length = unit(1, "mm"),
        axis.text = element_text(size = FS_TICK, colour = "black"),
        axis.title = element_text(size = FS_TITLE),
        plot.margin = margin(1, 1.5, 1, 1, unit = "mm"),
        legend.position = "bottom", legend.box = "horizontal",
        legend.text = element_text(size = FS_LEG), legend.title = element_blank(),
        legend.key = element_blank(), legend.key.size = unit(3, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"), legend.spacing.x = unit(4, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(1, 0, 0, 0, unit = "mm"))

# a panel letter on its line, at the left of its cell, and the row title after it
row_letter <- function(letter, title = NULL) {
  g <- gList(textGrob(letter, mm(M_LEFT), mm(TITLE_BASE), just = c("left", "bottom"),
                      gp = gpar(fontfamily = FONT, fontsize = FS_LETTER, fontface = "bold")))
  if (!is.null(title))
    g <- gList(g, textGrob(title, mm(M_LEFT + TITLE_DX), mm(TITLE_BASE), just = c("left", "bottom"),
                           gp = gpar(fontfamily = FONT, fontsize = FS_TITLE)))
  wrap_elements(full = gTree(children = g), clip = FALSE) + theme(plot.margin = margin(0, 0, 0, 0))
}

# the normal-theory ellipse of the points (x, y) holding a share `level` of
# them: the computation of ggplot2::stat_ellipse(type = "norm")
ellipse_of <- function(x, y, level = ELL_LEVEL, segments = ELL_SEG) {
  v <- stats::cov.wt(cbind(x, y))
  radius <- sqrt(2 * stats::qf(level, 2, length(x) - 1))
  ang <- (0:segments) * 2 * pi / segments
  E <- t(v$center + radius * t(cbind(cos(ang), sin(ang)) %*% chol(v$cov)))
  data.frame(x = E[, 1], y = E[, 2])
}

# the published log-ratio transform (Xiao et al., 2026): columns without
# variance dropped, each zero replaced by 0.65 x the smallest non-zero value of
# its row with the others scaled down, then compositions::ilr()
replace_zeros <- function(X, delta = NULL) {
  X <- as.matrix(X)
  for (i in seq_len(nrow(X))) {
    row_i <- X[i, ]; zero_idx <- row_i == 0
    if (!any(zero_idx)) next
    nonzero_min <- min(row_i[!zero_idx])
    d <- ifelse(is.null(delta), nonzero_min * 0.65, delta)
    n_zero <- sum(zero_idx)
    row_i[zero_idx]  <- d
    row_i[!zero_idx] <- row_i[!zero_idx] * (1 - n_zero * d)
    X[i, ] <- row_i
  }
  X
}
make_ilr <- function(power) {
  X    <- as.matrix(power)
  keep <- apply(X, 2, function(v) stats::sd(v, na.rm = TRUE) > 0)
  out  <- unclass(as.matrix(compositions::ilr(replace_zeros(X[, keep, drop = FALSE]))))
  attr(out, "V") <- NULL
  colnames(out) <- paste0("ilr_", seq_len(ncol(out)))
  out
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

# ---- the 58 EXP cores and the two representations ----------------------------------------
specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)),
          identical(names(PAL_TYPE), TYPOLOGY_ORDER))
typ <- factor(as.character(meta$Typology), levels = TYPOLOGY_ORDER)

X_pm <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
                 numeric(length(PM_FEATURES))))
prod <- read_spharm_direction()
prod_exp <- filter_exp(prod[, c("ID", "Typology")])
ix <- match(ids, prod$ID)
stopifnot(!anyNA(X_pm), !anyNA(ix), setequal(prod_exp$ID, ids),
          identical(as.character(prod_exp$Typology[match(ids, prod_exp$ID)]), as.character(typ)))
X_np <- make_ilr(prod[ix, paste0("power_l", 1:6)])
typ_pub <- droplevels(as.factor(as.character(typ)))      # as the published script: alphabetical levels

SETS <- list(
  pm = list(label = sprintf("SP-SPHARM: directions, starts and cross spectrum (%d features)",
                    length(PM_FEATURES)), letters = c("a", "b"),
            view = lda_view(X_pm, typ, flip = TRUE)),
  np = list(label = "Normalised power, directions (ILR; Xiao et al., 2026)", letters = c("c", "d"),
            view = lda_view(X_np, typ_pub, flip = FALSE)))
stopifnot(all(abs(round(SETS$np$view$pct[1:2], 1) - LD_PUBLISHED) < 1e-9))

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

# ---- one range for all eight axes -----------------------------------------------------------
axis_range <- function(s, k) {
  p <- which(vapply(PLANES, function(pl) k %in% pl, TRUE))
  e <- ell[ell$set == s & ell$panel == SETS[[s]]$letters[p], if (k == PLANES[[p]][1]) "x" else "y"]
  range(SETS[[s]]$view$S[, k], e)
}
EXT  <- lapply(stats::setNames(names(SETS), names(SETS)), function(s) lapply(seq_len(K_AXES), axis_range, s = s))
SPAN <- max(unlist(lapply(EXT, function(x) vapply(x, diff, 1)))) * (1 + 2 * PAD)
LIMS <- lapply(EXT, function(x) lapply(x, function(r) mean(r) + c(-1, 1) * SPAN / 2))

# ---- panels ----------------------------------------------------------------------------
KEY_TYPE <- guide_legend(order = 1, nrow = 1, override.aes = list(
  shape = 21, alpha = 1, size = size21(PT_KEY, ST_CORE), stroke = stroke_of(ST_CORE)))
KEY_MEAN <- guide_legend(order = 2, override.aes = list(
  shape = 21, fill = "white", colour = COL_DARK, alpha = 1,
  size = size21(PT_MEAN, ST_MEAN), stroke = stroke_of(ST_MEAN)))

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
    geom_point(aes(fill = type, colour = type), shape = 21, size = size21(PT_CORE, ST_CORE),
               stroke = stroke_of(ST_CORE), alpha = A_CORE) +
    geom_point(data = cen, aes(colour = type), shape = 21, fill = "white",
               size = size21(PT_MEAN, ST_MEAN), stroke = stroke_of(ST_MEAN), show.legend = FALSE) +
    # the key of the type means: a layer without data, drawn only in the legend
    geom_point(data = data.frame(x = NA_real_, y = NA_real_, k = "Type mean"), aes(x, y, alpha = k),
               na.rm = TRUE) +
    scale_fill_manual(values = PAL_TYPE, drop = FALSE) +
    scale_colour_manual(values = PAL_TYPE, drop = FALSE) +
    scale_alpha_manual(values = 1) +
    guides(fill = KEY_TYPE, colour = guide_legend(order = 1, nrow = 1), alpha = KEY_MEAN) +
    scale_x_continuous(limits = LIMS[[s]][[kx]], breaks = scales::breaks_pretty(n = 5), labels = num_lab,
                       expand = expansion(0)) +
    scale_y_continuous(limits = LIMS[[s]][[ky]], breaks = scales::breaks_pretty(n = 5), labels = num_lab,
                       expand = expansion(0)) +
    labs(x = sprintf("LD%d (%.1f%%)", kx, v$pct[kx]), y = sprintf("LD%d (%.1f%%)", ky, v$pct[ky])) +
    theme_fig +
    theme(aspect.ratio = 1,
          plot.margin = margin(1, if (k == 1) PANEL_GAP else 1.5, 1, 1, unit = "mm"))
}

# ---- assemble ------------------------------------------------------------------
cells <- list(row_letter("a", SETS$pm$label), row_letter("b"), plot_plane("pm", 1), plot_plane("pm", 2),
              row_letter("c", SETS$np$label), row_letter("d"), plot_plane("np", 1), plot_plane("np", 2))
design <- c(area(1, 1), area(1, 2), area(2, 1), area(2, 2),
            area(3, 1), area(3, 2), area(4, 1), area(4, 2))
# two rows of two square panels of side H mm
build <- function(H) wrap_plots(cells, design = design, widths = unit(c(H, H), "mm"),
                                heights = unit(c(TITLE_H, H, TITLE_H, H), "mm"), guides = "collect") &
  theme(legend.position = "bottom")
# total width and height (mm) of the assembled figure, measured with the output device
fig_size <- function(fig) {
  f <- tempfile(fileext = ".png")
  ragg::agg_png(f, width = FIG_W, height = FIG_W, units = "mm", res = 72)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- patchwork::patchworkGrob(fig)
  c(w = sum(convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
# the side H that fills FIG_W: everything but the panels has a fixed size
H0 <- 50
d0 <- fig_size(build(H0))
H <- (FIG_W - (d0[["w"]] - 2 * H0)) / 2
fig <- build(H)
d1 <- fig_size(fig)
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
cat(sprintf("Common axis range %.2f LD units; panels %.1f mm square; figure %.0f x %.1f mm\n",
            SPAN, H, FIG_W, FIG_H))

save_figure(fig, "fig_sh_lda.png", width = FIG_W, height = FIG_H, units = "mm")