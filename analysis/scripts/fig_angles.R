# fig_angles.R -- Figure 4 (CPI and PRA of the experimental peripheral cores),
# draft 2; layout only, not the final figure; not in pipeline.R yet.
#
#   a  CPI of every scar, one column per core, in six groups left to right:
#      Discoid, then the Levallois preferential, recurrent, convergent, Nubian
#      and laminar cores, with one empty column between groups; within a group
#      the cores run by CPI mean, highest first. Scars as translucent dots
#      jittered across the column, the core mean as a short dark grey line,
#      a light grey dashed line at 90 deg. The scar count of each core stands
#      above its column, outside the frame.
#   b  PRA of every scar, as a, in the column order of a, without the scar
#      counts. Below it two layers of brackets: the six groups with their core
#      counts, and one bracket for the five Levallois subtypes.
#   c  core by core, CPI mean against CPI GMD, marker shape by subtype. The
#      mean of the Discoid cores and of all Levallois cores as a larger open
#      circle with 95% t intervals along both axes (no subtype means).
#      Six-entry legend in the lower left corner of the frame.
#   d  PRA mean against PRA GMD, as c, no legend.
#
# Input : results/scar_angles/cpi_per_scar.csv; core types, and the check of
#         the core values, from results/angle_summary/cpi_pra_descriptive.csv
# Output: figures/drafts/fig_angles_draft2.png (600 dpi)
# Seed  : PROJECT_SEED + 900000 (horizontal jitter of the scar dots in a and b)

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

SEED_JIT <- PROJECT_SEED + 900000L

# the six column groups, left to right: type in cpi_pra_descriptive.csv -> label
SUBTYPE <- c("Discoid"                = "Discoid",
             "Levallois preferential" = "Preferential",
             "Levallois recurrent"    = "Recurrent",
             "Levallois convergent"   = "Convergent",
             "Levallois Nubian"       = "Nubian",
             "Levallois laminar"      = "Laminar")
N_SUB <- c(Discoid = 5L, Preferential = 10L, Recurrent = 2L, Convergent = 5L,
           Nubian = 2L, Laminar = 2L)
# the two classes: colour, and the group means of c and d
GROUPS  <- c("Discoid", "Levallois")
GRP_COL <- c(Discoid = "#CC6677", Levallois = "#882255")   # as in fig_scarcount.R
# c, d: marker per subtype (filled shapes, no outline): circle, circle,
# diamond, triangle, square, inverted triangle
SHAPE <- c(Discoid = 21, Preferential = 21, Recurrent = 23, Convergent = 24,
           Nubian = 22, Laminar = 25)
# per-scar axes of a and b
ANG <- list(CPI = list(lim = c(0, 180), breaks = seq(0, 180, 45)),
            PRA = list(lim = c(0, 90),  breaks = seq(0, 90, 30)))
ANG_COLS <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")

# ---- style ---------------------------------------------------------------------
FONT      <- "Arial"
FS_TICK   <- 6.5          # tick labels
FS_TITLE  <- 7.5          # axis titles
FS_LEG    <- 6.5          # legend of c, bracket labels below b
FS_N      <- 5            # scar counts above a
FS_LETTER <- 10
FRAME_COL <- "grey30"
DARK      <- "#333333"    # core means of a and b
N_COL     <- "grey45"     # scar counts above a
MID_COL   <- "grey75"     # a: the line at 90 deg
BR_COL    <- "grey55"     # brackets below b
# line widths, pt
LW_FRAME <- 0.5; LW_CORE_MEAN <- 0.8; LW_MID <- 0.5; LT_MID <- "44"
LW_BR <- 0.4; LW_CI <- 0.6; LW_OPEN <- 0.6
# a, b: points, diameter mm; widths in columns
PT_SCAR <- 0.9; A_SCAR <- 0.5
JIT <- 0.3                # scar dots: jitter, +- columns
CORE_MEAN_W <- 0.7        # core mean line: width, columns
# c, d: points, diameter mm
PT_CORE <- 1.8; A_CORE <- 0.7
PT_MEAN <- 3.0

# ---- geometry, mm --------------------------------------------------------------
FIG_W <- 190; FIG_H <- 160
TITLE_H <- 5; TITLE_BASE <- 1; M_LEFT <- 1   # line of a panel letter
PANEL_H <- c(a = 45, b = 38, cd = 55)        # relative panel heights of the three rows
N_H <- 2.6; N_BASE <- 0.6                    # row of the scar counts; their baseline
N_LEAD <- 0.25                               # "n": columns left of the frame
# brackets below b, mm from the bottom of the frame of b
BR_END  <- 0.4                               # bracket ends: columns beyond the outer cores
BR_Y    <- c(1.0, 5.2)                       # the two layers
BR_TICK <- 0.8                               # bracket end ticks, upward
BR_TXT  <- 0.5                               # bracket to the top of its label
BR_H    <- 8.4
# legend of c, lower left inside the frame
LEG_INSET <- 1.5; LEG_GAP <- 1.2; LEG_STEP <- 3.0

# ---- helpers -------------------------------------------------------------------
pt <- function(x) x / 0.75 / ggplot2::.pt         # line width in pt -> linewidth
fs <- function(x) x / ggplot2::.pt                # font size in pt -> text size
mm <- function(x) unit(x, "mm")
stroke_of <- function(x) x / 0.75 / (ggplot2::.stroke / 2)   # outline in pt -> stroke
size16 <- function(d) d / 0.75                    # shapes 16, 21-25, stroke 0: diameter d mm
size21 <- function(d, s)                          # shape 21: outer diameter d mm
  ((d * ggplot2::.pt - 0.75 * s * ggplot2::.stroke / 2) / 0.75 - s * ggplot2::.stroke / 2) /
    ggplot2::.pt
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
        legend.position = "none")
theme_strip <- theme_void(base_family = FONT) + theme(plot.margin = margin(0, 0, 0, 0))

rel <- function(...) here::here("results", ...)
# a panel letter alone on its line, at the left of its cell
row_letter <- function(letter) {
  g <- textGrob(letter, mm(M_LEFT), mm(TITLE_BASE), just = c("left", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = FS_LETTER, fontface = "bold"))
  wrap_elements(full = g, clip = FALSE) + theme(plot.margin = margin(0, 0, 0, 0))
}

# ---- data ----------------------------------------------------------------------
scar <- utils::read.csv(rel("scar_angles", "cpi_per_scar.csv"))
scar <- scar[scar$block == "EXP", c("ID", "cls", "scar", "CPI", "PRA")]
stopifnot(setequal(scar$cls, GROUPS), !anyNA(scar[c("CPI", "PRA")]))
for (v in names(ANG))
  if (any(scar[[v]] < ANG[[v]]$lim[1] | scar[[v]] > ANG[[v]]$lim[2]))
    stop(v, " outside ", ANG[[v]]$lim[1], "-", ANG[[v]]$lim[2])

desc <- utils::read.csv(rel("angle_summary", "cpi_pra_descriptive.csv"))
desc <- desc[desc$assemblage == "EXP", ]
stopifnot(all(desc$type %in% names(SUBTYPE)), !anyDuplicated(desc$ID),
          setequal(desc$ID, scar$ID))

# core values; must equal those of angle_summary.R
core <- do.call(rbind, lapply(split(scar, scar$ID), function(x) data.frame(
  ID = x$ID[1], class = x$cls[1], n_scar = nrow(x),
  CPI_mean = mean(x$CPI), CPI_GMD = gini_md(x$CPI),
  PRA_mean = mean(x$PRA), PRA_GMD = gini_md(x$PRA))))
chk <- desc[match(core$ID, desc$ID), ]
stopifnot(!anyNA(chk$ID), all(chk$class == core$class), all(chk$n_scar == core$n_scar),
          isTRUE(all.equal(unname(as.matrix(chk[ANG_COLS])), unname(as.matrix(core[ANG_COLS])))))
core$sub <- unname(SUBTYPE[chk$type])
n_sub <- table(factor(core$sub, names(N_SUB)))
if (any(n_sub != N_SUB))
  stop("cores per subtype: ", paste(names(n_sub), n_sub, collapse = ", "),
       "; expected ", paste(names(N_SUB), N_SUB, collapse = ", "))
stopifnot(all((core$sub == "Discoid") == (core$class == "Discoid")))

# columns of a and b: groups left to right, one empty column between groups;
# within a group by CPI mean, highest first
core <- core[order(match(core$sub, names(N_SUB)), -core$CPI_mean), ]
core$col <- seq_len(nrow(core)) + match(core$sub, names(N_SUB)) - 1L
N_COLS <- max(core$col)
X_LIM <- c(0.5, N_COLS + 0.5)

scar$col <- core$col[match(scar$ID, core$ID)]
scar$class <- core$class[match(scar$ID, core$ID)]
scar <- scar[order(scar$col, scar$scar), ]
set.seed(SEED_JIT)
scar$xj <- scar$col + stats::runif(nrow(scar), -JIT, JIT)

# c, d: group means and 95% t intervals of the core means and GMDs, per class
grp_ci <- function(v) do.call(rbind, lapply(GROUPS, function(g) {
  x <- core[core$class == g, paste0(v, "_mean")]
  y <- core[core$class == g, paste0(v, "_GMD")]
  cx <- stats::t.test(x)$conf.int; cy <- stats::t.test(y)$conf.int
  data.frame(class = g, n = length(x), x = mean(x), y = mean(y),
             x_lo = cx[1], x_hi = cx[2], y_lo = cy[1], y_hi = cy[2])
}))

# ---- console: values for checking --------------------------------------------------
grp_rows <- c(names(N_SUB), "Levallois, all")
in_row <- function(r, sub) if (r == "Levallois, all") sub != "Discoid" else sub == r
scar$sub <- core$sub[match(scar$ID, core$ID)]
cat("\nCores and scars per group\n")
print(data.frame(group = grp_rows,
                 cores = vapply(grp_rows, function(r) sum(in_row(r, core$sub)), integer(1)),
                 scars = vapply(grp_rows, function(r) sum(in_row(r, scar$sub)), integer(1)),
                 row.names = NULL), row.names = FALSE)
cat("\nMean of the core values per group (deg)\n")
print(data.frame(group = grp_rows,
                 t(vapply(grp_rows, function(r) colMeans(core[in_row(r, core$sub), ANG_COLS]),
                          numeric(length(ANG_COLS)))),
                 row.names = NULL), row.names = FALSE, digits = 4)
cat(sprintf("\nScars with CPI < 90: %d of %d (%s)\n", sum(scar$CPI < 90), nrow(scar),
            paste(names(N_SUB), vapply(names(N_SUB), function(s) sum(scar$CPI[scar$sub == s] < 90),
                                       integer(1)), collapse = ", ")))

# ---- panels --------------------------------------------------------------------
# a, b: scars of each core in its column, core means as short lines
plot_cols <- function(v) {
  a <- ANG[[v]]
  cm <- data.frame(col = core$col, y = core[[paste0(v, "_mean")]])
  ggplot() +
    (if (v == "CPI") geom_hline(yintercept = 90, colour = MID_COL, linewidth = pt(LW_MID),
                                linetype = LT_MID)) +
    geom_point(data = scar, aes(x = xj, y = .data[[v]], colour = class), shape = 16,
               size = size16(PT_SCAR), stroke = 0, alpha = A_SCAR) +
    geom_segment(data = cm, aes(x = col - CORE_MEAN_W / 2, xend = col + CORE_MEAN_W / 2,
                                y = y, yend = y),
                 colour = DARK, linewidth = pt(LW_CORE_MEAN), lineend = "butt") +
    scale_colour_manual(values = GRP_COL) +
    scale_x_continuous(limits = X_LIM, expand = expansion(0)) +
    scale_y_continuous(limits = a$lim, breaks = a$breaks, labels = num_lab,
                       expand = expansion(mult = 0.03)) +
    labs(x = NULL, y = paste0(v, " per scar (\u00b0)")) +
    theme_fig +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(if (v == "CPI") 0 else 1, 1.5, if (v == "PRA") 0 else 1, 1,
                               unit = "mm"))
}

# above a: the scar count of each core, and "n" before the row
n_row <- function() {
  ggplot(core) +
    geom_text(aes(x = col, y = N_BASE, label = n_scar), vjust = 0, size = fs(FS_N),
              colour = N_COL, family = FONT) +
    annotate("text", x = X_LIM[1] - N_LEAD, y = N_BASE, label = "n", fontface = "italic",
             hjust = 1, vjust = 0, size = fs(FS_N), colour = N_COL, family = FONT) +
    coord_cartesian(xlim = X_LIM, ylim = c(0, N_H), expand = FALSE, clip = "off") +
    theme_strip
}

# below b: the six groups with their core counts, then the Levallois subtypes together
bracket_row <- function() {
  grp <- do.call(rbind, lapply(names(N_SUB), function(s) {
    cc <- core$col[core$sub == s]
    data.frame(label = sprintf("%s (%d)", s, length(cc)),
               x0 = min(cc) - BR_END, x1 = max(cc) + BR_END, y = -BR_Y[1])
  }))
  lev <- grp[names(N_SUB) != "Discoid", ]
  top <- data.frame(label = "Levallois", x0 = min(lev$x0), x1 = max(lev$x1), y = -BR_Y[2])
  layer <- function(d) list(
    geom_segment(data = d, aes(x = x0, xend = x1, y = y, yend = y), colour = BR_COL,
                 linewidth = pt(LW_BR), lineend = "square"),
    geom_segment(data = d, aes(x = x0, xend = x0, y = y, yend = y + BR_TICK), colour = BR_COL,
                 linewidth = pt(LW_BR), lineend = "butt"),
    geom_segment(data = d, aes(x = x1, xend = x1, y = y, yend = y + BR_TICK), colour = BR_COL,
                 linewidth = pt(LW_BR), lineend = "butt"),
    geom_text(data = d, aes(x = (x0 + x1) / 2, y = y - BR_TXT, label = label), vjust = 1,
              size = fs(FS_LEG), colour = "black", family = FONT))
  ggplot() + layer(grp) + layer(top) +
    coord_cartesian(xlim = X_LIM, ylim = c(-BR_H, 0), expand = FALSE, clip = "off") +
    theme_strip
}

# c: legend inside the frame, lower left: marker and subtype
legend_c <- function() {
  k <- length(SHAPE)
  y <- mm(LEG_INSET + LEG_STEP * (rev(seq_len(k)) - 0.5))
  col <- GRP_COL[ifelse(names(SHAPE) == "Discoid", "Discoid", "Levallois")]
  gTree(children = gList(
    pointsGrob(mm(rep(LEG_INSET + PT_CORE / 2, k)), y, pch = unname(SHAPE),
               size = unit(1, "char"),
               gp = gpar(col = NA, fill = grDevices::adjustcolor(unname(col), A_CORE),
                         fontsize = size16(PT_CORE) * ggplot2::.pt)),
    textGrob(names(SHAPE), mm(LEG_INSET + PT_CORE + LEG_GAP), y, just = c("left", "centre"),
             gp = gpar(fontfamily = FONT, fontsize = FS_LEG))))
}

plot_scatter <- function(v, legend) {
  g <- grp_ci(v)
  d <- core[order(core$class == "Discoid"), ]                 # Discoid markers on top
  s_open <- stroke_of(LW_OPEN)
  ggplot() +
    geom_point(data = d, aes(x = .data[[paste0(v, "_mean")]], y = .data[[paste0(v, "_GMD")]],
                             shape = sub, fill = class),
               colour = "transparent", size = size16(PT_CORE), stroke = 0, alpha = A_CORE) +
    geom_segment(data = g, aes(x = x_lo, xend = x_hi, y = y, yend = y, colour = class),
                 linewidth = pt(LW_CI)) +
    geom_segment(data = g, aes(x = x, xend = x, y = y_lo, yend = y_hi, colour = class),
                 linewidth = pt(LW_CI)) +
    geom_point(data = g, aes(x = x, y = y, colour = class), shape = 21, fill = NA,
               size = size21(PT_MEAN, s_open), stroke = s_open) +
    (if (legend) annotation_custom(legend_c())) +
    scale_shape_manual(values = SHAPE) +
    scale_fill_manual(values = GRP_COL) +
    scale_colour_manual(values = GRP_COL) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 4), labels = num_lab,
                       expand = expansion(mult = 0.06)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4), labels = num_lab,
                       expand = expansion(mult = 0.06)) +
    labs(x = paste0(v, " mean (\u00b0)"), y = paste0(v, " GMD (\u00b0)")) +
    theme_fig
}

# ---- assemble ------------------------------------------------------------------
cells <- list(row_letter("a"), n_row(), plot_cols("CPI"),
              row_letter("b"), plot_cols("PRA"), bracket_row(),
              row_letter("c"), row_letter("d"),
              plot_scatter("CPI", legend = TRUE), plot_scatter("PRA", legend = FALSE))
design <- c(area(1, 1, 1, 2), area(2, 1, 2, 2), area(3, 1, 3, 2),
            area(4, 1, 4, 2), area(5, 1, 5, 2), area(6, 1, 6, 2),
            area(7, 1), area(7, 2), area(8, 1), area(8, 2))
heights <- unit(c(TITLE_H, N_H, PANEL_H[["a"]], TITLE_H, PANEL_H[["b"]], BR_H,
                  TITLE_H, PANEL_H[["cd"]]),
                c("mm", "mm", "null", "mm", "null", "mm", "mm", "null"))
fig <- wrap_plots(cells, design = design, widths = c(1, 1), heights = heights)

save_figure(fig, "fig_angles_draft2.png", sub = "drafts",
            width = FIG_W, height = FIG_H, units = "mm")