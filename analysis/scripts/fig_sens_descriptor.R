# fig_sens_descriptor.R -- supplementary figure (S8.3 and S8.6): the pairwise
# SP-SPHARM type tests of the 58 experimental cores (22 features at L = 6)
# under truncated scar starts and under other highest degrees L.
#
#   a  x = share f of scars whose start is truncated (0, 0.1, 0.2, 0.3, 0.5);
#      y = share of the replicates in which the pair is significant after the
#      Holm correction (p_holm <= 0.05; f = 0 is the main analysis, 0 or 1)
#      (sens_sh_start_truncation.R). One line per pair of types.
#   b  x = highest degree L (4-8; L = 6 is the main analysis); y = Holm p of
#      every pair (log10 axis); dashed line at 0.05 (COL_ACCENT, as
#      fig_sensitivity_summary.R) (sens_sh_degree.R).
# The eight other pairs are light grey; Bidirectional - Multiplatform and
# Levallois - Discoid take the type colours of R/palette.R (teal of
# Bidirectional, red of Levallois) and are labelled in the panel. COL_ACCENT
# stays the colour of the 5% line, as in every figure of the paper.
#
# Input : results/sens_sh_start_truncation/sh_trunc_f0.csv, sh_trunc_pairs.csv;
#         results/sens_sh_degree/sh_degree_pairwise.csv
# Output: figures/sensitivity/fig_sens_descriptor.png (600 dpi);
#         results/fig_sens_descriptor/fig_sens_descriptor_values.csv (the values drawn)
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})
OUT <- "fig_sens_descriptor"

# ---- style (fig_scarcount.R, fig_sensitivity_summary.R) ---------------------------
FONT <- "Arial"; FS_TICK <- 6.5; FS_TITLE <- 7.5; FS_LEG <- 6.5
FRAME_COL <- "grey30"; LW_FRAME <- 0.5
LW_LINE <- 0.7; LW_GREY <- 0.5; LW_RED <- 0.5; LT_RED <- "44"
GREY_PAIR <- "grey78"
PT_DOT <- 1.4
FIG_W <- 190; FIG_H <- 64; TITLE_H <- 5
theme_fig <- make_theme_fig(FONT, FS_TITLE, FS_TICK, FRAME_COL, LW_FRAME)

PAIR_BM <- "Bidirectional - Multiplatform"
PAIR_LD <- "Levallois - Discoid"
HL_COL  <- stats::setNames(c(unname(PAL_TYPE[["Bidirectional"]]), unname(PAL_TYPE[["Levallois"]])),
                           c(PAIR_BM, PAIR_LD))
HL_LAB  <- c(`Bidirectional - Multiplatform` = "Bidirectional–Multiplatform",
             `Levallois - Discoid` = "Levallois–Discoid")
F_LEV <- c(0, 0.1, 0.2, 0.3, 0.5)
L_LEV <- 4:8
L_MAIN <- PM_LMAX

rd_csv <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)
f0 <- rd_csv("sens_sh_start_truncation", "sh_trunc_f0.csv")
tp <- rd_csv("sens_sh_start_truncation", "sh_trunc_pairs.csv")
dp <- rd_csv("sens_sh_degree", "sh_degree_pairwise.csv")
PAIRS <- f0$test[f0$test != "overall W*d"]
stopifnot(length(PAIRS) == 10L, all(c(PAIR_BM, PAIR_LD) %in% PAIRS),
          setequal(unique(tp$pair), PAIRS), setequal(unique(dp$pair), PAIRS),
          identical(sort(unique(c(0, tp$f))), F_LEV), identical(as.integer(sort(unique(dp$L))), L_LEV),
          L_MAIN %in% L_LEV)

# ---- the values drawn ------------------------------------------------------------
f0p <- f0[f0$test %in% PAIRS, ]
va <- rbind(data.frame(panel = "a", pair = f0p$test, x = 0, y = as.numeric(f0p$p_holm <= 0.05)),
            data.frame(panel = "a", pair = tp$pair, x = tp$f, y = tp$pct_holm_le_05 / 100))
vb <- data.frame(panel = "b", pair = dp$pair, x = dp$L, y = dp$p_holm)
vals <- rbind(va, vb)
vals <- vals[order(vals$panel, match(vals$pair, PAIRS), vals$x), ]
rownames(vals) <- NULL
stopifnot(all(table(va$pair) == length(F_LEV)), all(table(vb$pair) == length(L_LEV)),
          all(va$y >= 0 & va$y <= 1), all(vb$y > 0 & vb$y <= 1),
          # L = 6 is the main analysis: its Holm p values are those at f = 0
          isTRUE(all.equal(vb$y[vb$x == L_MAIN][match(PAIRS, vb$pair[vb$x == L_MAIN])],
                           f0p$p_holm[match(PAIRS, f0p$test)], tolerance = 1e-9)))
save_result(vals, "fig_sens_descriptor_values.csv", OUT)

# ---- panels ------------------------------------------------------------------------
split_hl <- function(d) {
  d$hl <- ifelse(d$pair %in% names(HL_COL), d$pair, "other")
  list(grey = d[d$hl == "other", ], hl = d[d$hl != "other", ])
}
base_layers <- function(d) {
  s <- split_hl(d)
  list(geom_line(data = s$grey, aes(x, y, group = pair), colour = GREY_PAIR, linewidth = pt(LW_GREY)),
       geom_point(data = s$grey, aes(x, y), colour = GREY_PAIR, shape = 16, size = size16(PT_DOT * 0.8), stroke = 0),
       geom_line(data = s$hl, aes(x, y, group = pair, colour = pair), linewidth = pt(LW_LINE)),
       geom_point(data = s$hl, aes(x, y, colour = pair), shape = 16, size = size16(PT_DOT), stroke = 0),
       scale_colour_manual(values = HL_COL, guide = "none"))
}
lab_txt <- function(x, y, pair, hjust, vjust, colour = HL_COL[[pair]], label = HL_LAB[[pair]])
  annotate("text", x = x, y = y, label = label, colour = colour, family = FONT,
           size = fs(FS_LEG), hjust = hjust, vjust = vjust)

# a: share of replicates significant after Holm
bm_a <- va[va$pair == PAIR_BM, ]
pa <- ggplot() + base_layers(va) +
  lab_txt(0.5, bm_a$y[bm_a$x == 0.5] - 0.05, PAIR_BM, hjust = 1, vjust = 1) +
  lab_txt(0.5, 0.955, PAIR_LD, hjust = 1, vjust = 1) +
  lab_txt(0.5, 1.015, PAIR_LD, hjust = 1, vjust = 0, colour = "grey55", label = "Other 8 pairs") +
  scale_x_continuous(breaks = F_LEV, labels = num_lab, expand = expansion(mult = 0.05)) +
  scale_y_continuous(limits = c(0, 1.07), breaks = seq(0, 1, 0.25), labels = num_lab,
                     expand = expansion(mult = 0.03)) +
  labs(x = expression("Share of scars with truncated starts "*italic(f)),
       y = "Share of replicates significant (Holm)") +
  theme_fig

# b: Holm p against the highest degree L
bm_b <- vb[vb$pair == PAIR_BM, ]
ld_b <- vb[vb$pair == PAIR_LD, ]
y_lim_b <- c(min(vb$y) / 1.6, max(c(vb$y, 0.05)) * 1.9)
pb <- ggplot() +
  geom_hline(yintercept = 0.05, colour = COL_ACCENT, linewidth = pt(LW_RED), linetype = LT_RED) +
  base_layers(vb) +
  lab_txt(L_LEV[1] - 0.15, 0.035, PAIR_BM, hjust = 0, vjust = 0.5) +       # above the line, below 0.05
  lab_txt(5, ld_b$y[ld_b$x == 5] * 1.27, PAIR_LD, hjust = 0.5, vjust = 0.5) +  # above its peak at L = 5
  annotate("text", x = max(L_LEV), y = 0.05 * 1.12, label = "0.05", colour = COL_ACCENT, family = FONT,
           size = fs(FS_LEG), hjust = 1, vjust = 0) +
  scale_x_continuous(breaks = L_LEV, expand = expansion(mult = 0.05)) +
  scale_y_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1), labels = num_lab, limits = y_lim_b,
                expand = expansion(mult = 0.02)) +
  labs(x = expression("Highest degree "*italic(L)), y = expression("Holm-adjusted "*italic(p))) +
  theme_fig

fig <- wrap_plots(row_letter("a", "Truncated starting points", title_dx = 4),
                  row_letter("b", "Highest spherical harmonic degree", title_dx = 4),
                  pa, pb, nrow = 2, byrow = TRUE, heights = unit(c(TITLE_H, 1), c("mm", "null")))
save_figure(fig, "fig_sens_descriptor.png", sub = "sensitivity", width = FIG_W, height = FIG_H, units = "mm")
