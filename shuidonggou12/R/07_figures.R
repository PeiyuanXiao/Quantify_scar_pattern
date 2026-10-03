# shuidonggou12/R/07_figures.R
# -----------------------------------------------------------------------------
# The figures of the SDG12 study. PNG, 600 dpi, project theme (theme_spharm),
# all text in English, no explanatory text inside the image: the captions are
# in shuidonggou12/README.md. Material colours are a validated two-hue pair
# (blue dolomite, orange chert), always doubled by shape.
#
#   fig_sdg12_contrasts.png     dolomite - chert on every reading, in SD units
#   fig_sdg12_plunge.png        a: plunge of the body scars, scars pooled
#                               b: share struck upwards, per core
#   fig_sdg12_platform_spi.png  a: platform SPI in the plane against scar count,
#                                  with the planar random band
#                               b: platform SPI and ER, raw value and rarefied
#                                  index; random level and organised end marked
#   fig_sdg12_platform_aim.png  a: aim of the platform scars by material
#                               b: start position against aim (the convention)
#   fig_sdg12_bispectrum.png    D^2 / bound against scar count, every scar and
#                               body scars
#   fig_sdg12_working_face.png  a, b: span3 against log(cortex% + 1), log SDI
#                               c: span of k starts vs span3 of the same k
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

COL_INK <- "grey25"
MAT_LABEL <- c(dolomite = "Dolomite", chert = "Chert")
sc_mat <- list(
  scale_colour_manual(values = MAT_COLORS, labels = MAT_LABEL, name = NULL, drop = FALSE),
  scale_shape_manual(values = MAT_SHAPES, labels = MAT_LABEL, name = NULL, drop = FALSE))
theme_s12 <- function() theme_spharm() + theme(legend.position = "top")

cores <- read_s12_cores() %>% filter(has_vectors)
par   <- readr::read_csv(S12_RES("sdg12_parameters.csv"), show_col_types = FALSE)
pc    <- readr::read_csv(S12_RES("sdg12_platform_cores.csv"), show_col_types = FALSE)
ps    <- readr::read_csv(S12_RES("sdg12_platform_scars.csv"), show_col_types = FALSE)
bis   <- readr::read_csv(S12_RES("sdg12_bispectrum_cores.csv"), show_col_types = FALSE)
wf    <- readr::read_csv(S12_RES("sdg12_working_face.csv"), show_col_types = FALSE)
sub   <- readr::read_csv(S12_RES("sdg12_span_subsample_check.csv"), show_col_types = FALSE)

# --- 1. every material contrast in SD units ---------------------------------------------------
val <- function(set, v) { z <- par[par$set == set, ]; stats::setNames(z[[v]], z$core) }
pcv <- function(v) stats::setNames(pc[[v]], pc$core)
READ <- list(
  list("Platform scars", "Number of scars",              val("platform", "n"),            "count"),
  list("Platform scars", "SPI, raw",                     val("platform", "SPI"),          "raw"),
  list("Platform scars", "rarefied SPI",              val("platform", "rarefied_SPI"),       "rarefied"),
  list("Platform scars", "ER, raw",                   val("platform", "ER"),        "raw"),
  list("Platform scars", "rarefied ER",            val("platform", "rarefied_ER"),     "rarefied"),
  list("Platform scars", "SPI, length-weighted (Clarkson)", val("platform", "SPI_clarkson"), "raw"),
  list("Platform scars", "SPI, published",               stats::setNames(cores$spi_published, cores$core), "raw"),
  list("Platform scars", "Share struck from the working face", pcv("share_face"),         "angle"),
  list("Microblade scars", "Number of scars",            val("microblade", "n"),          "count"),
  list("Microblade scars", "rarefied SPI",            val("microblade", "rarefied_SPI"),     "rarefied"),
  list("Microblade scars", "rarefied ER",          val("microblade", "rarefied_ER"),   "rarefied"),
  list("Microblade scars", "Angle to the platform",      pcv("microblade_angle_median"),  "angle"),
  list("Microblade scars", "Angle to their common axis", pcv("microblade_axis_dev_median"), "angle"),
  list("Microblade scars", "CV of length",               pcv("microblade_length_cv"),     "angle"),
  list("Body scars", "Number of scars",                  val("body", "n"),                "count"),
  list("Body scars", "ER, raw",                       val("body", "ER"),            "raw"),
  list("Body scars", "rarefied SPI",                  val("body", "rarefied_SPI"),           "rarefied"),
  list("Body scars", "rarefied ER",                val("body", "rarefied_ER"),         "rarefied"),
  list("Body scars", "rarefied IR",                  val("body", "rarefied_IR"),           "rarefied"),
  list("Body scars", "Share struck upwards",             pcv("share_up"),                 "angle"),
  list("Every scar", "Number of scars",                  val("all", "n"),                 "count"),
  list("Every scar", "rarefied SPI",                  val("all", "rarefied_SPI"),            "rarefied"),
  list("Every scar", "rarefied ER",                val("all", "rarefied_ER"),          "rarefied"),
  list("Every scar", "rarefied IR",                  val("all", "rarefied_IR"),            "rarefied"))
mat_of <- stats::setNames(cores$material, cores$core)
con <- dplyr::bind_rows(lapply(READ, function(r) {
  v <- r[[3]]; v <- v[!is.na(v) & !is.na(mat_of[names(v)])]
  x <- v[mat_of[names(v)] == "dolomite"]; y <- v[mat_of[names(v)] == "chert"]
  s <- sqrt((stats::var(x) + stats::var(y)) / 2)
  tt <- stats::t.test(x, y)
  tibble::tibble(block = r[[1]], reading = r[[2]], kind = r[[4]],
                 d = (mean(x) - mean(y)) / s, lo = tt$conf.int[1] / s, hi = tt$conf.int[2] / s,
                 p = tt$p.value)
})) %>%
  mutate(block = factor(block, levels = unique(block)),
         reading = factor(paste(block, reading, sep = "|"),
                          levels = rev(paste(block, reading, sep = "|"))),
         kind = factor(kind, levels = c("count", "raw", "rarefied", "angle"),
                       labels = c("Scar count", "Raw value", "Rarefied index", "Angle or share")))
KIND_SHAPE <- c("Scar count" = 15, "Raw value" = 1, "Rarefied index" = 16, "Angle or share" = 17)
fig1 <- ggplot(con, aes(d, reading)) +
  geom_vline(xintercept = 0, colour = COL_GUIDE, linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, colour = "#2a78d6",
                orientation = "y") +
  geom_point(aes(shape = kind), size = 2.2, colour = "#2a78d6", fill = "white", stroke = 0.8) +
  scale_shape_manual(values = KIND_SHAPE, name = NULL) +
  scale_y_discrete(labels = function(x) sub("^.*\\|", "", x)) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Dolomite - chert (pooled SD units, 95% CI)", y = NULL) +
  theme_s12() +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1,
                                                                        face = "bold"),
        panel.spacing.y = grid::unit(6, "pt"))
s12_figure(fig1, "fig_sdg12_contrasts.png", width = 8, height = 7.4)

# --- 2. plunge of the body scars --------------------------------------------------------------------
bs <- ps %>% filter(class == "body", !is.na(material)) %>% mutate(material = mat_factor(material))
p2a <- ggplot(bs, aes(plunge, colour = material)) +
  geom_vline(xintercept = 0, colour = COL_GUIDE, linewidth = 0.4, linetype = "dashed") +
  geom_density(linewidth = 0.7, key_glyph = "path") +
  scale_x_continuous(limits = c(-90, 90), breaks = seq(-90, 90, 30)) +
  labs(x = "Plunge of body scars on the platform plane (deg)", y = "Density") +
  scale_colour_manual(values = MAT_COLORS, labels = MAT_LABEL, name = NULL) +
  theme_s12()
pu <- pc %>% filter(!is.na(share_up), !is.na(material)) %>% mutate(material = mat_factor(material))
mci <- pu %>% group_by(material) %>%
  summarise(m = mean(share_up), se = stats::sd(share_up) / sqrt(dplyr::n()), k = dplyr::n(),
            .groups = "drop") %>%
  mutate(lo = m - stats::qt(0.975, k - 1) * se, hi = m + stats::qt(0.975, k - 1) * se)
set.seed(SEED_S12 + 70L)
p2b <- ggplot(pu, aes(material, share_up, colour = material, shape = material)) +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 2, alpha = 0.8) +
  geom_errorbar(data = mci, aes(material, ymin = lo, ymax = hi), inherit.aes = FALSE,
                width = 0, linewidth = 0.6, colour = COL_INK, position = position_nudge(x = 0.3)) +
  geom_point(data = mci, aes(material, m), inherit.aes = FALSE, size = 2.2, colour = COL_INK,
             position = position_nudge(x = 0.3)) +
  scale_x_discrete(labels = MAT_LABEL) +
  labs(x = NULL, y = "Share of body scars struck upwards, per core") +
  sc_mat + theme_s12() + theme(legend.position = "none")
fig2 <- (p2a | p2b) + plot_layout(widths = c(1.7, 1)) + plot_annotation(tag_levels = "a")
s12_figure(fig2, "fig_sdg12_plunge.png", width = 9, height = 4)

# --- 3. platform SPI and scar count -------------------------------------------------------------------
pp <- par %>% filter(set == "platform", !is.na(SPI_plane), !is.na(material)) %>%
  mutate(material = mat_factor(material))
nn <- seq(3, max(pp$n))
band <- dplyr::bind_rows(lapply(nn, function(n) {
  b <- planar_baseline("SPI", 0, n)
  tibble::tibble(n = n, lo = b$lower05, med = b$median, hi = b$upper95)
}))
p3a <- ggplot() +
  geom_ribbon(data = band, aes(n, ymin = lo, ymax = hi), fill = "grey88") +
  geom_line(data = band, aes(n, med), colour = COL_GUIDE, linetype = "dashed", linewidth = 0.5) +
  geom_point(data = pp, aes(n, SPI_plane, colour = material, shape = material), size = 2.3) +
  labs(x = "Number of platform scars", y = "Platform SPI in the platform plane") +
  sc_mat + theme_s12()
long <- dplyr::bind_rows(
  par %>% filter(set == "platform", !is.na(SPI)) %>% transmute(material, panel = "SPI, raw", value = SPI),
  par %>% filter(set == "platform", !is.na(SPI)) %>% transmute(material, panel = "rarefied SPI", value = rarefied_SPI),
  par %>% filter(set == "platform", !is.na(SPI)) %>% transmute(material, panel = "ER, raw", value = ER),
  par %>% filter(set == "platform", !is.na(SPI)) %>% transmute(material, panel = "rarefied ER", value = rarefied_ER)) %>%
  filter(!is.na(material)) %>%
  mutate(material = mat_factor(material),
         panel = factor(panel, levels = c("SPI, raw", "rarefied SPI", "ER, raw", "rarefied ER")))
mci3 <- long %>% group_by(panel, material) %>%
  summarise(m = mean(value), se = stats::sd(value) / sqrt(dplyr::n()), k = dplyr::n(), .groups = "drop") %>%
  mutate(lo = m - stats::qt(0.975, k - 1) * se, hi = m + stats::qt(0.975, k - 1) * se)
# random level of the rarefied indices (mean of random cores of 3 scars on the
# sphere, rarefied_random_level()) on the rarefied panels; an arrow beside the
# y axis of every panel points to the organised end (up for SPI and ER)
rl  <- rarefied_random_level()
ref <- tibble::tibble(panel = factor(c("rarefied SPI", "rarefied ER"), levels = levels(long$panel)),
                      y = c(rl[["SPI"]], rl[["ER"]]))
y3  <- range(c(long$value, mci3$lo, mci3$hi, ref$y))
arrows3 <- dplyr::bind_rows(lapply(levels(long$panel), function(pn)
  organised_arrow(if (grepl("SPI", pn)) "SPI" else "ER", y3[1], y3[2], x = 0.42) %>%
    mutate(panel = factor(pn, levels = levels(long$panel)))))
set.seed(SEED_S12 + 71L)
p3b <- ggplot(long, aes(material, value, colour = material, shape = material)) +
  geom_hline(data = ref, aes(yintercept = y), colour = COL_GUIDE, linewidth = 0.5,
             linetype = "dashed") +
  geom_text(data = ref, aes(x = 2.6, y = y), label = "random", inherit.aes = FALSE,
            hjust = 1, vjust = -0.5, size = 2.7, colour = "grey40") +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.7, alpha = 0.75) +
  geom_errorbar(data = mci3, aes(material, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0,
                linewidth = 0.6, colour = COL_INK, position = position_nudge(x = 0.3)) +
  geom_point(data = mci3, aes(material, m), inherit.aes = FALSE, size = 2.1, colour = COL_INK,
             position = position_nudge(x = 0.3)) +
  organised_arrow_layers(arrows3) +
  facet_wrap(~ panel, nrow = 1) +
  scale_x_discrete(labels = MAT_LABEL, expand = ggplot2::expansion(add = c(0.8, 0.6))) +
  labs(x = NULL, y = NULL) +
  sc_mat + theme_s12() +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank())
fig3 <- (p3a | p3b) + plot_layout(widths = c(1, 2.3)) + plot_annotation(tag_levels = "a")
s12_figure(fig3, "fig_sdg12_platform_spi.png", width = 11, height = 4.2)

# --- 4. where the platform scars were struck from ------------------------------------------------------
pa <- ps %>% filter(class == "platform", !is.na(material)) %>% mutate(material = mat_factor(material))
unif <- pa %>% count(material) %>% mutate(per_bin = n / 12)
p4a <- ggplot(pa, aes(aim)) +
  geom_histogram(aes(fill = material), breaks = seq(0, 180, 15), colour = "white", linewidth = 0.4) +
  geom_hline(data = unif, aes(yintercept = per_bin), linetype = "dashed", colour = COL_INK,
             linewidth = 0.4) +
  facet_wrap(~ material, ncol = 1, scales = "free_y", labeller = as_labeller(MAT_LABEL)) +
  scale_fill_manual(values = MAT_COLORS, guide = "none") +
  scale_x_continuous(breaks = c(0, 45, 90, 135, 180)) +
  labs(x = "Aim of platform scars (deg)", y = "Platform scars") +
  theme_s12()
p4b <- ggplot(pa, aes(aim, start_pos, colour = material, shape = material)) +
  geom_hline(yintercept = 0, colour = COL_GUIDE, linewidth = 0.4) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_x_continuous(breaks = c(0, 45, 90, 135, 180)) +
  labs(x = "Aim of platform scars (deg)",
       y = "Start along the platform (-1 back edge, +1 face edge)") +
  sc_mat + theme_s12()
fig4 <- (p4a | p4b) + plot_layout(widths = c(1.15, 1)) + plot_annotation(tag_levels = "a")
s12_figure(fig4, "fig_sdg12_platform_aim.png", width = 10, height = 4.6)

# --- 5. bispectrum verdicts -------------------------------------------------------------------------------
bb <- bis %>% filter(!is.na(material)) %>%
  mutate(material = mat_factor(material),
         set = factor(set, levels = c("all", "body"), labels = c("Every scar", "Body scars")))
fig5 <- ggplot(bb, aes(n, D2 / bound)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = COL_GUIDE, linewidth = 0.5) +
  geom_point(data = bb[!bb$organised_sphere, ], aes(colour = material, shape = material),
             fill = "white", size = 2.5, stroke = 0.9, show.legend = FALSE) +
  geom_point(data = bb[bb$organised_sphere, ], aes(colour = material, shape = material, fill = material),
             size = 2.5, stroke = 0.9) +
  scale_shape_manual(values = c(dolomite = 21, chert = 24), labels = MAT_LABEL, name = NULL) +
  scale_colour_manual(values = MAT_COLORS, labels = MAT_LABEL, name = NULL) +
  scale_fill_manual(values = MAT_COLORS, labels = MAT_LABEL, name = NULL) +
  scale_y_log10() +
  facet_wrap(~ set, nrow = 1, scales = "free_x") +
  labs(x = "Number of scars", y = expression(italic(D)^2*" / 97.5% bound of random cores")) +
  theme_s12()
s12_figure(fig5, "fig_sdg12_bispectrum.png", width = 9, height = 4.2)

# --- 6. the working face and reduction ----------------------------------------------------------------------
ww <- wf %>% filter(!is.na(span3), !is.na(material)) %>% mutate(material = mat_factor(material))
p6a <- ggplot(ww, aes(log_cortex, span3, colour = material, shape = material)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6, show.legend = FALSE) +
  geom_point(size = 2.2) +
  labs(x = "log(cortex% + 1)", y = "Working-face span, three-start value (deg)") +
  sc_mat + theme_s12()
p6b <- ggplot(ww, aes(log_SDI, span3, colour = material, shape = material)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6, show.legend = FALSE) +
  geom_point(size = 2.2) +
  labs(x = "log SDI", y = NULL) +
  sc_mat + theme_s12() + theme(legend.position = "none")
sl <- sub %>% tidyr::pivot_longer(c(span_of_k_starts, span3_of_k_starts), names_to = "what") %>%
  mutate(what = factor(what, levels = c("span_of_k_starts", "span3_of_k_starts"),
                       labels = c("Span of the k starts", "Three-start value of the k starts")))
p6c <- ggplot(sl, aes(k, value, linetype = what)) +
  geom_line(colour = COL_INK, linewidth = 0.6) +
  geom_point(colour = COL_INK, size = 1.8) +
  scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  scale_x_continuous(breaks = 3:8) +
  labs(x = "Microblade starts read (k)", y = "Mean span (deg)") +
  theme_s12() + theme(legend.direction = "vertical")
fig6 <- (p6a | p6b | p6c) + plot_layout(widths = c(1, 1, 0.9)) + plot_annotation(tag_levels = "a")
s12_figure(fig6, "fig_sdg12_working_face.png", width = 12, height = 4.2)
