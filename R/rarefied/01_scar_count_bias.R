# R/rarefied/01_scar_count_bias.R
# -----------------------------------------------------------------------------
# The false difference scar count makes between two groups knapped the same
# way, in the raw values and in the rarefied indices.
#
# THE QUESTION. Two groups of cores are knapped identically; one carries n
# scars per core, the other 20. Comparing their raw SPI, ER or IR shows a
# difference anyway, because each index's expectation moves with n. Do the
# rarefied indices (rarefied_indices(), m = 3) remove it?
#
# THE MODELS are those of R/rarefied/rarefied_models.R: one per index, weak and
# strong. The generated unit vectors are handed to rarefied_indices() as they
# are, as list(v_hat), and combined exactly as the function combines a real
# core's scars.
#
# THE RUN. Every n from 3 to 40; 2,000 cores per (index, organisation, n);
# raw value and rarefied index per core, the latter on at most 100
# combinations (only the group mean is used here, and the mean over 100 random
# combinations is unbiased for the mean over all). One seed per
# (index, organisation, n) block, SEED + block index, so any block reruns
# alone -- and, since 2026-09-30, reruns identically (see rarefied_models.R).
#
# THE Y AXIS. mean at n minus mean at n = 20, same organisation, raw value and
# rarefied index each minus its own: the difference a direct comparison of an
# n-scar group with a 20-scar group shows when nothing but scar count differs.
#
# Output: results/rarefied/scar_count_bias.csv        every n, with MC SEs
#         results/rarefied/scar_count_bias_table.csv  n = 3, 5, 10, 40, wide
#         figures/rarefied/fig_scar_count_bias.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))
source(here::here("R", "rarefied", "rarefied_models.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

SEED     <- PROJECT_SEED + 100000L   # this module's block of streams
N_SCARS  <- 3:40
N_REF    <- 20L
N_CORES  <- 2000L
M        <- 3L
MAX_COMB <- 100L

PARAMS <- M_PARAMS
TITLES <- c(SPI = "SPI", ER = "ER", IR = "IR")

# ---- simulate --------------------------------------------------------------------

t0 <- proc.time()[["elapsed"]]

blocks <- expand.grid(n = N_SCARS, organization = c("weak", "strong"),
                      parameter = PARAMS, stringsAsFactors = FALSE)

sim <- bind_rows(lapply(seq_len(nrow(blocks)), function(b) {
  par <- blocks$parameter[b]; org <- blocks$organization[b]; n <- blocks$n[b]
  mod <- M_MODELS[[par]]
  lev <- mod$level[[org]]
  rcol <- paste0("rarefied_", par)
  set.seed(SEED + b)
  v <- vapply(seq_len(N_CORES), function(i) {
    X <- mod$gen(n, lev)
    core <- list(v_hat = X)
    c(raw      = rarefied_indices(core, m = n, seed = NULL)[[rcol]],   # m = n: raw
      rarefied = rarefied_indices(core, m = M, max_comb = MAX_COMB, seed = NULL)[[rcol]])
  }, numeric(2))
  tibble::tibble(parameter = par, organization = org, level = lev, n = n,
                 method = c("raw", "rarefied"),
                 mean = rowMeans(v), sd = apply(v, 1, stats::sd),
                 n_cores = N_CORES, max_comb = MAX_COMB, seed = SEED + b)
}))

cat(sprintf("simulated %d blocks x %d cores in %.0f s (seeds %d..%d)\n",
            nrow(blocks), N_CORES, proc.time()[["elapsed"]] - t0,
            SEED + 1L, SEED + nrow(blocks)))

res <- sim %>%
  group_by(parameter, organization, method) %>%
  mutate(ref_mean = mean[n == N_REF], ref_sd = sd[n == N_REF],
         diff = mean - ref_mean,
         se_diff = ifelse(n == N_REF, 0,
                          sqrt(sd^2 / n_cores + ref_sd^2 / n_cores))) %>%
  ungroup() %>%
  select(-ref_sd) %>%
  arrange(match(parameter, PARAMS), desc(organization),
          match(method, c("raw", "rarefied")), n)

save_result(res, "scar_count_bias.csv", "rarefied")

# ---- the small table: n = 3, 5, 10, 40 --------------------------------------------

LINE_LABEL <- c(raw_weak        = "Raw, weak organization",
                raw_strong      = "Raw, strong organization",
                rarefied_weak   = "Rarefied index, weak organization",
                rarefied_strong = "Rarefied index, strong organization")

tab <- res %>%
  filter(n %in% c(3L, 5L, 10L, 40L)) %>%
  mutate(line = LINE_LABEL[paste(method, organization, sep = "_")],
         parameter = TITLES[parameter]) %>%
  select(parameter, line, n, diff) %>%
  tidyr::pivot_wider(names_from = n, values_from = diff, names_prefix = "n_") %>%
  arrange(match(parameter, TITLES), match(line, LINE_LABEL))

save_result(tab, "scar_count_bias_table.csv", "rarefied")

cat("\nDifference from 20 scars, same organization (mean at n - mean at 20):\n")
print(as.data.frame(tab %>% mutate(across(starts_with("n_"), ~ round(.x, 3)))),
      row.names = FALSE)
rar <- res %>% filter(method == "rarefied", n != N_REF)
cat(sprintf("\nrarefied index, largest |difference| over every n: %.4f (%s, %s, n = %d)\n",
            max(abs(rar$diff)), rar$parameter[which.max(abs(rar$diff))],
            rar$organization[which.max(abs(rar$diff))],
            rar$n[which.max(abs(rar$diff))]))
cat(sprintf("  Monte Carlo SE of a rarefied-index difference: %.4f - %.4f; largest |difference| / its SE = %.1f\n",
            min(rar$se_diff), max(rar$se_diff), max(abs(rar$diff) / rar$se_diff)))
cat(sprintf("  share of rarefied-index differences within 2 SE: %.1f%% (%d of %d)\n",
            100 * mean(abs(rar$diff) <= 2 * rar$se_diff),
            sum(abs(rar$diff) <= 2 * rar$se_diff), nrow(rar)))

# ---- figure ------------------------------------------------------------------------
# The y axis is a difference, so the reference is 0, not the random level of
# the rarefied indices; the arrow beside it marks the direction in which a
# shift makes a core read as more organised (up for SPI and ER, down for IR).

COL_RAW      <- "grey50"
COL_RAREFIED <- "#2166AC"

plot_df <- res %>%
  mutate(series = factor(paste(method, organization, sep = "_"),
                         levels = names(LINE_LABEL)),
         panel = factor(TITLES[parameter], levels = TITLES))

KEYS <- c("raw_weak", "raw_strong", "rarefied_weak")
KEY_LABELS <- c("Raw, weak organization", "Raw, strong organization",
                "Rarefied index (both levels)")

# one arrow per panel, just right of the y axis and left of n = 3, over the
# panel's y range
y_rng <- range(plot_df$diff)
arrows <- do.call(rbind, lapply(PARAMS, function(p)
  organised_arrow(p, y_rng[1], y_rng[2], x = -2)))
arrows$panel <- factor(TITLES[arrows$parameter], levels = TITLES)

fig <- ggplot(plot_df, aes(n, diff, colour = series, linetype = series,
                           group = series)) +
  geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.3) +
  geom_vline(xintercept = N_REF, colour = "grey60", linewidth = 0.35,
             linetype = "dashed") +
  geom_line(linewidth = 0.65) +
  geom_point(size = 0.7, show.legend = FALSE) +
  organised_arrow_layers(arrows) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(name = NULL, breaks = KEYS, labels = KEY_LABELS,
                      values = c(raw_weak = COL_RAW, raw_strong = COL_RAW,
                                 rarefied_weak = COL_RAREFIED,
                                 rarefied_strong = COL_RAREFIED)) +
  scale_linetype_manual(name = NULL, breaks = KEYS, labels = KEY_LABELS,
                        values = c(raw_weak = "solid", raw_strong = "22",
                                   rarefied_weak = "solid", rarefied_strong = "solid")) +
  scale_x_continuous(breaks = c(3, 10, 20, 30, 40), limits = c(-3.2, 40)) +
  labs(x = "Number of scars",
       y = "Difference from 20 scars (same organization)") +
  theme_spharm() +
  theme(legend.position = "bottom",
        legend.key.width = grid::unit(26, "pt"),
        panel.spacing = grid::unit(12, "pt"))

save_figure(fig, "fig_scar_count_bias.png", "rarefied", width = 9, height = 3.9)
