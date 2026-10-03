# R/rarefied/04_rarefaction_demo.R
# -----------------------------------------------------------------------------
# A demonstration of rarefaction on the experimental cores: read the same core
# on fewer and fewer of its own scars, and watch the raw values move while the
# rarefied indices stay put.
#
# THE CORES. The EXP cores (R/utils/filters.R: filter_exp()) with at least 15
# scars, every type.
#
# THE RUN. For each core and each k = 3, 4, 5, 6, 8, 10, 12, 15: draw k of its
# scars at random without replacement, 200 times; on each draw compute SPI, ER
# and IR on the k scars (the raw value; rarefied_indices() with m = k) and the
# rarefied indices of the same k scars (rarefied_indices() with m = 3, every
# combination: C(15, 3) = 455 is under max_comb). Each core's values are the
# means over its 200 draws. One seed per core, PROJECT_SEED + 700000 + its
# position in the list, so any core reruns alone.
#
# THE OFFSET. Each core's mean at k minus its own mean at k = 15, for the raw
# value and for the rarefied index separately; then the mean of the offsets
# over the cores of each type.
#
# WHAT IT SHOWS, AND WHAT IT DOES NOT. The raw values drift with k, by an
# amount and in a direction that differ between types. The rarefied indices do
# not, but that is a mathematical property of drawing subsets of one core: the
# mean over random k-subsets of the mean over their 3-subsets is the mean over
# all 3-subsets of the core, whatever k. The near-zero dashed lines are
# Monte Carlo noise around an exact identity, shown for illustration, not
# evidence about knapping.
#
# Output: results/rarefied/rarefaction_demo_cores.csv     per core and k
#         results/rarefied/rarefaction_demo_by_type.csv   per type, k, index
#         figures/rarefied/fig_rarefaction_demo.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

SEED    <- PROJECT_SEED + 700000L   # this module's block of streams
N_MIN   <- 15L
K       <- c(3L, 4L, 5L, 6L, 8L, 10L, 12L, 15L)
K_REF   <- 15L
N_DRAW  <- 200L
INDICES <- c("SPI", "ER", "IR")

t0 <- proc.time()[["elapsed"]]

# ---- the cores --------------------------------------------------------------------

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, `[[`, "", "Typology"),
                                   n = vapply(specs, function(s) nrow(s$v_hat), 0L)))
stopifnot(nrow(meta) == 58L)
meta <- meta[meta$n >= N_MIN, , drop = FALSE]

counts <- meta %>% count(type = Typology, name = "cores", .drop = FALSE) %>%
  mutate(type = as.character(type))
cat(sprintf("EXP cores with >= %d scars: %d\n", N_MIN, nrow(meta)))
print(as.data.frame(counts), row.names = FALSE)

# ---- the draws --------------------------------------------------------------------

per_core <- bind_rows(lapply(seq_len(nrow(meta)), function(i) {
  id <- meta$ID[i]
  V  <- specs[[id]]$v_hat
  n  <- nrow(V)
  set.seed(SEED + i)
  bind_rows(lapply(K, function(k) {
    d <- t(vapply(seq_len(N_DRAW), function(r) {
      core <- list(v_hat = V[sort(sample.int(n, k)), , drop = FALSE])
      raw <- rarefied_indices(core, m = k, seed = NULL)     # m = k: the raw value
      rar <- rarefied_indices(core, m = 3L, seed = NULL)    # every combination
      c(unlist(raw[paste0("rarefied_", INDICES)]), unlist(rar[paste0("rarefied_", INDICES)]))
    }, numeric(6)))
    colnames(d) <- c(paste0("raw_", INDICES), paste0("rarefied_", INDICES))
    tibble::as_tibble(as.list(colMeans(d))) %>%
      mutate(ID = id, type = as.character(meta$Typology[i]), n = n, k = k,
             n_draw = N_DRAW, seed = SEED + i, .before = 1)
  }))
}))

# offsets from k = 15, core by core
per_core <- per_core %>%
  group_by(ID) %>%
  mutate(across(c(paste0("raw_", INDICES), paste0("rarefied_", INDICES)),
                ~ .x - .x[k == K_REF], .names = "offset_{.col}")) %>%
  ungroup()
save_result(per_core, "rarefaction_demo_cores.csv", "rarefied")

by_type <- bind_rows(lapply(INDICES, function(p) {
  per_core %>%
    group_by(type, k) %>%
    summarise(index = p, cores = dplyr::n(),
              offset_raw = mean(.data[[paste0("offset_raw_", p)]]),
              offset_rarefied = mean(.data[[paste0("offset_rarefied_", p)]]),
              .groups = "drop")
})) %>%
  mutate(type = factor(type, levels = TYPOLOGY_ORDER),
         index = factor(index, levels = INDICES)) %>%
  arrange(index, type, k) %>%
  mutate(type = as.character(type), index = as.character(index))
save_result(by_type, "rarefaction_demo_by_type.csv", "rarefied")

cat(sprintf("\n%d cores x %d k x %d draws in %.0f s (seeds %d..%d)\n",
            nrow(meta), length(K), N_DRAW, proc.time()[["elapsed"]] - t0,
            SEED + 1L, SEED + nrow(meta)))
cat("\nraw-value offset at k = 5 from k = 15, mean over the cores of each type:\n")
print(as.data.frame(by_type %>% filter(k == 5L) %>%
  select(type, cores, index, offset_raw) %>%
  tidyr::pivot_wider(names_from = index, values_from = offset_raw)),
  row.names = FALSE, digits = 3)
cat(sprintf("\nrarefied-index offsets, largest |mean| over every type, k and index: %.4f\n",
            max(abs(by_type$offset_rarefied))))

# ---- figure ---------------------------------------------------------------------------
# Three panels, one per index; one colour per type; solid = raw value, dashed =
# rarefied index; 0 = the core's own value at 15 scars. The axis is an offset,
# so its reference is 0, not the random level; the arrow marks the direction in
# which an offset makes a core read as more organised (up for SPI and ER, down
# for IR).

plot_df <- bind_rows(
  by_type %>% transmute(type, k, index, value = "Raw value", offset = offset_raw),
  by_type %>% transmute(type, k, index, value = "Rarefied index", offset = offset_rarefied)) %>%
  mutate(type = factor(type, levels = TYPOLOGY_ORDER),
         index = factor(index, levels = INDICES),
         value = factor(value, levels = c("Raw value", "Rarefied index")))

y_rng <- range(c(0, plot_df$offset))
arrows <- do.call(rbind, lapply(INDICES, function(p)
  organised_arrow(p, y_rng[1], y_rng[2], x = 1.6)))
arrows$index <- factor(arrows$parameter, levels = INDICES)

fig <- ggplot(plot_df, aes(k, offset, colour = type, linetype = value,
                           group = interaction(type, value))) +
  geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.3) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 0.9, show.legend = FALSE) +
  organised_arrow_layers(arrows) +
  facet_wrap(~ index, nrow = 1) +
  scale_colour_manual(name = NULL, values = TYPOLOGY_COLORS, breaks = TYPOLOGY_ORDER) +
  scale_linetype_manual(name = NULL, values = c("Raw value" = "solid",
                                                "Rarefied index" = "22")) +
  scale_x_continuous(breaks = K, limits = c(1, 15)) +
  labs(x = "Scars read (k)", y = "Offset from 15 scars (same core)") +
  theme_spharm() +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.key.width = grid::unit(26, "pt"),
        panel.spacing = grid::unit(12, "pt"))

save_figure(fig, "fig_rarefaction_demo.png", "rarefied", width = 9.5, height = 4.4)
