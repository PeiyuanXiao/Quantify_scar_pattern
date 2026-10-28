# angle_bias.R -- do the core summaries of CPI and PRA drift with the number of
# scars? The EXP Discoid and Levallois cores with at least N_MIN scars are read
# on m of their own scars, N_DRAW random subsets per core and m; the drift of a
# summary is (mean over the draws) - (value on all scars), then averaged over
# the cores of a class. Summaries: mean, median, Gini mean difference and IQR
# of CPI and of PRA (ring_angle_summary()); raw SPI, ER and IR of the same
# draws are the control.
#
# CPI and PRA per scar are those of scar_angles.R: a scar reads the same
# whichever other scars are drawn, so the draws index the per-scar values of
# the core. SPI, ER, IR of a draw are .rarefied_on_combinations()
# (rarefied_indices.R) on that one combination.
#
# Input : data/raw/Scar_orientation_data.xlsx, results/scar_angles/cpi_per_scar.csv,
#         results/angle_summary/cpi_pra_descriptive.csv, results/fabric/fabric.csv
# Output: results/angle_bias/angle_bias_per_core.csv (core x m x summary),
#         angle_bias_by_class.csv (class x m x summary: mean drift, its Monte
#         Carlo SE, and the drift as % of the mean value on all scars)
# Seed  : PROJECT_SEED + 800000, one stream for the whole unit

source("analysis/scripts/setup.R")
OUT <- "angle_bias"

N_MIN   <- 15L
M_SET   <- c(3L, 4L, 5L, 8L, 10L, 15L)
N_DRAW  <- 1000L
SEED_AB <- PROJECT_SEED + 800000L
CLASSES <- c("Discoid", "Levallois")
SUMMARY_ORDER <- c("CPI_mean", "CPI_median", "CPI_GMD", "CPI_IQR",
                   "PRA_mean", "PRA_median", "PRA_GMD", "PRA_IQR", "SPI", "ER", "IR")
res_csv <- function(...) readr::read_csv(here::here("results", ...), show_col_types = FALSE)

specs <- specimen_vectors(read_scar_orientation())
desc  <- res_csv("angle_summary", "cpi_pra_descriptive.csv")
fab   <- res_csv("fabric", "fabric.csv")
scar  <- res_csv("scar_angles", "cpi_per_scar.csv") %>% filter(block == "EXP")

sel <- desc %>%
  filter(assemblage == "EXP", class %in% CLASSES, n_scar >= N_MIN) %>%
  select(ID, class, n_scar)

# the draws: one stream for the whole unit, core by core and m by m, as before;
# only sample.int() draws, so the summaries below can run in parallel
set.seed(SEED_AB)
draws <- lapply(sel$n_scar, function(n) lapply(M_SET, function(m)
  t(vapply(seq_len(N_DRAW), function(k) sort(sample.int(n, m)), integer(m)))))

per_core <- bind_rows(par_lapply(seq_len(nrow(sel)), function(i) {
  sid <- sel$ID[i]
  V <- specs[[sid]]$v_hat
  a <- scar[scar$ID == sid, ]
  a <- a[order(a$scar), ]
  n <- nrow(a)
  full <- c(ring_angle_summary(a$CPI, a$PRA),
            .rarefied_on_combinations(V, matrix(seq_len(n), 1L))[1, ])
  # the same values as the core tables of angle_summary.R and fabric.R
  d <- desc[desc$ID == sid, ]
  same <- c("CPI_mean", "CPI_median", "CPI_GMD", "PRA_mean", "PRA_median", "PRA_GMD", "PRA_IQR")
  stopifnot(n == sel$n_scar[i], nrow(V) == n,
            isTRUE(all.equal(unname(full[same]), unlist(d[same]), check.attributes = FALSE)),
            isTRUE(all.equal(unname(full[c("SPI", "ER", "IR")]),
                             unlist(fab[fab$ID == sid, c("SPI", "ER", "IR")]),
                             check.attributes = FALSE, tolerance = 1e-8)))
  bind_rows(lapply(seq_along(M_SET), function(k) {
    m <- M_SET[k]
    idx <- draws[[i]][[k]]
    v <- cbind(t(apply(idx, 1L, function(j) ring_angle_summary(a$CPI[j], a$PRA[j]))),
               .rarefied_on_combinations(V, idx))[, names(full)]
    tibble::tibble(ID = sid, class = sel$class[i], n_scar = n, m = m,
                   summary = names(full), full = unname(full),
                   mean_draw = unname(colMeans(v, na.rm = TRUE)),
                   sd_draw = unname(apply(v, 2L, stats::sd, na.rm = TRUE)),
                   n_valid = unname(colSums(!is.na(v))),
                   drift = mean_draw - full)
  }))
}))
stopifnot(setequal(per_core$summary, SUMMARY_ORDER), !anyNA(per_core$drift))
save_result(per_core, "angle_bias_per_core.csv", OUT)

by_class <- per_core %>%
  group_by(class, summary, m) %>%
  summarise(cores = n(), mean_full = mean(full), mean_drift = mean(drift),
            sd_drift = stats::sd(drift),
            mc_se = sqrt(sum(sd_draw^2 / N_DRAW)) / n(), .groups = "drop") %>%
  mutate(pct_drift = 100 * mean_drift / mean_full) %>%
  arrange(class, match(summary, SUMMARY_ORDER), m)
save_result(by_class, "angle_bias_by_class.csv", OUT)

cat(sprintf("  %d cores (%s), m = %s, %d draws per core and m\n", nrow(sel),
            paste(names(table(sel$class)), table(sel$class), collapse = ", "),
            paste(M_SET, collapse = ", "), N_DRAW))