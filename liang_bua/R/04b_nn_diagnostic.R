# liang_bua/R/04b_nn_diagnostic.R
# -----------------------------------------------------------------------------
# What the bispectrum sees on the cores SPI, ER and IR cannot judge.
#
# SPI, ER and IR summarise the directions as one mean direction, one axis
# or one plane. A core worked from several platforms, each giving a short run
# of near-parallel removals, has none of these: its directions are spread, so
# all three sit inside their random intervals. The bispectrum reads every
# triple of directions and is not limited to those three shapes.
#
# A DIAGNOSTIC (not a framework parameter) to check that reading: for each scar,
# the angle to its most nearly parallel neighbour on the same core; per core,
# the median of these angles. A core made of parallel runs has a small median
# whatever its overall spread. It is read against 5000 random cores of the
# same scar count (directions uniform on the sphere; seed SEED_LB + 20 + n),
# percentile = share of random cores with a smaller median.
#
# Input : liang_bua/results/lb_bispectrum_cores.csv (04)
# Output: liang_bua/results/lb_nn_diagnostic.csv        per core
#         liang_bua/results/lb_nn_by_class.csv           per bispectrum class
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))

R_NN <- 5000L
nn_median <- function(U) {
  C <- tcrossprod(U); diag(C) <- -2
  stats::median(acos(pmin(1, apply(C, 1, max))) * 180 / pi)
}

sel <- lb_select(read_lb_scars())
bis <- readr::read_csv(LB_RES("lb_bispectrum_cores.csv"), show_col_types = FALSE)
ns  <- sort(unique(bis$n))
null_nn <- lapply(stats::setNames(ns, ns), function(n) {
  set.seed(SEED_LB + 20L + n)
  U <- rand_units(n, R_NN)
  vapply(seq_len(R_NN), function(r) nn_median(U[(r - 1L) * n + seq_len(n), , drop = FALSE]), 1)
})

tab <- dplyr::bind_rows(lapply(seq_len(nrow(bis)), function(i) {
  U <- lb_vhat(sel[sel$core == bis$core[i], ])
  v <- nn_median(U); z <- null_nn[[as.character(nrow(U))]]
  tibble::tibble(core = bis$core[i], group = bis$group[i], n = nrow(U),
                 nn_median_deg = v, nn_random_median_deg = stats::median(z),
                 nn_pct = 100 * mean(z < v), nn_below_2.5 = mean(z < v) < 0.025,
                 bispectrum_pct = bis$pct[i], class = bis$class[i])
}))
stopifnot(all(tab$n == bis$n))

by_class <- tab %>%
  mutate(class = factor(class, levels = c("both", "bispectrum only",
                                          "parameters only", "neither"))) %>%
  group_by(class, .drop = FALSE) %>%
  summarise(cores = dplyr::n(), nn_pct_median = stats::median(nn_pct),
            nn_below_2.5 = sum(nn_below_2.5), .groups = "drop") %>%
  mutate(class = as.character(class))

lb_write(tab, "lb_nn_diagnostic.csv")
lb_write(by_class, "lb_nn_by_class.csv")

cat("\n=== 04b  nearest-neighbour angle, by bispectrum class ===\n")
print(as.data.frame(by_class), row.names = FALSE, digits = 3)
print(as.data.frame(tab %>% arrange(class, nn_pct) %>%
  select(core, group, n, nn_median_deg, nn_random_median_deg, nn_pct, class)),
  row.names = FALSE, digits = 3)
