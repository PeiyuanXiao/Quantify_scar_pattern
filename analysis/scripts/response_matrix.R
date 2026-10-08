# response_matrix.R -- which parameter registers which gradient. For SPI, ER and
# IR along each of the five gradients at n = 20:
#
#   R* = (range of the median across the gradient) / (width of the 95% random
#        interval at n = 20, from baseline_table.csv)
#
# with rho_steps (Spearman of the step medians against gradient position) and
# rho_draws (over all draws). A cell with R* >= 1 and |rho| <= 0.9 responds but
# cannot order the gradient.
#
# Input : results/gradients/gradient_sim.rds, results/baseline/baseline_table.csv
# Output: results/response_matrix/response_matrix.csv
# Seed  : none

source("analysis/scripts/setup.R")

SIM <- readRDS(here::here("results", "gradients", "gradient_sim.rds"))
BT  <- readr::read_csv(here::here("results", "baseline", "baseline_table.csv"),
                       comment = "#", show_col_types = FALSE)

# the 95% random interval of a parameter at n, linear in log n
band_at <- function(par, n) {
  d <- BT[BT$parameter == par, ]
  d <- d[order(d$n), ]
  f <- function(col) stats::approx(log(d$n), d[[col]], xout = log(n), rule = 2)$y
  lo <- f("null_lower05"); hi <- f("null_upper95")
  list(lower = lo, upper = hi, median = f("null_median"), width = hi - lo)
}

FAMILY_ORDER <- c("polarity", "dispersion", "filling", "radial", "plunge")

cur <- SIM$curves %>% filter(n == N_MATRIX)
d20 <- SIM$draws20

rm_tbl <- dplyr::bind_rows(lapply(FAMILY_ORDER, function(fam) {
  dplyr::bind_rows(lapply(NULL_PARAMS, function(par) {
    c1 <- cur %>% filter(family == fam, parameter == par) %>% arrange(step)
    dd <- d20[d20$family == fam, ]
    w  <- band_at(par, N_MATRIX)$width
    rng <- max(c1$median, na.rm = TRUE) - min(c1$median, na.rm = TRUE)
    rho_s <- suppressWarnings(stats::cor(c1$median, c1$step, method = "spearman"))
    rho_d <- suppressWarnings(stats::cor(dd[[par]], dd$step, method = "spearman",
                                         use = "complete.obs"))
    tibble::tibble(
      gradient = fam, gradient_label = GRADIENTS[[fam]]$label,
      target = GRADIENTS[[fam]]$target, parameter = par,
      is_target = par == GRADIENTS[[fam]]$target, n = N_MATRIX,
      value_min = min(c1$median, na.rm = TRUE), value_max = max(c1$median, na.rm = TRUE),
      value_range = rng, null_width95 = w, R_star = rng / w,
      rho_steps = rho_s, rho_draws = rho_d,
      monotone = abs(rho_s) > 0.9, usable = rng / w >= 1,
      responds_but_unordered = rng / w >= 1 & abs(rho_s) <= 0.9)
  }))
}))
save_result(rm_tbl, "response_matrix.csv", "response_matrix")
