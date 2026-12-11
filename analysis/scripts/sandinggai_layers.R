# sandinggai_layers.R -- the 13 Sandinggai cores classified as centripetal,
# Layer 3 against Layer 4 (exploratory). For each core summary of CPI and PRA
# (mean and Gini mean difference, GMD): cores, mean and SD of each layer; Welch
# t (Layer 3 against Layer 4), the four p values adjusted together by Holm's
# method; Cohen d, Layer 3 minus Layer 4, as liangbua_groups.R, with a 95%
# percentile interval from a bootstrap stratified by layer (each layer
# resampled with replacement within itself, N_BOOT times). Also the median
# scar count of each layer and the minimum detectable effect (MDE): the d that
# a two-sided pooled-variance t test (alpha = 0.05) detects with 80% power at
# the two layer sizes, from the noncentral t distribution.
#
# Input : results/angle_summary/cpi_pra_descriptive.csv (the cores, CPI and PRA),
#         results/sandinggai_summary/sdg_cores.csv (the layer of each core)
# Output: results/sandinggai_layers/sdg_layer_tests.csv, sdg_layer_meta.csv
# Seed  : PROJECT_SEED + 2300000 once before the bootstrap

source("analysis/scripts/setup.R")
OUT <- "sandinggai_layers"

LAYERS    <- c(3L, 4L)                                   # x = Layer 3, y = Layer 4
VARS      <- c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")
N_BOOT    <- 9999L                                       # as liangbua_groups.R
SEED_SDGL <- PROJECT_SEED + 2300000L
ALPHA     <- 0.05
POWER     <- 0.8

cp <- readr::read_csv(here::here("results", "angle_summary", "cpi_pra_descriptive.csv"),
                      show_col_types = FALSE) %>%
  filter(assemblage == "SDG")
sc <- readr::read_csv(here::here("results", "sandinggai_summary", "sdg_cores.csv"),
                      show_col_types = FALSE)
stopifnot(!anyDuplicated(sc$ID), !anyDuplicated(cp$ID), all(cp$ID %in% sc$ID))
d <- cp %>%
  select(ID, class, n_scar, all_of(VARS)) %>%
  left_join(select(sc, ID, layer, core_type), by = "ID")
stopifnot(nrow(d) == 13L, identical(d$class, d$core_type),
          all(d$class %in% c("Unifacial_centripetal", "Bifacial_centripetal")),
          !anyNA(d$layer), setequal(d$layer, LAYERS), !anyNA(as.matrix(d[, VARS])))

i3 <- which(d$layer == LAYERS[1]); i4 <- which(d$layer == LAYERS[2])

# ---- Welch t, Holm over the four summaries, Cohen d -----------------------------------
# d = (mean_L3 - mean_L4) / sqrt((var_L3 + var_L4) / 2), signed, as liangbua_groups.R
cohen_d_signed <- function(x, y) (mean(x) - mean(y)) / sqrt((stats::var(x) + stats::var(y)) / 2)
tests <- bind_rows(lapply(VARS, function(v) {
  x <- d[[v]][i3]; y <- d[[v]][i4]
  tt <- stats::t.test(x, y, var.equal = FALSE)
  tibble::tibble(variable = v, n_L3 = length(x), n_L4 = length(y),
                 mean_L3 = mean(x), sd_L3 = stats::sd(x), mean_L4 = mean(y), sd_L4 = stats::sd(y),
                 t = unname(tt$statistic), df = unname(tt$parameter), p_welch = tt$p.value,
                 d = cohen_d_signed(x, y))
}))
tests$p_holm <- stats::p.adjust(tests$p_welch, "holm")

# ---- bootstrap interval of d, stratified by layer -------------------------------------
d_of <- function(a, b) vapply(VARS, function(v) cohen_d_signed(d[[v]][a], d[[v]][b]), numeric(1))
stopifnot(all(abs(d_of(i3, i4) - tests$d) < 1e-12))
set.seed(SEED_SDGL)
boot <- vapply(seq_len(N_BOOT), function(b) {
  a <- i3[sample.int(length(i3), replace = TRUE)]        # Layer 3 first, then Layer 4
  h <- i4[sample.int(length(i4), replace = TRUE)]
  d_of(a, h)
}, numeric(length(VARS)))
stopifnot(all(is.finite(boot)))
ci <- apply(boot, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
tests$d_ci_lo <- ci[1, ]
tests$d_ci_hi <- ci[2, ]
tests <- tests[, c("variable", "n_L3", "n_L4", "mean_L3", "sd_L3", "mean_L4", "sd_L4",
                   "t", "df", "p_welch", "p_holm", "d", "d_ci_lo", "d_ci_hi")]
save_result(tests, "sdg_layer_tests.csv", OUT)

# ---- minimum detectable effect -------------------------------------------------------
# power of a two-sided pooled-variance t test at alpha for a true d, with n1 and n2 cores:
# df = n1 + n2 - 2, ncp = d / sqrt(1/n1 + 1/n2), power = P(|T| > t_{1 - alpha/2, df})
power_t2 <- function(dd, n1, n2, alpha = ALPHA) {
  df <- n1 + n2 - 2; ncp <- dd / sqrt(1 / n1 + 1 / n2); tc <- stats::qt(1 - alpha / 2, df)
  stats::pt(-tc, df, ncp = ncp) + stats::pt(tc, df, ncp = ncp, lower.tail = FALSE)
}
# with equal groups the function is stats::power.t.test (strict = TRUE)
stopifnot(abs(power_t2(1, 10, 10) - stats::power.t.test(n = 10, delta = 1, strict = TRUE)$power) < 1e-10)
mde <- stats::uniroot(function(dd) power_t2(dd, length(i3), length(i4)) - POWER,
                      c(0.01, 10), tol = 1e-10)$root

meta <- tibble::tibble(n_L3 = length(i3), n_L4 = length(i4),
                       scar_median_L3 = stats::median(d$n_scar[i3]),
                       scar_median_L4 = stats::median(d$n_scar[i4]),
                       mde_d = mde, power = POWER, alpha = ALPHA, N_BOOT = N_BOOT, seed = SEED_SDGL)
save_result(meta, "sdg_layer_meta.csv", OUT)
print(as.data.frame(tests), digits = 4, row.names = FALSE)
print(as.data.frame(meta), digits = 4, row.names = FALSE)
