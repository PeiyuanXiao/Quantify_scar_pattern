# R/rarefied/02_effect_size_rarefied.R
# -----------------------------------------------------------------------------
# Does reading a core three scars at a time (the rarefied indices) cost any
# power to tell two knapping patterns apart?
#
# THE TEST. For each parameter take two settings of the manuscript's gradient
# model that differ in organisation, generate 1,000 cores of each at 8 scars
# and, separately, 1,000 of each at 20 scars, and compare the two settings by
# Cohen's d,
#
#     d = |mean_1 - mean_2| / sqrt((sd_1^2 + sd_2^2) / 2),
#
# on the raw value and on the rarefied index (m = 3). The ratio
# d_rarefied / d_raw says how much of the raw power the rarefied index keeps.
#
# THE MODELS are the gradient families of R/null_model/gradient_generator.R,
# each on its own target parameter:
#   SPI        polarity     unidirectional -> opposed (share of scars flipped)
#   ER      dispersion   bipolar axis spread in the plane (half-width)
#   IR        filling      flat girdle -> sphere (out-of-plane half-width)
# An n-scar core is drawn as the manuscript draws one: a 40-scar realisation
# at that gradient position, of which n scars are kept at random.
#
# CHOOSING THE PAIR. The two settings are two levels of the same family, as
# close together as possible, such that the raw d at 20 scars is about 1
# (0.5 - 1.5). The pair is chosen on a PILOT run that is not reused: 400 cores
# at 20 scars per gradient step, d for every pair of steps; the smallest step
# gap with a pair inside 0.5 - 1.5, and at that gap the pair with d closest to
# 1. The pilot's own d at those two steps is then discarded and the 1,000-core
# runs are fresh, so the choice does not flatter the raw value.
#
# Rarefied indices are computed exactly as a user would compute them:
# rarefied_indices() with its defaults (m = 3, max_comb = 2000, its fixed seed).
#
# Seeds: PROJECT_SEED + 200000 is this module's block; the pilot adds
# 1000 * parameter + step, the runs 100000 + 10000 * pair + 100 * n + setting.
#
# Output: results/rarefied/effect_size_pilot.csv      pilot d, chosen pairs
#         results/rarefied/effect_size_rarefied.csv   the table
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))
source(here::here("R", "null_model", "gradient_generator.R"))

suppressPackageStartupMessages(library(dplyr))

SEED         <- PROJECT_SEED + 200000L
PILOT_CORES  <- 400L
N_CORES      <- 1000L
N_EVAL       <- c(8L, 20L)
D_TARGET     <- c(0.5, 1.5)

FAMILY <- c(SPI = "polarity", ER = "dispersion", IR = "filling")
PARAMS <- names(FAMILY)

cohen_d <- function(a, b)
  abs(mean(a) - mean(b)) / sqrt((stats::var(a) + stats::var(b)) / 2)

# one n-scar core at gradient position x: 40 scars generated, n kept at random
draw_core <- function(family, x, n) {
  g <- generate_gradient(family, x, GRADIENT_N)
  i <- sample.int(GRADIENT_N, n)
  list(S = g$S[i, , drop = FALSE], V = g$V[i, , drop = FALSE])
}

display_x <- function(family, x) GRADIENTS[[family]]$display(x)

t0 <- proc.time()[["elapsed"]]

# ---- 1. pilot: raw d at 20 scars for every pair of steps -------------------------

pilot <- bind_rows(lapply(seq_along(PARAMS), function(p) {
  par <- PARAMS[p]; fam <- FAMILY[[par]]
  steps <- gradient_steps(fam)
  vals <- sapply(seq_along(steps), function(s) {
    set.seed(SEED + 1000L * p + s)
    vapply(seq_len(PILOT_CORES), function(i)
      rarefied_indices(draw_core(fam, steps[s], 20L), m = 20L)[[paste0("rarefied_", par)]],
      numeric(1))
  })
  pr <- t(utils::combn(length(steps), 2))
  tibble::tibble(parameter = par, family = fam,
                 step_a = pr[, 1], step_b = pr[, 2], gap = pr[, 2] - pr[, 1],
                 x_a = display_x(fam, steps[pr[, 1]]),
                 x_b = display_x(fam, steps[pr[, 2]]),
                 d_pilot = apply(pr, 1, function(k) cohen_d(vals[, k[1]], vals[, k[2]])))
}))

pick_pair <- function(par) {
  d <- pilot %>% filter(parameter == par, d_pilot >= D_TARGET[1], d_pilot <= D_TARGET[2])
  if (!nrow(d)) stop("no pair reaches d = 0.5 - 1.5 for ", par, call. = FALSE)
  d %>% filter(gap == min(gap)) %>% slice_min(abs(d_pilot - 1), n = 1, with_ties = FALSE)
}

chosen <- bind_rows(lapply(PARAMS, pick_pair))

pilot <- pilot %>%
  left_join(chosen %>% transmute(parameter, step_a, step_b, chosen = TRUE),
            by = c("parameter", "step_a", "step_b")) %>%
  mutate(chosen = !is.na(chosen))
save_result(pilot, "effect_size_pilot.csv", "rarefied")

cat(sprintf("pilot done in %.0f s; chosen pairs (raw d at 20 scars on the pilot):\n",
            proc.time()[["elapsed"]] - t0))
print(as.data.frame(chosen %>% select(parameter, family, step_a, step_b,
                                      x_a, x_b, d_pilot)),
      row.names = FALSE, digits = 3)

# ---- 2. the runs: 1,000 cores per setting per scar count ------------------------------

ALGS <- c("raw", "rarefied")

runs <- lapply(seq_len(nrow(chosen)), function(j) {
  par <- chosen$parameter[j]; fam <- chosen$family[j]
  steps <- gradient_steps(fam)[c(chosen$step_a[j], chosen$step_b[j])]
  lapply(N_EVAL, function(n) {
    lapply(1:2, function(s) {
      set.seed(SEED + 100000L + 10000L * j + 100L * n + s)
      v <- t(vapply(seq_len(N_CORES), function(i) {
        core <- draw_core(fam, steps[s], n)
        rcol <- paste0("rarefied_", par)
        c(raw      = rarefied_indices(core, m = n)[[rcol]],    # m = n: the raw value
          rarefied = rarefied_indices(core, m = 3L)[[rcol]])
      }, numeric(length(ALGS))))
      colnames(v) <- ALGS
      v
    })
  })
})

cat(sprintf("runs done in %.0f s\n", proc.time()[["elapsed"]] - t0))

# ---- 3. d and the ratio to raw ------------------------------------------------------------

tbl <- bind_rows(lapply(seq_len(nrow(chosen)), function(j) {
  bind_rows(lapply(seq_along(N_EVAL), function(k) {
    A <- runs[[j]][[k]][[1]]; B <- runs[[j]][[k]][[2]]
    d <- sapply(ALGS, function(a) cohen_d(A[, a], B[, a]))
    tibble::tibble(
      parameter = chosen$parameter[j], family = chosen$family[j],
      x_a = chosen$x_a[j], x_b = chosen$x_b[j],
      n_scar = N_EVAL[k], algorithm = ALGS,
      mean_a = colMeans(A), sd_a = apply(A, 2, stats::sd),
      mean_b = colMeans(B), sd_b = apply(B, 2, stats::sd),
      d = d, ratio = d / d[["raw"]], n_cores = N_CORES)
  }))
}))

save_result(tbl, "effect_size_rarefied.csv", "rarefied")

cat("\nCohen's d between the two settings, and the rarefied index's share of it:\n")
print(as.data.frame(tbl %>%
  transmute(parameter, levels = sprintf("%g vs %g", x_a, x_b), n_scar, algorithm,
            d = round(d, 3), ratio = round(ratio, 3))),
  row.names = FALSE)
r3 <- tbl$ratio[tbl$algorithm == "rarefied"]
cat(sprintf("\nrarefied d / raw d: %.3f - %.3f\n", min(r3), max(r3)))
