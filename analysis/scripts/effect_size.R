# effect_size.R -- does reading a core three scars at a time cost power? For each
# index, two settings of its gradient family (gradient_generator.R) that differ
# in organisation; 1000 cores of each at 8 and at 20 scars (an n-scar core: a
# 40-scar realisation of which n scars are kept at random); Cohen d between the
# settings on the raw value and on the rarefied index (m = 3), and their ratio.
# The pair is chosen on a pilot run (400 cores at 20 scars per step): the
# smallest step gap with a raw d in 0.5-1.5, at that gap the d closest to 1.
#
# Input : none
# Output: results/effect_size/effect_size_rarefied.csv
# Seed  : PROJECT_SEED + 200000; pilot + 1000 x parameter + step; runs
#         + 100000 + 10000 x pair + 100 x n + setting

source("analysis/scripts/setup.R")

SEED_ES      <- PROJECT_SEED + 200000L
PILOT_CORES  <- 400L
N_CORES      <- 1000L
N_EVAL       <- c(8L, 20L)
D_TARGET     <- c(0.5, 1.5)

FAMILY <- c(SPI = "polarity", ER = "dispersion", IR = "filling")
PARAMS_ES <- names(FAMILY)

cohen_d <- function(a, b)
  abs(mean(a) - mean(b)) / sqrt((stats::var(a) + stats::var(b)) / 2)

# one n-scar core at gradient position x: 40 scars generated, n kept at random
draw_core <- function(family, x, n) {
  g <- generate_gradient(family, x, GRADIENT_N)
  i <- sample.int(GRADIENT_N, n)
  list(S = g$S[i, , drop = FALSE], V = g$V[i, , drop = FALSE])
}

display_x <- function(family, x) GRADIENTS[[family]]$display(x)

# ---- pilot: raw d at 20 scars for every pair of steps ---------------------------
pilot <- bind_rows(lapply(seq_along(PARAMS_ES), function(p) {
  par <- PARAMS_ES[p]; fam <- FAMILY[[par]]
  steps <- gradient_steps(fam)
  vals <- do.call(cbind, par_lapply(seq_along(steps), function(s) {
    set.seed(SEED_ES + 1000L * p + s)
    vapply(seq_len(PILOT_CORES), function(i)
      rarefied_indices(draw_core(fam, steps[s], 20L), m = 20L)[[paste0("rarefied_", par)]],
      numeric(1))
  }))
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
chosen <- bind_rows(lapply(PARAMS_ES, pick_pair))

# ---- the runs: 1000 cores per setting per scar count ------------------------------
ALGS <- c("raw", "rarefied")

runs <- par_lapply(seq_len(nrow(chosen)), function(j) {
  par <- chosen$parameter[j]; fam <- chosen$family[j]
  steps <- gradient_steps(fam)[c(chosen$step_a[j], chosen$step_b[j])]
  lapply(N_EVAL, function(n) {
    lapply(1:2, function(s) {
      set.seed(SEED_ES + 100000L + 10000L * j + 100L * n + s)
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
save_result(tbl, "effect_size_rarefied.csv", "effect_size")
