# R/null_model/gradient_compute.R
# -----------------------------------------------------------------------------
# Turn generated gradient scars into the five parameters, through the project's
# own code path, and run one (family, step) job of the simulation.
#
# THE CODE PATH. Each configuration is written as the same Start/End table the
# real data arrive in and passed through derive_scar_vectors() (R/utils/
# geometry.R) -- the function every parameter script uses. Then:
#   SPI, ER, IR   par_fabric(v_hat)                   as fabric.R
#   CPI, PRA          ring_angles(S, v_hat, centre, n)    as cpi.R / pra.R,
#                     median over scars
# The only substitution: the synthetic core has no .igs outline, so the
# outline centre and normal are supplied exactly (origin, +z).
#
# Sourced by 22_gradients_simulate.R and by its parallel workers, and by the
# figure stages that recompute a thumbnail's own values.
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))
source(here::here("R", "null_model", "gradient_generator.R"))

R_REAL   <- 200L        # independent 40-scar realisations per gradient step
D_DRAWS  <- 300L        # draws per step
N_MATRIX <- 20L         # scars per draw: the n of the response matrix and the strips

gradient_params <- function(S, V) {
  g <- data.frame(Start_X = S[, 1], Start_Y = S[, 2], Start_Z = S[, 3],
                  End_X = S[, 1] + V[, 1], End_Y = S[, 2] + V[, 2],
                  End_Z = S[, 3] + V[, 3])
  sp <- derive_scar_vectors(g)
  fab <- par_fabric(sp$v_hat)
  ra <- ring_angles(sp$S, sp$v_hat, RING_CENTRE, RING_NORMAL)
  c(SPI = fab[["SPI"]], ER = fab[["ER"]], IR = fab[["IR"]],
    CPI = stats::median(ra$cpi, na.rm = TRUE),
    PRA = stats::median(ra$pra, na.rm = TRUE))
}

.summarise_draws <- function(vals, family, step, x, n) {
  dplyr::bind_rows(lapply(colnames(vals), function(p) {
    v <- vals[, p]
    tibble::tibble(family = family, step = step, x = x, n = n, parameter = p,
                   median = stats::median(v, na.rm = TRUE),
                   q25 = unname(stats::quantile(v, 0.25, na.rm = TRUE)),
                   q75 = unname(stats::quantile(v, 0.75, na.rm = TRUE)),
                   n_draws = sum(!is.na(v)))
  }))
}

# One (family, step): D_DRAWS draws, each one of the R_REAL 40-scar
# realisations at random with a random N_MATRIX of its scars kept.
run_gradient_job <- function(family, step) {
  x <- gradient_steps(family)[step]
  reals <- lapply(seq_len(R_REAL), function(r) gradient_realisation(family, step, r))

  set.seed(gradient_seed(family, step, 0L, "subsample"))
  vals <- t(vapply(seq_len(D_DRAWS), function(d) {
    rr <- reals[[sample.int(R_REAL, 1L)]]
    idx <- sample.int(GRADIENT_N, N_MATRIX)
    gradient_params(rr$S[idx, , drop = FALSE], rr$V[idx, , drop = FALSE])
  }, numeric(length(PARAMS))))

  list(curves = .summarise_draws(vals, family, step, x, N_MATRIX),
       draws20 = tibble::as_tibble(vals) %>%
         dplyr::mutate(family = family, step = step, x = x,
                       draw = dplyr::row_number()))
}
