# ir_pra_gradients.R -- IR and the per-scar PRA along the out-of-plane spread
# (filling) and plunge gradients. The draws are those of the gradient
# simulation, made as run_gradient_job() (R/gradient_compute.R) makes them: the
# same R_REAL 40-scar realisations of gradient_realisation(), the same subsample
# seed and the same order of sampling (one realisation, then N_MATRIX of its
# scars, D_DRAWS times). For each draw: IR from par_fabric(), and the mean and
# the Gini mean difference (gini_md(), as in the core summaries of CPI and PRA)
# of the per-scar PRA of ring_angles() (RING_CENTRE, RING_NORMAL). The medians
# of IR and of the PRA mean must equal those of
# results/gradients/gradient_curves.csv; the run stops if one differs.
#
# Input : results/gradients/gradient_curves.csv (the reproduction check)
# Output: results/ir_pra_gradients/ir_pra_gradients.csv (median and IQR of the
#         draws per family x step x parameter: IR, PRA_mean, PRA_GMD)
# Seed  : gradient_seed(family, step, r, stream), from GRADIENT_SEED, as gradients.R

source("analysis/scripts/setup.R")
OUT <- "ir_pra_gradients"
FAMILIES   <- c("filling", "plunge")
PARAMS_OUT <- c("IR", "PRA_mean", "PRA_GMD")

# IR, PRA mean and PRA GMD of one draw; the scars pass through the same steps
# as in gradient_params()
ir_pra_params <- function(S, V) {
  g <- data.frame(Start_X = S[, 1], Start_Y = S[, 2], Start_Z = S[, 3],
                  End_X = S[, 1] + V[, 1], End_Y = S[, 2] + V[, 2],
                  End_Z = S[, 3] + V[, 3])
  sp <- derive_scar_vectors(g)
  fab <- par_fabric(sp$v_hat)
  ra <- ring_angles(sp$S, sp$v_hat, RING_CENTRE, RING_NORMAL)
  c(IR = fab[["IR"]], PRA_mean = mean(ra$pra, na.rm = TRUE), PRA_GMD = gini_md(ra$pra))
}

# one (family, step): the draws of run_gradient_job()
ir_pra_job <- function(family, step) {
  x <- gradient_steps(family)[step]
  reals <- lapply(seq_len(R_REAL), function(r) gradient_realisation(family, step, r))

  set.seed(gradient_seed(family, step, 0L, "subsample"))
  vals <- t(vapply(seq_len(D_DRAWS), function(d) {
    rr <- reals[[sample.int(R_REAL, 1L)]]
    idx <- sample.int(GRADIENT_N, N_MATRIX)
    ir_pra_params(rr$S[idx, , drop = FALSE], rr$V[idx, , drop = FALSE])
  }, numeric(length(PARAMS_OUT))))
  .summarise_draws(vals, family, step, x, N_MATRIX)
}

res <- dplyr::bind_rows(lapply(FAMILIES, function(f)
  dplyr::bind_rows(par_lapply(seq_along(gradient_steps(f)), function(s) ir_pra_job(f, s)))))
stopifnot(all(res$n_draws == D_DRAWS),
          nrow(res) == length(PARAMS_OUT) * sum(lengths(lapply(FAMILIES, gradient_steps))))
res <- dplyr::select(res, family, step, x, n, parameter, median, q25, q75)

# reproduction: the medians of IR and of the PRA mean against gradient_curves.csv,
# (family, step) by (family, step)
curves <- utils::read.csv(here::here("results", "gradients", "gradient_curves.csv"))
ref <- curves[curves$family %in% FAMILIES & curves$parameter %in% c("IR", "PRA"),
              c("family", "step", "x", "parameter", "median")]
ref$parameter[ref$parameter == "PRA"] <- "PRA_mean"
chk <- merge(as.data.frame(res[res$parameter %in% c("IR", "PRA_mean"),
                               c("family", "step", "x", "parameter", "median")]),
             ref, by = c("family", "step", "parameter"), suffixes = c("", "_curves"),
             all = TRUE)
stopifnot(nrow(chk) == 2L * sum(lengths(lapply(FAMILIES, gradient_steps))),
          !anyNA(chk))
chk$equal <- mapply(function(a, b) isTRUE(all.equal(a, b)), chk$median, chk$median_curves) &
  mapply(function(a, b) isTRUE(all.equal(a, b)), chk$x, chk$x_curves)
if (!all(chk$equal)) {
  print(chk[!chk$equal, ], row.names = FALSE)
  stop("IR or PRA mean medians differ from results/gradients/gradient_curves.csv")
}
cat(sprintf(paste0("  IR and PRA mean medians equal gradient_curves.csv at all %d ",
                   "(family, step) pairs of each\n"), nrow(chk) / 2L))
save_result(res, "ir_pra_gradients.csv", OUT)

# the two readings the text sets side by side: where IR peaks on the plunge
# gradient, and the last step of the out-of-plane spread gradient
wide <- tidyr::pivot_wider(res[c("family", "step", "x", "parameter", "median")],
                           names_from = parameter, values_from = median)
pk  <- wide[wide$family == "plunge", ];  pk  <- pk[which.max(pk$IR), ]
end <- wide[wide$family == "filling", ]; end <- end[which.max(end$step), ]
cat("  medians where IR peaks on the plunge gradient, and at the end of the filling gradient:\n")
print(as.data.frame(rbind(pk, end)), row.names = FALSE)