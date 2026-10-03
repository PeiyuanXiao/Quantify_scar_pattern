# R/null_model/01_analytic_anchors.R
# -----------------------------------------------------------------------------
# TASK A. Closed forms for the three baseline parameters under the isotropic null, each
# checked against a large simulation THROUGH THE PROJECT'S OWN CODE. If a row
# of the table below fails, the simulation harness is wrong and nothing
# downstream should be believed.
#
# THE ANCHORS
#
#   SPI       For n unit vectors uniform on S^2, E|sum v|^2 = n (cross terms
#             vanish), so E[SPI^2] = E|mean v|^2 = 1/n EXACTLY and
#             SPI ~ n^(-1/2). The check below is on sqrt(E[SPI^2]), which is
#             the exact identity; E[SPI] itself is slightly below n^(-1/2) by
#             Jensen and is reported beside it.
#
#   n -> Inf  T -> I/3, so lam1 = lam2 = lam3 = 1/3 and
#             ER = 1 - lam2/lam1 -> 0,  IR = lam3/lam1 -> 1.
#
# Output: results/null_model/analytic_check.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

TOL_REL <- 0.01          # 1% relative disagreement fails a row
N_SPI   <- 50000L        # replicates behind the SPI identity
N_ASYM  <- 20000L        # the n -> Inf checks, one huge specimen each

set.seed(SEED + 900L)       # its own stream, clear of 02 (SEED) and 10 (SEED + n)
t0 <- proc.time()[["elapsed"]]

rows <- list()
add <- function(quantity, analytic, simulated, note = "", mc_se = NA_real_) {
  rows[[length(rows) + 1L]] <<- tibble::tibble(
    quantity = quantity, analytic = analytic, simulated = simulated,
    abs_diff = simulated - analytic,
    rel_diff = if (abs(analytic) > 1e-12) (simulated - analytic) / abs(analytic) else NA_real_,
    mc_se = mc_se,
    mc_z = if (is.na(mc_se) || mc_se <= 0) NA_real_ else (simulated - analytic) / mc_se,
    pass = is.na(abs_diff) | abs(simulated - analytic) <=
             TOL_REL * max(abs(analytic), 1e-9),
    note = note)
}

# --- SPI: sqrt(E[SPI^2]) = n^(-1/2), at three counts -------------------------
for (n in c(5L, 12L, 30L)) {
  spi <- vapply(seq_len(N_SPI), function(i) par_fabric(rand_unit(n))[["SPI"]],
                numeric(1))
  m2 <- mean(spi^2)
  se <- stats::sd(spi^2) / sqrt(N_SPI) / (2 * sqrt(m2))
  add(sprintf("SPI  sqrt(E[SPI^2]), n = %d", n), n^(-0.5), sqrt(m2),
      sprintf("E[SPI] = %.4f (below n^-1/2 by Jensen)", mean(spi)), mc_se = se)
}

# --- the n -> Inf eigenvalue limits ------------------------------------------
V_asym <- rand_unit(N_ASYM)
f <- par_fabric(V_asym)
add("ER     n -> Inf", 0, f[["ER"]], sprintf("n = %d", N_ASYM))
add("IR       n -> Inf", 1, f[["IR"]], sprintf("n = %d", N_ASYM))

e <- eig_desc(orientation_tensor(V_asym))
for (k in 1:3) add(sprintf("lambda%d  n -> Inf", k), 1/3, e$lam[k], "T -> I/3")

chk <- dplyr::bind_rows(rows)
# the n -> Inf rows are approached, not attained, so they are judged on an
# absolute tolerance scaled by the Monte Carlo rate 1/sqrt(n)
asym <- grepl("n -> Inf", chk$quantity)
chk$pass[asym] <- abs(chk$abs_diff[asym]) <= 6 / sqrt(N_ASYM)

cat(sprintf("=== Task A: analytic anchors vs simulation (%.1f s) ===\n",
            proc.time()[["elapsed"]] - t0))
print(as.data.frame(chk[, c("quantity", "analytic", "simulated",
                            "abs_diff", "rel_diff", "mc_z", "pass")]),
      row.names = FALSE, digits = 5)

readr::write_csv(chk, NULL_DIR("analytic_check.csv"))
cat(sprintf("  wrote %s\n", fs_rel(NULL_DIR("analytic_check.csv"))))

if (!all(chk$pass)) {
  stop("ANALYTIC/SIMULATED MISMATCH in: ",
       paste(chk$quantity[!chk$pass], collapse = "; "),
       " -- fix before running 02/03.", call. = FALSE)
}
cat(sprintf("  %d/%d anchors pass.
", sum(chk$pass), nrow(chk)))
