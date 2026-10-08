# null_anchors.R -- closed forms of the random-core model checked against a
# large simulation through the project's own parameter code; the run stops if
# one fails, because every random interval uses the same harness.
#
#   SPI  E[SPI^2] = 1/n exactly for n unit vectors uniform on S^2, checked as
#        sqrt(E[SPI^2]) = n^(-1/2) at n = 5, 12, 30
#   n -> Inf  T -> I/3: lam1 = lam2 = lam3 = 1/3, ER -> 0, IR -> 1
#
# Input : none
# Output: results/null_anchors/analytic_check.csv
# Seed  : SEED + 900

source("analysis/scripts/setup.R")

TOL_REL <- 0.01          # 1% relative disagreement fails a row
N_SPI   <- 50000L        # replicates behind the SPI identity
N_ASYM  <- 20000L        # the n -> Inf checks, one huge specimen each

set.seed(SEED + 900L)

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

for (n in c(5L, 12L, 30L)) {
  spi <- vapply(seq_len(N_SPI), function(i) par_fabric(rand_unit(n))[["SPI"]],
                numeric(1))
  m2 <- mean(spi^2)
  se <- stats::sd(spi^2) / sqrt(N_SPI) / (2 * sqrt(m2))
  add(sprintf("SPI  sqrt(E[SPI^2]), n = %d", n), n^(-0.5), sqrt(m2),
      sprintf("E[SPI] = %.4f (below n^-1/2 by Jensen)", mean(spi)), mc_se = se)
}

V_asym <- rand_unit(N_ASYM)
f <- par_fabric(V_asym)
add("ER     n -> Inf", 0, f[["ER"]], sprintf("n = %d", N_ASYM))
add("IR       n -> Inf", 1, f[["IR"]], sprintf("n = %d", N_ASYM))

e <- eig_desc(orientation_tensor(V_asym))
for (k in 1:3) add(sprintf("lambda%d  n -> Inf", k), 1/3, e$lam[k], "T -> I/3")

chk <- dplyr::bind_rows(rows)
# the n -> Inf rows are approached, not attained: absolute tolerance on the
# Monte Carlo rate 1/sqrt(n)
asym <- grepl("n -> Inf", chk$quantity)
chk$pass[asym] <- abs(chk$abs_diff[asym]) <= 6 / sqrt(N_ASYM)

print(as.data.frame(chk[, c("quantity", "analytic", "simulated",
                            "abs_diff", "rel_diff", "mc_z", "pass")]),
      row.names = FALSE, digits = 5)
save_result(chk, "analytic_check.csv", "null_anchors")

if (!all(chk$pass)) {
  stop("ANALYTIC/SIMULATED MISMATCH in: ",
       paste(chk$quantity[!chk$pass], collapse = "; "), call. = FALSE)
}
cat(sprintf("  %d/%d anchors pass.\n", sum(chk$pass), nrow(chk)))
