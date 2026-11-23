# null_anchors.R -- closed forms of the random-core model checked against a
# large simulation through the project's own parameter code; the run stops if
# one fails, because every random interval uses the same harness.
#
#   SPI  E[SPI^2] = 1/n exactly for n unit vectors uniform on S^2, checked as
#        sqrt(E[SPI^2]) = n^(-1/2) at n = 5, 12, 30
#   n -> Inf  T -> I/3: lam1 = lam2 = lam3 = 1/3, ER -> 0, IR -> 1
#   CPI, PRA  per scar, directions uniform on S^2, start off the centre: the
#        projected azimuth is uniform, so CPI ~ U(0, 180), mean 90 deg and Gini
#        mean difference 180/3 = 60 deg; |sin PRA| ~ U(0, 1), so the PRA
#        distribution function is sin(t), mean pi/2 - 1 rad and Gini mean
#        difference 2 * int sin(t) (1 - sin(t)) dt = 2 - pi/2 rad. A core mean or
#        GMD has the same expectation at any number of scars.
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
  spi <- vapply(seq_len(N_SPI), function(i) {
    V <- rand_unit(n)
    par_fabric(V)[["SPI"]]   # the SPI arithmetic of spharmlithic::compute_spi() (R/null_model.R)
  }, numeric(1))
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

# per-scar CPI and PRA of random directions; batch means give the estimate
# and its Monte Carlo SE (drawn after the rows above, which keep their stream)
N_ANG_BATCH <- 20L
N_ANG       <- 10000L
ang <- t(vapply(seq_len(N_ANG_BATCH), function(b) {
  a <- ring_angles(.pos_ring(N_ANG), rand_unit(N_ANG), RING_CENTRE, RING_NORMAL)
  c(CPI_mean = mean(a$cpi, na.rm = TRUE), CPI_GMD = gini_md(a$cpi),
    PRA_mean = mean(a$pra), PRA_GMD = gini_md(a$pra))
}, numeric(4)))
ANG_ANALYTIC <- c(CPI_mean = 90, CPI_GMD = 60, PRA_mean = (pi / 2 - 1) * 180 / pi,
                  PRA_GMD = (2 - pi / 2) * 180 / pi)
ANG_LABEL <- c(CPI_mean = "CPI per scar, random directions: mean (deg)",
               CPI_GMD  = "CPI per scar, random directions: Gini mean difference (deg)",
               PRA_mean = "PRA per scar, random directions: mean (deg)",
               PRA_GMD  = "PRA per scar, random directions: Gini mean difference (deg)")
for (q in names(ANG_ANALYTIC))
  add(ANG_LABEL[[q]], ANG_ANALYTIC[[q]], mean(ang[, q]),
      sprintf("%d batches of %d scars", N_ANG_BATCH, N_ANG),
      mc_se = stats::sd(ang[, q]) / sqrt(N_ANG_BATCH))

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
