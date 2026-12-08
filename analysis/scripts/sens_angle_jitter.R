# sens_angle_jitter.R -- sensitivity (supplementary S8.2): an error in the
# recorded flaking direction, and the CPI / PRA results built on it. Rerun of
# the first-round analysis of 2026-10-11, with the comparisons cut to EXP
# Levallois vs EXP Discoid and the Sandinggai peripheral cores read as ranges.
#
# Sample: the 26 EXP peripheral cores (Levallois 21, Discoid 5) and the 13
# Sandinggai cores classified as centripetal (class "SDG peripheral"), reference of scar_angles.R (centre = area
# centroid of the outline, plane = its best-fit plane; outline_basis(, 64)).
# Perturbation of each scar, independently (as the first round): deflection
# theta = |z| sigma (z ~ N(0, 1)), azimuth psi ~ U(0, 2 pi) in the tangent plane
# of v_hat; v' = cos(theta) v_hat + sin(theta) (cos(psi) e1 + sin(psi) e2).
# Starts fixed, polarity never flipped. sigma = 5, 10, 15, 20 deg, 1000
# replicates each.
# Per replicate: per-scar CPI, PRA (ring_angles()), core mean and GMD
# (ring_angle_summary()); Welch t, Levallois minus Discoid, for the 4 measures;
# min and max over the 13 SDG cores of each measure; the realised
# deflection of every scar.
# sigma = 0 must reproduce cpi_pra_descriptive.csv, the per-scar angles and the
# Levallois - Discoid Welch tests (tbl-angles).
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines.csv;
#         results/scar_angles/cpi_per_scar.csv, sdg_cpi_pra_per_scar.csv,
#         results/angle_summary/cpi_pra_descriptive.csv
# Output: results/sens_angle_jitter/jitter_levdisc.csv, jitter_realized.csv,
#         jitter_sdg_ranges.csv, jitter_class_shift.csv
# Seed  : PROJECT_SEED + 1700000 + 1000 i + r before replicate r of setting i
#         (sigma = 5 i); then z for every scar, then psi for every scar, scars
#         in the order of cpi_pra_descriptive.csv (EXP then SDG) and, within a
#         core, of the scar table

source("analysis/scripts/setup.R")
OUT <- "sens_angle_jitter"

SIGMA   <- c(5, 10, 15, 20)
N_REP_J <- 1000L
SEED_J  <- PROJECT_SEED + 1700000L
CLASSES <- c("EXP Levallois", "EXP Discoid", "SDG peripheral")

specs <- specimen_vectors(read_scar_orientation())
cp_desc <- sens_read("angle_summary", "cpi_pra_descriptive.csv")
cores <- data.frame(ID = cp_desc$ID,
                    class = ifelse(cp_desc$assemblage == "EXP", paste("EXP", cp_desc$class), "SDG peripheral"))
stopifnot(nrow(cores) == 39L, sum(cores$class == "EXP Levallois") == 21L,
          sum(cores$class == "EXP Discoid") == 5L, sum(cores$class == "SDG peripheral") == 13L)
geo <- lapply(cores$ID, function(id) {
  sp <- specs[[id]]
  ob <- outline_basis(id, 64L)
  list(S = sp$S, V = sp$v_hat, centre = ob$centroid_area, normal = ob$normal)
})
n_sc <- vapply(geo, function(g) nrow(g$V), 1L)
N_SCARS <- sum(n_sc)
core_of <- rep(seq_along(geo), n_sc)

core_values <- function(Vlist) {
  v <- t(vapply(seq_along(geo), function(k) {
    a <- ring_angles(geo[[k]]$S, Vlist[[k]], geo[[k]]$centre, geo[[k]]$normal)
    ring_angle_summary(a$cpi, a$pra)[SENS_MEAS]
  }, numeric(length(SENS_MEAS))))
  data.frame(ID = cores$ID, class = cores$class, v, check.names = FALSE)
}
lev_disc <- function(cv) do.call(rbind, lapply(SENS_MEAS, function(m) {
  a <- cv[[m]][cv$class == "EXP Levallois"]; b <- cv[[m]][cv$class == "EXP Discoid"]
  tt <- stats::t.test(a, b)
  data.frame(measure = m, diff = mean(a) - mean(b), p = tt$p.value)
}))
sdg_range <- function(cv) {
  s <- cv[cv$class == "SDG peripheral", ]
  data.frame(measure = SENS_MEAS, min = vapply(SENS_MEAS, function(m) min(s[[m]]), 0),
             max = vapply(SENS_MEAS, function(m) max(s[[m]]), 0))
}
class_means <- function(cv) do.call(rbind, lapply(CLASSES, function(cl)
  data.frame(class = cl, measure = SENS_MEAS, value = colMeans(cv[cv$class == cl, SENS_MEAS]))))

# ---- sigma = 0 -------------------------------------------------------------------------
cv0 <- core_values(lapply(geo, `[[`, "V"))
sens_check(all(vapply(SENS_MEAS, function(m) sens_near(cv0[[m]], cp_desc[[m]]), TRUE)),
      "sigma = 0: core CPI/PRA mean and GMD = cpi_pra_descriptive.csv (39 cores)")
ps <- rbind(sens_read("scar_angles", "cpi_per_scar.csv")[, c("ID", "CPI", "PRA")],
            filter_sdg(sens_read("scar_angles", "sdg_cpi_pra_per_scar.csv"))[, c("ID", "CPI", "PRA")])
sens_check(all(vapply(seq_along(geo), function(k) {
  a <- ring_angles(geo[[k]]$S, geo[[k]]$V, geo[[k]]$centre, geo[[k]]$normal)
  r <- ps[ps$ID == cores$ID[k], ]
  sens_near(a$cpi, r$CPI) && sens_near(a$pra, r$PRA)
}, TRUE)), sprintf("sigma = 0: per-scar CPI and PRA = cpi_per_scar.csv / sdg_cpi_pra_per_scar.csv (%d scars)", N_SCARS))
ld0 <- lev_disc(cv0)
for (m in SENS_MEAS) {
  e <- function(cl) cp_desc[[m]][cp_desc$assemblage == "EXP" & cp_desc$class == cl]
  sens_check(sens_near(ld0$p[ld0$measure == m], stats::t.test(e("Levallois"), e("Discoid"))$p.value),
        sprintf("sigma = 0: Levallois - Discoid Welch p of %s = tbl-angles", m))
}
rg0 <- sdg_range(cv0)

# ---- perturbation (as the first round) ------------------------------------------------------
tangent_basis <- function(V) {
  A <- matrix(c(1, 0, 0), nrow(V), 3, byrow = TRUE)
  near_x <- abs(V[, 1]) > 0.9
  A[near_x, ] <- matrix(c(0, 1, 0), sum(near_x), 3, byrow = TRUE)
  e1 <- A - rowSums(A * V) * V
  e1 <- e1 / sqrt(rowSums(e1^2))
  e2 <- cbind(V[, 2] * e1[, 3] - V[, 3] * e1[, 2], V[, 3] * e1[, 1] - V[, 1] * e1[, 3],
              V[, 1] * e1[, 2] - V[, 2] * e1[, 1])
  list(e1 = e1, e2 = e2)
}
V_ALL <- do.call(rbind, lapply(geo, `[[`, "V"))
TB <- tangent_basis(V_ALL)
runs <- lapply(seq_along(SIGMA), function(i) lapply(seq_len(N_REP_J), function(r) {
  set.seed(SEED_J + 1000L * i + r)
  z <- stats::rnorm(N_SCARS)
  psi <- stats::runif(N_SCARS, 0, 2 * pi)
  theta <- abs(z) * SIGMA[i] * pi / 180
  Vp <- cos(theta) * V_ALL + sin(theta) * (cos(psi) * TB$e1 + sin(psi) * TB$e2)
  # realised deflection = angle between v_hat and v'
  real <- acos(pmin(1, rowSums(Vp * V_ALL) / sqrt(rowSums(Vp^2)))) * 180 / pi
  cv <- core_values(split.data.frame(Vp, core_of))
  list(theta = real, ld = lev_disc(cv), rg = sdg_range(cv), cm = class_means(cv))
}))

# ---- tables -----------------------------------------------------------------------------
levdisc <- rbind(
  data.frame(sigma = 0, measure = ld0$measure, diff_median = ld0$diff, diff_q025 = ld0$diff,
             diff_q975 = ld0$diff, p_median = ld0$p, pct_p_lt_05 = 100 * (ld0$p < 0.05), replicates = 1L),
  do.call(rbind, lapply(seq_along(SIGMA), function(i) {
    d <- sapply(runs[[i]], function(x) x$ld$diff); pp <- sapply(runs[[i]], function(x) x$ld$p)
    qd <- t(apply(d, 1, sens_q3))
    data.frame(sigma = SIGMA[i], measure = SENS_MEAS, diff_median = qd[, 1], diff_q025 = qd[, 2], diff_q975 = qd[, 3],
               p_median = apply(pp, 1, stats::median), pct_p_lt_05 = 100 * rowMeans(pp < 0.05),
               replicates = N_REP_J)
  })))
save_result(levdisc, "jitter_levdisc.csv", OUT)
print(levdisc, row.names = FALSE, digits = 4)

realized <- do.call(rbind, lapply(seq_along(SIGMA), function(i) {
  th <- unlist(lapply(runs[[i]], `[[`, "theta"))
  data.frame(sigma = SIGMA[i], scars = N_SCARS, replicates = N_REP_J, deflection_median = stats::median(th),
             deflection_q90 = unname(stats::quantile(th, 0.9)))
}))
save_result(realized, "jitter_realized.csv", OUT)
print(realized, row.names = FALSE, digits = 4)

sdg_rng <- rbind(
  data.frame(sigma = 0, measure = rg0$measure, min_median = rg0$min, min_q025 = rg0$min, min_q975 = rg0$min,
             max_median = rg0$max, max_q025 = rg0$max, max_q975 = rg0$max),
  do.call(rbind, lapply(seq_along(SIGMA), function(i) {
    mn <- sapply(runs[[i]], function(x) x$rg$min); mx <- sapply(runs[[i]], function(x) x$rg$max)
    a <- t(apply(mn, 1, sens_q3)); b <- t(apply(mx, 1, sens_q3))
    data.frame(sigma = SIGMA[i], measure = SENS_MEAS, min_median = a[, 1], min_q025 = a[, 2], min_q975 = a[, 3],
               max_median = b[, 1], max_q025 = b[, 2], max_q975 = b[, 3])
  })))
rownames(sdg_rng) <- NULL
save_result(sdg_rng, "jitter_sdg_ranges.csv", OUT)
print(sdg_rng, row.names = FALSE, digits = 4)

cm0 <- class_means(cv0)
cshift <- do.call(rbind, lapply(seq_along(SIGMA), function(i) {
  vals <- sapply(runs[[i]], function(x) x$cm$value)
  qq <- t(apply(vals - cm0$value, 1, sens_q3))
  data.frame(sigma = SIGMA[i], class = cm0$class, measure = cm0$measure, baseline = cm0$value,
             shift_median = qq[, 1], shift_q025 = qq[, 2], shift_q975 = qq[, 3])
}))
rownames(cshift) <- NULL
save_result(cshift, "jitter_class_shift.csv", OUT)
