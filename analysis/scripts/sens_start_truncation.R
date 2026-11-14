# sens_start_truncation.R -- sensitivity (supplementary S8.3): a truncated
# scar start (the recorded start lies down the scar from where the removal
# began) and the CPI / PRA results. Rerun of the first-round analysis of
# 2026-10-20.
#
# Sample: the 26 EXP peripheral cores (Levallois 21, Discoid 5), reference of
# scar_angles.R (outline_basis(outline_path(id), 64): area centroid, best-fit
# plane). Each scar is affected with probability f; an affected scar has its
# start moved along its own removal direction, S' = S + u L v_hat (u ~ U(0,
# 0.5)); v_hat, centre and plane unchanged. f = 0.1, 0.2, 0.3, 0.5, 200
# replicates each. Per replicate: per-scar CPI, PRA, core mean and GMD, Welch t
# Levallois minus Discoid for the 4 measures, and the mean change of the core
# values in each class.
# f = 0 must reproduce cpi_pra_descriptive.csv, the per-scar angles and lengths
# and the Levallois - Discoid Welch tests (tbl-angles).
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines/;
#         results/scar_angles/cpi_per_scar.csv, results/angle_summary/cpi_pra_descriptive.csv
# Output: results/sens_start_truncation/trunc_levdisc.csv, trunc_class_shift.csv
# Seed  : PROJECT_SEED + 1800000 + 1000 i + r before replicate r of setting i
#         (f = F_AFF[i]); then a U(0, 1) draw for every scar (affected when
#         below f), then u for every scar; scars in the order of
#         cpi_pra_descriptive.csv and, within a core, of the scar table

source("analysis/scripts/setup.R")
OUT <- "sens_start_truncation"

F_AFF   <- c(0.1, 0.2, 0.3, 0.5)
U_MAX   <- 0.5
N_REP_T <- 200L
SEED_T  <- PROJECT_SEED + 1800000L
CLASSES <- c("Levallois", "Discoid")

specs <- specimen_vectors(read_scar_orientation())
cp_desc <- sens_read("angle_summary", "cpi_pra_descriptive.csv")
cp_desc <- cp_desc[cp_desc$assemblage == "EXP", ]
cores <- data.frame(ID = cp_desc$ID, class = cp_desc$class)
stopifnot(nrow(cores) == 26L, sum(cores$class == "Levallois") == 21L, sum(cores$class == "Discoid") == 5L)
geo <- lapply(cores$ID, function(id) {
  sp <- specs[[id]]
  ob <- outline_basis(outline_path(id), 64L)
  list(S = sp$S, V = sp$v_hat, L = sp$L, centre = ob$centroid_area, normal = ob$normal)
})
n_sc <- vapply(geo, function(g) nrow(g$V), 1L)
N_SCARS <- sum(n_sc)
core_of <- rep(seq_along(geo), n_sc)
S_ALL <- do.call(rbind, lapply(geo, `[[`, "S"))
V_ALL <- do.call(rbind, lapply(geo, `[[`, "V"))
L_ALL <- unlist(lapply(geo, `[[`, "L"))

scar_angles_of <- function(S_all) {
  Sl <- split.data.frame(S_all, core_of)
  a <- lapply(seq_along(geo), function(k) ring_angles(Sl[[k]], geo[[k]]$V, geo[[k]]$centre, geo[[k]]$normal))
  list(cpi = unlist(lapply(a, `[[`, "cpi")), pra = unlist(lapply(a, `[[`, "pra")))
}
core_values <- function(ang) {
  v <- t(vapply(seq_along(geo), function(k) {
    i <- core_of == k
    ring_angle_summary(ang$cpi[i], ang$pra[i])[SENS_MEAS]
  }, numeric(length(SENS_MEAS))))
  data.frame(ID = cores$ID, class = cores$class, v, check.names = FALSE)
}
class_shift <- function(cv, cv0) do.call(rbind, lapply(CLASSES, function(cl) {
  i <- cv$class == cl
  data.frame(class = cl, measure = SENS_MEAS, value = colMeans(cv[i, SENS_MEAS] - cv0[i, SENS_MEAS]))
}))
lev_disc <- function(cv) do.call(rbind, lapply(SENS_MEAS, function(m) {
  a <- cv[[m]][cv$class == "Levallois"]; b <- cv[[m]][cv$class == "Discoid"]
  data.frame(measure = m, diff = mean(a) - mean(b), p = stats::t.test(a, b)$p.value)
}))

# ---- f = 0 -------------------------------------------------------------------------
ang0 <- scar_angles_of(S_ALL)
cv0 <- core_values(ang0)
sens_check(all(vapply(SENS_MEAS, function(m) sens_near(cv0[[m]], cp_desc[[m]]), TRUE)),
      "f = 0: core CPI/PRA mean and GMD = cpi_pra_descriptive.csv (26 EXP cores)")
ps <- sens_read("scar_angles", "cpi_per_scar.csv")
sens_check(all(vapply(seq_along(geo), function(k) {
  r <- ps[ps$ID == cores$ID[k], ]; i <- core_of == k
  sens_near(ang0$cpi[i], r$CPI) && sens_near(ang0$pra[i], r$PRA) && sens_near(L_ALL[i], r$L)
}, TRUE)), sprintf("f = 0: per-scar CPI, PRA, L = cpi_per_scar.csv (%d scars)", N_SCARS))
t0 <- lev_disc(cv0)
for (m in SENS_MEAS)
  sens_check(sens_near(t0$p[t0$measure == m],
             stats::t.test(cp_desc[[m]][cp_desc$class == "Levallois"], cp_desc[[m]][cp_desc$class == "Discoid"])$p.value),
        sprintf("f = 0: Levallois - Discoid Welch p of %s = tbl-angles", m))

# ---- truncation ----------------------------------------------------------------------
runs <- lapply(seq_along(F_AFF), function(i) lapply(seq_len(N_REP_T), function(r) {
  set.seed(SEED_T + 1000L * i + r)
  hit <- stats::runif(N_SCARS) < F_AFF[i]
  u <- stats::runif(N_SCARS, 0, U_MAX)
  S1 <- S_ALL + (hit * u * L_ALL) * V_ALL
  cv <- core_values(scar_angles_of(S1))
  list(shift = class_shift(cv, cv0), cmp = lev_disc(cv))
}))

levdisc <- rbind(
  data.frame(f = 0, measure = t0$measure, diff_median = t0$diff, diff_q025 = t0$diff, diff_q975 = t0$diff,
             p_median = t0$p, pct_p_lt_05 = 100 * (t0$p < 0.05), replicates = 1L),
  do.call(rbind, lapply(seq_along(F_AFF), function(i) {
    d <- sapply(runs[[i]], function(x) x$cmp$diff); pp <- sapply(runs[[i]], function(x) x$cmp$p)
    qd <- t(apply(d, 1, sens_q3))
    data.frame(f = F_AFF[i], measure = SENS_MEAS, diff_median = qd[, 1], diff_q025 = qd[, 2], diff_q975 = qd[, 3],
               p_median = apply(pp, 1, stats::median), pct_p_lt_05 = 100 * rowMeans(pp < 0.05),
               replicates = N_REP_T)
  })))
save_result(levdisc, "trunc_levdisc.csv", OUT)
print(levdisc, row.names = FALSE, digits = 4)

cm0 <- do.call(rbind, lapply(CLASSES, function(cl)
  data.frame(class = cl, measure = SENS_MEAS, value = colMeans(cv0[cv0$class == cl, SENS_MEAS]))))
cshift <- do.call(rbind, lapply(seq_along(F_AFF), function(i) {
  vals <- sapply(runs[[i]], function(x) x$shift$value)
  qq <- t(apply(vals, 1, sens_q3))
  data.frame(f = F_AFF[i], class = cm0$class, measure = cm0$measure, baseline_class_mean = cm0$value,
             mean_shift_avg = rowMeans(vals), mean_shift_median = qq[, 1], mean_shift_q025 = qq[, 2],
             mean_shift_q975 = qq[, 3])
}))
rownames(cshift) <- NULL
save_result(cshift, "trunc_class_shift.csv", OUT)
print(cshift, row.names = FALSE, digits = 4)
