# sens_reference_frame.R -- sensitivity (supplementary S8.4): how far CPI and
# PRA depend on their reference frame, the centre and the plane of the core.
#
# Sample: the 26 EXP peripheral cores (Levallois 21, Discoid 5) and the 13
# Sandinggai cores classified as centripetal (class "SDG peripheral"), in the order of cpi_pra_descriptive.csv. Scar
# directions and starts never change; only the reference moves. Baseline =
# scar_angles.R: centre = area centroid of the outline (centroid_area), plane =
# best-fit plane of the 64 equal-arc-length landmarks (outline_basis(, 64)).
# e1, e2 = the in-plane axes of that plane; Rbar = mean distance from the 64
# landmarks to the baseline centre.
#
# Settings:
#   shift_5 / shift_10 / shift_20  centre moved in the plane by 5, 10, 20% of
#       Rbar, direction phi ~ U(0, 2 pi) drawn for every core independently;
#       plane unchanged; 200 replicates each
#   tilt_5 / tilt_10  normal turned by 5 or 10 deg towards an in-plane axis at
#       azimuth phi ~ U(0, 2 pi) (every core independently):
#       n' = cos(a) n + sin(a) (cos(phi) e1 + sin(phi) e2); centre unchanged;
#       200 replicates each
#   centre_vertices  centre = arithmetic mean of the outline vertices: (a1) the 64
#       equal-arc-length landmarks (= centroid_curve of outline_basis()), and
#       (a2) the points of the outline (data/raw/outlines.csv, the closing
#       point not repeated)
#   centre_starts    centre = centroid of all the core's scar starts (b)
# Per replicate: per-scar CPI and PRA (ring_angles()), core mean and GMD
# (ring_angle_summary()), the change of every core value from the baseline,
# Welch t Levallois minus Discoid for the 4 measures, min and max over the 13
# SDG cores, and the number of scars (of all 734) with CPI < 90 deg.
# The baseline must reproduce cpi_pra_descriptive.csv and the per-scar CPI/PRA.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines.csv;
#         results/angle_summary/cpi_pra_descriptive.csv,
#         results/scar_angles/cpi_per_scar.csv, sdg_cpi_pra_per_scar.csv
# Output: results/sens_reference_frame/frame_core_change.csv, frame_core_detail.csv,
#         frame_levdisc.csv, frame_sdg_ranges.csv, frame_cpi_lt90.csv,
#         frame_alt_centre_offset.csv, frame_cpi_mean_reps.csv (added
#         2026-11-13: the CPI mean of every core under every setting and
#         replicate, read by fig_sens_agreement.R and paper/_analysis.R)
# Seed  : centre shift, setting i (5, 10, 20% for i = 1, 2, 3), replicate r:
#         PROJECT_SEED + 2000000 + 1000 i + r, then phi for the 39 cores in
#         table order. Tilt, setting i (5, 10 deg for i = 1, 2):
#         PROJECT_SEED + 2100000 + 1000 i + r, then phi for the 39 cores. The
#         alternative centres have no random step.

source("analysis/scripts/setup.R")
OUT <- "sens_reference_frame"

SHIFT <- c(0.05, 0.10, 0.20)
TILT  <- c(5, 10)
N_REP <- 200L
SEED_SHIFT <- PROJECT_SEED + 2000000L
SEED_TILT  <- PROJECT_SEED + 2100000L
CLASSES <- c("EXP Levallois", "EXP Discoid", "SDG peripheral")

specs <- specimen_vectors(read_scar_orientation())
cp_desc <- sens_read("angle_summary", "cpi_pra_descriptive.csv")
cores <- data.frame(ID = cp_desc$ID,
                    class = ifelse(cp_desc$assemblage == "EXP", paste("EXP", cp_desc$class), "SDG peripheral"))
stopifnot(nrow(cores) == 39L)
geo <- lapply(cores$ID, function(id) {
  sp <- specs[[id]]
  ob <- outline_basis(id, 64L)
  B <- ob$plane$basis
  loop <- ob$loop
  if (all(abs(loop[nrow(loop), ] - loop[1, ]) < 1e-12)) loop <- loop[-nrow(loop), , drop = FALSE]
  list(S = sp$S, V = sp$v_hat, centre = ob$centroid_area, normal = ob$normal, e1 = B[1, ], e2 = B[2, ],
       Rbar = mean(sqrt(rowSums(sweep(ob$landmarks, 2, ob$centroid_area)^2))),
       c_landmarks = colMeans(ob$landmarks), c_curve = ob$centroid_curve, c_vertices = colMeans(loop), c_starts = colMeans(sp$S))
})
stopifnot(all(vapply(geo, function(g) abs(sum(g$e1 * g$normal)) < 1e-12 && abs(sum(g$e2 * g$normal)) < 1e-12 &&
                       abs(sum(g$e1 * g$e2)) < 1e-12, TRUE)),
          all(vapply(geo, function(g) sens_near(g$c_landmarks, g$c_curve), TRUE)))
n_sc <- vapply(geo, function(g) nrow(g$V), 1L)
N_SCARS <- sum(n_sc)
is_exp_scar <- rep(startsWith(cores$class, "EXP"), n_sc)

# ---- one reference -> everything reported --------------------------------------------
evaluate <- function(centres, normals) {
  a <- lapply(seq_along(geo), function(k) ring_angles(geo[[k]]$S, geo[[k]]$V, centres[[k]], normals[[k]]))
  cv <- t(vapply(a, function(x) ring_angle_summary(x$cpi, x$pra)[SENS_MEAS], numeric(4)))
  cpi <- unlist(lapply(a, `[[`, "cpi"))
  ld <- vapply(SENS_MEAS, function(m) {
    x <- cv[cores$class == "EXP Levallois", m]; y <- cv[cores$class == "EXP Discoid", m]
    c(mean(x) - mean(y), stats::t.test(x, y)$p.value)
  }, numeric(2))
  s <- cv[cores$class == "SDG peripheral", , drop = FALSE]
  list(cv = cv, ld_diff = ld[1, ], ld_p = ld[2, ], sdg_min = apply(s, 2, min), sdg_max = apply(s, 2, max),
       lt90_exp = sum(cpi[is_exp_scar] < 90, na.rm = TRUE), lt90_sdg = sum(cpi[!is_exp_scar] < 90, na.rm = TRUE),
       cpi_na = sum(is.na(cpi)), cpi = cpi, pra = unlist(lapply(a, `[[`, "pra")))
}
C0 <- lapply(geo, `[[`, "centre"); N0 <- lapply(geo, `[[`, "normal")
base <- evaluate(C0, N0)

sens_check(all(vapply(SENS_MEAS, function(m) sens_near(base$cv[, m], cp_desc[[m]]), TRUE)),
      "baseline: core CPI/PRA mean and GMD = cpi_pra_descriptive.csv (39 cores)")
ps <- rbind(sens_read("scar_angles", "cpi_per_scar.csv")[, c("ID", "CPI", "PRA")],
            filter_sdg(sens_read("scar_angles", "sdg_cpi_pra_per_scar.csv"))[, c("ID", "CPI", "PRA")])
ps <- ps[ps$ID %in% cores$ID, ]
ps <- ps[order(match(ps$ID, cores$ID)), ]
sens_check(sens_near(base$cpi, ps$CPI) && sens_near(base$pra, ps$PRA),
      sprintf("baseline: per-scar CPI and PRA = scar_angles tables (%d scars)", N_SCARS))
for (m in SENS_MEAS) {
  e <- function(cl) cp_desc[[m]][cp_desc$assemblage == "EXP" & cp_desc$class == cl]
  sens_check(sens_near(base$ld_p[[m]], stats::t.test(e("Levallois"), e("Discoid"))$p.value),
        sprintf("baseline: Levallois - Discoid Welch p of %s = tbl-angles", m))
}
cat(sprintf("  baseline scars with CPI < 90: EXP %d, SDG %d; CPI undefined: %d\n",
            base$lt90_exp, base$lt90_sdg, base$cpi_na))

# ---- the settings ---------------------------------------------------------------------
runs <- list()
for (i in seq_along(SHIFT)) {
  nm <- sprintf("shift_%d", round(100 * SHIFT[i]))
  runs[[nm]] <- lapply(seq_len(N_REP), function(r) {
    set.seed(SEED_SHIFT + 1000L * i + r)
    phi <- stats::runif(length(geo), 0, 2 * pi)
    Cs <- lapply(seq_along(geo), function(k) {
      g <- geo[[k]]
      g$centre + SHIFT[i] * g$Rbar * (cos(phi[k]) * g$e1 + sin(phi[k]) * g$e2)
    })
    evaluate(Cs, N0)
  })
}
for (i in seq_along(TILT)) {
  nm <- sprintf("tilt_%d", TILT[i])
  a <- TILT[i] * pi / 180
  runs[[nm]] <- lapply(seq_len(N_REP), function(r) {
    set.seed(SEED_TILT + 1000L * i + r)
    phi <- stats::runif(length(geo), 0, 2 * pi)
    Ns <- lapply(seq_along(geo), function(k) {
      g <- geo[[k]]
      cos(a) * g$normal + sin(a) * (cos(phi[k]) * g$e1 + sin(phi[k]) * g$e2)
    })
    evaluate(C0, Ns)
  })
}
runs[["centre_landmarks_a1"]] <- list(evaluate(lapply(geo, `[[`, "c_landmarks"), N0))
runs[["centre_vertices_a2"]]  <- list(evaluate(lapply(geo, `[[`, "c_vertices"), N0))
runs[["centre_starts_b"]]     <- list(evaluate(lapply(geo, `[[`, "c_starts"), N0))

# how far the alternative centres sit from the baseline centre, in the plane, / Rbar
off <- do.call(rbind, lapply(c("c_landmarks", "c_vertices", "c_starts"), function(w) {
  x <- vapply(geo, function(g) {
    d <- g[[w]] - g$centre
    sqrt(sum(d * g$e1)^2 + sum(d * g$e2)^2) / g$Rbar
  }, 0)
  do.call(rbind, lapply(CLASSES, function(cl) {
    v <- x[cores$class == cl]
    data.frame(centre = w, class = cl, offset_over_Rbar_median = stats::median(v), offset_over_Rbar_max = max(v))
  }))
}))
save_result(off, "frame_alt_centre_offset.csv", OUT)
print(off, row.names = FALSE, digits = 3)

# ---- tables -----------------------------------------------------------------------------
SETTINGS <- names(runs)
core_change <- do.call(rbind, lapply(SETTINGS, function(s) do.call(rbind, lapply(CLASSES, function(cl) {
  j <- cores$class == cl
  do.call(rbind, lapply(SENS_MEAS, function(m) {
    ch <- unlist(lapply(runs[[s]], function(x) x$cv[j, m] - base$cv[j, m]))
    qq <- sens_q3(ch)
    data.frame(setting = s, class = cl, measure = m, values = length(ch), change_median = qq[1],
               change_q025 = qq[2], change_q975 = qq[3], abs_change_max = max(abs(ch)))
  }))
}))))
rownames(core_change) <- NULL
save_result(core_change, "frame_core_change.csv", OUT)

# per core: the 97.5% quantile of |change| of each measure over the replicates
core_detail <- do.call(rbind, lapply(SETTINGS, function(s) {
  ch <- lapply(SENS_MEAS, function(m) abs(sapply(runs[[s]], function(x) x$cv[, m]) - base$cv[, m]))
  ch <- lapply(ch, function(x) matrix(x, nrow = length(geo)))
  data.frame(setting = s, ID = cores$ID, class = cores$class, n_scar = n_sc,
             CPI_mean_base = base$cv[, "CPI_mean"],
             abs_chg_q975_CPI_mean = apply(ch[[1]], 1, stats::quantile, 0.975, names = FALSE),
             abs_chg_q975_CPI_GMD = apply(ch[[2]], 1, stats::quantile, 0.975, names = FALSE),
             abs_chg_q975_PRA_mean = apply(ch[[3]], 1, stats::quantile, 0.975, names = FALSE),
             abs_chg_q975_PRA_GMD = apply(ch[[4]], 1, stats::quantile, 0.975, names = FALSE))
}))
save_result(core_detail, "frame_core_detail.csv", OUT)

# per core and replicate: the CPI mean (deg) under every setting, the baseline
# as setting "baseline", replicate 1; one column per core in table order (the
# order of cpi_pra_descriptive.csv), rounded to 1e-6 deg. Read by
# fig_sens_agreement.R and paper/_analysis.R.
cpi_reps <- rbind(
  data.frame(setting = "baseline", replicate = 1L, t(base$cv[, "CPI_mean"]), check.names = FALSE),
  do.call(rbind, lapply(SETTINGS, function(s) {
    m <- matrix(sapply(runs[[s]], function(x) x$cv[, "CPI_mean"]), nrow = length(geo))
    data.frame(setting = s, replicate = seq_len(ncol(m)), t(m), check.names = FALSE)
  })))
names(cpi_reps) <- c("setting", "replicate", cores$ID)
cpi_reps[cores$ID] <- round(cpi_reps[cores$ID], 6)
stopifnot(nrow(cpi_reps) == 1L + sum(lengths(runs)), !anyNA(cpi_reps),
          all(abs(unlist(cpi_reps[1, cores$ID]) - base$cv[, "CPI_mean"]) < 1e-6))
save_result(cpi_reps, "frame_cpi_mean_reps.csv", OUT)
top <- core_detail[core_detail$setting %in% c("shift_5", "shift_10", "tilt_5"), ]
top <- do.call(rbind, lapply(split(top, top$setting), function(d) head(d[order(-d$abs_chg_q975_CPI_mean), ], 5)))
print(top, row.names = FALSE, digits = 3)
print(core_change, row.names = FALSE, digits = 3)

levdisc <- rbind(
  data.frame(setting = "baseline", measure = SENS_MEAS, diff_median = base$ld_diff, diff_q025 = base$ld_diff,
             diff_q975 = base$ld_diff, p_median = base$ld_p, p_min = base$ld_p, p_max = base$ld_p,
             pct_p_lt_05 = 100 * (base$ld_p < 0.05), replicates = 1L),
  do.call(rbind, lapply(SETTINGS, function(s) {
    d <- sapply(runs[[s]], `[[`, "ld_diff"); p <- sapply(runs[[s]], `[[`, "ld_p")
    d <- matrix(d, nrow = 4); p <- matrix(p, nrow = 4)
    qd <- t(apply(d, 1, sens_q3))
    data.frame(setting = s, measure = SENS_MEAS, diff_median = qd[, 1], diff_q025 = qd[, 2], diff_q975 = qd[, 3],
               p_median = apply(p, 1, stats::median), p_min = apply(p, 1, min), p_max = apply(p, 1, max),
               pct_p_lt_05 = 100 * rowMeans(p < 0.05), replicates = ncol(p))
  })))
rownames(levdisc) <- NULL
save_result(levdisc, "frame_levdisc.csv", OUT)
print(levdisc, row.names = FALSE, digits = 4)

sdg_rng <- rbind(
  data.frame(setting = "baseline", measure = SENS_MEAS, min_median = base$sdg_min, min_q025 = base$sdg_min,
             min_q975 = base$sdg_min, max_median = base$sdg_max, max_q025 = base$sdg_max, max_q975 = base$sdg_max),
  do.call(rbind, lapply(SETTINGS, function(s) {
    mn <- matrix(sapply(runs[[s]], `[[`, "sdg_min"), nrow = 4); mx <- matrix(sapply(runs[[s]], `[[`, "sdg_max"), nrow = 4)
    a <- t(apply(mn, 1, sens_q3)); b <- t(apply(mx, 1, sens_q3))
    data.frame(setting = s, measure = SENS_MEAS, min_median = a[, 1], min_q025 = a[, 2], min_q975 = a[, 3],
               max_median = b[, 1], max_q025 = b[, 2], max_q975 = b[, 3])
  })))
rownames(sdg_rng) <- NULL
save_result(sdg_rng, "frame_sdg_ranges.csv", OUT)
print(sdg_rng, row.names = FALSE, digits = 4)

lt90 <- rbind(
  data.frame(setting = "baseline", exp_median = base$lt90_exp, exp_min = base$lt90_exp, exp_max = base$lt90_exp,
             sdg_median = base$lt90_sdg, sdg_min = base$lt90_sdg, sdg_max = base$lt90_sdg,
             all_median = base$lt90_exp + base$lt90_sdg, cpi_undefined_max = base$cpi_na, replicates = 1L),
  do.call(rbind, lapply(SETTINGS, function(s) {
    e <- vapply(runs[[s]], `[[`, 1L, "lt90_exp"); g <- vapply(runs[[s]], `[[`, 1L, "lt90_sdg")
    data.frame(setting = s, exp_median = stats::median(e), exp_min = min(e), exp_max = max(e),
               sdg_median = stats::median(g), sdg_min = min(g), sdg_max = max(g),
               all_median = stats::median(e + g), cpi_undefined_max = max(vapply(runs[[s]], `[[`, 1L, "cpi_na")),
               replicates = length(e))
  })))
save_result(lt90, "frame_cpi_lt90.csv", OUT)
print(lt90, row.names = FALSE)
