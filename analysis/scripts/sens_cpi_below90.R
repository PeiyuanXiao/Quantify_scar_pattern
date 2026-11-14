# sens_cpi_below90.R -- sensitivity (supplementary S8.4): every scar with
# CPI < 90 deg on the 26 EXP peripheral cores and the 18 Sandinggai peripheral
# cores, for checking by hand.
# A list only: nothing is judged or changed.
#
# CPI, PRA and the reference are those of scar_angles.R (centre = area centroid
# of the outline, plane = best-fit plane of the 64 landmarks). Per scar:
#   core, scar (index within the core, order of the scar table, = `scar` of the
#   scar_angles tables), Scar_ID of the workbook, class, CPI, PRA, L;
#   r_over_R: in the plane, r = distance from the centre to the projected start,
#     R = distance from the centre to the projected outline along the same
#     direction (ray from the centre through the start). n_cross = the number of
#     times that ray crosses the outline; with more than one crossing,
#     r_over_R uses the nearest crossing and r_over_R_far the farthest
#   start_to_outline_over_Rbar: 3D distance from the start to the outline
#     polyline / mean landmark radius (Rbar)
#   start and end coordinates as recorded in the workbook (read_scar_orientation(
#     apply_pose = FALSE)), and the same points in the analysis frame (pose
#     repairs applied; pose_repaired says whether the core has one)
# Sorted by CPI, smallest first.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines/;
#         results/angle_summary/cpi_pra_descriptive.csv, results/scar_angles/
# Output: results/sens_cpi_below90/cpi_below90.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "sens_cpi_below90"

raw_an <- read_scar_orientation()                      # analysis frame
raw_wb <- read_scar_orientation(apply_pose = FALSE)    # workbook coordinates
stopifnot(identical(raw_an$ID, raw_wb$ID), identical(raw_an$Scar_ID, raw_wb$Scar_ID))
specs <- specimen_vectors(raw_an)
cp_desc <- sens_read("angle_summary", "cpi_pra_descriptive.csv")
cls <- ifelse(cp_desc$assemblage == "EXP", paste("EXP", cp_desc$class), paste("SDG", cp_desc$type))
ps <- rbind(sens_read("scar_angles", "cpi_per_scar.csv")[, c("ID", "scar", "CPI", "PRA", "L")],
            filter_sdg(sens_read("scar_angles", "sdg_cpi_pra_per_scar.csv"))[, c("ID", "scar", "CPI", "PRA", "L")])

# distances along the ray from the origin at angle th to a closed 2D polygon P (first row = last)
ray_hits <- function(P, th) {
  d <- c(cos(th), sin(th))
  A <- P[-nrow(P), , drop = FALSE]; E <- P[-1, , drop = FALSE] - A
  den <- -d[1] * E[, 2] + d[2] * E[, 1]
  t <- (-A[, 1] * E[, 2] + A[, 2] * E[, 1]) / den
  s <- (d[1] * A[, 2] - d[2] * A[, 1]) / den
  ok <- abs(den) > 1e-15 & s >= 0 & s < 1 & t > 0
  sort(t[ok])
}

rows <- list()
for (k in seq_len(nrow(cp_desc))) {
  id <- cp_desc$ID[k]
  sp <- specs[[id]]
  ob <- outline_basis(outline_path(id), 64L)
  B <- ob$plane$basis[1:2, , drop = FALSE]
  cen <- ob$centroid_area
  a <- ring_angles(sp$S, sp$v_hat, cen, ob$normal)
  r <- ps[ps$ID == id, ]
  stopifnot(sens_near(a$cpi, r$CPI), sens_near(a$pra, r$PRA), sens_near(sp$L, r$L))
  lo <- which(a$cpi < 90)
  if (!length(lo)) next
  loop2 <- sweep(ob$loop, 2, cen) %*% t(B)
  if (any(abs(loop2[nrow(loop2), ] - loop2[1, ]) > 1e-9)) loop2 <- rbind(loop2, loop2[1, ])
  Rbar <- mean(sqrt(rowSums(sweep(ob$landmarks, 2, cen)^2)))
  wb <- raw_wb[raw_wb$ID == id, ][sp$keep, ]
  an <- raw_an[raw_an$ID == id, ][sp$keep, ]
  stopifnot(nrow(wb) == nrow(sp$S), sens_near(as.vector(as.matrix(an[, c("Start_X", "Start_Y", "Start_Z")])),
                                         as.vector(sp$S)))
  for (j in lo) {
    s2 <- as.vector((sp$S[j, ] - cen) %*% t(B))
    rr <- sqrt(sum(s2^2))
    hits <- ray_hits(loop2, atan2(s2[2], s2[1]))
    dist <- point_to_polyline(sp$S[j, , drop = FALSE], ob$loop)$dist
    rows[[length(rows) + 1L]] <- data.frame(
      ID = id, scar = j, Scar_ID = wb$Scar_ID[j], class = cls[k], CPI = a$cpi[j], PRA = a$pra[j], L = sp$L[j],
      r_over_R = if (length(hits)) rr / hits[1] else NA_real_,
      r_over_R_far = if (length(hits)) rr / hits[length(hits)] else NA_real_, n_cross = length(hits),
      start_to_outline_over_Rbar = dist / Rbar,
      wb_Start_X = wb$Start_X[j], wb_Start_Y = wb$Start_Y[j], wb_Start_Z = wb$Start_Z[j],
      wb_End_X = wb$End_X[j], wb_End_Y = wb$End_Y[j], wb_End_Z = wb$End_Z[j],
      pose_repaired = isTRUE(an$pose_repaired[j]),
      an_Start_X = an$Start_X[j], an_Start_Y = an$Start_Y[j], an_Start_Z = an$Start_Z[j],
      an_End_X = an$End_X[j], an_End_Y = an$End_Y[j], an_End_Z = an$End_Z[j])
  }
}
tab <- do.call(rbind, rows)
tab <- tab[order(tab$CPI), ]
rownames(tab) <- NULL
sens_check(nrow(tab) == sum(ps$CPI[ps$ID %in% cp_desc$ID] < 90, na.rm = TRUE),
      sprintf("the list holds every scar with CPI < 90 of the 44 cores (%d)", nrow(tab)))
save_result(tab, "cpi_below90.csv", OUT)
print(tab, row.names = FALSE, digits = 4)
