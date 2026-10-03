# R/debitage_params/cpi.R
# -----------------------------------------------------------------------------
# CPI (Centripetal Index) -- how centripetal the removals are, measured IN the
# ring plane.
#
#   c         = centroid of the area enclosed by the peripheral outline
#   n_hat     = normal of the outline's own best-fit plane
#   r_hat_i   = (S_i - c) / |S_i - c|                  unit start radius
#   v_hat_i   = (E_i - S_i) / |E_i - S_i|              unit removal direction
#
# WHERE THE BASIS COMES FROM. Changed 2026-09-09. Until then c was the centroid
# of the scar START CLOUD and n_hat the eigenvector of the smallest eigenvalue
# of mean(r_hat r_hat^T) -- both read off the same scars the parameter then
# measured. They now come from the specimen's peripheral outline
# (data/raw/outlines/<ID>.igs), which is an independent observation of the
# flaking surface: the closed curve the starts were digitised on.
#
# Three things follow.
#   * The centre is the centre of the FLAKING SURFACE, not of whichever scars
#     happen to have been digitised. On a real core the two differ: over the 26
#     EXP peripheral specimens the start-cloud centroid sits a median 5% of the
#     loop diagonal from the outline's, and CPI moves by a median +1.9 deg.
#   * The starts no longer have to form a ring. The old basis needed them to
#     before a radius from their centroid meant anything; an outline supplies a
#     centre and a plane whether or not the starts ring the core.
#   * The sample is limited to specimens WITH an outline. Since 2026-09-09 that
#     includes the ideal models, so the anchors are measured on the same basis
#     as everything else. They also test the change of basis directly: on a
#     perfect ring the two bases must coincide, and on the models they do --
#     the outline normal sits 0.0-0.1 deg from the start-cloud normal, and the
#     starts fall a median 0.1-0.2% of the loop diagonal from the outline.
#     (The bifacial and unifacial discoid models are one solid and share one
#     curve; see data/raw/outlines/_shared.csv.)
#
# `CPI_start`, the old start-cloud value, is written alongside for every
# specimen. It is what R/verify/01_verify_port.R checks against the frozen
# Python reference, so the port verification survives the change of basis.
#
#   v_par_i   = unit( v_hat_i - (v_hat_i . n_hat) n_hat )   in-plane direction
#   r_par_i   = unit( r_hat_i - (r_hat_i . n_hat) n_hat )   in-plane radius
#   CPI_i     = degrees( arccos( v_par_i . r_par_i ) )      0 .. 180
#   CPI       = median_i( CPI_i )
#
#   180  fully centripetal (the removal aims at the centre of the ring)
#    90  fully chordal     (the removal runs along the edge)
#     0  centrifugal
#
# WHY THE PROJECTION. The earlier definition took the angle between the raw
# v_hat and r_hat. Decomposing v_hat along n_hat gives
#
#     cos(alpha_raw) = cos(PRA) * cos(CPI)
#
# so a perfectly centripetal removal that also dives into the ring plane scores
# alpha_raw = 180 - PRA, not 180. The ideal discoid models demonstrate it
# exactly: alpha_raw = 151.46 with PRA = 28.47, and the per-scar identity
# |alpha_raw - (180 - PRA)| holds to 0.086 deg over all 16 scars. The raw
# angle therefore mixes two different things -- how centripetal the removal is
# and how steeply it comes in -- and the second of those is already the job of
# PRA (R/debitage_params/pra.R). Projecting into the plane first leaves CPI
# reporting centripetality and nothing else, and makes the two angles close to
# independent (Spearman with PRA over the 26 EXP peripheral cores: -0.599
# before the projection, +0.325 after).
#
# Both vectors are projected, not just v_hat: on a perfect ring r_hat already
# lies in the plane, but on a real core it does not, and the residual is the
# irregularity of the start ring rather than anything about the removal.
#
# Archaeological question: were the removals aimed at the centre of the flaking
# surface? That is the defining gesture of centripetal (discoid and Levallois
# preferential) reduction.
#
# SAMPLE. Peripheral reduction only: off the peripheral cores the centre sits
# inside a platform, r_hat carries no craft meaning, and the angle is not
# interpretable. The other three core types are dropped BEFORE anything is
# computed. The sample is the EXP Discoid + Levallois cores that have an
# outline in frame (26 of 26 as of 2026-09-09), plus the ideal models of the
# same two classes as anchors. Within it the Levallois subtypes are kept apart,
# not merged -- the subtype is read from the specimen ID, because the Typology
# column folds Nubian into preferential.
#
# CONDITIONING. NONE: no other parameter restricts the sample. `PRA_max` is
# reported as well: as a scar's PRA approaches 90 deg its in-plane component vanishes
# and its projected direction becomes ill-conditioned. Scars with no in-plane
# component at all are counted in `n_undef` and excluded from the median rather
# than contributing noise.
#
# NAME. CPI was called `alpha_inplane` until 2026-09-08. The archived reference
# outputs still carry the old column name; the port check below reads them.
#
# Ported from: the CEILING block of alpha_validity.py (now
#              archive/alpha_validity.py:277-286), whose `alpha_inplane` column
#              in archive/alpha_validity/anchor_ceiling.csv is the reference
#              this port is verified against. The unprojected form it replaces
#              came from ring_stats() in alpha_theta_map.py:83.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/cpi.csv          one row per specimen
#         results/params/cpi_per_scar.csv one row per scar
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)
frames <- outline_frame_check(raw = raw)          # which outlines are usable

# per-scar CPI on both bases: the outline one is the parameter, the start-cloud
# one is kept for the anchors and for the port check
cpi_of <- function(sid, sp) {
  if (sp$n_good < 3) return(NULL)
  sb <- start_ring_basis(sp)
  a_start <- ring_angles(sp$S[sp$good, , drop = FALSE],
                         sp$v_hat[sp$good, , drop = FALSE],
                         sb$centre, sb$normal)

  in_frame <- isTRUE(frames$in_frame[match(sid, frames$ID)])
  a_out <- NULL
  if (in_frame) {
    ob <- outline_basis(outline_path(sid), 64L)
    # every scar with a usable direction, not only those with a defined radius
    # from the start centroid -- the outline centre is what radii are measured
    # from now, and it does not depend on the scars at all
    a_out <- ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  }
  list(start = a_start, out = a_out, in_frame = in_frame,
       L = sp$L, L_good = sp$L[sp$good], gap = sb$gap)
}

fits <- lapply(names(specs), function(sid) cpi_of(sid, specs[[sid]]))
names(fits) <- names(specs)

all_tbl <- bind_rows(lapply(names(specs), function(sid) {
  sp <- specs[[sid]]; f <- fits[[sid]]
  has <- !is.null(f) && f$in_frame
  tibble::tibble(
    ID = sid, block = sp$block, Typology = sp$Typology,
    n_scar = sp$n_scar, n_used = if (has) sp$n_kept else if (is.null(f)) NA_integer_ else sp$n_good,
    has_outline = has,
    CPI = if (has) median(f$out$cpi, na.rm = TRUE) else NA_real_,
    CPI_IQR = if (has) IQR(f$out$cpi, na.rm = TRUE) else NA_real_,
    CPI_start = if (is.null(f)) NA_real_ else median(f$start$cpi, na.rm = TRUE),
    n_undef = if (has) sum(is.na(f$out$cpi)) else NA_integer_,
    PRA_max = if (has) max(f$out$pra) else NA_real_,
    gap =if (is.null(f)) NA_real_ else f$gap)
}))

# the peripheral sample -- everything else is dropped here, before any statistic
tbl <- filter_peripheral(all_tbl)

# one row per scar, for the specimens the outline basis covers
scar_tbl <- bind_rows(lapply(which(tbl$has_outline), function(i) {
  f <- fits[[tbl$ID[i]]]
  tibble::tibble(ID = tbl$ID[i], block = tbl$block[i],
                 cls = tbl$cls[i], subtype = tbl$subtype[i],
                 scar = seq_along(f$out$cpi), CPI = f$out$cpi,
                 PRA = f$out$pra, L = f$L)
}))

cat("=== CPI -- centripetality measured in the ring plane, degrees ===\n")
cat("  basis: the specimen's peripheral outline (changed 2026-09-09; the old\n")
cat("  start-cloud value is kept beside it as CPI_start)\n")
cat(sprintf("  peripheral sample: %d specimens (EXP %d, ideal models %d)\n",
            nrow(tbl), sum(tbl$block == "EXP"), sum(tbl$block == "IM")))
cat(sprintf("  with an outline in frame: %d specimens, %d scars -- these carry CPI\n",
            sum(tbl$has_outline), nrow(scar_tbl)))
if (any(!tbl$has_outline)) {
  cat(sprintf("  without an outline: %d (%s) -- CPI is NA, CPI_start still reported\n",
              sum(!tbl$has_outline),
              paste(tbl$ID[!tbl$has_outline], collapse = ", ")))
}
cat(sprintf("  %d of the %d specimens in the file are not peripheral and were dropped\n",
            nrow(all_tbl) - nrow(tbl), nrow(all_tbl)))
cat(sprintf("  scars with no in-plane component: %d of %d; steepest removal in the sample: PRA = %.1f deg\n",
            sum(tbl$n_undef, na.rm = TRUE), nrow(scar_tbl), max(tbl$PRA_max, na.rm = TRUE)))

save_result(tbl, "cpi.csv", "params")
save_result(scar_tbl, "cpi_per_scar.csv", "params")

im <- tbl[tbl$block == "IM", ]
cat("\n  ideal-model anchors (these should sit at 180 -- they are centripetal by\n")
cat("  construction). CPI is on the outline basis, CPI_start on the old one;\n")
cat("  the models are perfect rings, so the two must agree, and the gap between\n")
cat("  these two columns is how far they do:\n")
print(as.data.frame(im[order(im$cls, im$ID),
                       c("ID", "cls", "subtype", "n_used", "CPI", "CPI_start")]),
      row.names = FALSE, digits = 5)
cat(sprintf("  largest CPI - CPI_start over the anchors: %.3f deg\n",
            max(abs(im$CPI - im$CPI_start), na.rm = TRUE)))

exp_tbl <- tbl[tbl$block == "EXP" & tbl$has_outline, ]

cat(sprintf("\n  EXP by subtype (n = %d), Levallois unmerged:\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(subtype) %>%
  summarise(n = n(),
            median = median(CPI, na.rm = TRUE),
            IQR = IQR(CPI, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 5)

cat("\n  two-class contrast, Levallois pooled, ungated:\n")
exp_tbl %>%
  group_by(cls) %>%
  summarise(n = n(),
            median = median(CPI, na.rm = TRUE),
            IQR = IQR(CPI, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 5)

mw <- wilcox.test(CPI ~ cls, data = exp_tbl)
cat(sprintf("  Discoid vs Levallois, Mann-Whitney: W = %.0f, p = %.4g\n",
            mw$statistic, mw$p.value))
