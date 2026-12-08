# scar_angles.R -- CPI and PRA of every scar, read against the peripheral
# outline of its core: centre = area centroid of the outline, plane = its
# best-fit plane (outline_basis(), ring_angles()). Samples: the EXP Discoid and
# Levallois cores and the ideal models of the same two classes (with the
# start-cloud values CPI_start, PRA_start beside them), and the Sandinggai
# cores classified as centripetal (unifacial and bifacial) that carry an outline;
# the cores-on-flakes are left out (2026-12-04).
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines.csv,
#         data/raw/SDG_core_metric.xlsx
# Output: results/scar_angles/cpi.csv, cpi_per_scar.csv, pra.csv,
#         sdg_cpi_pra_per_scar.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "scar_angles"

raw    <- read_scar_orientation()
specs  <- specimen_vectors(raw)
frames <- outline_frame_check(raw = raw)          # which outlines are usable

# ---- EXP and ideal models: both bases ------------------------------------------
angles_of <- function(sid, sp) {
  if (sp$n_good < 3) return(NULL)
  sb <- start_ring_basis(sp)
  a_start <- ring_angles(sp$S[sp$good, , drop = FALSE],
                         sp$v_hat[sp$good, , drop = FALSE],
                         sb$centre, sb$normal)
  in_frame <- isTRUE(frames$in_frame[match(sid, frames$ID)])
  a_out <- NULL
  if (in_frame) {
    ob <- outline_basis(sid, 64L)
    a_out <- ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  }
  list(start = a_start, out = a_out, in_frame = in_frame,
       L = sp$L, L_good = sp$L[sp$good], gap = sb$gap)
}

fits <- lapply(names(specs), function(sid) angles_of(sid, specs[[sid]]))
names(fits) <- names(specs)

cpi_all <- bind_rows(lapply(names(specs), function(sid) {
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
    gap = if (is.null(f)) NA_real_ else f$gap)
}))
cpi_tbl <- filter_peripheral(cpi_all)

cpi_scar <- bind_rows(lapply(which(cpi_tbl$has_outline), function(i) {
  f <- fits[[cpi_tbl$ID[i]]]
  tibble::tibble(ID = cpi_tbl$ID[i], block = cpi_tbl$block[i],
                 cls = cpi_tbl$cls[i], subtype = cpi_tbl$subtype[i],
                 scar = seq_along(f$out$cpi), CPI = f$out$cpi,
                 PRA = f$out$pra, L = f$L)
}))

pra_all <- bind_rows(lapply(names(specs), function(sid) {
  sp <- specs[[sid]]; f <- fits[[sid]]
  has <- !is.null(f) && f$in_frame
  tibble::tibble(ID = sid, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar,
                 n_used = if (has) sp$n_kept else if (is.null(f)) NA_integer_ else sp$n_good,
                 has_outline = has,
                 PRA = if (has) median(f$out$pra) else NA_real_,
                 PRA_start = if (is.null(f)) NA_real_ else median(f$start$pra),
                 gap = if (is.null(f)) NA_real_ else f$gap)
}))
pra_tbl <- filter_peripheral(pra_all)
pra_tbl$gap_ok <- pra_tbl$gap <= GAP_MAX   # reported, not applied

save_result(cpi_tbl, "cpi.csv", OUT)
save_result(cpi_scar, "cpi_per_scar.csv", OUT)
save_result(pra_tbl, "pra.csv", OUT)

# ---- Sandinggai -----------------------------------------------------------------
# Two cores fail outline_frame_check() although their outline and scars share
# one frame: most of their starts sit inboard of the rim, on the flaking
# surface, so the start-to-outline distance is large. Centre and plane come
# from the outline alone, so both cores are included and read as they are.
FRAME_ADMITTED   <- c("SDG_L3_1066", "SDG_L3_804")
PERIPHERAL_TYPES <- c("Unifacial_centripetal", "Bifacial_centripetal")   # classified as centripetal (Li et al. 2022)

usable <- function(sid) isTRUE(frames$in_frame[match(sid, frames$ID)]) ||
                        sid %in% FRAME_ADMITTED

sdg_meta <- sdg_sample()
sdg_angles <- function(sid) {
  sp <- specs[[sid]]
  if (is.null(sp) || sp$n_good < 3 || !usable(sid)) return(NULL)
  ob <- outline_basis(sid, 64L)
  a <- ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  tibble::tibble(ID = sid, block = sp$block, scar = seq_along(a$cpi),
                 CPI = a$cpi, PRA = a$pra, L = sp$L)
}

sdg_outlined <- sort(intersect(intersect(names(specs)[block_of(names(specs)) == "SDG"],
                                         sdg_meta$ID), outline_ids()))
sdg_type_of <- sdg_meta$core_type[match(sdg_outlined, sdg_meta$ID)]
sdg_ids <- sdg_outlined[sdg_type_of %in% PERIPHERAL_TYPES]

sdg_scar <- bind_rows(lapply(sdg_ids, sdg_angles)) %>%
  mutate(core_type = sdg_meta$core_type[match(ID, sdg_meta$ID)],
         raw_material = sdg_meta$raw_material[match(ID, sdg_meta$ID)],
         .after = block)
save_result(sdg_scar, "sdg_cpi_pra_per_scar.csv", OUT)

cat(sprintf("  peripheral sample: %d specimens with an outline (%d scars); Sandinggai: %d cores (%d scars)\n",
            sum(cpi_tbl$has_outline), nrow(cpi_scar), dplyr::n_distinct(sdg_scar$ID), nrow(sdg_scar)))
