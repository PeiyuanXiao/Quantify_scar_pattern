# R/debitage_params/sdg_cpi_pra.R
# -----------------------------------------------------------------------------
# CPI and PRA of the Sandinggai (SDG) cores that carry a peripheral outline,
# scar by scar.
#
# WHY THIS IS A SEPARATE SCRIPT. cpi.R and pra.R compute the two parameters on
# the sample they were validated on -- the EXP peripheral cores and the ideal
# models -- and filter_peripheral() drops the archaeological block outright,
# because a Discoid / Levallois label is what it keys on and the SDG specimens
# carry none. That stays: the validation sample must not move when
# archaeological specimens are added. This script reads the same two angles on
# the SDG cores with the same helpers (outline_basis + ring_angles).
#
# SAMPLE. Every core of the 49-core Sandinggai sample (JAMT Table 1;
# sdg_sample() in R/utils/filters.R) with an outline on disk: the peripherally
# reduced cores (Unifacial_centripetal, Bifacial_centripetal) and the
# core-on-flake cores, typed from data/raw/SDG_core_metric.xlsx. Nothing is
# tested and nothing is classified here; the readings are made in
# R/debitage_params/cpi_pra_describe.R.
#
# outline_frame_check() asks whether an outline shares the coordinate frame of
# its specimen, and two specimens fail it for a reason that is not a lost pose;
# see FRAME_ADMITTED below, where the evidence is re-measured on every run
# rather than asserted.
#
# SELF-CHECK. The same code is run on the five EXP Discoid cores and compared
# with results/params/{cpi,pra}_per_scar.csv (tolerance 1e-9), so the SDG
# angles are computed exactly as the experimental ones.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines/<ID>.igs
#         data/raw/SDG_core_metric.xlsx
#         results/params/{cpi,pra}_per_scar.csv       (the self-check)
# Output: results/params/sdg_cpi_pra.csv           one row per core
#         results/params/sdg_cpi_pra_per_scar.csv  one row per scar
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages(library(dplyr))

TOL <- 1e-9
PERIPHERAL_TYPES <- c("Unifacial_centripetal", "Bifacial_centripetal", "Core_on_flake")

# --- specimens admitted although outline_frame_check() fails them ------------
# The frame check measures the distance from every scar start to the peripheral
# curve, because the starts were digitised ON that curve. It is a test for a
# LOST POSE, and it cannot by itself tell a lost pose apart from a core whose
# starts genuinely sit inboard of the rim. SDG_L3_1066 is the second case:
#
#   * three of its twelve starts sit 0.08, 0.54 and 0.75 from the curve, i.e.
#     ON it, in the coordinates the workbook holds. A specimen in the wrong
#     pose has no start on the curve at all.
#   * its start cloud is centred where the outline is: the centroid offset is
#     19% of the loop diagonal, inside the range of every specimen that passes
#     the check (SDG 3-22%, EXP 1-24%). Two specimens that PASS sit further out.
#   * fitting the pose back does not help. `fit_pose_repair()` moves the median
#     start-to-curve distance from 10.00 only to 8.53 and is refused on all
#     four admissibility grounds. The 13 EXP specimens that really had lost
#     their pose went from 17-57% of the diagonal down to about 1%.
#
# So there is no pose to repair, and storing a fitted transform would rotate a
# specimen that is already correctly posed -- which R/model_processing/pose.R
# forbids for exactly this reason. What the residual reports is a fact about
# the core: most of its removals initiate on the flaking surface rather than at
# the rim. CPI and PRA need only a centre and a plane, both taken from the
# outline alone, and neither depends on where the starts sit; an inboard start
# still has a well-defined radius from the outline's area centroid.
#
# SDG_L3_804 (core-on-flake) is the same case, checked the same way on
# 2026-09-27. Two of its six starts sit 0.5% and 0.6% of the loop diagonal
# from the curve; the other four sit INSIDE the outline (in-plane radius
# 0.03-0.72 of the rim's at the same bearing), i.e. on the flaking surface.
# Their offsets to the curve do not share a direction (|mean| / mean length
# 0.33), so no translation explains them, and `fit_pose_repair()` run dry
# gets the trimmed residual only from 10.5% to 4.5% and is refused. One of the
# four starts sits almost on the outline centre, so that scar's CPI has a
# near-arbitrary radius -- see `rho_frac` in the core-on-flake table.
#
# The first two bullets are re-measured below on every run. If either stops
# holding, the specimen is dropped and the run says so.
FRAME_ADMITTED <- c(SDG_L3_1066 = "starts sit inboard of the rim; the frame is right and there is no pose to fit",
                    SDG_L3_804  = "four of six starts sit inboard on the flaking surface; the two rim starts are on the curve and no rigid fit is admissible")

raw    <- read_scar_orientation()
specs  <- specimen_vectors(raw)
frames <- outline_frame_check(raw = raw)

# Re-measure the evidence for each admitted specimen. `on_curve` is how many
# starts sit within 1% of the loop diagonal of the curve; `centroid_frac` is
# the start-cloud centroid to outline-centre distance over that diagonal.
frame_evidence <- function(sid) {
  loop <- read_outline(outline_path(sid))
  ob <- outline_basis(outline_path(sid), 64L)
  S <- specs[[sid]]$S
  dg <- sqrt(sum((apply(loop, 2, max) - apply(loop, 2, min))^2))
  d <- point_to_polyline(S, loop)$dist
  list(n_scar = nrow(S), diagonal = dg,
       on_curve = sum(d <= 0.01 * dg), nearest = min(d),
       centroid_frac = sqrt(sum((colMeans(S) - ob$centroid_area)^2)) / dg)
}

# the widest centroid offset among the specimens that pass the check, which is
# the bar an admitted specimen has to stay inside
pass_ids <- frames$ID[frames$in_frame]
pass_cf <- vapply(pass_ids, function(i) frame_evidence(i)$centroid_frac, 0)
CF_MAX <- max(pass_cf)

admitted <- character(0)
if (length(FRAME_ADMITTED)) {
  cat("=== specimens admitted past outline_frame_check(), evidence re-measured ===\n")
  for (sid in names(FRAME_ADMITTED)) {
    if (isTRUE(frames$in_frame[match(sid, frames$ID)])) {
      cat(sprintf("  %-12s now PASSES the check -- entry no longer needed\n", sid))
      next
    }
    ev <- frame_evidence(sid)
    ok <- ev$on_curve >= 1 && ev$centroid_frac <= CF_MAX
    cat(sprintf("  %-12s %d of %d starts on the curve (nearest %.2f); centroid off %.1f%% of the diagonal (passing specimens reach %.1f%%) -- %s\n",
                sid, ev$on_curve, ev$n_scar, ev$nearest,
                100 * ev$centroid_frac, 100 * CF_MAX,
                if (ok) "ADMITTED" else "*** DROPPED, evidence no longer holds"))
    cat(sprintf("               reason on file: %s\n", FRAME_ADMITTED[[sid]]))
    if (ok) admitted <- c(admitted, sid)
  }
}

usable <- function(sid) isTRUE(frames$in_frame[match(sid, frames$ID)]) ||
                        sid %in% admitted

# ---- the two angles on the outline basis ------------------------------------
# Identical to what cpi.R and pra.R do; only the sample differs.
sdg_meta <- sdg_sample()
angles_of <- function(sid) {
  sp <- specs[[sid]]
  if (is.null(sp) || sp$n_good < 3 || !usable(sid)) return(NULL)
  ob <- outline_basis(outline_path(sid), 64L)
  a <- ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  tibble::tibble(ID = sid, block = sp$block, scar = seq_along(a$cpi),
                 CPI = a$cpi, PRA = a$pra, L = sp$L)
}

sdg_outlined <- sort(intersect(intersect(names(specs)[block_of(names(specs)) == "SDG"],
                                         sdg_meta$ID), outline_ids()))
sdg_type_of <- sdg_meta$core_type[match(sdg_outlined, sdg_meta$ID)]
sdg_ids   <- sdg_outlined[sdg_type_of %in% PERIPHERAL_TYPES]
sdg_other <- setdiff(sdg_outlined, sdg_ids)

scar <- bind_rows(lapply(sdg_ids, angles_of)) %>%
  mutate(core_type = sdg_meta$core_type[match(ID, sdg_meta$ID)],
         raw_material = sdg_meta$raw_material[match(ID, sdg_meta$ID)],
         .after = block)

cat("\n=== the SDG cores read with CPI and PRA ===\n")
cat(sprintf("  cores in the sample: %d; with an outline on disk: %d (read: %d%s)\n",
            nrow(sdg_meta), length(sdg_outlined), dplyr::n_distinct(scar$ID),
            if (length(sdg_other)) sprintf("; not peripheral, not read: %s",
                                           paste(sdg_other, collapse = ", ")) else ""))
dropped <- setdiff(sdg_ids, unique(scar$ID))
if (length(dropped)) cat(sprintf("  dropped: %s\n", paste(dropped, collapse = ", ")))

# ---- self-check on the EXP Discoid cores ---------------------------------------
exp_all <- filter_peripheral(
  tibble::tibble(ID = names(specs), Typology = vapply(specs, function(s) s$Typology, "")),
  blocks = "EXP")
ref <- bind_rows(lapply(exp_all$ID[exp_all$cls == "Discoid"], angles_of))
for (v in c("CPI", "PRA")) {
  f <- here::here("results", "params", paste0(tolower(v), "_per_scar.csv"))
  r <- readr::read_csv(f, show_col_types = FALSE)
  j <- inner_join(ref[, c("ID", "scar", v)], r[r$block == "EXP", c("ID", "scar", v)],
                  by = c("ID", "scar"), suffix = c("", "_ref"))
  d <- max(abs(j[[v]] - j[[paste0(v, "_ref")]]), na.rm = TRUE)
  cat(sprintf("  self-check %s: %d EXP Discoid scars, max abs diff %.2e\n", v, nrow(j), d))
  if (nrow(j) == 0L || d > TOL) stop("SDG angles are not computed as the EXP ones")
}

# ---- one row per core ------------------------------------------------------------
# NOTE the _med names and the rename: summarise() evaluates its arguments in
# order, so an output column called CPI would be read as a scalar by every
# later expression and the IQR would silently come back 0.
core <- scar %>%
  group_by(ID, block, core_type, raw_material) %>%
  summarise(n_scar = n(), n_undef = sum(is.na(CPI)),
            CPI_med = median(CPI, na.rm = TRUE), CPI_IQR = IQR(CPI, na.rm = TRUE),
            PRA_med = median(PRA), PRA_IQR = IQR(PRA), .groups = "drop") %>%
  rename(CPI = CPI_med, PRA = PRA_med)

save_result(core, "sdg_cpi_pra.csv", "params")
save_result(scar, "sdg_cpi_pra_per_scar.csv", "params")
print(as.data.frame(core), row.names = FALSE, digits = 4)
