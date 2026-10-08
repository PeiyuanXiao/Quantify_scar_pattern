# shuidonggou_vectors.R -- read the 164 TPS files of Shuidonggou locality 12 into
# one scar table and one core table (the published core table, with scar counts
# per class, the platform frame of every core with at least 2 platform scars,
# and whether its microblades run from two opposed platforms).
#
# Input : data/raw/Shuidonggou 12 core vectors/ (scar_data/*.tps,
#         SDG12_Specimens.csv)
# Output: results/shuidonggou_vectors/sdg12_scars.csv, sdg12_cores.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "shuidonggou_vectors"

meta  <- read_sdg12_meta()
files <- list.files(SDG12_SCAR_DIR(), pattern = "[.]tps$")
fcore <- sub("-[bfp][.]tps$", "", files)
fcls  <- substr(files, nchar(files) - 4L, nchar(files) - 4L)
stopifnot(all(fcls %in% c("b", "f", "p")), !anyDuplicated(paste(fcore, fcls)))

scars <- dplyr::bind_rows(lapply(seq_along(files), function(i) {
  d <- read_tps_scars(file.path(SDG12_SCAR_DIR(), files[i]))
  data.frame(core = fcore[i], class = fcls[i], class_name = CLASS_NAME[[fcls[i]]],
             file = files[i], d, stringsAsFactors = FALSE)
}))
scars$L <- sqrt((scars$End_X - scars$Start_X)^2 + (scars$End_Y - scars$Start_Y)^2 +
                (scars$End_Z - scars$Start_Z)^2)
if (any(scars$L <= SCAR_LEN_MIN)) stop("a zero-length scar")
scars$material <- meta$material[match(scars$core, meta$core)]

no_meta <- setdiff(unique(scars$core), meta$core)
if (length(no_meta)) stop("scar files without a row in the table: ", paste(no_meta, collapse = ", "))

per_core <- dplyr::bind_rows(lapply(split(scars, scars$core), function(g) {
  f  <- g[g$class == "f", , drop = FALSE]
  fr <- platform_frame(g)
  # opposed microblades along their common axis
  opp <- NA_integer_
  if (nrow(f) >= 2L) {
    Uf <- unit_dirs(f)
    ax <- eigen(crossprod(Uf), symmetric = TRUE)$vectors[, 1]
    s  <- sign(as.vector(Uf %*% ax))
    opp <- min(sum(s > 0), sum(s < 0))
  }
  f_up <- if (!is.null(fr) && nrow(f)) sum(signed_plunge(unit_dirs(f), fr$normal) > 0) else NA_integer_
  tibble::tibble(core = g$core[1],
                 n_all = nrow(g), n_platform = sum(g$class == "p"),
                 n_microblade = nrow(f), n_body = sum(g$class == "b"),
                 f_L_max = if (nrow(f)) max(f$L) else NA_real_,
                 f_L_mean = if (nrow(f)) mean(f$L) else NA_real_,
                 has_frame = !is.null(fr),
                 planarity = if (is.null(fr)) NA_real_ else fr$planarity,
                 rms_off_mm = if (is.null(fr)) NA_real_ else fr$rms_off,
                 frame_usable = if (is.null(fr)) FALSE else fr$usable,
                 frame_agrees_with_microblades = if (is.null(fr)) NA else fr$agrees_with_microblades,
                 microblades_towards_platform = f_up,
                 microblades_minority_sense = opp,
                 opposed_microblades = !is.na(opp) && opp >= 2L && opp >= 0.25 * nrow(f))
}))

cores <- meta %>%
  select(row, core, raw_material, material, cortex_pct, cortex_area, surface, volume, SDI,
         spi_published, angle, blade_length, num_scar, num_blade_scar) %>%
  left_join(per_core, by = "core") %>%
  mutate(has_vectors = !is.na(n_all),
         SDI_recomputed = n_all / surface * 100,
         count_matches = n_all == num_scar,
         blade_count_matches = n_microblade == num_blade_scar)

save_result(scars %>% select(-id_line), "sdg12_scars.csv", OUT)
save_result(cores, "sdg12_cores.csv", OUT)
