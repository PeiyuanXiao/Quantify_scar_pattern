# shuidonggou12/R/01_read_vectors.R
# -----------------------------------------------------------------------------
# Read the 164 TPS files into one scar table and one core table, and check them
# against the published core table (SDG12_Specimens.csv).
#
# CHECKS
#   * every scar file belongs to a core of the table; the table core without
#     files is named (L4-4894, quartzite)
#   * scars per core and microblade scars per core against num_scar and
#     num_blade_scar of the table
#   * SDI of the table = scars / surface x 100 (scars per cm2)
#   * ID lines that name another core (the file name is the authority)
#   * no two files hold the same coordinates
#   * blade_length of the table against the microblade scar lengths (it is not
#     a function of the vectors: read only as a note)
#
# PLATFORM FRAME (00: platform_frame()) of every core with at least 2 platform
# scars: planarity, rms off-plane distance, whether it is usable, and whether
# its orientation (away from the body) agrees with the microblades running
# away from it.
#
# OPPOSED MICROBLADES. On most cores every microblade scar runs the same way.
# A core is flagged when its microblade scars split into two opposed sets along
# their common axis (the smaller set at least 2 scars and at least 25%): the
# microblades were struck from both ends.
#
# Output: shuidonggou12/results/sdg12_scars.csv   one row per scar
#         shuidonggou12/results/sdg12_cores.csv   one row per core of the table
#         shuidonggou12/results/sdg12_data_checks.csv
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))

meta  <- read_sdg12_meta()
files <- list.files(SDG12_SCAR_DIR, pattern = "[.]tps$")
fcore <- sub("-[bfp][.]tps$", "", files)
fcls  <- substr(files, nchar(files) - 4L, nchar(files) - 4L)
stopifnot(all(fcls %in% c("b", "f", "p")), !anyDuplicated(paste(fcore, fcls)))

scars <- dplyr::bind_rows(lapply(seq_along(files), function(i) {
  d <- read_tps_scars(file.path(SDG12_SCAR_DIR, files[i]))
  data.frame(core = fcore[i], class = fcls[i], class_name = CLASS_NAME[[fcls[i]]],
             file = files[i], d, stringsAsFactors = FALSE)
}))
scars$L <- sqrt((scars$End_X - scars$Start_X)^2 + (scars$End_Y - scars$Start_Y)^2 +
                (scars$End_Z - scars$Start_Z)^2)
if (any(scars$L <= SCAR_LEN_MIN)) stop("a zero-length scar")
scars$material <- meta$material[match(scars$core, meta$core)]

no_meta  <- setdiff(unique(scars$core), meta$core)
no_files <- setdiff(meta$core, unique(scars$core))
if (length(no_meta)) stop("scar files without a row in the table: ", paste(no_meta, collapse = ", "))

id_mis <- unique(scars[scars$id_line != scars$core, c("file", "core", "id_line")])

# identical files?
sig <- vapply(split(scars, scars$file), function(g)
  paste(round(as.matrix(g[, c(S_COLS, E_COLS)]), 4), collapse = ","), "")
dup_files <- names(sig)[duplicated(sig) | duplicated(sig, fromLast = TRUE)]

# --- per core ------------------------------------------------------------------------------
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

v <- cores[cores$has_vectors, ]
checks <- tibble::tribble(
  ~check, ~value,
  "TPS files", as.character(length(files)),
  "scars (start-end pairs)", as.character(nrow(scars)),
  "cores with scar files", as.character(length(unique(scars$core))),
  "cores of the table without scar files", paste(no_files, collapse = ", "),
  "scars per core = num_scar", sprintf("%d of %d", sum(v$count_matches), nrow(v)),
  "microblade scars per core = num_blade_scar", sprintf("%d of %d", sum(v$blade_count_matches), nrow(v)),
  "largest |SDI - scars / surface x 100|", sprintf("%.2g", max(abs(v$SDI - v$SDI_recomputed))),
  "files whose ID line names another core", paste(sprintf("%s (ID=%s)", id_mis$file, id_mis$id_line), collapse = "; "),
  "files with identical coordinates", if (length(dup_files)) paste(dup_files, collapse = ", ") else "none",
  "cores with a platform frame (>= 2 platform scars)", as.character(sum(v$has_frame)),
  "  of which usable (planarity <= 0.5)", as.character(sum(v$frame_usable)),
  "  not usable", paste(v$core[v$has_frame & !v$frame_usable], collapse = ", "),
  "  orientation disagrees with the microblades", paste(v$core[v$has_frame & v$frame_usable & !v$frame_agrees_with_microblades %in% TRUE & v$n_microblade > 0], collapse = ", "),
  "cores with fewer than 2 platform scars", paste(v$core[!v$has_frame], collapse = ", "),
  "cores with opposed microblades", paste(v$core[v$opposed_microblades %in% TRUE], collapse = ", "),
  "Spearman rho, blade_length vs longest microblade scar", sprintf("%.3f", stats::cor(v$blade_length[v$n_microblade > 0], v$f_L_max[v$n_microblade > 0], method = "spearman")),
  "cores where blade_length equals the longest microblade scar (0.01 mm)", sprintf("%d of %d", sum(abs(v$blade_length - v$f_L_max) < 0.01, na.rm = TRUE), sum(v$n_microblade > 0)))

s12_write(scars %>% select(-id_line), "sdg12_scars.csv")
s12_write(cores, "sdg12_cores.csv")
s12_write(checks, "sdg12_data_checks.csv")

cat("\n=== 01  Shuidonggou 12 vectors ===\n")
print(as.data.frame(checks), right = FALSE, row.names = FALSE)
cat("\n  scars per class and material (cores with vectors):\n")
print(as.data.frame(scars %>% mutate(material = ifelse(is.na(material), "other", material)) %>%
  count(material, class_name) %>% tidyr::pivot_wider(names_from = class_name, values_from = n)),
  row.names = FALSE)
print(as.data.frame(v %>% mutate(material = ifelse(is.na(material), "other", material)) %>%
  group_by(material) %>% summarise(cores = n(), scars_median = median(n_all),
                                   platform = median(n_platform), microblade = median(n_microblade),
                                   body = median(n_body), .groups = "drop")), row.names = FALSE)
