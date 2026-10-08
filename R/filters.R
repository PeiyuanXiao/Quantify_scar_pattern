# filters.R -- which specimens enter which analysis: the experimental (EXP)
# convention, the 49-core Sandinggai sample and the peripheral sample of CPI
# and PRA.

# A scar whose start and end coincide has no direction; nothing longer is
# dropped (no physical length cut-off).
SCAR_LEN_MIN <- 1e-10

# a start point sitting exactly on the start-cloud centroid has no defined
# radius, so it drops out of every r_hat-based quantity
SCAR_RADIUS_MIN <- 1e-12

EXCLUDE_TYPES   <- c("Biface")

LEVALLOIS_MERGE <- c("Levallois convergent", "Levallois laminar",
                     "Levallois preferential", "Levallois recurrent")

# ID prefix -> specimen block. IM = ideal models, SDG = archaeological,
# everything else is experimental.
block_of <- function(id) {
  id <- as.character(id)
  ifelse(startsWith(id, "IM_"), "IM",
         ifelse(startsWith(id, "SDG"), "SDG", "EXP"))
}

# --- the Sandinggai analysis sample: Table 1 of Xiao et al. (2026), 49 cores ---
# The workbook holds 55 SDG specimens. Handaxe and Pick (shaped tools of the
# large-flake system, not cores) and Layer 2 (two cores) are excluded, as in
# Table 1 of Xiao et al. (2026): Layer 3 18 cores, Layer 4 31, seven core types.
# Type and raw material come from SDG_core_metric.xlsx (read_sdg_core_types()).
SDG_EXCLUDE_TYPES <- c("Handaxe", "Pick")
SDG_LAYERS        <- c(3L, 4L)
SDG_N_EXPECTED    <- 49L
SDG_TYPE_ORDER    <- c("Unifacial_unidirection", "Unifacial_centripetal",
                       "Bifacial_adjacent", "Bifacial_independent",
                       "Bifacial_centripetal", "Multifacial", "Core_on_flake")

.sdg_cache <- new.env(parent = emptyenv())

# The 49-core sample: ID, layer, core_type, raw_material (and organization,
# blank), one row per core.
sdg_sample <- function() {
  if (is.null(.sdg_cache$s)) {
    t <- read_sdg_core_types()
    s <- t[!t$core_type %in% SDG_EXCLUDE_TYPES & t$layer %in% SDG_LAYERS, ]
    if (nrow(s) != SDG_N_EXPECTED)
      warning("the Sandinggai sample has ", nrow(s), " cores, not the ",
              SDG_N_EXPECTED, " of Table 1 of Xiao et al. (2026)", call. = FALSE)
    .sdg_cache$s <- s
  }
  .sdg_cache$s
}

# Keep every non-SDG row, and an SDG row only if its core is in the sample.
filter_sdg <- function(df, id_col = "ID") {
  id <- as.character(df[[id_col]])
  df[block_of(id) != "SDG" | id %in% sdg_sample()$ID, , drop = FALSE]
}

merge_levallois <- function(typology) {
  typology <- as.character(typology)
  ifelse(typology %in% LEVALLOIS_MERGE, "Levallois", typology)
}

# The EXP convention on a one-row-per-specimen table: EXP only, Biface
# removed, the Levallois subtypes merged, Typology a factor on TYPOLOGY_ORDER.
filter_exp <- function(df, id_col = "ID", type_col = "Typology",
                       drop_unlisted = TRUE) {
  stopifnot(id_col %in% names(df), type_col %in% names(df))
  keep <- block_of(df[[id_col]]) == "EXP"
  df   <- df[keep, , drop = FALSE]
  df[[type_col]] <- merge_levallois(df[[type_col]])
  df   <- df[!df[[type_col]] %in% EXCLUDE_TYPES, , drop = FALSE]
  if (drop_unlisted)
    df <- df[df[[type_col]] %in% TYPOLOGY_ORDER, , drop = FALSE]
  df[[type_col]] <- typology_factor(df[[type_col]])
  rownames(df) <- NULL
  df
}

# lam3/lam2 of the start tensor: whether the start-cloud normal is identified.
# Reported beside PRA; it gates nothing.
GAP_MAX <- 0.7

# --- the peripheral sample, for CPI and PRA -----------------------------------
# Both angles are defined only for cores flaked from the periphery. Within the
# sample the Levallois subtypes are not merged: the Typology column folds
# Nubian into preferential, so the subtype is read from the ID and the
# Typology column is only the fallback.
LEVALLOIS_SUBTYPE_IDS <- c("Levallois preferential", "Levallois Nubian",
                           "Levallois convergent", "Levallois recurrent",
                           "Levallois laminar")

# "Discoid" / "Levallois" / NA, for EXP labels and ideal-model labels alike
peripheral_class <- function(typology) {
  tl <- tolower(as.character(typology))
  ifelse(grepl("discoid", tl), "Discoid",
         ifelse(startsWith(tl, "levallois"), "Levallois", NA_character_))
}

peripheral_subtype <- function(id, typology) {
  cls <- peripheral_class(typology)
  raw <- gsub("_", " ", sub("^[^_]*_", "", as.character(id)))
  out <- ifelse(raw %in% LEVALLOIS_SUBTYPE_IDS, raw, NA_character_)
  out <- ifelse(is.na(out) & cls == "Discoid", "Discoid", out)
  ifelse(is.na(out), merge_levallois(typology), out)
}

# Restrict a one-row-per-specimen table to the peripheral sample (EXP Discoid
# and Levallois plus the ideal models of the same two classes) and add `cls`
# and `subtype`; Typology is left untouched.
filter_peripheral <- function(df, id_col = "ID", type_col = "Typology",
                              blocks = c("EXP", "IM")) {
  stopifnot(id_col %in% names(df), type_col %in% names(df))
  cls <- peripheral_class(df[[type_col]])
  keep <- !is.na(cls) & block_of(df[[id_col]]) %in% blocks
  df <- df[keep, , drop = FALSE]
  df$cls <- class_factor(peripheral_class(df[[type_col]]))
  df$subtype <- subtype_factor(peripheral_subtype(df[[id_col]], df[[type_col]]))
  rownames(df) <- NULL
  df
}
