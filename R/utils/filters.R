# R/utils/filters.R -- the EXP filtering convention, in one place.
#
# The convention, exactly as it was applied by every script before the
# restructure:
#   * keep only specimens whose ID starts with "EXP"
#   * drop Typology "Biface"
#   * merge the four Levallois subtypes into a single "Levallois"
#   * order the types Unidirectional, Bidirectional, Levallois, Discoid,
#     Multiplatform (see palette.R)
#
# Scar length. NO physical length threshold is applied. Every parameter script
# in this project has always used SCAR_LEN_MIN = 1e-10, i.e. it removes only
# scars whose start and end coincide exactly (a direction cannot be formed from
# a zero-length vector). A 2 mm cut-off existed only in deff_fdom_test.py and
# fdom_test.py, both of which are archived; adopting it here would change
# CPI and PRA and break the recorded regression values.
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

# --- the Sandinggai analysis sample: JAMT Table 1, 49 cores -------------------
# The scar workbook (Archeaogical_model sheet) and SDG_core_metric.xlsx both
# hold 55 SDG specimens. The analysis sample is the 49 cores of Table 1 of the
# JAMT paper (Xiao et al. 2026), selected exactly as that paper selected them
# (H:/SPHARM_analysis/analysis/paper/manuscript.qmd, lines 122-139):
#
#   * Handaxe and Pick are EXCLUDED (manuscript.qmd line 136,
#     `filter(!core_type %in% c("Handaxe", "Pick"))`). They are large cutting
#     tools of the quartz-sandstone large-flake system, shaped tools rather
#     than cores, so a core-reduction reading does not apply to them. Here:
#     SDG_L3_1318, SDG_L3_636, SDG_L4_3341 (Pick), SDG_L4_4858 (Handaxe).
#   * Layer 2 is EXCLUDED (manuscript.qmd lines 122 and 138, `include_layer2 <-
#     FALSE`). It holds only two cores, too few for any layer-wise statistic,
#     and JAMT kept them out of every analysis for that reason. Here:
#     SDG_L2_489, SDG_L2_494.
#
# What is left is Table 1: Layer 3 18 cores, Layer 4 31, seven core types.
# The parameter tables (fabric.csv, cpi.csv, pra.csv) still carry every
# specimen in the workbook; the filter applies from the verdicts on, through
# filter_sdg(). Type and raw material come from SDG_core_metric.xlsx
# (read_sdg_core_types() in io.R). Decided 2026-09-30.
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
              SDG_N_EXPECTED, " of JAMT Table 1", call. = FALSE)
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

#' Apply the EXP convention to a one-row-per-specimen table.
#'
#' @param df        data frame with an ID column and a Typology column
#' @param id_col    name of the ID column
#' @param type_col  name of the typology column
#' @param drop_unlisted  drop rows whose merged type is not in TYPOLOGY_ORDER
#' @return df restricted to EXP, Biface removed, Levallois merged, Typology a
#'         factor on TYPOLOGY_ORDER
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

# --- NO SAMPLE IS GATED ON A PARAMETER VALUE ----------------------------------
# The restriction that matters for CPI and PRA is to peripherally reduced cores,
# and that restriction is a judgement about the specimen -- made by eye, from
# the core itself, and recorded as its type. A numeric cut-off on top of that
# judgement can only drop cores that were judged peripheral for good reason but
# read low because they carry few scars. Do not introduce one here. If a future
# analysis needs one, it belongs in that analysis, named for what it is for,
# and argued there.
#
# GAP_MAX: lam3/lam2 of the start tensor says whether the START-CLOUD normal is
# identified. That normal is no longer what PRA measures against, so it gates
# nothing; pra.R reports `gap` beside the parameter and nothing acts on it.
GAP_MAX <- 0.7

# --- the peripheral sample, for CPI and PRA -----------------------------------
# Both parameters are only defined for cores flaked from the periphery, so the
# other three types are dropped before anything is computed. Within the sample
# the Levallois subtypes are NOT merged: the Typology column folds Nubian into
# preferential, but the specimen ID keeps it separate, so the subtype is read
# from the ID and the Typology column is only the fallback.
LEVALLOIS_SUBTYPE_IDS <- c("Levallois preferential", "Levallois Nubian",
                           "Levallois convergent", "Levallois recurrent",
                           "Levallois laminar")

# "Discoid" / "Levallois" / NA. Works for both the EXP labels ("Discoid",
# "Levallois convergent") and the ideal-model ones ("bifacial_discoid",
# "Levallois_preferential").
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

# Restrict a one-row-per-specimen table to the peripheral sample: EXP Discoid
# and Levallois plus the ideal-model anchors of the same two classes. Adds
# `cls` and `subtype`; leaves Typology untouched so the merged-Levallois
# statistics can still be taken from it.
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
