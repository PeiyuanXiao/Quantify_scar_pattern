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
# P_gird, CPI and PRA and break the recorded regression values.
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

# --- P_gird CARRIES NO THRESHOLD -- project standard, set 2026-09-17 ----------
# `PGIRD_MIN` (0.5, from alpha_theta_map.py:41) used to be a gate: below it the
# start cloud was held not to be a ring, so CPI and PRA were treated as
# uninterpretable. It was retired in two steps.
#
#   2026-09-09, the change of basis. CPI and PRA stopped measuring against a
#   plane fitted to the scar starts and started measuring against the
#   specimen's own peripheral outline. An outline supplies a centre and a plane
#   whether or not the starts girdle the core, so the gate stopped being a
#   precondition of anything and was only reported.
#
#   2026-09-17, retired outright. The restriction that matters is to
#   peripherally reduced cores, and that restriction is a judgement about the
#   specimen -- made by eye, from the core itself, and recorded as its type.
#   Once a core has been judged peripheral there is nothing left for a numeric
#   cut-off on P_gird to decide; all it can do is drop cores that were judged
#   peripheral for good reason but read low because they carry few scars. So
#   P_gird is now reported as what it is, a continuous reading of how far the
#   start points girdle the core, and no script thresholds it.
#
# Do not reintroduce a cut-off here. If a future analysis needs one, it belongs
# in that analysis, named for what it is for, and argued there.
#
# GAP_MAX survives because it is a different statement: lam3/lam2 of the start
# tensor says whether the START-CLOUD normal is identified. That normal is no
# longer what PRA measures against, so it gates nothing either; pra.R reports
# `gap` beside the parameter and nothing acts on it.
GAP_MAX <- 0.7

# --- the two reduction strategies P_gird separates ----------------------------
# Peripheral reduction initiates removals all round the circumference (Levallois
# and Discoid); the other three types are driven from one or more platforms.
PERIPHERAL_TYPES <- c("Levallois", "Discoid")
POLARITY_TYPES   <- c("Unidirectional", "Bidirectional", "Multiplatform")

reduction_group <- function(typology) {
  t <- merge_levallois(typology)
  ifelse(t %in% PERIPHERAL_TYPES, "Peripheral",
         ifelse(t %in% POLARITY_TYPES, "Polarity", NA_character_))
}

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
