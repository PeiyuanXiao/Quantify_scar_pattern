# R/utils/io.R -- project paths and data readers.
#
# Every path is relative to the project root, resolved with `here`. No absolute
# H:/ path appears anywhere under R/.

suppressPackageStartupMessages({
  library(here)
  library(readr)
  library(readxl)
  library(dplyr)
})

raw_path <- function(...) here::here("data", "raw", ...)

# create-on-demand output locations
derived_dir <- function(...) {
  p <- here::here("data", "derived", ...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}
results_dir <- function(...) {
  p <- here::here("results", ...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}
figures_dir <- function(...) {
  p <- here::here("figures", ...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

PATH_SCAR_XLSX   <- function() raw_path("Scar_orientation_data.xlsx")
PATH_DIRECTION   <- function() raw_path("SPHARM_direction.csv")
PATH_MORPHOLOGY  <- function() raw_path("SPHARM_morphology.csv")
PATH_ALIGNED_SVD <- function() raw_path("directions_aligned_svd.csv")

COORD_COLS <- c("Start_X", "Start_Y", "Start_Z", "End_X", "End_Y", "End_Z")

# --- pose-repair hook -- TEMPORARY, goes with R/model_processing/ -------------
# Some CAD models were re-posed between the session that digitised their scars
# and the session that exported their peripheral outline, so the two do not
# share a coordinate frame. While that is being sorted out,
# R/model_processing/pose.R replaces the stub below with the real thing: it
# reads data/derived/pose_repairs.csv and moves the affected specimens back
# into frame. See that file for what a repair is and why applying one cannot
# move any existing parameter.
#
# This stub is the identity, so the reader below behaves exactly as it did
# before any of this existed. Deleting R/model_processing/ therefore needs NO
# edit anywhere: the override simply stops happening.
#
# To purge the hook as well, once every model is exported in its digitising
# pose, there are exactly three edits and this is the complete list:
#   1. delete this block
#   2. drop the `apply_pose` argument and the line that calls the hook, both
#      in read_scar_orientation() below
#   3. drop `apply_pose = FALSE` from the read in R/verify/01_verify_port.R
# Nothing else in the project refers to any of it.
apply_pose_repairs <- function(raw, ...) {
  raw$pose_repaired <- FALSE
  raw
}
# --- end pose-repair hook ----------------------------------------------------

# Read Scar_orientation_data.xlsx, all sheets stacked.
#
# Mirrors `pd.concat([xf.parse(s) for s in xf.sheet_names])` in the Python
# scripts: the three sheets (Ideal_model, Archeaogical_model, Exp_model) are
# concatenated in file order and the ID column is trimmed. One row per scar.
#
# `apply_pose` belongs to the hook above: TRUE lets a loaded repair module move
# the specimens it has transforms for, FALSE returns the coordinates exactly as
# the workbook holds them. With no module loaded the two are the same thing.
read_scar_orientation <- function(path = PATH_SCAR_XLSX(), apply_pose = TRUE) {
  if (!file.exists(path)) {
    stop("Scar_orientation_data.xlsx not found at ", path, call. = FALSE)
  }
  sheets <- readxl::excel_sheets(path)
  # A fixed schema is built per sheet before binding: the Archeaogical_model
  # sheet has no Typology column, and the three sheets do not agree on which
  # numeric columns are stored as integers. Columns absent from a sheet become
  # NA, which is what pandas' concat did in the Python originals.
  num_cols <- c(COORD_COLS, "Norm_X", "Norm_Y", "Norm_Z")
  raw <- dplyr::bind_rows(lapply(sheets, function(s) {
    d <- readxl::read_excel(path, sheet = s)
    out <- data.frame(sheet = s,
                      ID = trimws(as.character(d[["ID"]])),
                      stringsAsFactors = FALSE)
    out$Scar_ID <- if ("Scar_ID" %in% names(d)) as.character(d[["Scar_ID"]])
                   else NA_character_
    for (cc in num_cols) {
      out[[cc]] <- if (cc %in% names(d)) suppressWarnings(as.numeric(d[[cc]]))
                   else NA_real_
    }
    out$Typology <- if ("Typology" %in% names(d)) as.character(d[["Typology"]])
                    else NA_character_
    out
  }))
  raw$Typology[is.na(raw$Typology) | raw$Typology == "nan"] <- ""
  if (apply_pose) raw <- apply_pose_repairs(raw) else raw$pose_repaired <- FALSE
  raw
}

read_spharm_direction <- function(path = PATH_DIRECTION()) {
  readr::read_csv(path, show_col_types = FALSE)
}

read_spharm_morphology <- function(path = PATH_MORPHOLOGY()) {
  readr::read_csv(path, show_col_types = FALSE)
}

read_directions_aligned_svd <- function(path = PATH_ALIGNED_SVD()) {
  readr::read_csv(path, show_col_types = FALSE)
}

PATH_SDG_METRIC <- function() raw_path("SDG_core_metric.xlsx")

# The recorded core type of every SDG specimen, from SDG_core_metric.xlsx.
#
# `core_type` is the merged classification (Core_type_Li_merged, e.g.
# Unifacial_centripetal, Core_on_flake) and `organization` the platform
# organisation it implies (Peripheral / Polarity / Multi; NA for the LCTs).
# Both are judgements made on the specimen and recorded, not derived here.
# `raw_material` is Raw_mat, trimmed (one cell carries a trailing space);
# `layer` is read from the ID (SDG_L<layer>_<number>).
read_sdg_core_types <- function(path = PATH_SDG_METRIC()) {
  if (!file.exists(path)) {
    stop("SDG_core_metric.xlsx not found at ", path, call. = FALSE)
  }
  d <- readxl::read_excel(path)
  id <- trimws(as.character(d[["ID"]]))
  tibble::tibble(ID = id,
                 layer = as.integer(sub("^SDG_L([0-9]+)_.*$", "\\1", id)),
                 core_type = trimws(as.character(d[["Core_type_Li_merged"]])),
                 raw_material = trimws(as.character(d[["Raw_mat"]])),
                 organization = as.character(d[["Organization"]]),
                 blank = as.character(d[["Blank"]]))
}

# path relative to the project root, for tidy console output
fs_rel <- function(p) {
  root <- normalizePath(here::here(), winslash = "/", mustWork = FALSE)
  p    <- normalizePath(p, winslash = "/", mustWork = FALSE)
  if (startsWith(p, root)) sub("^/", "", substring(p, nchar(root) + 1L)) else p
}

# Write a result table under results/<sub>/<name> and report the path.
save_result <- function(df, name, sub = NULL) {
  dir <- if (is.null(sub)) results_dir() else results_dir(sub)
  p <- file.path(dir, name)
  readr::write_csv(df, p)
  cat(sprintf("  wrote %s\n", fs_rel(p)))
  invisible(p)
}

# Write a figure under figures/<sub>/<name> and report the path.
# figures/ holds PNG only, at publication resolution.
save_figure <- function(plot, name, sub = NULL,
                        width = 7, height = 4.6, dpi = 600) {
  dir <- if (is.null(sub)) figures_dir() else figures_dir(sub)
  p <- file.path(dir, name)
  ggplot2::ggsave(p, plot, width = width, height = height, dpi = dpi)
  cat(sprintf("  wrote %s\n", fs_rel(p)))
  invisible(p)
}
