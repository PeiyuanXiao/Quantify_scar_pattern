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

# Read Scar_orientation_data.xlsx, all sheets stacked.
#
# Mirrors `pd.concat([xf.parse(s) for s in xf.sheet_names])` in the Python
# scripts: the three sheets (Ideal_model, Archeaogical_model, Exp_model) are
# concatenated in file order and the ID column is trimmed. One row per scar.
read_scar_orientation <- function(path = PATH_SCAR_XLSX()) {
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
