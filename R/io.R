# io.R -- project paths, data readers and the result writer. Every path is
# relative to the project root, resolved with `here`.

raw_path <- function(...) here::here("data", "raw", ...)

# create-on-demand output locations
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
PATH_SDG_METRIC  <- function() raw_path("SDG_core_metric.xlsx")

COORD_COLS <- c("Start_X", "Start_Y", "Start_Z", "End_X", "End_Y", "End_Z")

# Read Scar_orientation_data.xlsx, all sheets stacked in file order (Ideal_model,
# Archeaogical_model, Exp_model), ID trimmed, one row per scar. A fixed schema is
# built per sheet before binding: the sheets do not share every column, and
# absent columns become NA. The coordinates are returned as they are in the
# workbook.
read_scar_orientation <- function(path = PATH_SCAR_XLSX()) {
  if (!file.exists(path)) {
    stop("Scar_orientation_data.xlsx not found at ", path, call. = FALSE)
  }
  sheets <- readxl::excel_sheets(path)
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

# The recorded core type of every SDG specimen, from SDG_core_metric.xlsx:
# `core_type` (Core_type_Li_merged), `organization`, `raw_material` (Raw_mat,
# trimmed), `blank`, and `layer` read from the ID (SDG_L<layer>_<number>).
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

# Cap a number of parallel workers by the environment variable QSP_MAX_CORES
# (a positive whole number), so a container or a CI runner can limit the
# pipeline to the cores it has. When QSP_MAX_CORES is unset or empty, `n` is
# returned unchanged. Every task that runs in parallel sets its own seed, so
# the number of workers does not change any result.
max_cores <- function(n) {
  n <- max(1L, as.integer(n))
  cap <- Sys.getenv("QSP_MAX_CORES", unset = "")
  if (!nzchar(cap)) return(n)
  cap <- suppressWarnings(as.integer(cap))
  if (is.na(cap) || cap < 1L)
    stop("QSP_MAX_CORES is set to '", Sys.getenv("QSP_MAX_CORES"),
         "'; it must be a positive whole number", call. = FALSE)
  min(n, cap)
}

# Parallel map over independent tasks that set their own deterministic seeds.
par_lapply <- function(X, FUN, cores = max_cores(min(12L, parallel::detectCores() - 2L))) {
  if (.Platform$OS.type == "unix" && cores > 1L && length(X) > 1L) {
    parallel::mclapply(X, FUN, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(X, FUN)
  }
}

# Write a result table under results/<sub>/<name> and report the path.
save_result <- function(df, name, sub = NULL) {
  dir <- if (is.null(sub)) results_dir() else results_dir(sub)
  p <- file.path(dir, name)
  readr::write_csv(df, p)
  cat(sprintf("  wrote %s\n", fs_rel(p)))
  invisible(p)
}

FIG_DPI <- 600   # every figure of the project: PNG at this resolution

# Write a figure under figures/<sub>/<name>, PNG only, at FIG_DPI. `plot` is a
# ggplot, or a function that draws on the open device (grid or base graphics);
# width and height are in `units`.
save_figure <- function(plot, name, sub = NULL, width = 7, height = 4.6,
                        units = c("in", "mm")) {
  units <- match.arg(units)
  if (!grepl("[.]png$", name, ignore.case = TRUE))
    stop("save_figure() writes PNG only: ", name, call. = FALSE)
  dir <- if (is.null(sub)) figures_dir() else figures_dir(sub)
  p <- file.path(dir, name)
  if (is.function(plot)) {
    ragg::agg_png(p, width = width, height = height, units = units, res = FIG_DPI,
                  background = "white")
    tryCatch(plot(), finally = grDevices::dev.off())
  } else {
    ggplot2::ggsave(p, plot, device = ragg::agg_png, width = width, height = height,
                    units = units, dpi = FIG_DPI, bg = "white")
  }
  cat(sprintf("  wrote %s\n", fs_rel(p)))
  invisible(p)
}
