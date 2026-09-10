# R/verify/01_verify_port.R
# -----------------------------------------------------------------------------
# Port verification: the R parameter scripts against the old Python code.
#
# Prerequisite (run once, outside R, with the Python that has numpy/pandas):
#
#     py tools/make_python_reference.py
#
# That writes results/python_reference/params_python.csv and
# align_svd_python.csv from the ORIGINAL Python functions, lifted verbatim.
# This script runs each R parameter script, joins on ID, and reports the
# maximum absolute difference per parameter.
#
# TOLERANCE: 1e-6. Anything above it is printed in full, specimen by specimen.
# Do NOT edit the R code to make a difference go away -- report it.
#
# align_svd gets its own block because it is the one piece of shared geometry
# that travelled R -> Python -> R (align_svd.R in the sibling project, then
# p_block_test.py, then the R form now in R/utils/geometry.R), so it is the
# most likely place for a silent divergence.
#
# Output: results/verify/port_verification.csv, plus the console report.
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

TOL <- 1e-6

REF_DIR <- here::here("results", "python_reference")
ref_params_path  <- file.path(REF_DIR, "params_python.csv")
ref_align_path   <- file.path(REF_DIR, "align_svd_python.csv")

if (!file.exists(ref_params_path)) {
  stop("Reference not found. Run:  py tools/make_python_reference.py",
       call. = FALSE)
}

ref <- readr::read_csv(ref_params_path, show_col_types = FALSE)

# --- 1. run the five parameter scripts ---------------------------------------

# SPI and Iso now come from the merged fabric.R, so the parameter -> script
# map is many-to-one and the scripts are run over the unique set. Elong, the
# third parameter fabric.R writes, has no Python counterpart -- it was added on
# 2026-09-08, after make_python_reference.py was frozen -- so it is not compared
# here; it is reported as absent from the reference rather than silently skipped.
PARAM_SCRIPTS <- c(SPI    = "fabric.R",
                   Iso    = "fabric.R",
                   P_gird = "p_gird.R",
                   CPI    = "cpi.R",
                   PRA    = "pra.R")

PARAM_OUTPUT <- c(SPI    = "fabric.csv",
                  Iso    = "fabric.csv",
                  P_gird = "p_gird.csv",
                  CPI    = "cpi.csv",
                  PRA    = "pra.csv")

# parameters fabric.R writes that the frozen Python reference does not carry
PARAM_NO_REFERENCE <- c("Elong")

# Where a parameter's R column is not named after the reference parameter.
#
# CPI and PRA changed basis on 2026-09-09: they are now measured against the
# peripheral outline, not against a plane fitted to the scar starts. That is a
# change of DEFINITION, so comparing the new value against a Python reference
# computed under the old one would be meaningless -- it would report a real
# scientific decision as a porting bug, and no amount of correct porting could
# make it pass.
#
# Both scripts still write the old value, as CPI_start / PRA_start, computed by
# the same ported formula on the same basis as the Python original. Those are
# what this check compares, so the port verification chain survives the change
# of basis intact. What it no longer covers is the new basis; that is checked
# instead by R/model_processing/01_outline_pose.R (is the outline in frame at
# all) and, on the ideal models, by the anchor agreement check in
# R/verify/02_regression_checks.R.
PARAM_R_COL <- c(CPI = "CPI_start", PRA = "PRA_start")
r_col_of <- function(param)
  if (param %in% names(PARAM_R_COL)) PARAM_R_COL[[param]] else param

cat(strrep("=", 78), "\n")
cat("[1] running the R parameter scripts\n")
for (f in unique(unname(PARAM_SCRIPTS))) {
  cat(sprintf("\n--- %s ---\n", f))
  source(here::here("R", "debitage_params", f),
         local = new.env(parent = globalenv()), echo = FALSE)
}

# --- 2. compare each parameter ------------------------------------------------

compare_one <- function(param) {
  got <- readr::read_csv(file.path(results_dir("params"), PARAM_OUTPUT[[param]]),
                         show_col_types = FALSE)
  got <- got[, c("ID", r_col_of(param))]
  names(got)[2] <- param
  m <- dplyr::inner_join(
    got,
    ref[, c("ID", param)],
    by = "ID", suffix = c("_R", "_py"))
  a <- m[[paste0(param, "_R")]]
  b <- m[[paste0(param, "_py")]]
  both <- !is.na(a) & !is.na(b)
  # a value that is NA on one side only is a structural mismatch, not a
  # numerical one -- count it separately rather than hiding it
  na_mismatch <- sum(is.na(a) != is.na(b))
  d <- abs(a[both] - b[both])
  worst <- if (any(both)) m$ID[both][which.max(d)] else NA_character_
  list(param = param, n = sum(both), na_mismatch = na_mismatch,
       max_abs_diff = if (any(both)) max(d) else NA_real_,
       worst_ID = worst,
       detail = m[both, ][d > TOL, , drop = FALSE])
}

cat("\n", strrep("=", 78), "\n", sep = "")
cat("[2] R vs Python, per parameter   (tolerance ", format(TOL), ")\n", sep = "")

res <- lapply(names(PARAM_SCRIPTS), compare_one)

summary_tbl <- bind_rows(lapply(res, function(r)
  tibble::tibble(parameter = r$param, n_compared = r$n,
                 na_mismatch = r$na_mismatch,
                 max_abs_diff = r$max_abs_diff,
                 worst_ID = r$worst_ID,
                 pass = !is.na(r$max_abs_diff) &
                        r$max_abs_diff <= TOL & r$na_mismatch == 0)))

print(as.data.frame(summary_tbl), row.names = FALSE, digits = 4)

# A parameter with no Python counterpart cannot pass or fail this check. Name it
# so that its absence from the table above is a stated fact and not an oversight.
for (nm in PARAM_NO_REFERENCE) {
  cat(sprintf("\n  note: %s is not in the Python reference (added after\n",
              nm))
  cat("        tools/make_python_reference.py was frozen) -- not compared.\n")
}

for (r in res) {
  if (nrow(r$detail)) {
    cat(sprintf("\n  !! %s exceeds the tolerance on %d specimen(s):\n",
                r$param, nrow(r$detail)))
    print(as.data.frame(r$detail), row.names = FALSE, digits = 12)
  }
}

# --- 3. align_svd -------------------------------------------------------------

cat("\n", strrep("=", 78), "\n", sep = "")
cat("[3] align_svd: R/utils/geometry.R vs archive/p_block_test.py\n")

if (!file.exists(ref_align_path)) {
  cat("  reference align_svd_python.csv absent -- skipped\n")
  align_row <- tibble::tibble(parameter = "align_svd", n_compared = NA_integer_,
                              na_mismatch = NA_integer_, max_abs_diff = NA_real_,
                              worst_ID = NA_character_, pass = NA)
} else {
  ref_al <- readr::read_csv(ref_align_path, show_col_types = FALSE)
  # The Python reference was computed from the workbook AS DELIVERED, so the
  # port check must read it the same way. A pose repair is a change of input,
  # not a change of port: feeding repaired coordinates in here would compare
  # two different inputs and call the difference a porting bug. It would also
  # fail loudly rather than subtly -- align_svd's frame is not rigid-invariant
  # (its normal-sign convention follows the world z axis), so a repaired
  # specimen comes back rotated by 180 degrees. That the PARAMETERS are
  # unaffected is a separate claim, checked by
  # R/model_processing/03_pose_invariance.R.
  #
  # `apply_pose` is io.R's pose-repair hook and is the only line in this script
  # that knows about R/model_processing/. It stays valid after that folder is
  # deleted -- the hook falls back to an identity stub.
  raw <- read_scar_orientation(apply_pose = FALSE)

  r_rows <- bind_rows(lapply(unique(raw$ID), function(sid) {
    g <- raw[raw$ID == sid, , drop = FALSE]
    L <- sqrt(rowSums((as.matrix(g[, c("End_X", "End_Y", "End_Z")]) -
                       as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")]))^2))
    if (sum(L > SCAR_LEN_MIN) < 3) return(NULL)
    a <- align_svd(g)
    tibble::tibble(ID = sid, scar = seq_len(nrow(a$S)),
                   S_x = a$S[, 1], S_y = a$S[, 2], S_z = a$S[, 3],
                   D_x = a$D[, 1], D_y = a$D[, 2], D_z = a$D[, 3],
                   L = a$L)
  }))

  cols <- c("S_x", "S_y", "S_z", "D_x", "D_y", "D_z", "L")
  m <- dplyr::inner_join(r_rows, ref_al, by = c("ID", "scar"),
                         suffix = c("_R", "_py"))
  cat(sprintf("  %d scars over %d specimens compared\n",
              nrow(m), dplyr::n_distinct(m$ID)))

  per_col <- vapply(cols, function(cc)
    max(abs(m[[paste0(cc, "_R")]] - m[[paste0(cc, "_py")]]), na.rm = TRUE),
    numeric(1))
  print(data.frame(component = names(per_col),
                   max_abs_diff = as.numeric(per_col)),
        row.names = FALSE, digits = 4)

  # worst specimen, so a divergence can be traced rather than just noted
  A <- as.matrix(m[, paste0(cols, "_R")])
  B <- as.matrix(m[, paste0(cols, "_py")])
  by_spec <- data.frame(ID = m$ID, d = apply(abs(A - B), 1, max)) %>%
    group_by(ID) %>%
    summarise(max_abs_diff = max(d), .groups = "drop") %>%
    arrange(desc(max_abs_diff))

  worst <- max(per_col)
  cat(sprintf("\n  overall max |R - Python| = %.3e   (%s)\n",
              worst, if (worst <= TOL) "PASS" else "EXCEEDS TOLERANCE"))
  if (worst > TOL) {
    cat("  !! specimens above tolerance -- report these, do not tune the code:\n")
    print(as.data.frame(by_spec[by_spec$max_abs_diff > TOL, ]),
          row.names = FALSE, digits = 12)
    cat("  Note: align_svd fixes the sign of the fitted normal by its z\n",
        "  component. A specimen whose normal is nearly horizontal can flip\n",
        "  between LAPACK builds; check normal[3] before assuming a real bug.\n",
        sep = "")
  }
  align_row <- tibble::tibble(parameter = "align_svd", n_compared = nrow(m),
                              na_mismatch = 0L, max_abs_diff = worst,
                              worst_ID = by_spec$ID[1], pass = worst <= TOL)
}

out <- bind_rows(summary_tbl, align_row)
save_result(out, "port_verification.csv", "verify")

cat("\n", strrep("=", 78), "\n", sep = "")
if (all(out$pass %in% TRUE)) {
  cat("VERDICT: every parameter and align_svd agree with the Python originals\n",
      "         to within ", format(TOL), ".\n", sep = "")
} else {
  cat("VERDICT: ", sum(!(out$pass %in% TRUE)),
      " item(s) did NOT pass. See the detail above.\n", sep = "")
}
