# R/verify/02_regression_checks.R
# -----------------------------------------------------------------------------
# Known-value regression checks.
#
# These are the numbers already quoted in the write-up. The restructured code
# must reproduce them. If a check fails, report it -- do NOT adjust the code or
# the target to make it pass.
#
# Prerequisites:
#   * the five parameter scripts have been run (01_verify_port.R runs them, or
#     source them individually) so results/params/*.csv exist
#   * results/combined/global_test_summary.csv exists, either from the archived
#     run that was moved there by tools/reorganize.sh or from a fresh run of
#     R/bispectrum/02_bispectrum_tests.R
#
# On the bispectrum row: the check is written against the BIS block, per the
# ruling of 2026-09-05. The previously circulated pair R2 = 0.443 /
# PERMDISP p = 0.772 belongs to the "P (start point)" row of the same table,
# not to BIS; it is carried below as a recorded value rather than as a check.
#
# Output: results/verify/regression_checks.csv, plus the console report.
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

checks <- list()

add_check <- function(group, what, observed, expected, tol,
                      relative = FALSE, note = "") {
  diff <- abs(observed - expected)
  ok <- if (relative) {
    !is.na(observed) && diff <= tol * abs(expected)
  } else {
    !is.na(observed) && diff <= tol
  }
  checks[[length(checks) + 1L]] <<- tibble::tibble(
    group = group, check = what, observed = observed, expected = expected,
    tolerance = tol, relative = relative, pass = ok, note = note)
  invisible(NULL)
}

read_param <- function(f) {
  p <- file.path(here::here("results", "params"), f)
  if (!file.exists(p))
    stop("missing ", p, " -- run the parameter scripts first.", call. = FALSE)
  readr::read_csv(p, show_col_types = FALSE)
}

# --- P_gird -------------------------------------------------------------------

pg <- read_param("p_gird.csv")
pick <- function(df, id, col) {
  v <- df[[col]][df$ID == id]
  if (length(v) == 1) v else NA_real_
}

add_check("P_gird", "IM_discoid (ring start cloud)",
          pick(pg, "IM_discoid", "P_gird"), 0.998, 5e-4,
          note = "recorded to 3 dp")
add_check("P_gird", "IM_cylindrical_bipolar (bipolar cluster)",
          pick(pg, "IM_cylindrical_bipolar", "P_gird"), 0.0015, 5e-5,
          note = "recorded to 4 dp; stored value 0.00153917")

pg_exp <- filter_exp(pg)
kw <- kruskal.test(P_gird ~ Typology, data = pg_exp)
add_check("P_gird", "EXP by core type, Kruskal-Wallis p",
          as.numeric(kw$p.value), 6.8e-07, 0.02, relative = TRUE,
          note = sprintf("n = %d, chi2 = %.4f, df = %d",
                         nrow(pg_exp), kw$statistic, kw$parameter))

# --- CPI ----------------------------------------------------------------------
#
# SUPERSEDED, 2026-09-05. The centripetality parameter used to be `alpha_med`,
# the angle between the raw v_hat and r_hat, and its recorded values were
#
#     IM_discoid 151.5 | IM_discoid_unifacial 151.7
#     EXP Discoid 138.9 vs Levallois 129.9  (Mann-Whitney p = 0.00036)
#
# Those numbers are correct for that definition and are NOT failures; the
# definition itself was replaced. cos(alpha_raw) = cos(PRA)*cos(CPI), so
# alpha_med carried the out-of-plane inclination that PRA already measures
# (Spearman alpha_med vs PRA = -0.599 over the 26 EXP peripheral cores). CPI
# projects both vectors into the ring plane first and reports centripetality
# alone (Spearman vs PRA = +0.325).
#
# Cost of the change, recorded here so it is not lost: the EXP Discoid vs
# Levallois separation weakens from p = 0.00036 to p = 0.067, because part of
# what separated the two types was the inclination rather than the aim.
#
# CPI carried the name `alpha_inplane` until 2026-09-08; the archived reference
# file named below still uses that column name.

cp <- read_param("cpi.csv")

# BASIS CHANGE, 2026-09-09. CPI is now measured against the peripheral outline
# instead of a plane fitted to the scar starts, so the group medians recorded
# on 2026-09-05 no longer describe the quantity this file checks. They are not
# adjusted to fit -- they are RETIRED, with the value they had, and replaced by
# baselines taken on the new definition. Both stay live below, so the size of
# the change is on the record and a regression in either is still caught:
#
#   EXP Discoid,   group median   163.93 (start-cloud basis)  ->  164.91
#   EXP Levallois, group median   156.25 (start-cloud basis)  ->  159.52
#
# The ideal-model anchors are NOT retired. They come from the `alpha_inplane`
# column of archive/alpha_validity/anchor_ceiling.csv, written by the CEILING
# block of archive/alpha_validity.py long before this restructure, and they
# still hold exactly -- checked against CPI_start, the basis they were computed
# on.
add_check("CPI", "IM_discoid",
          pick(cp, "IM_discoid", "CPI_start"), 179.82, 0.005,
          note = "archive/alpha_validity/anchor_ceiling.csv; start-cloud basis")
add_check("CPI", "IM_discoid_unifacial",
          pick(cp, "IM_discoid_unifacial", "CPI_start"), 179.58, 0.005,
          note = "archive/alpha_validity/anchor_ceiling.csv; start-cloud basis")

# The direct test of the basis change, possible since the ideal models got
# outlines on 2026-09-09. The models are perfect rings (P_gird 0.95-0.998), and
# on a perfect ring the outline plane and the start-cloud plane are the same
# plane -- so the two bases must give the same angle. Drift here would be a
# fault in the outline geometry, not a property of the cores.
add_check("CPI", "anchors: max |CPI - CPI_start|",
          max(abs(cp$CPI[cp$block == "IM"] - cp$CPI_start[cp$block == "IM"]),
              na.rm = TRUE), 0, 2,
          note = "the two bases coincide on a perfect ring; 0 +/- 2 deg")

cp_exp <- filter_exp(cp)
med_of <- function(t, col = "CPI") median(cp_exp[[col]][cp_exp$Typology == t],
                                          na.rm = TRUE)

# Baselines on the outline basis, first established 2026-09-09.
add_check("CPI", "EXP Discoid, group median",
          med_of("Discoid"), 164.91, 0.005,
          note = sprintf("baseline 2026-09-09, outline basis, n = %d",
                         sum(cp_exp$Typology == "Discoid" & cp_exp$has_outline)))
add_check("CPI", "EXP Levallois, group median",
          med_of("Levallois"), 159.52, 0.005,
          note = sprintf("baseline 2026-09-09, outline basis, n = %d",
                         sum(cp_exp$Typology == "Levallois" & cp_exp$has_outline)))

# The retired baselines, still live: the old basis is still computed, so a
# regression in the ported formula shows up here rather than going silent.
add_check("CPI", "EXP Discoid, group median (start-cloud basis)",
          med_of("Discoid", "CPI_start"), 163.93, 0.005,
          note = "retired as the parameter 2026-09-09; baseline 2026-09-05")
add_check("CPI", "EXP Levallois, group median (start-cloud basis)",
          med_of("Levallois", "CPI_start"), 156.25, 0.005,
          note = "retired as the parameter 2026-09-09; baseline 2026-09-05")

# --- bispectrum ---------------------------------------------------------------

gts_path <- here::here("results", "combined", "global_test_summary.csv")
if (!file.exists(gts_path)) {
  cat("NOTE: results/combined/global_test_summary.csv absent -- ",
      "bispectrum checks skipped.\n", sep = "")
  bis_note <- ""
} else {
  gts <- readr::read_csv(gts_path, show_col_types = FALSE)
  bis_note <- sprintf("from %s, modified %s",
                      fs_rel(gts_path),
                      format(file.mtime(gts_path), "%Y-%m-%d %H:%M"))
  grab <- function(set, col) {
    v <- gts[[col]][gts$Feature_set == set]
    if (length(v) == 1) as.numeric(v) else NA_real_
  }

  add_check("bispectrum", "BIS single block, PERMANOVA R2",
            grab("BIS (bispectrum)", "PERMANOVA_R2"), 0.2889, 5e-4,
            note = bis_note)
  add_check("bispectrum", "BIS single block, PERMDISP p",
            grab("BIS (bispectrum)", "PERMDISP_p"), 1e-4, 1e-9,
            note = "permutation floor at N_PERM = 9999")

  cat(strrep("=", 78), "\n")
  cat("Recorded for reference -- the P (start point) row, which is where the\n")
  cat("previously circulated 0.443 / 0.772 pair actually comes from:\n")
  cat(sprintf("  P (start point)  R2 = %.4f   PERMDISP p = %.4f\n",
              grab("P (start point)", "PERMANOVA_R2"),
              grab("P (start point)", "PERMDISP_p")))
}

# --- report -------------------------------------------------------------------

tbl <- bind_rows(checks)

cat("\n", strrep("=", 78), "\n", sep = "")
cat("REGRESSION CHECKS\n\n")
print(as.data.frame(tbl[, c("group", "check", "observed", "expected", "pass")]),
      row.names = FALSE, digits = 6)

failed <- tbl[!tbl$pass, ]
if (nrow(failed)) {
  cat("\n!! ", nrow(failed), " check(s) FAILED:\n", sep = "")
  for (i in seq_len(nrow(failed))) {
    cat(sprintf("   %s / %s: observed %.8g, expected %.8g (tol %s%s)\n",
                failed$group[i], failed$check[i],
                failed$observed[i], failed$expected[i],
                format(failed$tolerance[i]),
                if (failed$relative[i]) " relative" else ""))
  }
  cat("   Report these. Do not change the code or the target to close the gap.\n")
} else {
  cat("\nAll ", nrow(tbl), " checks passed.\n", sep = "")
}

save_result(tbl, "regression_checks.csv", "verify")
