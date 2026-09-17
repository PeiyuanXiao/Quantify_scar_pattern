# R/null_model/run_all.R
# -----------------------------------------------------------------------------
# The whole module, in order. Nothing under R/debitage_params/, R/bispectrum/,
# R/utils/ or paper/ is touched: this module only READS results/params/*.csv,
# data/raw/Scar_orientation_data.xlsx and the shared layer, and writes under
# results/{null_model,baseline,verdicts,gradients}/ and the matching figures/.
#
#   Rscript R/null_model/run_all.R
#
# What the method now is: the baseline table, per-specimen verdicts, the
# group-level scar-count displacement check, and a demonstration on controlled
# synthetic gradients of what each parameter registers.
#   01-02  the isotropic null and its small-n bias
#   04-05  observed specimens over the null band; the null-model summary
#   06-09  the scar-count confound between core types
#   10-13  the reader-facing baseline: table, reference chart, READER_GUIDE.md
#   14,16  verdicts per specimen; displacement per tested contrast
#   19-20  the two-classes figure and the parameter x pattern matrix
#   22-27  synthetic gradients: simulation, arrow strips, response matrix,
#          detectability maps, summary, interactive explorer (HTML)
#
# REMOVED 2026-09-15, scripts and outputs sent to the Recycle Bin: the power /
# minimum-detectable-difference analysis (03, 18), the minimum-scar-count
# criteria (08, and the section of 02 that produced the 25%-of-range version),
# the dispersion normalisation (17), and the bootstrap test of wrong-side
# specimens (21).
#
# ALSO REMOVED, 2026-09-15: stage 12, which copied the baseline CSVs into the
# spharmlithic source tree so the package's own scar_baseline() could read
# them. scar_baseline() is this project's function now
# (R/null_model/scar_baseline.R, sourced by null_common.R) and it reads
# results/baseline/ directly, so there is nothing left to ship. The reshape and
# the validation stage 12 performed moved into scar_baseline.R with it.
#
# Stage 01 STOPS the run if any analytic anchor fails, because every number
# downstream is read off the same harness. Stages 06-09 depend on 02's saved
# replicates and quantiles.
#
# STAGE ORDER MATTERS AROUND THE BASELINE. 10a simulates, 10 builds the table
# from simulation, 10b finalises it (Iso to n = 200, SPI analytic) and
# supersedes 10's table, fits and quantile grid. 13 and 14 then read that
# finalised output through scar_baseline(), which caches results/baseline/ on
# first use. 10 and 10b drop that cache after rewriting the files, so a rerun
# in a live session cannot leave 13 or 14 reading the previous baseline.
# Nothing has to be installed or reinstalled for the baseline to be current.
#
# Runtime with every simulation cached: a few minutes, most of it stage 01's
# analytic checks and the gradient simulation.
# -----------------------------------------------------------------------------

STAGES <- c("01_analytic_anchors.R", "02_null_distributions.R",
            "04_figures.R", "05_summary.R",
            "06_confound_describe.R", "07_confound_adjust.R",
            "09_summary_confound.R",
            "10a_iso_extension.R", "10_baseline_table.R", "10b_baseline_final.R",
            "11_baseline_figures.R", "13_reader_guide.R",
            "14_verdicts.R", "16_displacement.R",
            "19_fig_two_classes.R", "20_fig_param_matrix.R",
            "22_gradients_simulate.R", "23_fig_gradient_strips.R",
            "24_fig_response_matrix.R", "25_fig_detectability.R",
            "26_summary_gradients.R", "27_gradient_explorer.R")

t0 <- proc.time()[["elapsed"]]
for (f in STAGES) {
  cat(sprintf("\n########## %s ##########\n", f))
  source(here::here("R", "null_model", f), local = new.env(), echo = FALSE)
}
cat(sprintf("\n########## total runtime: %.1f min ##########\n",
            (proc.time()[["elapsed"]] - t0) / 60))
