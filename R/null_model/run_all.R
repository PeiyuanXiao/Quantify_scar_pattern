# R/null_model/run_all.R
# -----------------------------------------------------------------------------
# The random baselines, the verdicts, the gradient models and the bispectrum,
# in order. Reads results/params/*.csv (R/debitage_params/ must have run) and
# data/raw/; writes under results/{null_model,baseline,verdicts,gradients}/
# and the matching figures/.
#
#   Rscript R/null_model/run_all.R        (or R/run_all.R for the whole chain)
#
#   01     analytic anchors of the SPI / ER / IR null; STOPS the run if one
#          fails, because everything downstream uses the same harness
#   02     the null on the analysis grid (n = 3..200), 5000 replicates per n
#   04     fig_null_bands.png: every specimen over the random interval of its
#          own scar count
#   10a,10,10b   the reader-facing baseline: every n = 3..60 (IR to 200),
#          SPI analytic, formulae past the table. 10b supersedes files of 10.
#   11     fig_baseline_reference.png, the lookup chart
#   13     READER_GUIDE.md and its worked example
#   14     verdicts: SPI, ER, IR of every specimen against the random
#          interval of its own n
#   22-24  the five gradient models at 20 scars: simulation, arrow strips,
#          response matrix
#   30-33  the bispectrum baseline: closed form checked against the
#          production SPHARM chain (30 STOPS the run if it fails), 5000 random
#          cores per n = 3..60 (31), the D^2 bound per n and its column in
#          baseline_table.csv (32; must follow 10b), verdicts of the 58 EXP
#          cores beside SPI / ER / IR (33; reads 14)
#   35     does Typology still explain the bispectrum after n, SPI, ER and
#          IR? W*d with Freedman-Lane permutation, dbRDA, residual dispersion
#   37     the cores only the bispectrum detects, parameter by parameter
#          (reads R/debitage_params/cpi_pra_describe.R output)
#   38     the Sandinggai sample (JAMT Table 1, 49 cores), core by core and
#          type by type (reads R/rarefied/rarefied_indices.R)
#
# The two angles are read descriptively (R/debitage_params/cpi_pra_describe.R);
# they appear here as values in the gradient models only.
#
# SANDINGGAI is the 49-core sample of JAMT Table 1 in every stage that reads
# SDG -- filter_sdg() / sdg_sample() in R/utils/filters.R, applied before the
# verdicts (14).
#
# Every random draw starts from PROJECT_SEED (R/utils/settings.R); every
# permutation test uses N_PERM permutations. The .rds caches of 02, 10, 10a, 22
# and 31 are reused when present; delete results/ to rerun from scratch.
# -----------------------------------------------------------------------------

STAGES <- c("01_analytic_anchors.R", "02_null_distributions.R",
            "04_figures.R",
            "10a_ir_extension.R", "10_baseline_table.R", "10b_baseline_final.R",
            "11_baseline_figures.R", "13_reader_guide.R",
            "14_verdicts.R",
            "22_gradients_simulate.R", "23_fig_gradient_strips.R",
            "24_fig_response_matrix.R",
            "30_bispec_analytic_check.R", "31_bispec_null_simulate.R",
            "32_bispec_null_bounds.R", "33_bispec_verdicts.R",
            "35_bispec_partial_dbrda.R",
            "37_bispec_only_cores.R", "38_sdg_summary.R")

t0 <- proc.time()[["elapsed"]]
for (f in STAGES) {
  cat(sprintf("\n########## %s ##########\n", f))
  source(here::here("R", "null_model", f), local = new.env(), echo = FALSE)
}
cat(sprintf("\n########## null_model runtime: %.1f min ##########\n",
            (proc.time()[["elapsed"]] - t0) / 60))
