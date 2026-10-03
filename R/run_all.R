# R/run_all.R
# -----------------------------------------------------------------------------
# The whole analysis, from data/raw/ to every table and figure the manuscript
# and the supplementary read, in dependency order:
#
#   Rscript R/run_all.R
#
#   1. R/model_processing/01_outline_pose.R  which outlines share the frame of
#                                            their scars (results/diagnostics/)
#   2. R/debitage_params/fabric.R            SPI, ER, IR    -> fabric.csv
#      R/debitage_params/cpi.R               CPI, EXP + ideal   -> cpi*.csv
#      R/debitage_params/pra.R               PRA, EXP + ideal   -> pra*.csv
#      R/debitage_params/sdg_cpi_pra.R       CPI, PRA on the Sandinggai cores
#      R/debitage_params/cpi_pra_describe.R  CPI / PRA readings, the IR check
#   3. R/null_model/run_all.R                baselines, verdicts, gradients,
#                                            bispectrum, Sandinggai summary
#   4. R/rarefied/00_check_rarefied_indices.R  rarefied_indices() against the
#                                            project code (22 checks)
#      R/rarefied/01_scar_count_bias.R       raw values vs rarefied indices
#                                            against n
#      R/rarefied/02_effect_size_rarefied.R  power kept by the rarefied indices
#      R/rarefied/03_false_positive_groups.R false positives of group tests
#      R/rarefied/04_rarefaction_demo.R      subsets of the EXP cores with
#                                            >= 15 scars, raw vs rarefied
#   5. R/verify/01_verify_port.R             R against the Python reference
#      R/verify/02_regression_checks.R       recorded values
#      R/model_processing/03_pose_invariance.R  pose repairs move nothing
#
# Each script also runs on its own from the project root. 4 and 5 need only 2.
# Runtime from an empty results/: roughly an hour, most of it the
# rarefied-index simulations and the bispectrum null.
# -----------------------------------------------------------------------------

SCRIPTS <- c("R/model_processing/01_outline_pose.R",
             "R/debitage_params/fabric.R", "R/debitage_params/cpi.R",
             "R/debitage_params/pra.R", "R/debitage_params/sdg_cpi_pra.R",
             "R/debitage_params/cpi_pra_describe.R",
             "R/null_model/run_all.R",
             "R/rarefied/00_check_rarefied_indices.R", "R/rarefied/01_scar_count_bias.R",
             "R/rarefied/02_effect_size_rarefied.R", "R/rarefied/03_false_positive_groups.R",
             "R/rarefied/04_rarefaction_demo.R",
             "R/verify/01_verify_port.R", "R/verify/02_regression_checks.R",
             "R/model_processing/03_pose_invariance.R")

t0 <- proc.time()[["elapsed"]]
for (f in SCRIPTS) {
  cat(sprintf("\n==================== %s ====================\n", f))
  source(here::here(f), local = new.env(), echo = FALSE)
}
cat(sprintf("\n==================== total runtime: %.1f min ====================\n",
            (proc.time()[["elapsed"]] - t0) / 60))
