# tar_pipeline.R -- target functions for the {targets} pipeline (_targets.R).
# Each unit_*() function executes its corresponding analysis unit in a clean
# child environment of globalenv(), verifies that all declared output files
# exist, and returns their relative paths for format = "file" tracking.
# `_targets.R` automatically injects each script's MD5 digest and R/ symbol
# references into its unit_*() wrapper at pipeline load time.

run_unit_script <- function(script, out, stage = NULL, desc = NULL,
                            reset_baseline = FALSE) {
  unit <- sub("[.]R$", "", basename(script))
  prefix <- if (!is.null(stage)) sprintf("[%s] %s", stage, unit) else unit
  hdr <- if (!is.null(desc)) sprintf("%s -- %s", prefix, desc) else prefix
  cat(sprintf("\n==================== %s ====================\n", hdr))
  t0 <- proc.time()[["elapsed"]]
  env <- new.env(parent = globalenv())
  sys.source(here::here(script), envir = env, keep.source = FALSE)
  if (reset_baseline) {
    scar_baseline_reset()
  }
  missing_out <- out[!file.exists(here::here(out))]
  if (length(missing_out) > 0L) {
    stop("Unit ", script, " did not produce expected output(s): ",
         paste(missing_out, collapse = ", "), call. = FALSE)
  }
  elapsed <- proc.time()[["elapsed"]] - t0
  cat(sprintf("---- Completed %s in %.1fs (%s)\n",
              prefix, elapsed, paste(out, collapse = ", ")))
  out
}

.make_unit_fn <- function(script, out, stage, desc, reset_baseline = FALSE) {
  force(script); force(out); force(stage); force(desc); force(reset_baseline)
  eval(bquote(function(...) {
    run_unit_script(.(script), out = .(out), stage = .(stage),
                    desc = .(desc), reset_baseline = .(reset_baseline))
  }), envir = topenv())
}

.S1 <- "Stage 1/9: Core parameters"
.S2 <- "Stage 2/9: Null baseline"
.S3 <- "Stage 3/9: Synthetic gradients"
.S4 <- "Stage 4/9: Scar-count bias & rarefaction"
.S5 <- "Stage 5/9: Spherical harmonics"
.S6 <- "Stage 6/9: Sandinggai case study"
.S7 <- "Stage 7/9: Liang Bua case study"
.S8 <- "Stage 8/9: Shuidonggou 12 case study"

unit_fabric <- .make_unit_fn(
  "analysis/scripts/fabric.R", "results/fabric/fabric.csv",
  .S1, "SPI, ER, IR of every specimen")

unit_scar_angles <- .make_unit_fn(
  "analysis/scripts/scar_angles.R",
  c("results/scar_angles/cpi.csv", "results/scar_angles/cpi_per_scar.csv",
    "results/scar_angles/pra.csv", "results/scar_angles/sdg_cpi_pra_per_scar.csv"),
  .S1, "per-scar CPI and PRA (EXP peripheral, ideal models, Sandinggai)")

unit_angle_summary <- .make_unit_fn(
  "analysis/scripts/angle_summary.R",
  c("results/angle_summary/cpi_pra_descriptive.csv",
    "results/angle_summary/cpi_pra_descriptive_summary.csv",
    "results/angle_summary/cpi_pra_ideal_models.csv"),
  .S1, "CPI and PRA core-by-core and pooled summaries")

unit_angle_bias <- .make_unit_fn(
  "analysis/scripts/angle_bias.R",
  c("results/angle_bias/angle_bias_per_core.csv",
    "results/angle_bias/angle_bias_by_class.csv"),
  .S1, "scar-count drift of CPI and PRA core summaries")

unit_ir_pra_check <- .make_unit_fn(
  "analysis/scripts/ir_pra_check.R", "results/ir_pra_check/ir_pra_check.csv",
  .S1, "IR against IR implied by per-scar PRA")

unit_fig_angles <- .make_unit_fn(
  "analysis/scripts/fig_angles.R",
  c("figures/fig_angles.png",
    "results/fig_angles/fig_angles_values.csv",
    "results/fig_angles/fig_angles_tests.csv"),
  .S1, "Figure -- CPI and PRA of the EXP peripheral cores, Levallois against Discoid")

unit_null_anchors <- .make_unit_fn(
  "analysis/scripts/null_anchors.R", "results/null_anchors/analytic_check.csv",
  .S2, "analytic anchors of random cores (12 checks)")

unit_baseline <- .make_unit_fn(
  "analysis/scripts/baseline.R",
  c("results/baseline/null_quantiles.csv",
    "results/baseline/baseline_quantiles_fine.csv",
    "results/baseline/baseline_table.csv",
    "results/baseline/spi_analytic_validation.csv"),
  .S2, "random intervals of SPI, ER, IR for n = 3..200", reset_baseline = TRUE)

unit_worked_example <- .make_unit_fn(
  "analysis/scripts/worked_example.R", "results/worked_example/worked_example.csv",
  .S2, "EXP16 evaluated against random intervals")

unit_verdicts <- .make_unit_fn(
  "analysis/scripts/verdicts.R", "results/verdicts/verdicts.csv",
  .S2, "every specimen evaluated against its own n random interval")

unit_gradients <- .make_unit_fn(
  "analysis/scripts/gradients.R",
  c("results/gradients/gradient_sim.rds", "results/gradients/gradient_curves.csv"),
  .S3, "five synthetic gradients simulated at 20 scars")

unit_ir_pra_gradients <- .make_unit_fn(
  "analysis/scripts/ir_pra_gradients.R", "results/ir_pra_gradients/ir_pra_gradients.csv",
  .S3, "IR and PRA mean/GMD along out-of-plane spread and plunge gradients")

unit_response_matrix <- .make_unit_fn(
  "analysis/scripts/response_matrix.R", "results/response_matrix/response_matrix.csv",
  .S3, "GRR and monotonicity of each parameter across gradients")

unit_fig_gradients <- .make_unit_fn(
  "analysis/scripts/fig_gradients.R",
  c("figures/fig_gradients.png",
    "results/fig_gradients/fig_gradients_cells.csv",
    "results/fig_gradients/fig_gradients_states.csv"),
  .S3, "Fig. 1 -- target trends, GRR and CPI/PRA changes")

unit_scar_count_bias <- .make_unit_fn(
  "analysis/scripts/scar_count_bias.R", "results/scar_count_bias/scar_count_bias.csv",
  .S4, "scar-count bias of raw values vs rarefied indices")

unit_effect_size <- .make_unit_fn(
  "analysis/scripts/effect_size.R", "results/effect_size/effect_size_rarefied.csv",
  .S4, "power retained by rarefied indices (Cohen's d)")

unit_false_pos_pool <- .make_unit_fn(
  "analysis/scripts/false_pos_pool.R",
  c("results/false_pos_pool/pool.rds", "results/false_pos_pool/false_positive_sd.csv"),
  .S4, "pool of simulated cores per scar count for group tests")

unit_false_pos_tests <- .make_unit_fn(
  "analysis/scripts/false_pos_tests.R", "results/false_pos_tests/false_positive_groups.csv",
  .S4, "false-positive rates of group tests (raw vs rarefied)")

unit_rarefaction_demo <- .make_unit_fn(
  "analysis/scripts/rarefaction_demo.R", "results/rarefaction_demo/rarefaction_demo_by_type.csv",
  .S4, "EXP cores subsampled at successively smaller scar counts")

unit_sh_coef_check <- .make_unit_fn(
  "analysis/scripts/sh_coef_check.R",
  c("results/sh_coef_check/degree_check.csv", "results/sh_coef_check/power_check.csv"),
  .S5, "closed-form SH coefficients against production SPHARM file")

unit_pm_check <- .make_unit_fn(
  "analysis/scripts/pm_check.R",
  c("results/pm_check/pm_identity.csv", "results/pm_check/pm_random.csv",
    "results/pm_check/pm_start1.csv", "results/pm_check/pm_diff1.csv",
    "results/pm_check/pm_cross_random.csv"),
  .S5, "pair-mean spectrum identities and random directions")

unit_sh_false_pos <- .make_unit_fn(
  "analysis/scripts/sh_false_pos.R",
  c("results/sh_false_pos/pm_null_rates.csv",
    "results/sh_false_pos/pm_null_redraws.csv",
    "results/sh_false_pos/pm_null_pvalues.csv"),
  .S5, "false positives of SH group tests (22 SP-SPHARM features vs published form)")

unit_fig_scarcount <- .make_unit_fn(
  "analysis/scripts/fig_scarcount.R",
  c("figures/fig_scarcount.png", "results/fig_scarcount/fig_scarcount_values.csv"),
  .S5, "Fig. 2 -- random intervals, rarefaction and false positives")

unit_sh_type_test <- .make_unit_fn(
  "analysis/scripts/sh_type_test.R",
  c("results/sh_type_test/pm_type_test.csv", "results/sh_type_test/pm_type_pairwise.csv"),
  .S5, "SP-SPHARM 22 features across EXP core types (overall and pairwise W*d)")

unit_fig_sh_lda <- .make_unit_fn(
  "analysis/scripts/fig_sh_lda.R",
  c("figures/fig_sh_lda.png",
    "results/fig_sh_lda/fig_sh_lda_values.csv",
    "results/fig_sh_lda/fig_sh_lda_ellipses.csv",
    "results/fig_sh_lda/fig_sh_lda_axes.csv",
    "results/fig_sh_lda/fig_sh_lda_loadings.csv",
    "results/fig_sh_lda/fig_sh_lda_accuracy.csv"),
  .S5, "Figure -- LDA of 58 EXP cores (SP-SPHARM 22 features)")

unit_sandinggai_summary <- .make_unit_fn(
  "analysis/scripts/sandinggai_summary.R",
  c("results/sandinggai_summary/sdg_cores.csv", "results/sandinggai_summary/sdg_by_type.csv"),
  .S6, "49 Sandinggai cores core-by-core and by type")

unit_sandinggai_groups <- .make_unit_fn(
  "analysis/scripts/sandinggai_groups.R",
  c("results/sandinggai_groups/sdg_groups_rule.csv",
    "results/sandinggai_groups/sdg_groups_summary.csv",
    "results/sandinggai_groups/sdg_groups_welch.csv",
    "results/sandinggai_groups/sdg_groups_multifacial.csv",
    "results/sandinggai_groups/sdg_peripheral_vs_exp.csv"),
  .S6, "four structural groups and peripheral vs EXP comparisons")

unit_liangbua_vectors <- .make_unit_fn(
  "analysis/scripts/liangbua_vectors.R",
  c("results/liangbua_vectors/lb_scars.csv", "results/liangbua_vectors/lb_cores.csv"),
  .S7, "read Liang Bua scar vector files")

unit_liangbua_replication <- .make_unit_fn(
  "analysis/scripts/liangbua_replication.R", "results/liangbua_replication/lin2024_replication.csv",
  .S7, "reproduce Lin et al. (2024)")

unit_liangbua_groups <- .make_unit_fn(
  "analysis/scripts/liangbua_groups.R",
  c("results/liangbua_groups/lb_group_tests.csv", "results/liangbua_groups/lb_d_ci.csv"),
  .S7, "H. floresiensis vs H. sapiens (rarefied indices, IR, n)")

unit_liangbua_subsets <- .make_unit_fn(
  "analysis/scripts/liangbua_subsets.R",
  c("results/liangbua_subsets/lb_subset_cores.csv", "results/liangbua_subsets/lb_subset_tests.csv"),
  .S7, "H. floresiensis vs H. sapiens, rarefied IR and ER on subsets of k = 3-6 scars")

unit_false_pos_lb <- .make_unit_fn(
  "analysis/scripts/false_pos_lb.R", "results/false_pos_lb/false_positive_lb.csv",
  .S7, "false-positive rates of group tests in the Liang Bua design (raw vs rarefied)")

unit_fig_archaeo <- .make_unit_fn(
  "analysis/scripts/fig_archaeo.R",
  c("figures/fig_archaeo.png", "results/fig_archaeo/fig_archaeo_values.csv"),
  .S7, "Fig. 3 -- Liang Bua IR and ER against scar count (raw and rarefied)")

unit_liangbua_sh_test <- .make_unit_fn(
  "analysis/scripts/liangbua_sh_test.R", "results/liangbua_sh_test/pm_lb_tests.csv",
  .S7, "H. floresiensis vs H. sapiens SP-SPHARM 22 features (W*d)")

unit_shuidonggou_vectors <- .make_unit_fn(
  "analysis/scripts/shuidonggou_vectors.R",
  c("results/shuidonggou_vectors/sdg12_scars.csv", "results/shuidonggou_vectors/sdg12_cores.csv"),
  .S8, "read Shuidonggou 12 TPS scar vector files")

unit_shuidonggou_tests <- .make_unit_fn(
  "analysis/scripts/shuidonggou_tests.R", "results/shuidonggou_tests/sdg12_parameter_tests.csv",
  .S8, "dolomite vs chert comparisons by scar class")

unit_fig_shuidonggou <- .make_unit_fn(
  "analysis/scripts/fig_shuidonggou.R",
  c("figures/fig_shuidonggou.png", "results/fig_shuidonggou/fig_shuidonggou_values.csv"),
  .S8, "Figure -- Shuidonggou 12 platform SPI against platform scar count")

# ---- supplementary material (added 2026-11) -----------------------------------------
unit_ideal_models <- .make_unit_fn(
  "analysis/scripts/ideal_models.R", "results/ideal_models/ideal_models_rarefied.csv",
  "Supplementary S4", "rarefied SPI, ER, IR of the ideal models")

# ---- supplementary S8: sensitivity analyses (added 2026-11) ------------------------
.SS <- "Supplementary S8: Sensitivity analyses"

unit_sens_spi_weighting <- .make_unit_fn(
  "analysis/scripts/sens_spi_weighting.R",
  c("results/sens_spi_weighting/spi_cores.csv",
    "results/sens_spi_weighting/spi_correlations.csv",
    "results/sens_spi_weighting/spi_type_summary.csv",
    "results/sens_spi_weighting/spi_kendall.csv",
    "results/sens_spi_weighting/spi_diff_summary.csv",
    "results/sens_spi_weighting/spi_diff_top5.csv",
    "figures/sens_spi_weighting/fig_sens_spi_weighting.png"),
  .SS, "length-weighted against unit-vector SPI (EXP 58, Sandinggai 49)")

unit_sens_scar_length <- .make_unit_fn(
  "analysis/scripts/sens_scar_length.R",
  c("results/sens_scar_length/counts.csv", "results/sens_scar_length/verdicts.csv",
    "results/sens_scar_length/angles_levdisc.csv", "results/sens_scar_length/angles_sdg_ranges.csv",
    "results/sens_scar_length/spharm_overall.csv", "results/sens_scar_length/spharm_pairwise.csv",
    "results/sens_scar_length/lb.csv"),
  .SS, "scar-length thresholds T = 0, 5, 10 mm (EXP, Sandinggai, Liang Bua)")

unit_sens_angle_jitter <- .make_unit_fn(
  "analysis/scripts/sens_angle_jitter.R",
  c("results/sens_angle_jitter/jitter_levdisc.csv", "results/sens_angle_jitter/jitter_realized.csv",
    "results/sens_angle_jitter/jitter_sdg_ranges.csv", "results/sens_angle_jitter/jitter_class_shift.csv"),
  .SS, "direction recording error, sigma = 5-20 deg, and CPI / PRA")

unit_sens_start_truncation <- .make_unit_fn(
  "analysis/scripts/sens_start_truncation.R",
  c("results/sens_start_truncation/trunc_levdisc.csv",
    "results/sens_start_truncation/trunc_class_shift.csv"),
  .SS, "truncated scar starts and CPI / PRA")

unit_sens_sh_start_truncation <- .make_unit_fn(
  "analysis/scripts/sens_sh_start_truncation.R",
  c("results/sens_sh_start_truncation/sh_trunc_f0.csv",
    "results/sens_sh_start_truncation/sh_trunc_reps.csv",
    "results/sens_sh_start_truncation/sh_trunc_overall.csv",
    "results/sens_sh_start_truncation/sh_trunc_nsig.csv",
    "results/sens_sh_start_truncation/sh_trunc_pairs.csv"),
  .SS, "truncated scar starts and the SP-SPHARM type tests (800 replicates, parallel)")

unit_sens_sh_degree <- .make_unit_fn(
  "analysis/scripts/sens_sh_degree.R",
  c("results/sens_sh_degree/sh_degree_overall.csv", "results/sens_sh_degree/sh_degree_pairwise.csv"),
  .SS, "highest spherical harmonic degree L = 4-8 of the SP-SPHARM features")

unit_sens_rarefied_cap <- .make_unit_fn(
  "analysis/scripts/sens_rarefied_cap.R",
  c("results/sens_rarefied_cap/cap_cores.csv", "results/sens_rarefied_cap/cap_max.csv",
    "results/sens_rarefied_cap/cap_lb_tests.csv"),
  .SS, "cap on the combinations of the rarefied indices against full enumeration")

unit_sens_reference_frame <- .make_unit_fn(
  "analysis/scripts/sens_reference_frame.R",
  c("results/sens_reference_frame/frame_core_change.csv",
    "results/sens_reference_frame/frame_core_detail.csv",
    "results/sens_reference_frame/frame_levdisc.csv",
    "results/sens_reference_frame/frame_sdg_ranges.csv",
    "results/sens_reference_frame/frame_cpi_lt90.csv",
    "results/sens_reference_frame/frame_alt_centre_offset.csv",
    "results/sens_reference_frame/frame_cpi_mean_reps.csv"),
  .SS, "centre and plane of CPI / PRA perturbed")

unit_sens_cpi_below90 <- .make_unit_fn(
  "analysis/scripts/sens_cpi_below90.R", "results/sens_cpi_below90/cpi_below90.csv",
  .SS, "list of the scars with CPI < 90 deg (EXP and Sandinggai peripheral cores)")

unit_fig_sensitivity_summary <- .make_unit_fn(
  "analysis/scripts/fig_sensitivity_summary.R",
  c("figures/sensitivity/fig_sensitivity_summary.png",
    "results/fig_sensitivity_summary/fig_sensitivity_summary_values.csv"),
  .SS, "Supplementary figure -- share of significant Levallois - Discoid comparisons")

unit_fig_sens_length <- .make_unit_fn(
  "analysis/scripts/fig_sens_length.R",
  c("figures/sensitivity/fig_sens_length.png",
    "results/fig_sens_length/fig_sens_length_values.csv"),
  .SS, "Supplementary figure -- scar-length thresholds (Levallois - Discoid, Liang Bua d)")

unit_fig_sens_frame <- .make_unit_fn(
  "analysis/scripts/fig_sens_frame.R",
  c("figures/sensitivity/fig_sens_frame.png",
    "results/fig_sens_frame/fig_sens_frame_boxes.csv",
    "results/fig_sens_frame/fig_sens_frame_sdg.csv"),
  .SS, "Supplementary figure -- CPI mean under perturbed reference frames")

unit_fig_sens_descriptor <- .make_unit_fn(
  "analysis/scripts/fig_sens_descriptor.R",
  c("figures/sensitivity/fig_sens_descriptor.png",
    "results/fig_sens_descriptor/fig_sens_descriptor_values.csv"),
  .SS, "Supplementary figure -- SP-SPHARM pairwise tests under truncation and degree L")

unit_fig_sens_agreement <- .make_unit_fn(
  "analysis/scripts/fig_sens_agreement.R",
  c("figures/sensitivity/fig_sens_agreement.png",
    "results/fig_sens_agreement/fig_sens_agreement_values.csv"),
  .SS, "Supplementary figure -- agreement of each perturbation with the claims of the main text")

unit_fig_sens_spi <- .make_unit_fn(
  "analysis/scripts/fig_sens_spi.R",
  c("figures/sensitivity/fig_sens_spi.png", "results/fig_sens_spi/fig_sens_spi_values.csv"),
  .SS, "Supplementary figure -- length-weighted against unit-vector SPI (scatter panels)")

# Evaluate paper/_analysis.R in an isolated environment and return all bindings
# as a named list for inline R expressions and tables in the Quarto documents.
unit_analysis_values <- function(...) {
  cat("\n==================== [Stage 9/9: Manuscript] analysis_values -- paper/_analysis.R bindings ====================\n")
  t0 <- proc.time()[["elapsed"]]
  env <- new.env(parent = globalenv())
  r_files <- setdiff(
    list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE),
    here::here("R", "tar_pipeline.R")
  )
  for (rf in r_files) {
    sys.source(rf, envir = env, keep.source = FALSE)
  }
  sys.source(here::here("paper", "_analysis.R"), envir = env, keep.source = FALSE)
  out <- as.list(env, all.names = TRUE)
  elapsed <- proc.time()[["elapsed"]] - t0
  cat(sprintf("---- Completed [Stage 9/9: Manuscript] analysis_values in %.1fs (%d bindings)\n",
              elapsed, length(out)))
  out
}
