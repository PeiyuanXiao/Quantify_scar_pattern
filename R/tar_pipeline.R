# tar_pipeline.R -- target functions for the {targets} pipeline (_targets.R).
# Each unit_*() function executes its corresponding analysis unit in a clean
# child environment of globalenv(), verifies that all declared output files
# exist, and returns their relative paths for format = "file" tracking. Explicit
# symbol references to R/ helpers allow {targets} static code analysis to track
# function-level dependencies across R/.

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

unit_fabric <- function(raw_scar_xlsx, pose_repairs_csv) {
  list(filter_exp, read_scar_orientation, save_result, specimen_vectors)
  run_unit_script(
    "analysis/scripts/fabric.R",
    out = "results/fabric/fabric.csv",
    stage = "Stage 1/9: Core parameters",
    desc = "SPI, ER, IR of every specimen"
  )
}

unit_scar_angles <- function(raw_scar_xlsx, pose_repairs_csv, raw_outlines_dir,
                             raw_sdg_metric) {
  list(block_of, filter_peripheral, GAP_MAX, outline_basis,
       outline_frame_check, outline_ids, outline_path, read_scar_orientation,
       ring_angles, save_result, sdg_sample, specimen_vectors, start_ring_basis)
  run_unit_script(
    "analysis/scripts/scar_angles.R",
    out = c(
      "results/scar_angles/cpi.csv",
      "results/scar_angles/cpi_per_scar.csv",
      "results/scar_angles/pra.csv",
      "results/scar_angles/sdg_cpi_pra_per_scar.csv"
    ),
    stage = "Stage 1/9: Core parameters",
    desc = "per-scar CPI and PRA (EXP peripheral, ideal models, Sandinggai)"
  )
}

unit_angle_summary <- function(scar_angles, raw_sdg_metric) {
  list(filter_sdg, gini_md, save_result, sdg_sample)
  run_unit_script(
    "analysis/scripts/angle_summary.R",
    out = c(
      "results/angle_summary/cpi_pra_descriptive.csv",
      "results/angle_summary/cpi_pra_descriptive_summary.csv",
      "results/angle_summary/cpi_pra_ideal_models.csv"
    ),
    stage = "Stage 1/9: Core parameters",
    desc = "CPI and PRA core-by-core and pooled summaries"
  )
}

unit_angle_bias <- function(raw_scar_xlsx, pose_repairs_csv, scar_angles,
                            angle_summary, fabric) {
  list(.rarefied_on_combinations, PROJECT_SEED, read_scar_orientation,
       ring_angle_summary, save_result, specimen_vectors)
  run_unit_script(
    "analysis/scripts/angle_bias.R",
    out = c(
      "results/angle_bias/angle_bias_per_core.csv",
      "results/angle_bias/angle_bias_by_class.csv"
    ),
    stage = "Stage 1/9: Core parameters",
    desc = "scar-count drift of CPI and PRA core summaries"
  )
}

unit_ir_pra_check <- function(scar_angles, fabric) {
  list(save_result)
  run_unit_script(
    "analysis/scripts/ir_pra_check.R",
    out = "results/ir_pra_check/ir_pra_check.csv",
    stage = "Stage 1/9: Core parameters",
    desc = "IR against IR implied by per-scar PRA"
  )
}

unit_null_anchors <- function() {
  list(.pos_ring, eig_desc, gini_md, orientation_tensor, par_fabric,
       rand_unit, ring_angles, RING_CENTRE, RING_NORMAL, save_result, SEED)
  run_unit_script(
    "analysis/scripts/null_anchors.R",
    out = "results/null_anchors/analytic_check.csv",
    stage = "Stage 2/9: Null baseline",
    desc = "analytic anchors of random cores (12 checks)"
  )
}

unit_baseline <- function(null_anchors) {
  list(fs_rel, N_REP, NULL_PARAMS, PAR_ASYMPTOTE, par_fabric, par_lapply,
       PAR_RANGE, rand_unit, results_dir, save_result, scar_baseline_reset,
       SEED, spi_density, spi_quantiles)
  run_unit_script(
    "analysis/scripts/baseline.R",
    out = c(
      "results/baseline/null_quantiles.csv",
      "results/baseline/baseline_quantiles_fine.csv",
      "results/baseline/baseline_table.csv",
      "results/baseline/spi_analytic_validation.csv"
    ),
    stage = "Stage 2/9: Null baseline",
    desc = "random intervals of SPI, ER, IR for n = 3..200",
    reset_baseline = TRUE
  )
}

unit_worked_example <- function(fabric, baseline) {
  list(NULL_PARAMS, save_result, scar_baseline)
  run_unit_script(
    "analysis/scripts/worked_example.R",
    out = "results/worked_example/worked_example.csv",
    stage = "Stage 2/9: Null baseline",
    desc = "EXP16 evaluated against random intervals"
  )
}

unit_verdicts <- function(fabric, baseline, raw_sdg_metric) {
  list(filter_sdg, NULL_PARAMS, save_result, scar_baseline, sdg_sample,
       SDG_TYPE_ORDER, TYPOLOGY_ORDER)
  run_unit_script(
    "analysis/scripts/verdicts.R",
    out = "results/verdicts/verdicts.csv",
    stage = "Stage 2/9: Null baseline",
    desc = "every specimen evaluated against its own n random interval"
  )
}

unit_gradients <- function() {
  list(D_DRAWS, fs_rel, gradient_families, GRADIENT_SEED, gradient_steps,
       N_MATRIX, par_lapply, R_REAL, results_dir, run_gradient_job, save_result)
  run_unit_script(
    "analysis/scripts/gradients.R",
    out = c(
      "results/gradients/gradient_sim.rds",
      "results/gradients/gradient_curves.csv"
    ),
    stage = "Stage 3/9: Synthetic gradients",
    desc = "five synthetic gradients simulated at 20 scars"
  )
}

unit_ir_pra_gradients <- function(gradients) {
  list(.summarise_draws, D_DRAWS, derive_scar_vectors, gini_md, GRADIENT_N,
       gradient_realisation, gradient_seed, gradient_steps, N_MATRIX,
       par_fabric, par_lapply, R_REAL, ring_angles, RING_CENTRE, RING_NORMAL,
       save_result)
  run_unit_script(
    "analysis/scripts/ir_pra_gradients.R",
    out = "results/ir_pra_gradients/ir_pra_gradients.csv",
    stage = "Stage 3/9: Synthetic gradients",
    desc = "IR and PRA mean/GMD along out-of-plane spread and plunge gradients"
  )
}

unit_response_matrix <- function(gradients, baseline) {
  list(GRADIENTS, N_MATRIX, NULL_PARAMS, save_result)
  run_unit_script(
    "analysis/scripts/response_matrix.R",
    out = "results/response_matrix/response_matrix.csv",
    stage = "Stage 3/9: Synthetic gradients",
    desc = "GRR and monotonicity of each parameter across gradients"
  )
}

unit_fig_gradients <- function(gradients, baseline, response_matrix,
                               fig_assets_dir) {
  list(COL_DARK, gradient_steps, GRADIENTS, RAMP_CHANGE, RAMP_RSTAR,
       save_figure, save_result)
  run_unit_script(
    "analysis/scripts/fig_gradients.R",
    out = c(
      "figures/fig_gradients.png",
      "results/fig_gradients/fig_gradients_cells.csv",
      "results/fig_gradients/fig_gradients_states.csv"
    ),
    stage = "Stage 3/9: Synthetic gradients",
    desc = "Fig. 1 -- target trends, GRR and CPI/PRA changes"
  )
}

unit_scar_count_bias <- function() {
  list(M_MODELS, M_PARAMS, par_lapply, PROJECT_SEED, rarefied_indices,
       save_result)
  run_unit_script(
    "analysis/scripts/scar_count_bias.R",
    out = "results/scar_count_bias/scar_count_bias.csv",
    stage = "Stage 4/9: Scar-count bias & rarefaction",
    desc = "scar-count bias of raw values vs rarefied indices"
  )
}

unit_effect_size <- function() {
  list(generate_gradient, GRADIENT_N, gradient_steps, GRADIENTS, par_lapply,
       PROJECT_SEED, rarefied_indices, save_result)
  run_unit_script(
    "analysis/scripts/effect_size.R",
    out = "results/effect_size/effect_size_rarefied.csv",
    stage = "Stage 4/9: Scar-count bias & rarefaction",
    desc = "power retained by rarefied indices (Cohen's d)"
  )
}

unit_false_pos_pool <- function() {
  list(fs_rel, M_MODELS, M_PARAMS, par_lapply, PROJECT_SEED, rarefied_indices,
       results_dir, save_result)
  run_unit_script(
    "analysis/scripts/false_pos_pool.R",
    out = c(
      "results/false_pos_pool/pool.rds",
      "results/false_pos_pool/false_positive_sd.csv"
    ),
    stage = "Stage 4/9: Scar-count bias & rarefaction",
    desc = "pool of simulated cores per scar count for group tests"
  )
}

unit_false_pos_tests <- function(false_pos_pool) {
  list(PROJECT_SEED, save_result)
  run_unit_script(
    "analysis/scripts/false_pos_tests.R",
    out = "results/false_pos_tests/false_positive_groups.csv",
    stage = "Stage 4/9: Scar-count bias & rarefaction",
    desc = "false-positive rates of group tests (raw vs rarefied)"
  )
}

unit_rarefaction_demo <- function(raw_scar_xlsx, pose_repairs_csv) {
  list(filter_exp, par_lapply, PROJECT_SEED, rarefied_indices,
       read_scar_orientation, save_result, specimen_vectors, TYPOLOGY_ORDER)
  run_unit_script(
    "analysis/scripts/rarefaction_demo.R",
    out = "results/rarefaction_demo/rarefaction_demo_by_type.csv",
    stage = "Stage 4/9: Scar-count bias & rarefaction",
    desc = "EXP cores subsampled at successively smaller scar counts"
  )
}

unit_sh_coef_check <- function(raw_spharm_direction, raw_directions_svd) {
  list(A00, cf_c0, cf_c1, DEGREE_FACTOR, filter_exp, POWER_FEATURES,
       POWER_LMAX, power_rows, raw_path, read_spharm_direction, save_result,
       sh_coef, SH_LMAX, W_L)
  run_unit_script(
    "analysis/scripts/sh_coef_check.R",
    out = c(
      "results/sh_coef_check/degree_check.csv",
      "results/sh_coef_check/power_check.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "closed-form SH coefficients against production SPHARM file"
  )
}

unit_pm_check <- function(raw_scar_xlsx, pose_repairs_csv, fabric) {
  list(filter_exp, N_REP, pair_mean, pair_mean_cross, pair_mean_diff1,
       pair_mean_features, PM_DIFF, PM_LMAX, PM_SAME, PM_W, POWER_LMAX,
       power_rows, rand_units, read_scar_orientation, save_result, SEED,
       sh_coef, SH_WEIGHT, specimen_vectors)
  run_unit_script(
    "analysis/scripts/pm_check.R",
    out = c(
      "results/pm_check/pm_identity.csv",
      "results/pm_check/pm_random.csv",
      "results/pm_check/pm_start1.csv",
      "results/pm_check/pm_diff1.csv",
      "results/pm_check/pm_cross_random.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "pair-mean spectrum identities and random directions"
  )
}

unit_sh_false_pos <- function(raw_scar_xlsx, pose_repairs_csv, pm_check) {
  list(filter_exp, fl_p, KAPPA, pair_mean, pair_mean_diff1, pair_mean_features,
       par_lapply, PM_DIR, PM_FEATURES, power_rows, PROJECT_SEED,
       rand_rotation, read_scar_orientation, rvmf_about, save_result,
       SCAR_RADIUS_MIN, sh_coef_list, SH_WEIGHT, specimen_vectors)
  run_unit_script(
    "analysis/scripts/sh_false_pos.R",
    out = c(
      "results/sh_false_pos/pm_null_rates.csv",
      "results/sh_false_pos/pm_null_redraws.csv",
      "results/sh_false_pos/pm_null_pvalues.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "false positives of SH group tests (22 SP-SPHARM features vs published form)"
  )
}

unit_fig_scarcount <- function(baseline, verdicts, rarefaction_demo,
                               angle_bias, false_pos_tests, sh_false_pos) {
  list(COL_ACCENT, COL_DARK, filter_exp, PAL_TYPE, save_figure, save_result,
       TYPOLOGY_ORDER)
  run_unit_script(
    "analysis/scripts/fig_scarcount.R",
    out = c(
      "figures/fig_scarcount.png",
      "results/fig_scarcount/fig_scarcount_values.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "Fig. 2 -- random intervals, rarefaction and false positives"
  )
}

unit_sh_type_test <- function(raw_scar_xlsx, pose_repairs_csv, pm_check) {
  list(filter_exp, fl_p, N_PERM, pair_mean_features, PM_DIFF, PM_DIR,
       PM_FEATURES, PM_SAME, PM_START, read_scar_orientation, save_result,
       SEED, specimen_vectors)
  run_unit_script(
    "analysis/scripts/sh_type_test.R",
    out = c(
      "results/sh_type_test/pm_type_test.csv",
      "results/sh_type_test/pm_type_pairwise.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "SP-SPHARM 22 features across EXP core types (overall and pairwise W*d)"
  )
}

unit_fig_sh_lda <- function(raw_scar_xlsx, pose_repairs_csv,
                            raw_spharm_direction) {
  list(COL_DARK, filter_exp, pair_mean_features, PAL_TYPE, PM_FEATURES,
       read_scar_orientation, read_spharm_direction, save_figure, save_result,
       specimen_vectors, TYPOLOGY_ORDER)
  run_unit_script(
    "analysis/scripts/fig_sh_lda.R",
    out = c(
      "figures/fig_sh_lda.png",
      "results/fig_sh_lda/fig_sh_lda_values.csv",
      "results/fig_sh_lda/fig_sh_lda_ellipses.csv",
      "results/fig_sh_lda/fig_sh_lda_axes.csv",
      "results/fig_sh_lda/fig_sh_lda_loadings.csv",
      "results/fig_sh_lda/fig_sh_lda_accuracy.csv"
    ),
    stage = "Stage 5/9: Spherical harmonics",
    desc = "Figure -- LDA of 58 EXP cores (SP-SPHARM 22 features vs power spectrum)"
  )
}

unit_sandinggai_summary <- function(verdicts, angle_summary, raw_scar_xlsx,
                                    pose_repairs_csv, raw_sdg_metric) {
  list(rarefied_indices, read_scar_orientation, save_result, sdg_sample,
       SDG_TYPE_ORDER)
  run_unit_script(
    "analysis/scripts/sandinggai_summary.R",
    out = c(
      "results/sandinggai_summary/sdg_cores.csv",
      "results/sandinggai_summary/sdg_by_type.csv"
    ),
    stage = "Stage 6/9: Sandinggai case study",
    desc = "49 Sandinggai cores core-by-core and by type"
  )
}

unit_sandinggai_groups <- function(sandinggai_summary, angle_summary,
                                   raw_sdg_metric) {
  list(PATH_SDG_METRIC, results_dir)
  run_unit_script(
    "analysis/scripts/sandinggai_groups.R",
    out = c(
      "results/sandinggai_groups/sdg_groups_rule.csv",
      "results/sandinggai_groups/sdg_groups_summary.csv",
      "results/sandinggai_groups/sdg_groups_welch.csv",
      "results/sandinggai_groups/sdg_groups_multifacial.csv",
      "results/sandinggai_groups/sdg_peripheral_vs_exp.csv"
    ),
    stage = "Stage 6/9: Sandinggai case study",
    desc = "four structural groups and peripheral vs EXP comparisons"
  )
}

unit_liangbua_vectors <- function(raw_liangbua_dir) {
  list(LB_CUTOFF_MM, LB_RAW_DIR, parse_rhino_lines, read_lb_meta, save_result,
       SCAR_LEN_MIN)
  run_unit_script(
    "analysis/scripts/liangbua_vectors.R",
    out = c(
      "results/liangbua_vectors/lb_scars.csv",
      "results/liangbua_vectors/lb_cores.csv"
    ),
    stage = "Stage 7/9: Liang Bua case study",
    desc = "read Liang Bua scar vector files"
  )
}

unit_liangbua_replication <- function(liangbua_vectors) {
  list(LB_CUTOFF_MM, liangbua_select, save_result)
  run_unit_script(
    "analysis/scripts/liangbua_replication.R",
    out = "results/liangbua_replication/lin2024_replication.csv",
    stage = "Stage 7/9: Liang Bua case study",
    desc = "reproduce Lin et al. (2024)"
  )
}

unit_liangbua_groups <- function(liangbua_vectors) {
  list(GROUP_ORDER, LB_CUTOFF_MM, liangbua_select, liangbua_vhat, NULL_PARAMS,
       par_fabric, rarefied_indices, save_result, SEED_LB)
  run_unit_script(
    "analysis/scripts/liangbua_groups.R",
    out = c(
      "results/liangbua_groups/lb_group_tests.csv",
      "results/liangbua_groups/lb_d_ci.csv"
    ),
    stage = "Stage 7/9: Liang Bua case study",
    desc = "H. floresiensis vs H. sapiens (rarefied indices, IR, n)"
  )
}

unit_fig_archaeo <- function(liangbua_vectors, liangbua_groups,
                             liangbua_replication) {
  list(COL_DARK, GROUP_ORDER, LB_CUTOFF_MM, liangbua_select, liangbua_vhat,
       PAL_GROUP, par_fabric, PROJECT_SEED, rarefied_indices, save_figure,
       save_result)
  run_unit_script(
    "analysis/scripts/fig_archaeo.R",
    out = c(
      "figures/fig_archaeo.png",
      "results/fig_archaeo/fig_archaeo_values.csv"
    ),
    stage = "Stage 7/9: Liang Bua case study",
    desc = "Fig. 3 -- Liang Bua IR and ER against scar count (raw and rarefied)"
  )
}

unit_liangbua_sh_test <- function(liangbua_vectors, pm_check) {
  list(derive_scar_vectors, group_factor, LB_CUTOFF_MM, liangbua_select,
       N_PERM, pair_mean_features, PM_FEATURES, save_result, SEED_LB)
  run_unit_script(
    "analysis/scripts/liangbua_sh_test.R",
    out = "results/liangbua_sh_test/pm_lb_tests.csv",
    stage = "Stage 7/9: Liang Bua case study",
    desc = "H. floresiensis vs H. sapiens SP-SPHARM 22 features (W*d)"
  )
}

unit_shuidonggou_vectors <- function(raw_sdg12_dir) {
  list(CLASS_NAME, platform_frame, read_sdg12_meta, read_tps_scars,
       save_result, SCAR_LEN_MIN, SDG12_SCAR_DIR, signed_plunge, unit_dirs)
  run_unit_script(
    "analysis/scripts/shuidonggou_vectors.R",
    out = c(
      "results/shuidonggou_vectors/sdg12_scars.csv",
      "results/shuidonggou_vectors/sdg12_cores.csv"
    ),
    stage = "Stage 8/9: Shuidonggou 12 case study",
    desc = "read Shuidonggou 12 TPS scar vector files"
  )
}

unit_shuidonggou_tests <- function(shuidonggou_vectors) {
  list(NULL_PARAMS, par_fabric, pts_end, pts_start, rarefied_indices,
       save_result, unit_dirs, welch_mat)
  run_unit_script(
    "analysis/scripts/shuidonggou_tests.R",
    out = "results/shuidonggou_tests/sdg12_parameter_tests.csv",
    stage = "Stage 8/9: Shuidonggou 12 case study",
    desc = "dolomite vs chert comparisons by scar class"
  )
}

unit_fig_shuidonggou <- function(shuidonggou_vectors, shuidonggou_tests) {
  list(COL_DARK, MAT_ORDER, PAL_GROUP, par_fabric, PROJECT_SEED,
       rarefied_indices, save_figure, save_result, unit_dirs)
  run_unit_script(
    "analysis/scripts/fig_shuidonggou.R",
    out = c(
      "figures/fig_shuidonggou.png",
      "results/fig_shuidonggou/fig_shuidonggou_values.csv"
    ),
    stage = "Stage 8/9: Shuidonggou 12 case study",
    desc = "Figure -- Shuidonggou 12 platform SPI against platform scar count"
  )
}

# Evaluate paper/_analysis.R in an isolated environment and return all bindings
# as a named list for inline R expressions and tables in the Quarto documents.
unit_analysis_values <- function(
  fabric,
  scar_angles,
  angle_summary,
  angle_bias,
  ir_pra_check,
  null_anchors,
  baseline,
  worked_example,
  verdicts,
  gradients,
  ir_pra_gradients,
  response_matrix,
  fig_gradients,
  scar_count_bias,
  effect_size,
  false_pos_pool,
  false_pos_tests,
  rarefaction_demo,
  sh_coef_check,
  pm_check,
  sh_false_pos,
  sh_type_test,
  sandinggai_summary,
  sandinggai_groups,
  liangbua_vectors,
  liangbua_replication,
  liangbua_groups,
  liangbua_sh_test,
  shuidonggou_vectors,
  shuidonggou_tests,
  raw_sdg_metric
) {
  list(filter_exp, GRADIENT_N, N_PERM, PM_FEATURES, PROJECT_SEED,
       rarefied_indices, rarefied_random_level, read_sdg_core_types, sdg_sample)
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
