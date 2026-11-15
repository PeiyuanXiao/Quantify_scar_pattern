# _targets.R -- {targets} pipeline for the core-reduction framework manuscript.
# Run from the project root:
#
#   targets::tar_make()
#
# Check status, descriptions or inspect the dependency graph:
#
#   targets::tar_outdated()
#   targets::tar_manifest(fields = c(name, description, command))
#   targets::tar_visnetwork()

library(targets)
library(tarchetypes)

tar_option_set(
  packages = c(
    "here",
    "readr",
    "readxl",
    "dplyr",
    "tidyr",
    "tibble",
    "ggplot2",
    "patchwork",
    "ragg"
  )
)

tar_source("R")

# Stamp each unit_*() function in the pipeline environment with both the MD5
# digest of its underlying script and explicit symbol references to the R/
# helpers it calls, so edits to analysis/scripts/*.R, paper/_analysis.R, or R/*.R
# automatically invalidate the corresponding target without manual symbol lists.
local({
  env <- tar_option_get("envir")
  r_syms <- ls(env, all.names = TRUE)
  r_syms <- setdiff(r_syms[!startsWith(r_syms, "unit_")],
                    c(".make_unit_fn", "run_unit_script", paste0(".S", 1:8)))
  stamp_fn <- function(fn_name, rel_path) {
    p <- here::here(rel_path)
    if (exists(fn_name, envir = env, inherits = FALSE) && file.exists(p)) {
      fn <- get(fn_name, envir = env, inherits = FALSE)
      md5 <- unname(tools::md5sum(p))
      ast <- parse(file = p, keep.source = FALSE)
      tmp_f <- as.function(c(list(), list(as.call(c(list(as.name("{")), as.list(ast))))))
      used <- sort(intersect(codetools::findGlobals(tmp_f), r_syms))
      ref_call <- as.call(c(list(as.name("list"), md5), lapply(used, as.name)))
      b <- as.list(body(fn))
      body(fn) <- as.call(c(b[1L], list(ref_call), b[-1L]))
      assign(fn_name, fn, envir = env)
    }
  }
  scripts <- list.files(here::here("analysis", "scripts"), pattern = "[.]R$")
  for (s in scripts) {
    u <- sub("[.]R$", "", s)
    stamp_fn(paste0("unit_", u), file.path("analysis", "scripts", s))
  }
  stamp_fn("unit_analysis_values", file.path("paper", "_analysis.R"))
})

list(
  # ---- Input data and asset files --------------------------------------------
  tar_target(
    raw_scar_xlsx,
    "data/raw/Scar_orientation_data.xlsx",
    format = "file",
    description = "Input: scar orientation workbook (EXP, IM, Sandinggai)"
  ),
  tar_target(
    pose_repairs_csv,
    "data/derived/pose_repairs.csv",
    format = "file",
    description = "Input: specimen pose repairs table"
  ),
  tar_target(
    raw_sdg_metric,
    "data/raw/SDG_core_metric.xlsx",
    format = "file",
    description = "Input: Sandinggai core typology and metric workbook"
  ),
  tar_target(
    raw_spharm_direction,
    "data/raw/SPHARM_direction.csv",
    format = "file",
    description = "Input: production SPHARM direction coefficients"
  ),
  tar_target(
    raw_directions_svd,
    "data/raw/directions_aligned_svd.csv",
    format = "file",
    description = "Input: SVD-aligned scar directions"
  ),
  tar_target(
    raw_outlines_dir,
    "data/raw/outlines",
    format = "file",
    description = "Input: peripheral outline curves directory"
  ),
  tar_target(
    raw_liangbua_dir,
    "data/raw/Liang Bua core vectors",
    format = "file",
    description = "Input: Liang Bua core vector files (Lin et al., 2024)"
  ),
  tar_target(
    raw_sdg12_dir,
    "data/raw/Shuidonggou 12 core vectors",
    format = "file",
    description = "Input: Shuidonggou 12 TPS scar vectors (Cao et al., 2025)"
  ),
  tar_target(
    fig_assets_dir,
    "figures/figure_assets",
    format = "file",
    description = "Input: schematic PNG assets for Fig. 1"
  ),

  # ---- 1. Core parameters: fabric, CPI and PRA -------------------------------
  tar_target(
    fabric,
    unit_fabric(raw_scar_xlsx, pose_repairs_csv),
    format = "file",
    description = "Stage 1/9: SPI, ER, IR of every specimen"
  ),
  tar_target(
    scar_angles,
    unit_scar_angles(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_outlines_dir,
      raw_sdg_metric
    ),
    format = "file",
    description = "Stage 1/9: per-scar CPI and PRA (EXP, ideal models, Sandinggai)"
  ),
  tar_target(
    angle_summary,
    unit_angle_summary(scar_angles, raw_sdg_metric),
    format = "file",
    description = "Stage 1/9: CPI and PRA core-by-core and pooled summaries"
  ),
  tar_target(
    angle_bias,
    unit_angle_bias(
      raw_scar_xlsx,
      pose_repairs_csv,
      scar_angles,
      angle_summary,
      fabric
    ),
    format = "file",
    description = "Stage 1/9: scar-count drift of CPI and PRA core summaries"
  ),
  tar_target(
    ir_pra_check,
    unit_ir_pra_check(scar_angles, fabric),
    format = "file",
    description = "Stage 1/9: IR against IR implied by per-scar PRA"
  ),
  tar_target(
    fig_angles,
    unit_fig_angles(scar_angles, angle_summary),
    format = "file",
    description = "Stage 1/9: Figure -- CPI and PRA of the EXP peripheral cores (Levallois vs Discoid)"
  ),

  # ---- 2. Isotropic null baseline and specimen verdicts ----------------------
  tar_target(
    null_anchors,
    unit_null_anchors(),
    format = "file",
    description = "Stage 2/9: analytic anchors of random cores (12 checks)"
  ),
  tar_target(
    baseline,
    unit_baseline(null_anchors),
    format = "file",
    description = "Stage 2/9: random intervals of SPI, ER, IR for n = 3..200"
  ),
  tar_target(
    worked_example,
    unit_worked_example(fabric, baseline),
    format = "file",
    description = "Stage 2/9: EXP16 evaluated against random intervals"
  ),
  tar_target(
    verdicts,
    unit_verdicts(fabric, baseline, raw_sdg_metric),
    format = "file",
    description = "Stage 2/9: every specimen against its n-matched random interval"
  ),

  # ---- 3. Synthetic gradients and response matrix (Fig. 1) -------------------
  tar_target(
    gradients,
    unit_gradients(),
    format = "file",
    description = "Stage 3/9: five synthetic gradients simulated at 20 scars"
  ),
  tar_target(
    ir_pra_gradients,
    unit_ir_pra_gradients(gradients),
    format = "file",
    description = "Stage 3/9: IR and PRA mean/GMD along filling and plunge gradients"
  ),
  tar_target(
    response_matrix,
    unit_response_matrix(gradients, baseline),
    format = "file",
    description = "Stage 3/9: GRR and monotonicity of each parameter across gradients"
  ),
  tar_target(
    fig_gradients,
    unit_fig_gradients(gradients, baseline, response_matrix, fig_assets_dir),
    format = "file",
    description = "Stage 3/9: Fig. 1 -- target trends, GRR and CPI/PRA changes"
  ),

  # ---- 4. Scar-count bias and rarefaction (m = 3) ----------------------------
  tar_target(
    scar_count_bias,
    unit_scar_count_bias(),
    format = "file",
    description = "Stage 4/9: scar-count bias of raw values vs rarefied indices"
  ),
  tar_target(
    effect_size,
    unit_effect_size(),
    format = "file",
    description = "Stage 4/9: power retained by rarefied indices (Cohen's d)"
  ),
  tar_target(
    false_pos_pool,
    unit_false_pos_pool(),
    format = "file",
    description = "Stage 4/9: pool of simulated cores per scar count for group tests"
  ),
  tar_target(
    false_pos_tests,
    unit_false_pos_tests(false_pos_pool),
    format = "file",
    description = "Stage 4/9: false-positive rates of group tests (raw vs rarefied)"
  ),
  tar_target(
    rarefaction_demo,
    unit_rarefaction_demo(raw_scar_xlsx, pose_repairs_csv),
    format = "file",
    description = "Stage 4/9: EXP cores subsampled at smaller scar counts"
  ),

  # ---- 5. Spherical harmonics and pair-mean representation (Fig. 2, S2) ------
  tar_target(
    sh_coef_check,
    unit_sh_coef_check(raw_spharm_direction, raw_directions_svd),
    format = "file",
    description = "Stage 5/9: closed-form SH coefficients vs production SPHARM"
  ),
  tar_target(
    pm_check,
    unit_pm_check(raw_scar_xlsx, pose_repairs_csv, fabric),
    format = "file",
    description = "Stage 5/9: pair-mean spectrum identities and random directions"
  ),
  tar_target(
    sh_false_pos,
    unit_sh_false_pos(raw_scar_xlsx, pose_repairs_csv, pm_check),
    format = "file",
    description = "Stage 5/9: false positives of SH group tests (22 features vs published)"
  ),
  tar_target(
    fig_scarcount,
    unit_fig_scarcount(
      baseline,
      verdicts,
      rarefaction_demo,
      angle_bias,
      false_pos_tests,
      sh_false_pos
    ),
    format = "file",
    description = "Stage 5/9: Fig. 2 -- random intervals, rarefaction and false positives"
  ),
  tar_target(
    sh_type_test,
    unit_sh_type_test(raw_scar_xlsx, pose_repairs_csv, pm_check),
    format = "file",
    description = "Stage 5/9: SP-SPHARM 22 features across EXP core types (W*d)"
  ),
  tar_target(
    fig_sh_lda,
    unit_fig_sh_lda(raw_scar_xlsx, pose_repairs_csv),
    format = "file",
    description = "Stage 5/9: Figure -- LDA of 58 EXP cores (22 SP-SPHARM features)"
  ),

  # ---- 6. Sandinggai case study ----------------------------------------------
  tar_target(
    sandinggai_summary,
    unit_sandinggai_summary(
      verdicts,
      angle_summary,
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_sdg_metric
    ),
    format = "file",
    description = "Stage 6/9: 49 Sandinggai cores core-by-core and by type"
  ),
  tar_target(
    sandinggai_groups,
    unit_sandinggai_groups(sandinggai_summary, angle_summary, raw_sdg_metric),
    format = "file",
    description = "Stage 6/9: four structural groups and peripheral vs EXP comparisons"
  ),

  # ---- 7. Liang Bua case study (Fig. 3) --------------------------------------
  tar_target(
    liangbua_vectors,
    unit_liangbua_vectors(raw_liangbua_dir),
    format = "file",
    description = "Stage 7/9: read Liang Bua scar vector files"
  ),
  tar_target(
    liangbua_replication,
    unit_liangbua_replication(liangbua_vectors),
    format = "file",
    description = "Stage 7/9: reproduce Lin et al. (2024)"
  ),
  tar_target(
    liangbua_groups,
    unit_liangbua_groups(liangbua_vectors),
    format = "file",
    description = "Stage 7/9: H. floresiensis vs H. sapiens (rarefied indices, IR, n)"
  ),
  tar_target(
    liangbua_subsets,
    unit_liangbua_subsets(liangbua_vectors, liangbua_groups),
    format = "file",
    description = "Stage 7/9: rarefied IR and ER on subsets of k = 3-6 scars (k = 3 checked)"
  ),
  tar_target(
    false_pos_lb,
    unit_false_pos_lb(false_pos_pool, liangbua_vectors),
    format = "file",
    description = "Stage 7/9: false positives of group tests in the Liang Bua design"
  ),
  tar_target(
    fig_archaeo,
    unit_fig_archaeo(liangbua_vectors, liangbua_groups, liangbua_replication),
    format = "file",
    description = "Stage 7/9: Fig. 3 -- Liang Bua IR and ER against scar count"
  ),
  tar_target(
    liangbua_sh_test,
    unit_liangbua_sh_test(liangbua_vectors, pm_check),
    format = "file",
    description = "Stage 7/9: H. floresiensis vs H. sapiens SP-SPHARM 22 features (W*d)"
  ),

  # ---- 8. Shuidonggou Locality 12 case study (Supplementary S1) --------------
  tar_target(
    shuidonggou_vectors,
    unit_shuidonggou_vectors(raw_sdg12_dir),
    format = "file",
    description = "Stage 8/9: read Shuidonggou 12 TPS scar vector files"
  ),
  tar_target(
    shuidonggou_tests,
    unit_shuidonggou_tests(shuidonggou_vectors),
    format = "file",
    description = "Stage 8/9: dolomite vs chert comparisons by scar class"
  ),
  tar_target(
    fig_shuidonggou,
    unit_fig_shuidonggou(shuidonggou_vectors, shuidonggou_tests),
    format = "file",
    description = "Stage 8/9: Figure -- Shuidonggou 12 platform SPI vs scar count"
  ),

  # ---- S4. Ideal models, rarefied indices (supplementary S4.3, added 2026-11)
  tar_target(
    ideal_models,
    unit_ideal_models(raw_scar_xlsx, pose_repairs_csv, fabric),
    format = "file",
    description = "Supplementary S4: rarefied SPI, ER, IR of the ideal models"
  ),

  # ---- S8. Sensitivity analyses (supplementary S8, added 2026-11) -----------
  tar_target(
    sens_spi_weighting,
    unit_sens_spi_weighting(raw_scar_xlsx, pose_repairs_csv, raw_sdg_metric, fabric),
    format = "file",
    description = "Supplementary S8: length-weighted against unit-vector SPI"
  ),
  tar_target(
    sens_scar_length,
    unit_sens_scar_length(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_sdg_metric,
      fabric,
      baseline,
      verdicts,
      scar_angles,
      angle_summary,
      sandinggai_summary,
      sh_type_test,
      liangbua_vectors,
      liangbua_groups,
      liangbua_subsets
    ),
    format = "file",
    description = "Supplementary S8: scar-length thresholds T = 0, 5, 10 mm"
  ),
  tar_target(
    sens_angle_jitter,
    unit_sens_angle_jitter(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_outlines_dir,
      raw_sdg_metric,
      scar_angles,
      angle_summary
    ),
    format = "file",
    description = "Supplementary S8: direction recording error and CPI / PRA"
  ),
  tar_target(
    sens_start_truncation,
    unit_sens_start_truncation(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_outlines_dir,
      scar_angles,
      angle_summary
    ),
    format = "file",
    description = "Supplementary S8: truncated scar starts and CPI / PRA"
  ),
  tar_target(
    sens_sh_start_truncation,
    unit_sens_sh_start_truncation(raw_scar_xlsx, pose_repairs_csv, sh_type_test),
    format = "file",
    description = "Supplementary S8: truncated scar starts and the SP-SPHARM type tests"
  ),
  tar_target(
    sens_sh_degree,
    unit_sens_sh_degree(raw_scar_xlsx, pose_repairs_csv, sh_type_test),
    format = "file",
    description = "Supplementary S8: highest degree L = 4-8 of the SP-SPHARM features"
  ),
  tar_target(
    sens_rarefied_cap,
    unit_sens_rarefied_cap(raw_scar_xlsx, pose_repairs_csv, raw_sdg_metric, liangbua_vectors),
    format = "file",
    description = "Supplementary S8: cap on the combinations of the rarefied indices"
  ),
  tar_target(
    sens_reference_frame,
    unit_sens_reference_frame(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_outlines_dir,
      raw_sdg_metric,
      scar_angles,
      angle_summary
    ),
    format = "file",
    description = "Supplementary S8: centre and plane of CPI / PRA perturbed"
  ),
  tar_target(
    sens_cpi_below90,
    unit_sens_cpi_below90(
      raw_scar_xlsx,
      pose_repairs_csv,
      raw_outlines_dir,
      raw_sdg_metric,
      scar_angles,
      angle_summary
    ),
    format = "file",
    description = "Supplementary S8: scars with CPI < 90 deg, listed for checking"
  ),
  tar_target(
    fig_sensitivity_summary,
    unit_fig_sensitivity_summary(sens_angle_jitter, sens_start_truncation, sens_reference_frame),
    format = "file",
    description = "Supplementary S8: figure -- share of significant Levallois - Discoid comparisons"
  ),
  tar_target(
    fig_sens_length,
    unit_fig_sens_length(sens_scar_length),
    format = "file",
    description = "Supplementary S8: figure -- scar-length thresholds (Levallois - Discoid, Liang Bua d)"
  ),
  tar_target(
    fig_sens_frame,
    unit_fig_sens_frame(sens_reference_frame),
    format = "file",
    description = "Supplementary S8: figure -- CPI mean under perturbed reference frames"
  ),
  tar_target(
    fig_sens_descriptor,
    unit_fig_sens_descriptor(sens_sh_start_truncation, sens_sh_degree),
    format = "file",
    description = "Supplementary S8: figure -- SP-SPHARM pairwise tests under truncation and degree L"
  ),
  tar_target(
    fig_sens_agreement,
    unit_fig_sens_agreement(sens_scar_length, sens_angle_jitter, sens_start_truncation, sens_reference_frame),
    format = "file",
    description = "Supplementary S8: figure -- agreement matrix of the perturbations with the main-text claims"
  ),
  tar_target(
    fig_sens_spi,
    unit_fig_sens_spi(sens_spi_weighting),
    format = "file",
    description = "Supplementary S8: figure -- length-weighted against unit-vector SPI (scatter panels)"
  ),

  # ---- 9. Pre-computed manuscript values & Quarto manuscript -----------------
  tar_target(
    analysis_values,
    unit_analysis_values(
      fabric,
      scar_angles,
      angle_summary,
      angle_bias,
      ir_pra_check,
      fig_angles,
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
      fig_sh_lda,
      sandinggai_summary,
      sandinggai_groups,
      liangbua_vectors,
      liangbua_replication,
      liangbua_groups,
      liangbua_subsets,
      false_pos_lb,
      liangbua_sh_test,
      shuidonggou_vectors,
      shuidonggou_tests,
      raw_sdg_metric,
      ideal_models,
      sens_spi_weighting,
      sens_scar_length,
      sens_angle_jitter,
      sens_start_truncation,
      sens_sh_start_truncation,
      sens_sh_degree,
      sens_rarefied_cap,
      sens_reference_frame,
      sens_cpi_below90,
      fig_sensitivity_summary,
      fig_sens_length,
      fig_sens_frame,
      fig_sens_descriptor,
      fig_sens_agreement,
      fig_sens_spi
    ),
    description = "Stage 9/9: pre-computed manuscript & supplementary bindings (paper/_analysis.R)"
  ),
  tar_quarto(
    manuscript,
    path = "paper/manuscript.qmd",
    extra_files = c(
      "paper/_packages.R",
      "paper/references.bib",
      "paper/packages.bib"
    ),
    quarto_args = "--quiet",
    description = "Stage 9/9: render paper/manuscript.qmd -> paper/manuscript.docx"
  )
)
