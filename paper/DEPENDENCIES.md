# What the manuscript and the supplementary read, and where it comes from

Every number is an inline `r name` defined in `paper/_analysis.R`; the name is
given here with the file it is read from and the script that writes the file.
Paths under `results/` and `figures/`. Scripts are run in order by `R/run_all.R`.

## Main text: figures and tables

The main text cites 图 1-4 and 表 1-3 by number but does not insert them
(decided 2026-09-30); the figures are the PNG files below, and the tables are
to be built from the files named.

| Item | File | Script |
|---|---|---|
| 表 1 (the five parameters) | no data | -- |
| 图 1 gradient strips, SPI / ER / IR | `figures/gradients/fig_gradient_strips_direction.png` | `R/null_model/23_fig_gradient_strips.R` (reads 22, 10b) |
| 图 2 gradient strips, CPI / PRA | `figures/gradients/fig_gradient_strips_position.png` | `23_fig_gradient_strips.R` |
| 图 3 response matrix | `figures/gradients/fig_response_matrix.png` | `24_fig_response_matrix.R` |
| 表 2 ideal models | `params/fabric.csv`, `cpi.csv`, `pra.csv`, `pra_per_scar.csv`, `verdicts/verdicts.csv` | `R/debitage_params/fabric.R`, `cpi.R`, `pra.R`; `14_verdicts.R` |
| 图 4 random intervals and specimens | `figures/null_model/fig_null_bands.png` | `04_figures.R` (reads 02, `fabric.csv`) |
| 表 3 bispectrum vs SPI / ER / IR | `verdicts/bispectrum_by_type.csv` | `33_bispec_verdicts.R` |

## Main text: numbers

| Where | Objects | File | Script |
|---|---|---|---|
| 2.1 samples | `n_exp`, `n_exp_type`, `n_im`, `n_sdg`, `n_sdg_L2` | `params/fabric.csv`; `data/raw/SDG_core_metric.xlsx` via `sdg_sample()` | `fabric.R`; `R/utils/filters.R` |
| 2.4 random intervals, rarefied indices | `N_BASE`, `N_REP_NULL`, `MAX_COMB` | `baseline/baseline_table.csv`, `baseline/null_quantiles.csv`; `formals(rarefied_indices)` | `10_baseline_table.R`, `10b_baseline_final.R`; `R/rarefied/rarefied_indices.R` |
| 2.5 gradients | `grad_steps`, `grad_n`, `grad_draws`, `grad_real`, `GRADIENT_N`, `START_JITTER` | `gradients/gradient_curves.csv`, `gradient_sim.rds`; `gradient_generator.R` | `22_gradients_simulate.R` |
| 2.6, 3.3 | `n_exp` | as above | |
| 3.1 IR peak | `ir_peak_theory` (tan^2 = 1/2); checked against `ir_peak_grad` | `gradients/gradient_curves.csv` | `22` |
| 3.1 CPI / PRA along their gradients | `cpi_grad_hi`, `cpi_grad_lo`, `pra_grad_lo`, `pra_grad_hi` | `gradients/gradient_curves.csv` | `22` |
| 3.1 SPI bounds | `spi_up6`, `spi_up20` | `baseline/baseline_table.csv` | `10b` (SPI analytic) |
| 3.1 scar-count bias | `b5w`, `b5s`, `bias_rarefied_max` | `rarefied/scar_count_bias.csv` | `R/rarefied/01_scar_count_bias.R` |
| 3.1 power kept | `eff_ratio` | `rarefied/effect_size_rarefied.csv` | `R/rarefied/02_effect_size_rarefied.R` |
| 3.1 false positives | `fp_raw_max`, `fp_rarefied_welch` | `rarefied/false_positive_groups.csv` | `R/rarefied/03_false_positive_groups.R` |
| (for citation) rarefaction on the EXP cores | `demo_cores`, `demo_k5_raw`, `demo_rarefied_max` | `rarefied/rarefaction_demo_by_type.csv`; figure `figures/rarefied/fig_rarefaction_demo.png` | `R/rarefied/04_rarefaction_demo.R` |
| (figures) random level of the rarefied indices | `RL_RAREFIED` | `baseline/null_quantiles.csv` (mean, n = 3) | `rarefied_random_level()` in `R/null_model/scar_baseline.R` |
| 3.2 scar counts | `n_exp_scar`, `scar_med_lev`, `scar_med_other` | `params/fabric.csv` | `fabric.R` |
| 3.2 SPI verdicts, bidirectional cores | `spi_uni`, `spi_multi`, `spi_bi`, `bi_sentence` | `verdicts/verdicts.csv` | `14_verdicts.R` |
| 3.2 CPI, PRA | `cpi_med_lo/hi/all`, `cpi_lt135_disc/lev`, `pra_med_disc/lev`, `pra_iqr_disc/lev`, `n_disc_exp` | `params/cpi_pra_descriptive_summary.csv` | `R/debitage_params/cpi_pra_describe.R` |
| 3.3 detection | `bis_det`, `par_det`, `both_det`, `bis_only_n`, `bo_type_text`, `bo_er_text`, `bo_all_in`, `par_not` | `verdicts/bispectrum_by_type.csv`, `bispectrum_verdicts.csv`, `bispectrum_only_cores.csv` | `33_bispec_verdicts.R`, `37_bispec_only_cores.R` |
| 3.3 expected false detections | `bis_expected_false` = `par_not` x `bis_fp` | `null_model/bispec_null_summary.csv` | `32_bispec_null_bounds.R` |
| 3.3 CPI of the bispectrum-only and Discoid cores | `bo_lev_cpi`, `bo_lev_share`, `cpi_disc_lo/hi`, `cpi_gt135_disc` | `verdicts/bispectrum_only_cores.csv`; `params/cpi_pra_descriptive_summary.csv` | `37`; `cpi_pra_describe.R` |
| 3.3 type test | `wd_part_p` | `null_model/bispec_partial_dbrda.csv` | `35_bispec_partial_dbrda.R` |
| 3.4 Sandinggai | `sdg_scar_med`, `sdg_lt10`, `sdg_inside3`, `sdg_inside3_lt10`, `sdg_periph`, `sdg_cpi_major` | `verdicts/sdg_by_type.csv` | `38_sdg_summary.R` |

## Supplementary material 1

| Item | File | Script |
|---|---|---|
| S1 (text only) | -- | -- |
| Table S1 random intervals; S2 numbers `spi_val_zmax` | `baseline/baseline_table.csv`, `baseline/spi_analytic_validation.csv` | `10b_baseline_final.R` |
| Fig. S1 lookup chart | `figures/baseline/fig_baseline_reference.png` | `11_baseline_figures.R` |
| Fig. S2 scar-count bias; S3 numbers | `figures/rarefied/fig_scar_count_bias.png`, `rarefied/scar_count_bias.csv` | `R/rarefied/01_scar_count_bias.R` (models `rarefied_models.R`) |
| Table S2 effect sizes | `rarefied/effect_size_rarefied.csv` | `R/rarefied/02_effect_size_rarefied.R` |
| Table S3 false positives; S5 numbers | `rarefied/false_positive_groups.csv`, `false_positive_sd.csv` | `R/rarefied/03_false_positive_groups.R` |
| S6 IR and PRA | `params/ir_pra_check.csv`; `gradients/gradient_curves.csv` | `cpi_pra_describe.R`; `22` |
| S7 numbers | `null_model/bispec_analytic_degree.csv`, `bispec_analytic_features.csv`, `bispec_null_bounds.csv`, `bispec_null_summary.csv` | `30`, `32` |
| Table S4 bispectrum bounds | `null_model/bispec_null_bounds.csv` | `32_bispec_null_bounds.R` |
| Fig. S3 bispectrum baseline | `figures/null_model/fig_bispec_baseline.png` | `32_bispec_null_bounds.R` |
| Table S5 type test; S8 numbers | `null_model/bispec_partial_dbrda.csv` | `35_bispec_partial_dbrda.R` |
| Tables S6, S7 Sandinggai | `verdicts/sdg_cores.csv`, `sdg_by_type.csv` | `38_sdg_summary.R` (reads 14, `rarefied_indices.R`, `cpi_pra_descriptive.csv`) |
| Table S8 worked example | `baseline/worked_example.csv` | `13_reader_guide.R` |
| Table S9 software | installed packages | `supplementary_1.qmd` |

## Supplementary material 2

Not traced yet. The Sandinggai text, group by group, carries its numbers typed
by hand: none is an inline `r name`, and several come from ad hoc computations
that still need a script under `R/`.

## Upstream of everything above

`fabric.R`, `cpi.R`, `pra.R`, `sdg_cpi_pra.R` (parameters); `01_outline_pose.R`
and `R/model_processing/pose.R` (which outlines are usable, pose repairs);
`01_analytic_anchors.R`, `02_null_distributions.R`, `10a_ir_extension.R`
(null simulations the baseline is built from); `31_bispec_null_simulate.R`
(random cores of the bispectrum). Checks that gate or verify the chain:
`01_analytic_anchors.R`, `30_bispec_analytic_check.R`,
`R/rarefied/00_check_rarefied_indices.R`, `R/verify/01_verify_port.R`,
`R/verify/02_regression_checks.R`, `R/model_processing/03_pose_invariance.R`.
