# pipeline.R -- the whole analysis, from data/raw/ to every table that
# paper/_analysis.R reads, in dependency order. Each unit runs in its own R
# process from the project root and writes to results/<unit>/; the run stops at
# the first unit that fails.
#
#   Rscript analysis/scripts/pipeline.R

UNITS <- c(
  "fabric.R",               # SPI, ER, IR of every specimen
  "scar_angles.R",          # per-scar CPI and PRA: EXP peripheral cores, ideal models, Sandinggai
  "angle_summary.R",        # CPI and PRA core by core, and the pooled readings
  "angle_bias.R",           # scar-count drift of the CPI and PRA core summaries
  "ir_pra_check.R",         # IR against the IR implied by the per-scar PRA
  "null_anchors.R",         # analytic anchors of the random cores; stops the run if one fails
  "baseline.R",             # random intervals of SPI, ER, IR for every n = 3..200
  "worked_example.R",       # EXP16 read against the random intervals
  "verdicts.R",             # every specimen against the random interval of its own n
  "gradients.R",            # the five synthetic gradients at 20 scars (parallel)
  "ir_pra_gradients.R",     # IR and the PRA mean and GMD along the out-of-plane spread and plunge gradients
  "response_matrix.R",      # R* and monotonicity of each parameter along each gradient
  "fig_gradients.R",        # Figure 2: target trends, R* and the change of CPI / PRA
  "scar_count_bias.R",      # scar-count bias of the raw values and the rarefied indices
  "effect_size.R",          # power kept by the rarefied indices (Cohen d)
  "false_pos_pool.R",       # pool of simulated cores per scar count for the group tests
  "false_pos_tests.R",      # false-positive rates of the group tests, raw vs rarefied
  "rarefaction_demo.R",     # EXP cores read on fewer and fewer of their own scars
  "sh_coef_check.R",        # closed-form coefficients against the production SPHARM file
  "pm_check.R",             # pair-mean spectrum: identities and random directions; stops the run if one fails
  "sh_false_pos.R",         # false positives of the spherical-harmonic group tests: SP-SPHARM features (22), published form (parallel)
  "fig_scarcount.R",        # Figure 3: scar count: random intervals, rarefaction, false positives
  "sh_type_test.R",         # SP-SPHARM features (22): core types, overall and pairwise (W*d)
  "fig_sh_lda.R",           # Figure: LDA of the 58 EXP cores, SP-SPHARM features (22) and the published power spectrum
  "sandinggai_summary.R",   # the 49 Sandinggai cores, core by core and by type
  "sandinggai_groups.R",    # the four structural groups; peripheral cores against EXP
  "liangbua_vectors.R",     # read the Liang Bua vector files
  "liangbua_replication.R", # reproduce Lin et al. (2024)
  "liangbua_groups.R",      # H. floresiensis against H. sapiens: rarefied indices, IR, n
  "fig_archaeo.R",          # Figure: Liang Bua, IR and ER against scar count, raw and rarefied
  "liangbua_sh_test.R",     # H. floresiensis against H. sapiens: SP-SPHARM features (22), no covariate (W*d)
  "shuidonggou_vectors.R",  # read the Shuidonggou 12 TPS files
  "shuidonggou_tests.R",    # dolomite against chert by scar class
  "fig_shuidonggou.R"       # Figure: Shuidonggou 12 platform SPI against platform scar count, raw and rarefied
)

rscript <- file.path(R.home("bin"), "Rscript")
t0 <- proc.time()[["elapsed"]]
for (u in UNITS) {
  cat(sprintf("\n==================== %s ====================\n", u))
  t1 <- proc.time()[["elapsed"]]
  status <- system2(rscript, file.path("analysis", "scripts", u))
  if (!identical(as.integer(status), 0L)) stop(u, " failed (exit status ", status, ")")
  cat(sprintf("---- %s: %.1f min\n", u, (proc.time()[["elapsed"]] - t1) / 60))
}
cat(sprintf("\n==================== total runtime: %.1f min ====================\n",
            (proc.time()[["elapsed"]] - t0) / 60))
