# paper/_analysis.R -- every number the manuscript and supplementary report.
#
# manuscript.qmd and supplementary_1.qmd hold prose, figures and tables only.
# Every value they report is read or derived here from the tables the scripts
# under R/ wrote to results/, and referenced inline as `r name`, so a claim and
# the output behind it cannot drift apart and both documents report the same
# numbers. Nothing is simulated here: run analysis/scripts/pipeline.R first.
#
#   source(here::here("paper", "_analysis.R"))

source(here::here("analysis", "scripts", "setup.R"))   # every function file of R/
suppressPackageStartupMessages(library(dplyr))

# ---------------------------------------------------------------------------
# 1. Reporting helpers (f, pc, fp, rg provided by R/palette.R via setup.R)
# ---------------------------------------------------------------------------

.res <- function(...) here::here("results", ...)
.rd  <- function(...) readr::read_csv(.res(...), show_col_types = FALSE)
.rdc <- function(...) readr::read_csv(.res(...), comment = "#", show_col_types = FALSE)
short_id <- function(id) sub("_.*$", "", id)

# ---------------------------------------------------------------------------
# 2. The result tables
# ---------------------------------------------------------------------------

fabric      <- .rd("fabric", "fabric.csv")
cpi         <- .rd("scar_angles", "cpi.csv")
pra         <- .rd("scar_angles", "pra.csv")
cpi_desc    <- .rd("angle_summary", "cpi_pra_descriptive.csv")
cpi_sum     <- .rd("angle_summary", "cpi_pra_descriptive_summary.csv")
ir_pra     <- .rd("ir_pra_check", "ir_pra_check.csv")

base_tab    <- .rdc("baseline", "baseline_table.csv")
base_q      <- .rd("baseline", "null_quantiles.csv")
worked      <- .rd("worked_example", "worked_example.csv")
verd        <- .rd("verdicts", "verdicts.csv")

grad        <- .rd("gradients", "gradient_curves.csv")
resp        <- .rd("response_matrix", "response_matrix.csv")

sdg_cores   <- .rd("sandinggai_summary", "sdg_cores.csv")
sdg_type    <- .rd("sandinggai_summary", "sdg_by_type.csv")

bias        <- .rd("scar_count_bias", "scar_count_bias.csv")
eff         <- .rd("effect_size", "effect_size_rarefied.csv")
fpg         <- .rd("false_pos_tests", "false_positive_groups.csv")
fpsd        <- .rd("false_pos_pool", "false_positive_sd.csv")
demo        <- .rd("rarefaction_demo", "rarefaction_demo_by_type.csv")

# ---------------------------------------------------------------------------
# 3. Settings
# ---------------------------------------------------------------------------

SEED        <- PROJECT_SEED            # R/settings.R
N_PERM_ALL  <- N_PERM                  # every permutation test
MAX_COMB    <- eval(formals(rarefied_indices)$max_comb)
# the random level of the rarefied indices: mean of random cores of 3 scars
RL_RAREFIED <- rarefied_random_level()             # SPI, ER, IR
N_REP_NULL  <- unique(base_q$n_rep[base_q$parameter == "ER" & base_q$n <= 60])
N_BASE      <- range(base_tab$n[base_tab$parameter == "SPI"])
stopifnot(length(N_REP_NULL) == 1L)

# ---------------------------------------------------------------------------
# 4. Samples
# ---------------------------------------------------------------------------

fabric_exp  <- filter_exp(fabric)
n_exp       <- nrow(fabric_exp)
n_exp_type  <- table(fabric_exp$Typology)          # in TYPOLOGY_ORDER
n_exp_scar  <- range(fabric_exp$n_used)
scar_med_type <- tapply(fabric_exp$n_used, fabric_exp$Typology, stats::median)
scar_med_lev  <- scar_med_type[["Levallois"]]
scar_med_other <- range(scar_med_type[names(scar_med_type) != "Levallois"])

sdg         <- sdg_sample()
n_sdg       <- nrow(sdg)
n_sdg_L3    <- sum(sdg$layer == 3); n_sdg_L4 <- sum(sdg$layer == 4)

n_periph_exp <- sum(cpi_desc$assemblage == "EXP")
n_disc_exp   <- sum(cpi_desc$assemblage == "EXP" & cpi_desc$class == "Discoid")

# ---------------------------------------------------------------------------
# 5. Reading the parameters (Methods) and 3.1
# ---------------------------------------------------------------------------

# the random interval of SPI at a few scar counts (SPI is analytic)
spi_up <- function(n) base_tab$null_upper95[base_tab$parameter == "SPI" & base_tab$n == n]
spi_up4  <- spi_up(4); spi_up6 <- spi_up(6); spi_up20 <- spi_up(20)
stopifnot(spi_up4 > 0.8, spi_up20 < 0.55, spi_up6 > 0.55)
spi_up3  <- spi_up(3)
# the mean of SPI on random cores (simulated; at n = 3 it is the random level
# of rarefied SPI, rarefied_random_level())
spi_mean <- function(n) base_q$mean[base_q$null == "isotropic" & base_q$parameter == "SPI" &
                                      base_q$n == n]
spi_mean3 <- spi_mean(3); spi_mean20 <- spi_mean(20)
stopifnot(length(spi_mean3) == 1L, length(spi_mean20) == 1L,
          isTRUE(all.equal(spi_mean3, RL_RAREFIED[["SPI"]])))

# the gradient models at 20 scars
g_at <- function(fam, par, step) grad$median[grad$family == fam & grad$parameter == par &
                                               grad$step == step]
g_last <- function(fam) max(grad$step[grad$family == fam])
cpi_grad_hi <- g_at("radial", "CPI", 1);  cpi_grad_lo <- g_at("radial", "CPI", g_last("radial"))
pra_grad_lo <- g_at("plunge", "PRA", 1);  pra_grad_hi <- g_at("plunge", "PRA", g_last("plunge"))
ir_plunge  <- grad[grad$family == "plunge" & grad$parameter == "IR", ]
ir_peak_grad <- ir_plunge$x[which.max(ir_plunge$median)]
# IR of random directions at the scar count of the gradients (grad_n, section 9)
ir_med_grad <- base_tab$null_median[base_tab$parameter == "IR" &
                                      base_tab$n == unique(grad$n)]   # results/baseline/baseline_table.csv
stopifnot(length(ir_med_grad) == 1L, ir_med_grad > 0.40, ir_med_grad < 0.55)
# IR, PRA mean and PRA GMD (medians of the draws) where IR peaks on the plunge
# gradient, and at the last step of the out-of-plane spread (filling) gradient
.irpra    <- .rd("ir_pra_gradients", "ir_pra_gradients.csv")   # results/ir_pra_gradients/ir_pra_gradients.csv
.irpra_at <- function(fam, par, step) .irpra$median[.irpra$family == fam & .irpra$parameter == par &
                                                     .irpra$step == step]
.ir_pl    <- .irpra[.irpra$family == "plunge" & .irpra$parameter == "IR", ]
.pk_step  <- .ir_pl$step[which.max(.ir_pl$median)]
.fill_end <- max(.irpra$step[.irpra$family == "filling"])
stopifnot(.ir_pl$x[which.max(.ir_pl$median)] == ir_peak_grad)
ir_plunge_pk      <- .irpra_at("plunge", "IR", .pk_step)            # results/ir_pra_gradients/ir_pra_gradients.csv
pramean_plunge_pk <- .irpra_at("plunge", "PRA_mean", .pk_step)      # results/ir_pra_gradients/ir_pra_gradients.csv
pragmd_plunge_pk  <- .irpra_at("plunge", "PRA_GMD", .pk_step)       # results/ir_pra_gradients/ir_pra_gradients.csv
ir_fill_end       <- .irpra_at("filling", "IR", .fill_end)          # results/ir_pra_gradients/ir_pra_gradients.csv
pramean_fill_end  <- .irpra_at("filling", "PRA_mean", .fill_end)    # results/ir_pra_gradients/ir_pra_gradients.csv
pragmd_fill_end   <- .irpra_at("filling", "PRA_GMD", .fill_end)     # results/ir_pra_gradients/ir_pra_gradients.csv
stopifnot(all(lengths(list(ir_plunge_pk, pramean_plunge_pk, pragmd_plunge_pk,
                           ir_fill_end, pramean_fill_end, pragmd_fill_end)) == 1L))
# the text: at the IR peak of the plunge gradient, IR and the PRA mean are close to
# those at the end of the out-of-plane spread gradient; the PRA GMD tells them apart
stopifnot(abs(ir_plunge_pk - ir_fill_end) < 0.05,
          abs(pramean_plunge_pk - pramean_fill_end) < 5,
          pragmd_plunge_pk < pragmd_fill_end / 2)# where the IR implied by a centripetal plunge peaks: tan^2(theta) = 1/2
ir_peak_theory <- atan(sqrt(0.5)) * 180 / pi

# ideal models: the three verdicts and the two angles
im_tab <- fabric %>% filter(block == "IM") %>%
  select(ID, n = n_used, SPI, ER, IR) %>%
  left_join(verd %>% filter(assemblage == "IM") %>%
              select(ID = specimen, parameter, verdict) %>%
              tidyr::pivot_wider(names_from = parameter, values_from = verdict,
                                 names_prefix = "v_"), by = "ID") %>%
  left_join(cpi %>% select(ID, CPI), by = "ID") %>%
  left_join(pra %>% select(ID, PRA), by = "ID")
lam_laminar <- im_tab[im_tab$ID == "IM_Levallois_laminar", ]
stopifnot(nrow(lam_laminar) == 1L,
          all(unlist(lam_laminar[, c("v_SPI", "v_ER", "v_IR")]) == "indistinguishable"))

# scar-count bias: n = 5 against n = 20, same organisation
bias_at <- function(par, org, n, method = "raw")
  bias$diff[bias$parameter == par & bias$organization == org & bias$n == n &
              bias$method == method]
b5w <- c(SPI = bias_at("SPI", "weak", 5), ER = bias_at("ER", "weak", 5),
         IR = bias_at("IR", "weak", 5))
b5s <- c(SPI = bias_at("SPI", "strong", 5), ER = bias_at("ER", "strong", 5),
         IR = bias_at("IR", "strong", 5))
bias_rarefied_max <- max(abs(bias$diff[bias$method == "rarefied"]))
bias_rarefied_se  <- max(bias$se_diff[bias$method == "rarefied"])

# power kept by the rarefied indices
eff_ratio <- eff$ratio[eff$algorithm == "rarefied"]

# false positives of group comparisons
fp_raw_max    <- max(fpg$rate[fpg$value == "raw"])
fp_rarefied_welch <- fpg$rate[fpg$value == "rarefied" & grepl("Welch", fpg$test)]
fp_rarefied_rank  <- fpg$rate[fpg$value == "rarefied" & !grepl("Welch", fpg$test)]

# the rarefaction demonstration on the EXP cores with >= 15 scars
# (analysis/scripts/rarefaction_demo.R): cores per type, and the mean offset of
# the raw value at k = 5 from k = 15, per type and index
demo_cores  <- with(demo[demo$k == 5L & demo$index == "SPI", ], setNames(cores, type))
demo_k5_raw <- with(demo[demo$k == 5L, ], tapply(offset_raw, list(type, index), identity))
demo_rarefied_max <- max(abs(demo$offset_rarefied))
# the numbers these replace in the text (45 cores; offsets at k = 5 as printed by f())
stopifnot(sum(demo_cores) == 45,
          f(demo_k5_raw["Unidirectional", "SPI"]) == "0.05", f(demo_k5_raw["Discoid", "SPI"]) == "0.20",
          f(demo_k5_raw["Discoid", "ER"]) == "0.21", f(demo_k5_raw["Discoid", "IR"]) == "-0.28",
          f(demo_k5_raw["Bidirectional", "SPI"]) == "0.16",
          abs(demo_k5_raw["Unidirectional", "ER"]) < 0.02)               # "ER 几乎不变"
# the text's upper bound on the rarefied drift: demo_rarefied_max rounded up to 3 decimals,
# so that "均不超过" holds (rounding to nearest would print 0.012 < 0.0125)
demo_rarefied_bound <- ceiling(demo_rarefied_max * 1000) / 1000
stopifnot(demo_rarefied_bound >= demo_rarefied_max)

# ---------------------------------------------------------------------------
# 6. 3.2 Experimental validation
# ---------------------------------------------------------------------------

v_exp <- verd %>% filter(assemblage == "EXP")
n_above <- function(par, type, side = "above")
  sum(v_exp$parameter == par & v_exp$type == type & v_exp$verdict == side)
spi_uni   <- n_above("SPI", "Unidirectional"); n_uni   <- n_exp_type[["Unidirectional"]]
spi_multi <- n_above("SPI", "Multiplatform");  n_multi <- n_exp_type[["Multiplatform"]]
spi_bi    <- n_above("SPI", "Bidirectional");  n_bi    <- n_exp_type[["Bidirectional"]]

# the six bidirectional cores: which parameter detects each
wide_exp <- v_exp %>% select(specimen, type, parameter, verdict) %>%
  tidyr::pivot_wider(names_from = parameter, values_from = verdict)
bi <- wide_exp %>% filter(type == "Bidirectional") %>%
  mutate(er_hi = ER == "above", ir_lo = IR == "below", spi_hi = SPI == "above")
bi_er <- sum(bi$er_hi); bi_ir <- sum(bi$ir_lo)
bi_both  <- sum(bi$er_hi & bi$ir_lo); bi_any <- sum(bi$er_hi | bi$ir_lo | bi$spi_hi)
disc <- wide_exp %>% filter(type == "Discoid")
bi_spi_in <- sum(bi$SPI == "indistinguishable")
# cores detected by any of the three (SPI or ER above, IR below), per type
par_any <- function(type) with(wide_exp[wide_exp$type == type, ],
                               sum(SPI == "above" | ER == "above" | IR == "below"))
uni_any <- par_any("Unidirectional"); multi_any <- par_any("Multiplatform")
stopifnot(bi_any == par_any("Bidirectional"))

# CPI and PRA
cs <- function(q) cpi_sum$value[cpi_sum$quantity == q]
cpi_med_lo   <- cs("EXP All: lowest core median of CPI")
cpi_med_hi   <- cs("EXP All: highest core median of CPI")
cpi_med_all  <- cs("EXP All: median of the core medians of CPI")
cpi_lt135_disc <- cs("EXP Discoid: share of scars with CPI < 135")
cpi_lt135_lev  <- cs("EXP Levallois: share of scars with CPI < 135")
pra_med_disc <- cs("EXP Discoid: median of the core medians of PRA")
pra_med_lev  <- cs("EXP Levallois: median of the core medians of PRA")
pra_iqr_disc <- cs("EXP Discoid: median of the core IQRs of PRA")
pra_iqr_lev  <- cs("EXP Levallois: median of the core IQRs of PRA")
# the core IQRs of PRA behind those two medians, and their Welch t test
pra_iqr_lev_all  <- cpi_desc$PRA_IQR[cpi_desc$assemblage == "EXP" & cpi_desc$class == "Levallois"]
pra_iqr_disc_all <- cpi_desc$PRA_IQR[cpi_desc$assemblage == "EXP" & cpi_desc$class == "Discoid"]
pra_iqr_p <- stats::t.test(pra_iqr_lev_all, pra_iqr_disc_all)$p.value
stopifnot(isTRUE(all.equal(stats::median(pra_iqr_lev_all), pra_iqr_lev)),
          isTRUE(all.equal(stats::median(pra_iqr_disc_all), pra_iqr_disc)))
cpi_disc_lo  <- cs("EXP Discoid: lowest core median of CPI")
cpi_disc_hi  <- cs("EXP Discoid: highest core median of CPI")
cpi_gt135_disc <- cs("EXP Discoid (5 cores pooled): share of scars with CPI > 135")
ir_pra_rho  <- unique(ir_pra$spearman_rho); ir_pra_p <- unique(ir_pra$spearman_p)
n_ir_pra    <- nrow(ir_pra)

# ---------------------------------------------------------------------------
# 8. 3.4 Sandinggai
# ---------------------------------------------------------------------------

sa <- sdg_type[sdg_type$core_type == "All", ]
sdg_scar_med <- sa$scars_median; sdg_lt10 <- sa$n_lt10
sdg_scar_min <- sa$scars_min
sdg_n_min    <- sum(sdg_cores$n == sa$scars_min)
sdg_inside3  <- sa$all_three_inside; sdg_inside3_lt10 <- sa$all_three_inside_lt10
sdg_periph   <- sa$n_with_outline;  sdg_cpi_major <- sa$cpi_gt135_majority
sdg_min_rarefied <- min(sdg_cores$n_scar_rarefied)
stopifnot(n_sdg == 49L, nrow(sdg_cores) == n_sdg)

# ---------------------------------------------------------------------------
# 9. Design constants, read from the code that used them
# ---------------------------------------------------------------------------

n_im       <- sum(fabric$block == "IM")
n_sdg_L2   <- sum(read_sdg_core_types()$layer == 2L)
grad_steps <- max(grad$step)
grad_n     <- unique(grad$n)
grad_draws <- unique(grad$n_draws)
grad_real  <- readRDS(.res("gradients", "gradient_sim.rds"))$spec$R_REAL
stopifnot(length(grad_n) == 1L, length(grad_draws) == 1L)

# the power spectrum P_1..P_6, closed form against the production coefficients:
# the lowest correlation over the six degrees (58 EXP cores)
sh_pow_cor_min <- min(.rd("sh_coef_check", "power_check.csv")$cor)

spi_val      <- .rd("baseline", "spi_analytic_validation.csv")
spi_val_zmax <- max(abs(spi_val$z[spi_val$role == "table"]))

bias_cores   <- unique(bias$n_cores); bias_maxcomb <- unique(bias$max_comb)
eff_cores    <- unique(eff$n_cores)
fp_pool      <- unique(fpg$pool_size); fp_group <- unique(fpg$n_group)
fp_rep       <- unique(fpg$n_rep)
# combinations of three scars at most per core for the rarefied index of the pool
fp_max_comb  <- readRDS(.res("false_pos_pool", "pool.rds"))$max_comb   # results/false_pos_pool/pool.rds
stopifnot(length(fp_max_comb) == 1L, !is.na(fp_max_comb))

# the sentence of 3.2 that says which parameter detects the bidirectional cores
bi_none_ids <- bi$specimen[!(bi$er_hi | bi$ir_lo | bi$spi_hi)]
bi_sentence <- local({
  parts <- c(if (bi_er) sprintf("ER（%d 件高于随机区间）", bi_er),
             if (bi_ir)   sprintf("IR（%d 件低于随机区间）", bi_ir))
  txt <- paste0("它们的组织由 ", paste(parts, collapse = "与 "), "读出")
  if (length(bi_none_ids))
    txt <- paste0(txt, sprintf("；另有 %d 件（%s）三个参数都在随机区间内",
                               length(bi_none_ids), paste(short_id(bi_none_ids), collapse = "、")))
  txt
})

# ---------------------------------------------------------------------------
# 10. Tables of the supplementary material
# ---------------------------------------------------------------------------

# S1: the random intervals, n = 3..60
.bt <- function(par) base_tab[base_tab$parameter == par & base_tab$n <= 60, ]
si_tbl_baseline <- tibble::tibble(
  n = .bt("SPI")$n,
  SPI_med = .bt("SPI")$null_median, SPI_up = .bt("SPI")$null_upper95,
  ER_med = .bt("ER")$null_median, ER_up = .bt("ER")$null_upper95,
  IR_med = .bt("IR")$null_median, IR_lo = .bt("IR")$null_lower05)
stopifnot(identical(.bt("SPI")$n, .bt("ER")$n), identical(.bt("SPI")$n, .bt("IR")$n))

# S2: effect sizes, raw value against rarefied index
FAM_LABEL <- c(polarity = "polarity (% flipped)", dispersion = "angular dispersion (°)",
               filling = "spherical filling (°)")
si_tbl_effect <- eff %>%
  select(parameter, family, x_a, x_b, n_scar, algorithm, d) %>%
  tidyr::pivot_wider(names_from = algorithm, values_from = d) %>%
  transmute(parameter, family = FAM_LABEL[family],
            levels = sprintf("%g vs %g", x_a, x_b), n_scar,
            d_raw = raw, d_rarefied = rarefied, ratio = rarefied / raw)

# S3: false-positive rates, in per cent
si_tbl_fp <- fpg %>%
  mutate(kind = paste(value, ifelse(grepl("Welch", test), "welch", "rank"), sep = "_"),
         rate = 100 * rate) %>%
  select(parameter, organization, design, kind, rate) %>%
  tidyr::pivot_wider(names_from = kind, values_from = rate) %>%
  mutate(design = ifelse(design == "two", "Two", "Four"),
         parameter = factor(parameter, levels = c("SPI", "ER", "IR")),
         organization = factor(organization, levels = c("weak", "strong"))) %>%
  arrange(parameter, organization, desc(design)) %>%
  select(parameter, organization, design, raw_rank, raw_welch, rarefied_rank, rarefied_welch)

# S6, S7: Sandinggai
SDG_ABBR <- c(Unifacial_unidirection = "UU", Unifacial_centripetal = "UC",
              Bifacial_adjacent = "BA", Bifacial_independent = "BI",
              Bifacial_centripetal = "BC", Multifacial = "MF", Core_on_flake = "CF")
.sm <- function(v, verdict) paste0(f(v), ifelse(verdict == "above", "^+^",
                                            ifelse(verdict == "below", "^−^", "")))
si_tbl_sdg <- sdg_cores %>%
  transmute(ID, layer, type = SDG_ABBR[core_type], raw_material, n,
            SPI = .sm(SPI_value, SPI_verdict), ER = .sm(ER_value, ER_verdict),
            IR = .sm(IR_value, IR_verdict),
            rarefied_SPI = f(rarefied_SPI), rarefied_ER = f(rarefied_ER),
            rarefied_IR = f(rarefied_IR),
            CPI = ifelse(is.na(CPI_median), "–", f(CPI_median, 1)),
            share = ifelse(is.na(share_cpi_gt135), "–", paste0(pc(share_cpi_gt135, 0), "%")),
            PRA = ifelse(is.na(PRA_median), "–", sprintf("%s (%s)", f(PRA_median, 1), f(PRA_IQR, 1))))
si_tbl_sdgtype <- sdg_type %>%
  transmute(Type = ifelse(core_type == "All", "All", SDG_ABBR[core_type]),
            Cores = n_cores,
            Scars = sprintf("%g (%d–%d)", scars_median, scars_min, scars_max),
            lt10 = n_lt10, SPI = SPI_above, ER = ER_above, IR = IR_below,
            inside = sprintf("%d (%d)", all_three_inside, all_three_inside_lt10),
            cpi = ifelse(n_with_outline > 0, sprintf("%d/%d", cpi_gt135_majority, n_with_outline), "–"))

# S8: the worked example of the reader guide
si_tbl_worked <- worked %>%
  transmute(parameter, n, value, null_median, bound, percentile,
            reading = ifelse(verdict == "non-random", "organised", "inside: cannot judge"))

# the Chinese names of the five EXP types, for sentences built here
TYPE_ZH <- c(Unidirectional = "单向", Bidirectional = "双向", Levallois = "勒瓦娄哇",
             Discoid = "盘状", Multiplatform = "多台面")

# ---------------------------------------------------------------------------
# 11. 2026-10 新增
# ---------------------------------------------------------------------------
# Added 2026-10-08 for the revised text. Nothing above is changed or removed;
# the old variables are cleaned up once the text has been switched over. Every
# value here is read from an output file, named in the comment on its line.

# 11.1 Spherical harmonics: the SP-SPHARM features (PM, R/pair_mean.R; 22 features, dir_1..dir_6,
# start_2..start_6, same_1..same_6 and diff_2..diff_6) and the published form, the normalised power
# spectrum of the directions (NP_dir).

pm_n_feat <- length(PM_FEATURES)                                    # PM_FEATURES of R/pair_mean.R

# false-positive rate of the group test (W*d + Freedman-Lane, 999 permutations), two groups of m cores
# from one template, by features and covariates
pm_fp_tab <- .rd("sh_false_pos", "pm_null_rates.csv")              # results/sh_false_pos/pm_null_rates.csv
.pmfp <- function(feat, cov, m) pm_fp_tab$rate[pm_fp_tab$features == feat & pm_fp_tab$covariates == cov &
                                                 pm_fp_tab$m == m]
pm_fp_none_m10   <- .pmfp("PM", "none", 10)                         # results/sh_false_pos/pm_null_rates.csv
pm_fp_none_m20   <- .pmfp("PM", "none", 20)                         # results/sh_false_pos/pm_null_rates.csv
pm_fp_n_m10      <- .pmfp("PM", "n", 10)                            # results/sh_false_pos/pm_null_rates.csv
pm_fp_n_m20      <- .pmfp("PM", "n", 20)                            # results/sh_false_pos/pm_null_rates.csv
pm_fp_dir_m10    <- .pmfp("PM_dir", "none", 10)                     # results/sh_false_pos/pm_null_rates.csv
pm_fp_dir_m20    <- .pmfp("PM_dir", "none", 20)                     # results/sh_false_pos/pm_null_rates.csv
pm_fp_start1_m10 <- .pmfp("PM_start1", "none", 10)                  # results/sh_false_pos/pm_null_rates.csv
pm_fp_start1_m20 <- .pmfp("PM_start1", "none", 20)                  # results/sh_false_pos/pm_null_rates.csv
pm_fp_diff1_m10  <- .pmfp("PM_diff1", "none", 10)                   # results/sh_false_pos/pm_null_rates.csv
pm_fp_diff1_m20  <- .pmfp("PM_diff1", "none", 20)                   # results/sh_false_pos/pm_null_rates.csv
np_fp_none_m10   <- .pmfp("NP_dir", "none", 10)                     # results/sh_false_pos/pm_null_rates.csv
np_fp_none_m20   <- .pmfp("NP_dir", "none", 20)                     # results/sh_false_pos/pm_null_rates.csv
np_fp_n_m10      <- .pmfp("NP_dir", "n", 10)                        # results/sh_false_pos/pm_null_rates.csv
np_fp_n_m20      <- .pmfp("NP_dir", "n", 20)                        # results/sh_false_pos/pm_null_rates.csv
pm_fp_mcse_max   <- max(pm_fp_tab$mc_se)                            # results/sh_false_pos/pm_null_rates.csv
pm_fp_datasets   <- unique(pm_fp_tab$datasets)                      # results/sh_false_pos/pm_null_rates.csv
pm_fp_perm       <- unique(pm_fp_tab$permutations)                  # results/sh_false_pos/pm_null_rates.csv

# EXP core types (S8): W*d of the types, no covariate
pm_type_tab <- .rd("sh_type_test", "pm_type_test.csv")             # results/sh_type_test/pm_type_test.csv
.pmt <- function(q) pm_type_tab$value[pm_type_tab$quantity == q]
pm_type_p_alone     <- .pmt("W*d Typology alone, p")                                         # results/sh_type_test/pm_type_test.csv

# EXP core types, the 10 pairs: two-group W*d without covariates, Holm over the pairs
pm_pw_tab <- .rd("sh_type_test", "pm_type_pairwise.csv")           # results/sh_type_test/pm_type_pairwise.csv
pm_pairs_sig   <- sum(pm_pw_tab$p_holm <= 0.05)                     # results/sh_type_test/pm_type_pairwise.csv
pm_pairs_total <- nrow(pm_pw_tab)                                   # results/sh_type_test/pm_type_pairwise.csv
# Levallois against Discoid, Holm-adjusted p (the pair is written "Levallois - Discoid" in the table)
pm_p_lev_disc  <- pm_pw_tab$p_holm[pm_pw_tab$pair == "Levallois - Discoid"]   # results/sh_type_test/pm_type_pairwise.csv
stopifnot(length(pm_p_lev_disc) == 1L, !is.na(pm_p_lev_disc))
.pm_ns <- strsplit(pm_pw_tab$pair[pm_pw_tab$p_holm > 0.05], " - ", fixed = TRUE)
pm_pairs_ns_zh <- paste(vapply(.pm_ns, function(x) paste0(TYPE_ZH[[x[1]]], "与", TYPE_ZH[[x[2]]], "石核"), ""),
                        collapse = "、")                             # results/sh_type_test/pm_type_pairwise.csv

# Liang Bua, the Lin et al. (2024) sample: two-group W*d, no covariate
pm_lb_tab <- .rd("liangbua_sh_test", "pm_lb_tests.csv")            # results/liangbua_sh_test/pm_lb_tests.csv
pm_lb_p   <- pm_lb_tab$p[pm_lb_tab$sample == "lin2024" & pm_lb_tab$test == "W*d, group"]  # results/liangbua_sh_test/pm_lb_tests.csv

# start degree 1 of the EXP cores: the unweighted pair mean over -1 / (n - 1), median over the cores
pm_s1_tab <- .rd("pm_check", "pm_start1.csv")                      # results/pm_check/pm_start1.csv
pm_start1_ratio <- pm_s1_tab$median                                 # results/pm_check/pm_start1.csv
# 11.2 Sandinggai, the four structural groups (analysis/scripts/sandinggai_groups.R)

sdgg_sum  <- .rd("sandinggai_groups", "sdg_groups_summary.csv")    # results/sandinggai_groups/sdg_groups_summary.csv
.sdgg_n <- function(g) sdgg_sum$cores[sdgg_sum$structural_group == g]
sdgg_n_uu <- .sdgg_n("Unifacial polar")                            # results/sandinggai_groups/sdg_groups_summary.csv
sdgg_n_bp <- .sdgg_n("Bifacial polar")                             # results/sandinggai_groups/sdg_groups_summary.csv
sdgg_n_mf <- .sdgg_n("Multifacial")                                # results/sandinggai_groups/sdg_groups_summary.csv
sdgg_n_pe <- .sdgg_n("Peripheral")                                 # results/sandinggai_groups/sdg_groups_summary.csv
# the peripheral group by original type
sdgg_rule <- .rd("sandinggai_groups", "sdg_groups_rule.csv")       # results/sandinggai_groups/sdg_groups_rule.csv
sdgg_pe_uc <- sdgg_rule$cores[sdgg_rule$original_type == "Unifacial_centripetal"]  # results/sandinggai_groups/sdg_groups_rule.csv
sdgg_pe_bc <- sdgg_rule$cores[sdgg_rule$original_type == "Bifacial_centripetal"]   # results/sandinggai_groups/sdg_groups_rule.csv
sdgg_pe_cf <- sdgg_rule$cores[sdgg_rule$original_type == "Core_on_flake"]          # results/sandinggai_groups/sdg_groups_rule.csv
stopifnot(sdgg_n_uu + sdgg_n_bp + sdgg_n_mf + sdgg_n_pe == n_sdg,
          sdgg_pe_uc + sdgg_pe_bc + sdgg_pe_cf == sdgg_n_pe)

# Welch ANOVA among the three non-peripheral groups, and Holm-corrected pairwise Welch t-tests
sdgg_w <- .rd("sandinggai_groups", "sdg_groups_welch.csv")         # results/sandinggai_groups/sdg_groups_welch.csv
.sdgg_w <- function(v, cmp, col = "p") sdgg_w[[col]][sdgg_w$variable == v & sdgg_w$comparison == cmp]
.UB <- "Unifacial polar vs Bifacial polar"; .UM <- "Unifacial polar vs Multifacial"; .BM <- "Bifacial polar vs Multifacial"
sdgg_welch_p_spi <- .sdgg_w("rarefied SPI", "Welch ANOVA, 3 groups")      # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_welch_p_er  <- .sdgg_w("rarefied ER", "Welch ANOVA, 3 groups")       # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_welch_p_ir  <- .sdgg_w("rarefied IR", "Welch ANOVA, 3 groups")       # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_welch_p_n   <- .sdgg_w("scar count", "Welch ANOVA, 3 groups")        # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_spi_uu_bp <- .sdgg_w("rarefied SPI", .UB, "p_holm")             # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_spi_uu_mf <- .sdgg_w("rarefied SPI", .UM, "p_holm")             # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_spi_bp_mf <- .sdgg_w("rarefied SPI", .BM, "p_holm")             # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_er_uu_bp  <- .sdgg_w("rarefied ER", .UB, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_er_uu_mf  <- .sdgg_w("rarefied ER", .UM, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_er_bp_mf  <- .sdgg_w("rarefied ER", .BM, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_ir_uu_bp  <- .sdgg_w("rarefied IR", .UB, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_ir_uu_mf  <- .sdgg_w("rarefied IR", .UM, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_ir_bp_mf  <- .sdgg_w("rarefied IR", .BM, "p_holm")              # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_n_uu_bp   <- .sdgg_w("scar count", .UB, "p_holm")               # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_n_uu_mf   <- .sdgg_w("scar count", .UM, "p_holm")               # results/sandinggai_groups/sdg_groups_welch.csv
sdgg_holm_n_bp_mf   <- .sdgg_w("scar count", .BM, "p_holm")               # results/sandinggai_groups/sdg_groups_welch.csv

# multifacial cores with at least one of SPI, ER, IR outside the random interval of their own n
sdgg_mf <- .rd("sandinggai_groups", "sdg_groups_multifacial.csv")  # results/sandinggai_groups/sdg_groups_multifacial.csv
sdgg_mf_par_det <- sdgg_mf$value[sdgg_mf$quantity ==
  "at least one of SPI, ER, IR outside the random interval (above or below)"]  # results/sandinggai_groups/sdg_groups_multifacial.csv
# the text reads these cores as beyond the interval on the concentrated side (SPI, ER above; IR below):
# the same count, as no multifacial core is outside on the other side only (results/verdicts/verdicts.csv)
.mf_ids <- sdg_cores$ID[sdg_cores$core_type == "Multifacial"]
.mf_sig <- tapply(verd$is_signal[verd$specimen %in% .mf_ids], verd$specimen[verd$specimen %in% .mf_ids], any)
stopifnot(length(.mf_sig) == sdgg_n_mf, sdgg_mf_par_det == sum(.mf_sig))

# peripheral cores against EXP Discoid and EXP Levallois, core by core: group means and Welch t p
sdgpe <- .rd("sandinggai_groups", "sdg_peripheral_vs_exp.csv")    # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
.sdgpe <- function(meas, ctl, col) sdgpe[[col]][sdgpe$measure == meas & sdgpe$control == ctl]
.SH <- "share of scars with CPI > 135"; .CM <- "CPI median (deg)"; .PM <- "PRA median (deg)"
.PI <- "PRA interquartile range (deg)"; .DI <- "EXP Discoid"; .LE <- "EXP Levallois"
sdgpe_share_sdg    <- .sdgpe(.SH, .DI, "mean_sdg")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_share_disc   <- .sdgpe(.SH, .DI, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_share_lev    <- .sdgpe(.SH, .LE, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_share_p_disc <- .sdgpe(.SH, .DI, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_share_p_lev  <- .sdgpe(.SH, .LE, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpi_sdg      <- .sdgpe(.CM, .DI, "mean_sdg")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpi_disc     <- .sdgpe(.CM, .DI, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpi_lev      <- .sdgpe(.CM, .LE, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpi_p_disc   <- .sdgpe(.CM, .DI, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpi_p_lev    <- .sdgpe(.CM, .LE, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pra_sdg      <- .sdgpe(.PM, .DI, "mean_sdg")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pra_disc     <- .sdgpe(.PM, .DI, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pra_lev      <- .sdgpe(.PM, .LE, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pra_p_disc   <- .sdgpe(.PM, .DI, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pra_p_lev    <- .sdgpe(.PM, .LE, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_praiqr_sdg   <- .sdgpe(.PI, .DI, "mean_sdg")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_praiqr_disc  <- .sdgpe(.PI, .DI, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_praiqr_lev   <- .sdgpe(.PI, .LE, "mean_exp")                 # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_praiqr_p_disc <- .sdgpe(.PI, .DI, "p")                       # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_praiqr_p_lev <- .sdgpe(.PI, .LE, "p")                        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
stopifnot(all(sdgpe$mean_sdg == sdgpe_share_sdg | sdgpe$measure != .SH),
          isTRUE(all.equal(.sdgpe(.CM, .LE, "mean_sdg"), sdgpe_cpi_sdg)))

# 11.3 Liang Bua (analysis/scripts/liangbua_*.R), the Lin et al. (2024) sample (lines >= 5 mm); Hf = H. floresiensis, Hs = H. sapiens
lb_gt <- .rd("liangbua_groups", "lb_group_tests.csv")                                 # results/liangbua_groups/lb_group_tests.csv
.lbg <- function(v, col) lb_gt[[col]][lb_gt$sample == "lin2024" & lb_gt$variable == v]
lb_ir_hf   <- .lbg("IR", "mean_Hf")                                # results/liangbua_groups/lb_group_tests.csv
lb_ir_hs   <- .lbg("IR", "mean_Hs")                                # results/liangbua_groups/lb_group_tests.csv
lb_ir_p_mw <- .lbg("IR", "p_mw")                                   # results/liangbua_groups/lb_group_tests.csv
lb_rep <- .rd("liangbua_replication", "lin2024_replication.csv")                           # results/liangbua_replication/lin2024_replication.csv
stopifnot(isTRUE(all.equal(lb_ir_p_mw, lb_rep$reproduced[lb_rep$quantity == "isotropy, Mann-Whitney p"])))
lb_n_hf    <- .lbg("n", "mean_Hf")                                 # results/liangbua_groups/lb_group_tests.csv
lb_n_hs    <- .lbg("n", "mean_Hs")                                 # results/liangbua_groups/lb_group_tests.csv
lb_rspi_hf <- .lbg("rarefied_SPI", "mean_Hf")                      # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rspi_hs <- .lbg("rarefied_SPI", "mean_Hs")                      # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rspi_p  <- .lbg("rarefied_SPI", "p_welch")                      # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rer_hf  <- .lbg("rarefied_ER", "mean_Hf")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rer_hs  <- .lbg("rarefied_ER", "mean_Hs")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rer_p   <- .lbg("rarefied_ER", "p_welch")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rir_hf  <- .lbg("rarefied_IR", "mean_Hf")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rir_hs  <- .lbg("rarefied_IR", "mean_Hs")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rir_p   <- .lbg("rarefied_IR", "p_welch")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
# raw ER (Mann-Whitney, as Lin et al.); its p is the one Lin et al. report, as reproduced
stopifnot(isTRUE(all.equal(.lbg("ER", "p_mw"), lb_rep$reproduced[lb_rep$quantity == "elongation, Mann-Whitney p"])))
# effect sizes, Hf against Hs: Cohen d as cohen_d() of analysis/scripts/effect_size.R, absolute,
# |mean_Hf - mean_Hs| / sqrt((sd_Hf^2 + sd_Hs^2) / 2)
.lbd <- function(v) abs(.lbg(v, "mean_Hf") - .lbg(v, "mean_Hs")) / sqrt((.lbg(v, "sd_Hf")^2 + .lbg(v, "sd_Hs")^2) / 2)
lb_d_ir_raw <- .lbd("IR")                                          # results/liangbua_groups/lb_group_tests.csv
lb_d_ir_rar <- .lbd("rarefied_IR")                                 # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_d_er_raw <- .lbd("ER")                                          # results/liangbua_groups/lb_group_tests.csv
lb_d_er_rar <- .lbd("rarefied_ER")                                 # results/liangbua_groups/lb_group_tests.csv (m = 3)
# both tests for the raw and rarefied IR and ER: Welch t and Mann-Whitney
lb_ir_p_welch <- .lbg("IR", "p_welch")                             # results/liangbua_groups/lb_group_tests.csv
lb_er_p_welch <- .lbg("ER", "p_welch")                             # results/liangbua_groups/lb_group_tests.csv
lb_er_p_mw    <- .lbg("ER", "p_mw")                                # results/liangbua_groups/lb_group_tests.csv
lb_rir_p_mw   <- .lbg("rarefied_IR", "p_mw")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rer_p_mw   <- .lbg("rarefied_ER", "p_mw")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
# Cohen d with its 95% interval (bootstrap stratified by group, percentile; liangbua_groups.R), point
# estimate and interval multiplied by the sign of the observed d, so the estimate is positive and the
# lower end may be negative
.lb_dci <- .rd("liangbua_groups", "lb_d_ci.csv")                                          # results/liangbua_groups/lb_d_ci.csv
.lbdci <- function(v, which) {
  r <- .lb_dci[.lb_dci$variable == v, ]
  stopifnot(nrow(r) == 1L)
  s <- sign(r$d)
  x <- sort(s * c(r$ci_lo, r$ci_hi))
  c(d = s * r$d, lo = x[1], hi = x[2])[[which]]
}
lb_d_ir_raw_lo <- .lbdci("IR", "lo")                               # results/liangbua_groups/lb_d_ci.csv
lb_d_ir_raw_hi <- .lbdci("IR", "hi")                               # results/liangbua_groups/lb_d_ci.csv
lb_d_ir_rar_lo <- .lbdci("rarefied_IR", "lo")                      # results/liangbua_groups/lb_d_ci.csv (m = 3)
lb_d_ir_rar_hi <- .lbdci("rarefied_IR", "hi")                      # results/liangbua_groups/lb_d_ci.csv (m = 3)
lb_d_er_raw_lo <- .lbdci("ER", "lo")                               # results/liangbua_groups/lb_d_ci.csv
lb_d_er_raw_hi <- .lbdci("ER", "hi")                               # results/liangbua_groups/lb_d_ci.csv
lb_d_er_rar_lo <- .lbdci("rarefied_ER", "lo")                      # results/liangbua_groups/lb_d_ci.csv (m = 3)
lb_d_er_rar_hi <- .lbdci("rarefied_ER", "hi")                      # results/liangbua_groups/lb_d_ci.csv (m = 3)
# the bootstrap point estimates are the Cohen d above
stopifnot(abs(.lbdci("IR", "d") - lb_d_ir_raw) < 1e-12, abs(.lbdci("rarefied_IR", "d") - lb_d_ir_rar) < 1e-12,
          abs(.lbdci("ER", "d") - lb_d_er_raw) < 1e-12, abs(.lbdci("rarefied_ER", "d") - lb_d_er_rar) < 1e-12,
          all(.lb_dci$B == 9999L))
# range of the four ER p values (raw and rarefied ER; Welch t and Mann-Whitney), for the text
lb_er_p_min <- min(lb_er_p_welch, lb_er_p_mw, lb_rer_p, lb_rer_p_mw)   # results/liangbua_groups/lb_group_tests.csv
lb_er_p_max <- max(lb_er_p_welch, lb_er_p_mw, lb_rer_p, lb_rer_p_mw)   # results/liangbua_groups/lb_group_tests.csv

# 11.3a Liang Bua, rarefied IR and ER on subsets of k = 4, 5, 6 scars (analysis/scripts/liangbua_subsets.R;
# every core has at least 6 scars; each k with the rule of k = 3: every combination, or MAX_COMB of
# them drawn under the fixed seed). Welch t p; Cohen d absolute, from the group means and SDs as
# lb_d_ir_rar; 95% interval from the bootstrap of liangbua_groups.R, signed as .lbdci
.lb_kt <- .rd("liangbua_subsets", "lb_subset_tests.csv")                                   # results/liangbua_subsets/lb_subset_tests.csv
.lbk <- function(v, k, which) {
  r <- .lb_kt[.lb_kt$variable == v & .lb_kt$k == k, ]
  stopifnot(nrow(r) == 1L)
  x <- sort(sign(r$d_signed) * c(r$ci_lo, r$ci_hi))
  c(d = abs(r$mean_Hf - r$mean_Hs) / sqrt((r$sd_Hf^2 + r$sd_Hs^2) / 2),
    p = r$p_welch, lo = x[1], hi = x[2])[[which]]
}
lb_d_ir_k4    <- .lbk("rarefied_IR", 4, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k5    <- .lbk("rarefied_IR", 5, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k6    <- .lbk("rarefied_IR", 6, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k4_lo <- .lbk("rarefied_IR", 4, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k4_hi <- .lbk("rarefied_IR", 4, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k5_lo <- .lbk("rarefied_IR", 5, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k5_hi <- .lbk("rarefied_IR", 5, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k6_lo <- .lbk("rarefied_IR", 6, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_ir_k6_hi <- .lbk("rarefied_IR", 6, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_rir_p_k4   <- .lbk("rarefied_IR", 4, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_rir_p_k5   <- .lbk("rarefied_IR", 5, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_rir_p_k6   <- .lbk("rarefied_IR", 6, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k4    <- .lbk("rarefied_ER", 4, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k5    <- .lbk("rarefied_ER", 5, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k6    <- .lbk("rarefied_ER", 6, "d")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k4_lo <- .lbk("rarefied_ER", 4, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k4_hi <- .lbk("rarefied_ER", 4, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k5_lo <- .lbk("rarefied_ER", 5, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k5_hi <- .lbk("rarefied_ER", 5, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k6_lo <- .lbk("rarefied_ER", 6, "lo")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_d_er_k6_hi <- .lbk("rarefied_ER", 6, "hi")                      # results/liangbua_subsets/lb_subset_tests.csv
lb_rer_p_k4   <- .lbk("rarefied_ER", 4, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_rer_p_k5   <- .lbk("rarefied_ER", 5, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
lb_rer_p_k6   <- .lbk("rarefied_ER", 6, "p")                       # results/liangbua_subsets/lb_subset_tests.csv
# k = 3 recomputed by the same code equals the values above exactly
stopifnot(.lbk("rarefied_IR", 3, "d") == lb_d_ir_rar, .lbk("rarefied_IR", 3, "p") == lb_rir_p,
          .lbk("rarefied_ER", 3, "d") == lb_d_er_rar, .lbk("rarefied_ER", 3, "p") == lb_rer_p,
          .lbk("rarefied_IR", 3, "lo") == lb_d_ir_rar_lo, .lbk("rarefied_IR", 3, "hi") == lb_d_ir_rar_hi,
          .lbk("rarefied_ER", 3, "lo") == lb_d_er_rar_lo, .lbk("rarefied_ER", 3, "hi") == lb_d_er_rar_hi,
          all(.lb_kt$B == 9999L), all(.lb_kt$max_comb == MAX_COMB))
.new_lbk <- paste0(rep(c("lb_d_ir_k", "lb_rir_p_k", "lb_d_er_k", "lb_rer_p_k"), each = 3), 4:6)
.new_lbk <- c(.new_lbk, paste0(rep(paste0(rep(c("lb_d_ir_k", "lb_d_er_k"), each = 3), 4:6), each = 2), c("_lo", "_hi")))
stopifnot(length(.new_lbk) == 24L,
          all(vapply(mget(.new_lbk), function(x) length(x) == 1L && !is.na(x), TRUE)))

# 11.3b false positives of group tests in the Liang Bua design (analysis/scripts/false_pos_lb.R): the
# models, pool, replicates and tests of false_pos_tests.R, with 10 and 11 cores per group carrying the
# observed scar counts of the H. floresiensis and H. sapiens cores; rates of the Welch t test
.fplb   <- .rd("false_pos_lb", "false_positive_lb.csv")                                    # results/false_pos_lb/false_positive_lb.csv
.fplb_w <- .fplb[.fplb$test == "Welch t", ]
fp_lb_raw_min <- min(.fplb_w$rate[.fplb_w$value == "raw"])        # results/false_pos_lb/false_positive_lb.csv (SPI, ER, IR x weak, strong)
fp_lb_raw_max <- max(.fplb_w$rate[.fplb_w$value == "raw"])        # results/false_pos_lb/false_positive_lb.csv (SPI, ER, IR x weak, strong)
fp_lb_rar_min <- min(.fplb_w$rate[.fplb_w$value == "rarefied"])   # results/false_pos_lb/false_positive_lb.csv (SPI, ER, IR x weak, strong)
fp_lb_rar_max <- max(.fplb_w$rate[.fplb_w$value == "rarefied"])   # results/false_pos_lb/false_positive_lb.csv (SPI, ER, IR x weak, strong)
# IR alone: the median over its two generating models (weak and strong)
fp_lb_raw_ir  <- stats::median(.fplb_w$rate[.fplb_w$value == "raw" & .fplb_w$parameter == "IR"])       # results/false_pos_lb/false_positive_lb.csv
fp_lb_rar_ir  <- stats::median(.fplb_w$rate[.fplb_w$value == "rarefied" & .fplb_w$parameter == "IR"])  # results/false_pos_lb/false_positive_lb.csv
# IR alone: the smaller and the larger of its two generating models (weak and strong)
fp_lb_raw_ir_min <- min(.fplb_w$rate[.fplb_w$value == "raw" & .fplb_w$parameter == "IR"])           # results/false_pos_lb/false_positive_lb.csv
fp_lb_raw_ir_max <- max(.fplb_w$rate[.fplb_w$value == "raw" & .fplb_w$parameter == "IR"])           # results/false_pos_lb/false_positive_lb.csv
fp_lb_rar_ir_min <- min(.fplb_w$rate[.fplb_w$value == "rarefied" & .fplb_w$parameter == "IR"])      # results/false_pos_lb/false_positive_lb.csv
fp_lb_rar_ir_max <- max(.fplb_w$rate[.fplb_w$value == "rarefied" & .fplb_w$parameter == "IR"])      # results/false_pos_lb/false_positive_lb.csv
# cores per simulated group (H. floresiensis, H. sapiens)
fp_lb_n_hf    <- unique(.fplb$n_Hf)                               # results/false_pos_lb/false_positive_lb.csv
fp_lb_n_hs    <- unique(.fplb$n_Hs)                               # results/false_pos_lb/false_positive_lb.csv
# the simulated groups are the observed ones: core counts and scar-count ranges of lb_subset_cores.csv
.lb_kc <- .rd("liangbua_subsets", "lb_subset_cores.csv")                                   # results/liangbua_subsets/lb_subset_cores.csv
.lb_kc <- .lb_kc[.lb_kc$k == 3L, ]
.lb_nhf <- .lb_kc$n[.lb_kc$group == "H. floresiensis"]; .lb_nhs <- .lb_kc$n[.lb_kc$group == "H. sapiens"]
stopifnot(nrow(.fplb_w) == 12L, nrow(.fplb) == 24L, all(.fplb$n_rep == fp_rep), all(.fplb$pool_size == fp_pool),
          setequal(paste(.fplb_w$parameter, .fplb_w$organization), paste(fpsd$parameter, fpsd$organization)),
          sum(.fplb_w$parameter == "IR" & .fplb_w$value == "raw") == 2L,
          fp_lb_n_hf == length(.lb_nhf), fp_lb_n_hs == length(.lb_nhs),
          all(.fplb$scar_min_Hf == min(.lb_nhf)), all(.fplb$scar_max_Hf == max(.lb_nhf)),
          all(.fplb$scar_min_Hs == min(.lb_nhs)), all(.fplb$scar_max_Hs == max(.lb_nhs)))
# scar-count range of each simulated group (= the observed range)
fp_lb_scar_min_hf <- min(.lb_nhf)                                  # results/liangbua_subsets/lb_subset_cores.csv
fp_lb_scar_max_hf <- max(.lb_nhf)                                  # results/liangbua_subsets/lb_subset_cores.csv
fp_lb_scar_min_hs <- min(.lb_nhs)                                  # results/liangbua_subsets/lb_subset_cores.csv
fp_lb_scar_max_hs <- max(.lb_nhs)                                  # results/liangbua_subsets/lb_subset_cores.csv
.new_fplb <- c("fp_lb_raw_min", "fp_lb_raw_max", "fp_lb_rar_min", "fp_lb_rar_max", "fp_lb_raw_ir", "fp_lb_rar_ir",
               "fp_lb_raw_ir_min", "fp_lb_raw_ir_max", "fp_lb_rar_ir_min", "fp_lb_rar_ir_max",
               "fp_lb_n_hf", "fp_lb_n_hs",
               "fp_lb_scar_min_hf", "fp_lb_scar_max_hf", "fp_lb_scar_min_hs", "fp_lb_scar_max_hs")
stopifnot(all(vapply(mget(.new_fplb), function(x) length(x) == 1L && !is.na(x), TRUE)),
          fp_lb_raw_ir_min <= fp_lb_raw_ir, fp_lb_raw_ir <= fp_lb_raw_ir_max,
          fp_lb_rar_ir_min <= fp_lb_rar_ir, fp_lb_rar_ir <= fp_lb_rar_ir_max,
          fp_lb_raw_min <= fp_lb_raw_ir_min, fp_lb_raw_ir_max <= fp_lb_raw_max,
          fp_lb_rar_min <= fp_lb_rar_ir_min, fp_lb_rar_ir_max <= fp_lb_rar_max)

# supplementary_1 S5: the rates of the Liang Bua design (%), formatted with pc() as in the text
si_tbl_fp_lb <- .fplb %>%
  mutate(kind = paste(value, ifelse(test == "Welch t", "welch", "rank"), sep = "_"),
         rate = pc(rate)) %>%
  select(parameter, organization, kind, rate) %>%
  tidyr::pivot_wider(names_from = kind, values_from = rate) %>%
  mutate(parameter = factor(parameter, levels = c("SPI", "ER", "IR")),
         organization = factor(organization, levels = c("weak", "strong"))) %>%
  arrange(parameter, organization) %>%
  select(parameter, organization, raw_rank, raw_welch, rarefied_rank, rarefied_welch)
# the extremes the text prints are cells of the table
.ir_rows <- si_tbl_fp_lb$parameter == "IR"
stopifnot(nrow(si_tbl_fp_lb) == 6L, !anyNA(si_tbl_fp_lb),
          pc(fp_lb_raw_min) %in% si_tbl_fp_lb$raw_welch, pc(fp_lb_raw_max) %in% si_tbl_fp_lb$raw_welch,
          pc(fp_lb_rar_min) %in% si_tbl_fp_lb$rarefied_welch, pc(fp_lb_rar_max) %in% si_tbl_fp_lb$rarefied_welch,
          setequal(c(pc(fp_lb_raw_ir_min), pc(fp_lb_raw_ir_max)), si_tbl_fp_lb$raw_welch[.ir_rows]),
          setequal(c(pc(fp_lb_rar_ir_min), pc(fp_lb_rar_ir_max)), si_tbl_fp_lb$rarefied_welch[.ir_rows]))

# 11.4 SDG12 (analysis/scripts/shuidonggou_*.R), dolomite against chert, by scar class
s12_pt <- .rd("shuidonggou_tests", "sdg12_parameter_tests.csv")                         # results/shuidonggou_tests/sdg12_parameter_tests.csv
.s12 <- function(reading, v, col) s12_pt[[col]][s12_pt$reading == reading & s12_pt$variable == v]
.PL <- "platform scars: rarefied index"; .MB <- "microblade scars: rarefied index"
.BO <- "body scars: rarefied index";     .AL <- "all scars: rarefied index"
# cores entering each comparison (the same for every index of a scar class; checked below)
sdg12_ndol_plat_count <- .s12("platform scars: count", "n", "n_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_nch_plat_count  <- .s12("platform scars: count", "n", "n_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_ndol_plat <- .s12(.PL, "rarefied_SPI", "n_dolomite")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_nch_plat  <- .s12(.PL, "rarefied_SPI", "n_chert")            # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_ndol_mb   <- .s12(.MB, "rarefied_SPI", "n_dolomite")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_nch_mb    <- .s12(.MB, "rarefied_SPI", "n_chert")            # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_ndol_body <- .s12(.BO, "rarefied_SPI", "n_dolomite")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_nch_body  <- .s12(.BO, "rarefied_SPI", "n_chert")            # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_ndol_all  <- .s12(.AL, "rarefied_SPI", "n_dolomite")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_nch_all   <- .s12(.AL, "rarefied_SPI", "n_chert")            # results/shuidonggou_tests/sdg12_parameter_tests.csv
stopifnot(.s12(.PL, "rarefied_ER", "n_dolomite") == sdg12_ndol_plat, .s12(.PL, "rarefied_ER", "n_chert") == sdg12_nch_plat,
          .s12("platform scars: raw", "ER", "n_dolomite") == sdg12_ndol_plat,
          .s12("platform scars: raw", "ER", "n_chert") == sdg12_nch_plat,
          all(vapply(c("rarefied_ER", "rarefied_IR"), function(v) .s12(.MB, v, "n_dolomite") == sdg12_ndol_mb &&
                       .s12(.MB, v, "n_chert") == sdg12_nch_mb &&
                       .s12(.BO, v, "n_dolomite") == sdg12_ndol_body && .s12(.BO, v, "n_chert") == sdg12_nch_body &&
                       .s12(.AL, v, "n_dolomite") == sdg12_ndol_all && .s12(.AL, v, "n_chert") == sdg12_nch_all, TRUE)))
# rarefied indices by scar class: dolomite mean, chert mean, Welch p
sdg12_plat_rspi_dol <- .s12(.PL, "rarefied_SPI", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_rspi_ch  <- .s12(.PL, "rarefied_SPI", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_rspi_p   <- .s12(.PL, "rarefied_SPI", "p_welch")        # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_rer_dol  <- .s12(.PL, "rarefied_ER", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_rer_ch   <- .s12(.PL, "rarefied_ER", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_rer_p    <- .s12(.PL, "rarefied_ER", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rspi_dol   <- .s12(.MB, "rarefied_SPI", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rspi_ch    <- .s12(.MB, "rarefied_SPI", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rspi_p     <- .s12(.MB, "rarefied_SPI", "p_welch")        # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rer_dol    <- .s12(.MB, "rarefied_ER", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rer_ch     <- .s12(.MB, "rarefied_ER", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rer_p      <- .s12(.MB, "rarefied_ER", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rir_dol    <- .s12(.MB, "rarefied_IR", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rir_ch     <- .s12(.MB, "rarefied_IR", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_mb_rir_p      <- .s12(.MB, "rarefied_IR", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rspi_dol <- .s12(.BO, "rarefied_SPI", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rspi_ch  <- .s12(.BO, "rarefied_SPI", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rspi_p   <- .s12(.BO, "rarefied_SPI", "p_welch")        # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rer_dol  <- .s12(.BO, "rarefied_ER", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rer_ch   <- .s12(.BO, "rarefied_ER", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rer_p    <- .s12(.BO, "rarefied_ER", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rir_dol  <- .s12(.BO, "rarefied_IR", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rir_ch   <- .s12(.BO, "rarefied_IR", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_body_rir_p    <- .s12(.BO, "rarefied_IR", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rspi_dol  <- .s12(.AL, "rarefied_SPI", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rspi_ch   <- .s12(.AL, "rarefied_SPI", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rspi_p    <- .s12(.AL, "rarefied_SPI", "p_welch")        # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rer_dol   <- .s12(.AL, "rarefied_ER", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rer_ch    <- .s12(.AL, "rarefied_ER", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rer_p     <- .s12(.AL, "rarefied_ER", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rir_dol   <- .s12(.AL, "rarefied_IR", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rir_ch    <- .s12(.AL, "rarefied_IR", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_all_rir_p     <- .s12(.AL, "rarefied_IR", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
# platform scars: raw ER (3-D), and the platform scar count
sdg12_plat_er_dol   <- .s12("platform scars: raw", "ER", "mean_dolomite")   # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_er_ch    <- .s12("platform scars: raw", "ER", "mean_chert")      # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_er_p     <- .s12("platform scars: raw", "ER", "p_welch")         # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_n_dol    <- .s12("platform scars: count", "n", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_n_ch     <- .s12("platform scars: count", "n", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
# platform scars: raw SPI, of the unit directions (this paper) and length-weighted (Clarkson et al., 2006;
# Cao et al., 2025); the same cores as the rarefied indices of the platform scars
.PR <- "platform scars: raw"; .PW <- "platform scars: raw, length-weighted"
sdg12_plat_spi_dol  <- .s12(.PR, "SPI", "mean_dolomite")           # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_spi_ch   <- .s12(.PR, "SPI", "mean_chert")              # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_spi_p    <- .s12(.PR, "SPI", "p_welch")                 # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_wspi_dol <- .s12(.PW, "SPI_weighted", "mean_dolomite")  # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_wspi_ch  <- .s12(.PW, "SPI_weighted", "mean_chert")     # results/shuidonggou_tests/sdg12_parameter_tests.csv
sdg12_plat_wspi_p   <- .s12(.PW, "SPI_weighted", "p_welch")        # results/shuidonggou_tests/sdg12_parameter_tests.csv
stopifnot(.s12(.PR, "SPI", "n_dolomite") == sdg12_ndol_plat, .s12(.PR, "SPI", "n_chert") == sdg12_nch_plat,
          .s12(.PW, "SPI_weighted", "n_dolomite") == sdg12_ndol_plat,
          .s12(.PW, "SPI_weighted", "n_chert") == sdg12_nch_plat)# the core with scar vectors that is neither dolomite nor chert, left out of the comparisons
s12_cores <- .rd("shuidonggou_vectors", "sdg12_cores.csv")                                # results/shuidonggou_vectors/sdg12_cores.csv
.s12_out  <- s12_cores[s12_cores$has_vectors & !s12_cores$material %in% c("dolomite", "chert"), ]
stopifnot(nrow(.s12_out) == 1L)
sdg12_excl_material <- .s12_out$raw_material                      # results/shuidonggou_vectors/sdg12_cores.csv

# every new value is a single, non-missing value (a failed lookup would give numeric(0))
.new_2026_10 <- grep("^(pm_|np_|sdgg_|sdgpe_|lb_|sdg12_)", ls(), value = TRUE)
.new_2026_10 <- setdiff(.new_2026_10, c("pm_fp_tab", "pm_type_tab", "pm_pw_tab", "pm_lb_tab", "pm_s1_tab",
                                        "sdgg_sum", "sdgg_rule", "sdgg_w", "sdgg_mf", "lb_gt", "lb_rep"))
stopifnot(all(vapply(mget(.new_2026_10), function(x) length(x) == 1L && !is.na(x), TRUE)))
stopifnot(all(c(paste0("lb_d_", rep(c("ir_raw", "ir_rar", "er_raw", "er_rar"), each = 2), c("_lo", "_hi")),
                "lb_ir_p_welch", "lb_er_p_welch", "lb_er_p_mw", "lb_rir_p_mw", "lb_rer_p_mw") %in% .new_2026_10))
stopifnot(pm_pairs_total == 10L)

# 11.5 CPI and PRA as mean and Gini mean difference (GMD), core by core
# (analysis/scripts/angle_summary.R, sandinggai_groups.R, angle_bias.R, null_anchors.R)
# (a) EXP Levallois against EXP Discoid: group means, differences, 95% CIs, and Welch t p
.exp_ang  <- function(cl, col) cpi_desc[[col]][cpi_desc$assemblage == "EXP" & cpi_desc$class == cl]  # results/angle_summary/cpi_pra_descriptive.csv
.welch_ci <- function(col) {
  tt <- stats::t.test(.exp_ang("Levallois", col), .exp_ang("Discoid", col))
  c(diff = unname(tt$estimate[1] - tt$estimate[2]), lo = tt$conf.int[1], hi = tt$conf.int[2],
    p = tt$p.value)
}
.welch_ld <- function(col) .welch_ci(col)[["p"]]
.ci_cpimean <- .welch_ci("CPI_mean")                    # results/angle_summary/cpi_pra_descriptive.csv
.ci_cpigmd  <- .welch_ci("CPI_GMD")                     # results/angle_summary/cpi_pra_descriptive.csv
.ci_pramean <- .welch_ci("PRA_mean")                    # results/angle_summary/cpi_pra_descriptive.csv
.ci_pragmd  <- .welch_ci("PRA_GMD")                     # results/angle_summary/cpi_pra_descriptive.csv
cpi_mean_lev  <- mean(.exp_ang("Levallois", "CPI_mean"))   # results/angle_summary/cpi_pra_descriptive.csv
cpi_mean_disc <- mean(.exp_ang("Discoid", "CPI_mean"))     # results/angle_summary/cpi_pra_descriptive.csv
cpi_mean_p    <- .ci_cpimean[["p"]]                        # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_lev   <- mean(.exp_ang("Levallois", "CPI_GMD"))    # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_disc  <- mean(.exp_ang("Discoid", "CPI_GMD"))      # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_p     <- .ci_cpigmd[["p"]]                         # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_lev  <- mean(.exp_ang("Levallois", "PRA_mean"))   # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_disc <- mean(.exp_ang("Discoid", "PRA_mean"))     # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_p    <- .ci_pramean[["p"]]                        # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_lev   <- mean(.exp_ang("Levallois", "PRA_GMD"))    # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_disc  <- mean(.exp_ang("Discoid", "PRA_GMD"))      # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_p     <- .ci_pragmd[["p"]]                         # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_lev_all  <- .exp_ang("Levallois", "PRA_GMD")       # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_disc_all <- .exp_ang("Discoid", "PRA_GMD")         # results/angle_summary/cpi_pra_descriptive.csv

# (b), (c) the Sandinggai peripheral cores against EXP Discoid and EXP Levallois: group means and Welch t p
.CMN <- "CPI mean (deg)"; .CGM <- "CPI Gini mean difference (deg)"
.PMN <- "PRA mean (deg)"; .PGM <- "PRA Gini mean difference (deg)"
sdgpe_cpimean_sdg    <- .sdgpe(.CMN, .DI, "mean_sdg")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpimean_disc   <- .sdgpe(.CMN, .DI, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpimean_lev    <- .sdgpe(.CMN, .LE, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpimean_p_disc <- .sdgpe(.CMN, .DI, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpimean_p_lev  <- .sdgpe(.CMN, .LE, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpigmd_sdg     <- .sdgpe(.CGM, .DI, "mean_sdg")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpigmd_disc    <- .sdgpe(.CGM, .DI, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpigmd_lev     <- .sdgpe(.CGM, .LE, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpigmd_p_disc  <- .sdgpe(.CGM, .DI, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_cpigmd_p_lev   <- .sdgpe(.CGM, .LE, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pramean_sdg    <- .sdgpe(.PMN, .DI, "mean_sdg")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pramean_disc   <- .sdgpe(.PMN, .DI, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pramean_lev    <- .sdgpe(.PMN, .LE, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pramean_p_disc <- .sdgpe(.PMN, .DI, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pramean_p_lev  <- .sdgpe(.PMN, .LE, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pragmd_sdg     <- .sdgpe(.PGM, .DI, "mean_sdg")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pragmd_disc    <- .sdgpe(.PGM, .DI, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pragmd_lev     <- .sdgpe(.PGM, .LE, "mean_exp")      # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pragmd_p_disc  <- .sdgpe(.PGM, .DI, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
sdgpe_pragmd_p_lev   <- .sdgpe(.PGM, .LE, "p")             # results/sandinggai_groups/sdg_peripheral_vs_exp.csv

# the nine ideal models of the text, model by model (NA: no peripheral outline, no CPI / PRA)
.im_ids <- c("IM_cylindrical_unipolar_cortical", "IM_cylindrical_bipolar", "IM_conical_unipolar_cortical",
             "IM_Multiplatform", "IM_discoid_unifacial", "IM_discoid", "IM_Levallois_preferential",
             "IM_Levallois_convergent", "IM_Levallois_laminar")
im_ang <- .rd("angle_summary", "cpi_pra_ideal_models.csv")       # results/angle_summary/cpi_pra_ideal_models.csv
stopifnot(all(.im_ids %in% im_tab$ID), all(im_ang$ID %in% .im_ids))
.im_val <- function(col) stats::setNames(im_ang[[col]][match(.im_ids, im_ang$ID)], .im_ids)
im_cpimean <- .im_val("CPI_mean")                                  # results/angle_summary/cpi_pra_ideal_models.csv
im_cpigmd  <- .im_val("CPI_GMD")                                   # results/angle_summary/cpi_pra_ideal_models.csv
im_pramean <- .im_val("PRA_mean")                                  # results/angle_summary/cpi_pra_ideal_models.csv
im_pragmd  <- .im_val("PRA_GMD")                                   # results/angle_summary/cpi_pra_ideal_models.csv

# drift of the core summaries on m = 3-15 of the scars of the EXP cores with >= 15 scars
abias <- .rd("angle_bias", "angle_bias_by_class.csv")            # results/angle_bias/angle_bias_by_class.csv
.ab <- function(cl, s, m, col) abias[[col]][abias$class == cl & abias$summary == s & abias$m == m]
ang_iqr_shift3_pct_lev  <- .ab("Levallois", "PRA_IQR", 3, "pct_drift")   # results/angle_bias/angle_bias_by_class.csv
ang_iqr_shift3_pct_disc <- .ab("Discoid", "PRA_IQR", 3, "pct_drift")     # results/angle_bias/angle_bias_by_class.csv
ang_med_shift_max <- max(abs(abias$mean_drift[abias$summary %in% c("CPI_median", "PRA_median")]))  # results/angle_bias/angle_bias_by_class.csv
ang_u_shift_max   <- max(abs(abias$mean_drift[abias$summary %in%
                                                c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")]))  # results/angle_bias/angle_bias_by_class.csv
# SI table: mean value on all scars and mean drift at each m, per class and summary
si_tbl_angle_bias <- abias %>%
  select(class, summary, cores, mean_full, m, mean_drift) %>%
  tidyr::pivot_wider(names_from = m, values_from = mean_drift, names_prefix = "drift_m")  # results/angle_bias/angle_bias_by_class.csv

# per-scar CPI and PRA of random directions: mean and GMD (closed forms, checked by simulation)
nanch <- .rd("null_anchors", "analytic_check.csv")               # results/null_anchors/analytic_check.csv
.nul <- function(q) { r <- nanch[nanch$quantity == q, ]; stopifnot(nrow(r) == 1L, r$pass); r$analytic }
null_cpi_mean <- .nul("CPI per scar, random directions: mean (deg)")                   # results/null_anchors/analytic_check.csv
null_cpi_gmd  <- .nul("CPI per scar, random directions: Gini mean difference (deg)")   # results/null_anchors/analytic_check.csv
null_pra_mean <- .nul("PRA per scar, random directions: mean (deg)")                   # results/null_anchors/analytic_check.csv
null_pra_gmd  <- .nul("PRA per scar, random directions: Gini mean difference (deg)")   # results/null_anchors/analytic_check.csv

.new_angle <- c("cpi_mean_lev", "cpi_mean_disc", "cpi_mean_p", "cpi_gmd_lev", "cpi_gmd_disc", "cpi_gmd_p",
                "pra_mean_lev", "pra_mean_disc", "pra_mean_p", "pra_gmd_lev", "pra_gmd_disc", "pra_gmd_p",
                grep("^sdgpe_(cpimean|cpigmd|pramean|pragmd)_", ls(), value = TRUE),
                "ang_iqr_shift3_pct_lev", "ang_iqr_shift3_pct_disc", "ang_med_shift_max", "ang_u_shift_max",
                "null_cpi_mean", "null_cpi_gmd", "null_pra_mean", "null_pra_gmd")
stopifnot(length(.new_angle) == 40L,
          all(vapply(mget(.new_angle), function(x) length(x) == 1L && !is.na(x), TRUE)),
          length(pra_gmd_lev_all) == sum(cpi_desc$assemblage == "EXP" & cpi_desc$class == "Levallois"),
          length(pra_gmd_disc_all) == sum(cpi_desc$assemblage == "EXP" & cpi_desc$class == "Discoid"),
          sum(!is.na(im_cpimean)) == 5L)
# 11.6 The 2026-10 text: the nine ideal models, Figure 2, scar counts of the angle comparisons
# the ideal models of the text: the nine of .im_ids (11.5); left out are the unipolar
# cylinder and cone whose platform carries one scar (the "scarred" versions: one more
# scar at 90 deg to the flaking direction) and the biface
n_im   <- length(.im_ids)
im_tab <- im_tab[match(.im_ids, im_tab$ID), ]
im_excluded <- setdiff(fabric$ID[fabric$block == "IM"], .im_ids)          # results/fabric/fabric.csv
stopifnot(nrow(im_tab) == n_im, !anyNA(im_tab$ID),
          setequal(im_excluded, c("IM_cylindrical_unipolar_scarred", "IM_conical_unipolar_scarred",
                                  "IM_biface")))

# R* of SPI, ER, IR along a gradient (results/response_matrix/response_matrix.csv)
rstar <- function(par, fam) unname(vapply(par, function(p) {
  v <- resp$R_star[resp$parameter == p & resp$gradient == fam]
  stopifnot(length(v) == 1L)
  v
}, numeric(1)))
# the text: GRR > 1 of SPI, ER and IR on their own gradients (reversal, in-plane, out-of-plane)
stopifnot(rstar("SPI", "polarity") > 1, rstar("ER", "dispersion") > 1, rstar("IR", "filling") > 1)
# change of the CPI / PRA mean along a gradient (deg): max - min of the step medians,
# as block 2 of fig_gradients.R (results/gradients/gradient_curves.csv)
chg <- function(par, fam) {
  m <- grad$median[grad$family == fam & grad$parameter == par]
  stopifnot(par %in% c("CPI", "PRA"), length(m) > 1L)
  max(m) - min(m)
}
# both against the values in the cells of Figure 2b
fig2_cells <- .rd("fig_gradients", "fig_gradients_cells.csv")         # results/fig_gradients/fig_gradients_cells.csv
.f2c <- fig2_cells[fig2_cells$block == "change", ]
.f2r <- fig2_cells[fig2_cells$block == "R*", ]
stopifnot(nrow(.f2c) == 4L, nrow(.f2r) == 15L,
          isTRUE(all.equal(unname(mapply(chg, .f2c$parameter, .f2c$gradient)), .f2c$value)),
          isTRUE(all.equal(unname(mapply(rstar, .f2r$parameter, .f2r$gradient)), .f2r$value)))
rstar_radial_max <- max(rstar(c("SPI", "ER", "IR"), "radial"))         # results/response_matrix/response_matrix.csv

# mean scar count of the three groups of comparisons (b), (c): Sandinggai peripheral, EXP Discoid, EXP Levallois
sdgpe_n_sdg  <- mean(cpi_desc$n_scar[cpi_desc$assemblage == "SDG"])     # results/angle_summary/cpi_pra_descriptive.csv
sdgpe_n_disc <- mean(.exp_ang("Discoid", "n_scar"))                    # results/angle_summary/cpi_pra_descriptive.csv
sdgpe_n_lev  <- mean(.exp_ang("Levallois", "n_scar"))                  # results/angle_summary/cpi_pra_descriptive.csv
stopifnot(sum(cpi_desc$assemblage == "SDG") == unique(sdgpe$n_sdg),
          length(.exp_ang("Discoid", "n_scar")) == unique(sdgpe$n_exp[sdgpe$control == .DI]),
          length(.exp_ang("Levallois", "n_scar")) == unique(sdgpe$n_exp[sdgpe$control == .LE]))

# cores subsampled by angle_bias.R
ang_n_cores <- sum(unique(abias[c("class", "cores")])$cores)           # results/angle_bias/angle_bias_by_class.csv
# ang_iqr_shift3_pct_* (11.5) are already percentages (pct_drift = 100 x drift / value): format with f(), not pc()

# Table: the nine ideal models. SPI, ER, IR raw, "+" when outside the random interval of the
# same n on the organised side (SPI, ER above; IR below); CPI, PRA per-scar means and GMD
.im_short <- c(IM_cylindrical_unipolar_cortical = "Cylindrical, unipolar",
               IM_cylindrical_bipolar           = "Cylindrical, bipolar",
               IM_conical_unipolar_cortical     = "Conical, unipolar",
               IM_Multiplatform                 = "Polyhedral",
               IM_discoid_unifacial             = "Discoid, unifacial",
               IM_discoid                       = "Discoid, bifacial",
               IM_Levallois_preferential        = "Levallois, preferential",
               IM_Levallois_convergent          = "Levallois, convergent",
               IM_Levallois_laminar             = "Levallois, laminar")
.org_side <- vapply(c("SPI", "ER", "IR"), function(p) unique(base_tab$signal_side[base_tab$parameter == p]),
                    character(1))                                       # results/baseline/baseline_table.csv
.idx_cell <- function(p) paste0(f(im_tab[[p]], 2), ifelse(im_tab[[paste0("v_", p)]] == .org_side[[p]], "+", ""))
.ang_cell <- function(x) ifelse(is.na(x), "\u2014", f(x, 1))
tbl_im <- data.frame(Model = unname(.im_short[im_tab$ID]), n = im_tab$n,
                     SPI = .idx_cell("SPI"), ER = .idx_cell("ER"), IR = .idx_cell("IR"),
                     `CPI mean` = .ang_cell(im_cpimean[im_tab$ID]), `CPI GMD` = .ang_cell(im_cpigmd[im_tab$ID]),
                     `PRA mean` = .ang_cell(im_pramean[im_tab$ID]), `PRA GMD` = .ang_cell(im_pragmd[im_tab$ID]),
                     check.names = FALSE, stringsAsFactors = FALSE)
rownames(tbl_im) <- NULL
stopifnot(nrow(tbl_im) == 9L, !anyNA(tbl_im$Model), length(.org_side) == 3L,
          all(vapply(list(n_im, rstar_radial_max, sdgpe_n_sdg, sdgpe_n_disc, sdgpe_n_lev, ang_n_cores),
                     function(x) length(x) == 1L && !is.na(x), TRUE)))

# 11.7 EXP Levallois against EXP Discoid: difference (Levallois - Discoid) and its 95% CI,
# from the Welch t test results computed in 11.5 (a)
cpi_mean_diff  <- .ci_cpimean[["diff"]]                 # results/angle_summary/cpi_pra_descriptive.csv
cpi_mean_ci_lo <- .ci_cpimean[["lo"]]                   # results/angle_summary/cpi_pra_descriptive.csv
cpi_mean_ci_hi <- .ci_cpimean[["hi"]]                   # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_diff   <- .ci_cpigmd[["diff"]]                  # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_ci_lo  <- .ci_cpigmd[["lo"]]                    # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_ci_hi  <- .ci_cpigmd[["hi"]]                    # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_diff  <- .ci_pramean[["diff"]]                 # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_ci_lo <- .ci_pramean[["lo"]]                   # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_ci_hi <- .ci_pramean[["hi"]]                   # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_diff   <- .ci_pragmd[["diff"]]                  # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_ci_lo  <- .ci_pragmd[["lo"]]                    # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_ci_hi  <- .ci_pragmd[["hi"]]                    # results/angle_summary/cpi_pra_descriptive.csv
# cores in the two groups
n_disc <- length(.exp_ang("Discoid", "CPI_mean"))       # results/angle_summary/cpi_pra_descriptive.csv
n_lev  <- length(.exp_ang("Levallois", "CPI_mean"))     # results/angle_summary/cpi_pra_descriptive.csv

# smallest and largest |difference| (deg) among the CPI / PRA group comparisons of the text with
# Welch p <= 0.05: EXP Levallois - EXP Discoid (11.5 (a)) and the Sandinggai peripheral cores
# - EXP Discoid / EXP Levallois (11.5 (b), (c)); four summaries each, 12 comparisons
.ang_d_ld <- c(cpi_mean_diff, cpi_gmd_diff, pra_mean_diff, pra_gmd_diff)   # results/angle_summary/cpi_pra_descriptive.csv
.ang_p_ld <- c(cpi_mean_p, cpi_gmd_p, pra_mean_p, pra_gmd_p)               # results/angle_summary/cpi_pra_descriptive.csv
.ang_pe   <- sdgpe[sdgpe$measure %in% c(.CMN, .CGM, .PMN, .PGM), ]        # results/sandinggai_groups/sdg_peripheral_vs_exp.csv
.ang_sig  <- abs(c(.ang_d_ld, .ang_pe$mean_sdg - .ang_pe$mean_exp))[c(.ang_p_ld, .ang_pe$p) <= 0.05]  # both files above
ang_diff_sig_min <- min(.ang_sig)    # results/angle_summary/cpi_pra_descriptive.csv, results/sandinggai_groups/sdg_peripheral_vs_exp.csv
ang_diff_sig_max <- max(.ang_sig)    # results/angle_summary/cpi_pra_descriptive.csv, results/sandinggai_groups/sdg_peripheral_vs_exp.csv
stopifnot(nrow(.ang_pe) == 8L, setequal(.ang_pe$control, c(.DI, .LE)),
          abs(ang_diff_sig_min - 7.5) <= 0.05, abs(ang_diff_sig_max - 15.5) <= 0.05)

.new_ci <- c(paste0(rep(c("cpi_mean", "cpi_gmd", "pra_mean", "pra_gmd"), each = 3),
                    c("_diff", "_ci_lo", "_ci_hi")), "n_disc", "n_lev", "ang_diff_sig_min", "ang_diff_sig_max")
stopifnot(all(vapply(mget(.new_ci), function(x) length(x) == 1L && !is.na(x), TRUE)),
          n_disc == n_disc_exp, n_disc + n_lev == n_periph_exp,
          isTRUE(all.equal(c(cpi_mean_diff, cpi_gmd_diff, pra_mean_diff, pra_gmd_diff),
                           c(cpi_mean_lev - cpi_mean_disc, cpi_gmd_lev - cpi_gmd_disc,
                             pra_mean_lev - pra_mean_disc, pra_gmd_lev - pra_gmd_disc))),
          isTRUE(all.equal(c(.ci_cpimean[["p"]], .ci_cpigmd[["p"]], .ci_pramean[["p"]], .ci_pragmd[["p"]]),
                           c(cpi_mean_p, cpi_gmd_p, pra_mean_p, pra_gmd_p))))