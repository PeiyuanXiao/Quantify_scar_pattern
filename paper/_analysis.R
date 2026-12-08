# paper/_analysis.R -- every number the manuscript and supplementary report.
#
# manuscript.qmd and supplementary_1.qmd hold prose, figures and tables only.
# Every value they report is read or derived here from the tables the scripts
# under R/ wrote to results/, and referenced inline as `r name`, so a claim and
# the output behind it cannot drift apart and both documents report the same
# numbers. Nothing is simulated here: the {targets} pipeline (_targets.R,
# targets::tar_make()) runs every analysis unit first and then this file, as
# the target analysis_values.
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
# a signed value with a true minus sign (U+2212): differences, d, t
fm <- function(x, digits = 2) sub("^-", "\u2212", f(x, digits))

# Cross-references between the manuscript and the supplementary material
# (R/xref.R). The number of a figure, table or section is read from the Quarto
# source when the reference is made, so a renumbered item is cited by its new
# number; a label that does not exist stops the render.
#   si("tbl-x") -> "Table S3", si("fig-x") -> "Fig. S1", si("sec-si-x") -> "Section S4.3"
#   mt("fig-x") -> "Fig. 5",   mt("tbl-x") -> "Table 3", mt("sec-x")    -> "Section 4.3"
#   si_n(), mt_n(): the number alone ("S3", "5"), for "Tables S3 and S4"
.xref_si <- function(label) xref_lookup(here::here("paper", "supplementary_1.qmd"), label)
.xref_mt <- function(label) xref_lookup(here::here("paper", "manuscript.qmd"), label)
si_n <- function(label) paste0("S", .xref_si(label)$number)
si   <- function(label) paste(XREF_WORD[[.xref_si(label)$type]], si_n(label))
mt_n <- function(label) .xref_mt(label)$number
mt   <- function(label) paste(XREF_WORD[[.xref_mt(label)$type]], mt_n(label))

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
# Results 4.3 since 2026-12-05: "SPI and ER changed least on unidirectional cores,
# and all three indices changed most on discoidal cores"
stopifnot(names(which.min(abs(demo_k5_raw[, "SPI"]))) == "Unidirectional",
          names(which.min(abs(demo_k5_raw[, "ER"]))) == "Unidirectional",
          all(apply(abs(demo_k5_raw[, c("SPI", "ER", "IR")]), 2, function(v) names(which.max(v))) == "Discoid"))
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
pm_type_stat        <- .pmt("W*d Typology alone, statistic")                                 # results/sh_type_test/pm_type_test.csv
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

# the same 10 pairs with the direction-only version of rarefied SP-SPHARM (dir_1-dir_6), with the
# permutations of sh_type_test.R, Holm over the pairs (analysis/scripts/pm_feature_groups.R)
.pm_pwd <- .rd("pm_feature_groups", "pm_pairwise_dir.csv")         # results/pm_feature_groups/pm_pairwise_dir.csv
stopifnot(identical(.pm_pwd$pair, pm_pw_tab$pair), identical(.pm_pwd$n_a, pm_pw_tab$n_a),
          identical(.pm_pwd$n_b, pm_pw_tab$n_b), !anyNA(.pm_pwd$p_holm))
pm_pw_dir_sig <- sum(.pm_pwd$p_holm <= 0.05)                        # results/pm_feature_groups/pm_pairwise_dir.csv

# the 10 pairs as a lower-triangle table of Holm-adjusted p (main-text table of the pairwise comparisons):
# each cell "<full> (<direction-only>)", the Holm-adjusted p of the full version (22 features) and, in
# parentheses, of the direction-only version (6 features), each adjusted over the 10 pairs of its version;
# rows Bidirectional to Multiplatform, columns Unidirectional to Discoidal (written out, no sample sizes);
# the pair "A - B" has A before B in TYPOLOGY_ORDER and goes in row B, column A; the other cells stay ""
.pw_nm   <- function(x) sub("^Discoid$", "Discoidal", x)
.pw_rows <- TYPOLOGY_ORDER[-1]
.pw_cols <- TYPOLOGY_ORDER[-length(TYPOLOGY_ORDER)]
pm_pw_mat <- matrix("", length(.pw_rows), length(.pw_cols),
                    dimnames = list(.pw_nm(.pw_rows), .pw_nm(.pw_cols)))   # results/sh_type_test/pm_type_pairwise.csv
for (.i in seq_len(nrow(pm_pw_tab))) {
  .ab <- strsplit(pm_pw_tab$pair[.i], " - ", fixed = TRUE)[[1]]
  stopifnot(length(.ab) == 2L, match(.ab[1], TYPOLOGY_ORDER) < match(.ab[2], TYPOLOGY_ORDER),
            pm_pw_mat[.pw_nm(.ab[2]), .pw_nm(.ab[1])] == "")               # each cell filled once
  pm_pw_mat[.pw_nm(.ab[2]), .pw_nm(.ab[1])] <- sprintf("%s (%s)",
    formatC(pm_pw_tab$p_holm[.i], format = "f", digits = 3),   # results/sh_type_test/pm_type_pairwise.csv
    formatC(.pm_pwd$p_holm[.i], format = "f", digits = 3))     # results/pm_feature_groups/pm_pairwise_dir.csv
}
# all 10 pairs in, and only in the cells where the column type comes before the row type
stopifnot(sum(pm_pw_mat != "") == 10L, sum(pm_pw_mat != "") == nrow(pm_pw_tab),
          all((pm_pw_mat != "") == outer(seq_along(.pw_rows) + 1L, seq_along(.pw_cols), ">")))

# leave-one-out accuracy of the LDA of the EXP core types on the 22 SP-SPHARM features (analysis/scripts/fig_sh_lda.R)
.lda_acc <- .rd("fig_sh_lda", "fig_sh_lda_accuracy.csv")           # results/fig_sh_lda/fig_sh_lda_accuracy.csv
.lda_all <- .lda_acc[.lda_acc$set == "pm" & .lda_acc$type == "all", ]
stopifnot(nrow(.lda_all) == 1L, .lda_all$cores == 58L)
lda_loo_n   <- as.integer(round(.lda_all$leave_one_out * .lda_all$cores))   # results/fig_sh_lda/fig_sh_lda_accuracy.csv
lda_loo_pct <- pc(.lda_all$leave_one_out, 1)                                # results/fig_sh_lda/fig_sh_lda_accuracy.csv
stopifnot(abs(lda_loo_n / .lda_all$cores - .lda_all$leave_one_out) < 1e-9)

# Liang Bua, the Lin et al. (2024) sample: two-group W*d, no covariate
pm_lb_tab <- .rd("liangbua_sh_test", "pm_lb_tests.csv")            # results/liangbua_sh_test/pm_lb_tests.csv
pm_lb_p   <- pm_lb_tab$p[pm_lb_tab$sample == "lin2024" & pm_lb_tab$test == "W*d, group"]  # results/liangbua_sh_test/pm_lb_tests.csv
# the same test with the direction-only version of rarefied SP-SPHARM (analysis/scripts/pm_feature_groups.R)
.pm_lbd     <- .rd("pm_feature_groups", "pm_lb_dir.csv")           # results/pm_feature_groups/pm_lb_dir.csv
pm_lb_p_dir <- .pm_lbd$p[.pm_lbd$sample == "lin2024" & .pm_lbd$test == "W*d, group"]  # results/pm_feature_groups/pm_lb_dir.csv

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
# effect sizes, signed, H. floresiensis minus H. sapiens:
# (mean_Hf - mean_Hs) / sqrt((sd_Hf^2 + sd_Hs^2) / 2)
.lbd <- function(v) (.lbg(v, "mean_Hf") - .lbg(v, "mean_Hs")) / sqrt((.lbg(v, "sd_Hf")^2 + .lbg(v, "sd_Hs")^2) / 2)
lb_d_ir_raw <- .lbd("IR")                                          # results/liangbua_groups/lb_group_tests.csv
lb_d_ir_rar <- .lbd("rarefied_IR")                                 # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_d_er_raw <- .lbd("ER")                                          # results/liangbua_groups/lb_group_tests.csv
lb_d_er_rar <- .lbd("rarefied_ER")                                 # results/liangbua_groups/lb_group_tests.csv (m = 3)
# both tests for the raw and rarefied IR and ER: Welch t and Mann-Whitney
lb_ir_p_welch <- .lbg("IR", "p_welch")                             # results/liangbua_groups/lb_group_tests.csv
lb_er_p_welch <- .lbg("ER", "p_welch")                             # results/liangbua_groups/lb_group_tests.csv
lb_er_p_mw    <- .lbg("ER", "p_mw")                                # results/liangbua_groups/lb_group_tests.csv
# Mann-Whitney U (W of wilcox.test, H. floresiensis first), as reported by Lin et al. (2024)
lb_ir_u_mw <- .lbg("IR", "W_mw")                                   # results/liangbua_groups/lb_group_tests.csv
lb_er_u_mw <- .lbg("ER", "W_mw")                                   # results/liangbua_groups/lb_group_tests.csv
# Welch t and degrees of freedom for the raw IR and ER comparisons (main text, Section 4.5)
lb_ir_t_welch  <- .lbg("IR", "t")                                  # results/liangbua_groups/lb_group_tests.csv
lb_ir_df_welch <- .lbg("IR", "df")                                 # results/liangbua_groups/lb_group_tests.csv
lb_er_t_welch  <- .lbg("ER", "t")                                  # results/liangbua_groups/lb_group_tests.csv
lb_er_df_welch <- .lbg("ER", "df")                                 # results/liangbua_groups/lb_group_tests.csv
stopifnot(length(lb_ir_t_welch) == 1, length(lb_ir_df_welch) == 1,
          length(lb_er_t_welch) == 1, length(lb_er_df_welch) == 1)
stopifnot(lb_ir_u_mw == lb_rep$reproduced[lb_rep$quantity == "isotropy, Mann-Whitney W"],
          lb_er_u_mw == lb_rep$reproduced[lb_rep$quantity == "elongation, Mann-Whitney W"])
lb_rir_p_mw   <- .lbg("rarefied_IR", "p_mw")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
lb_rer_p_mw   <- .lbg("rarefied_ER", "p_mw")                       # results/liangbua_groups/lb_group_tests.csv (m = 3)
# signed d with its 95% interval (bootstrap stratified by group, percentile; liangbua_groups.R)
.lb_dci <- .rd("liangbua_groups", "lb_d_ci.csv")                                          # results/liangbua_groups/lb_d_ci.csv
.lbdci <- function(v, which) {
  r <- .lb_dci[.lb_dci$variable == v, ]
  stopifnot(nrow(r) == 1L)
  c(d = r$d, lo = r$ci_lo, hi = r$ci_hi)[[which]]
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
# them drawn under the fixed seed). Welch t p; d signed (H. floresiensis minus H. sapiens), from the
# group means and SDs as lb_d_ir_rar; 95% interval from the bootstrap of liangbua_subsets.R
.lb_kt <- .rd("liangbua_subsets", "lb_subset_tests.csv")                                   # results/liangbua_subsets/lb_subset_tests.csv
.lbk <- function(v, k, which) {
  r <- .lb_kt[.lb_kt$variable == v & .lb_kt$k == k, ]
  stopifnot(nrow(r) == 1L)
  c(d = (r$mean_Hf - r$mean_Hs) / sqrt((r$sd_Hf^2 + r$sd_Hs^2) / 2),
    p = r$p_welch, lo = r$ci_lo, hi = r$ci_hi)[[which]]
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

# every new value is a single, non-missing value (a failed lookup would give numeric(0))
.new_2026_10 <- grep("^(pm_|np_|sdgg_|sdgpe_|lb_)", ls(), value = TRUE)
.new_2026_10 <- setdiff(.new_2026_10, c("pm_fp_tab", "pm_type_tab", "pm_pw_tab", "pm_pw_mat", "pm_lb_tab", "pm_s1_tab",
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
    p = tt$p.value, t = unname(tt$statistic), df = unname(tt$parameter))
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
# Welch t and its degrees of freedom for the same four comparisons
cpi_mean_t  <- .ci_cpimean[["t"]]; cpi_mean_df <- .ci_cpimean[["df"]]   # results/angle_summary/cpi_pra_descriptive.csv
cpi_gmd_t   <- .ci_cpigmd[["t"]];  cpi_gmd_df  <- .ci_cpigmd[["df"]]    # results/angle_summary/cpi_pra_descriptive.csv
pra_mean_t  <- .ci_pramean[["t"]]; pra_mean_df <- .ci_pramean[["df"]]   # results/angle_summary/cpi_pra_descriptive.csv
pra_gmd_t   <- .ci_pragmd[["t"]];  pra_gmd_df  <- .ci_pragmd[["df"]]    # results/angle_summary/cpi_pra_descriptive.csv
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
          abs(ang_diff_sig_min - 7.5) <= 0.05, abs(ang_diff_sig_max - 15.0) <= 0.05)

.new_ci <- c(paste0(rep(c("cpi_mean", "cpi_gmd", "pra_mean", "pra_gmd"), each = 3),
                    c("_diff", "_ci_lo", "_ci_hi")), "n_disc", "n_lev", "ang_diff_sig_min", "ang_diff_sig_max")
stopifnot(all(vapply(mget(.new_ci), function(x) length(x) == 1L && !is.na(x), TRUE)),
          n_disc == n_disc_exp, n_disc + n_lev == n_periph_exp,
          isTRUE(all.equal(c(cpi_mean_diff, cpi_gmd_diff, pra_mean_diff, pra_gmd_diff),
                           c(cpi_mean_lev - cpi_mean_disc, cpi_gmd_lev - cpi_gmd_disc,
                             pra_mean_lev - pra_mean_disc, pra_gmd_lev - pra_gmd_disc))),
          isTRUE(all.equal(c(.ci_cpimean[["p"]], .ci_cpigmd[["p"]], .ci_pramean[["p"]], .ci_pragmd[["p"]]),
                           c(cpi_mean_p, cpi_gmd_p, pra_mean_p, pra_gmd_p))))

# fig-angles (analysis/scripts/fig_angles.R): the p values and group means drawn equal those above
.fig_ang <- .rd("fig_angles", "fig_angles_tests.csv")                # results/fig_angles/fig_angles_tests.csv
stopifnot(identical(.fig_ang$measure, c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")),
          all(.fig_ang$n_Discoid == n_disc), all(.fig_ang$n_Levallois == n_lev),
          max(abs(.fig_ang$p_welch - c(cpi_mean_p, cpi_gmd_p, pra_mean_p, pra_gmd_p))) < 1e-12,
          max(abs(.fig_ang$mean_Discoid - c(cpi_mean_disc, cpi_gmd_disc, pra_mean_disc, pra_gmd_disc))) < 1e-9,
          max(abs(.fig_ang$mean_Levallois - c(cpi_mean_lev, cpi_gmd_lev, pra_mean_lev, pra_gmd_lev))) < 1e-9)

# ---------------------------------------------------------------------------
# ---- SI (2026-11) ----
# ---------------------------------------------------------------------------
# Added 2026-11-13 for the restructured supplementary_1.qmd (S3.1, S4.1, S4.3,
# S5.2, S6.2, S6.5, S7.2, S8 and S9). Appended only: nothing above is changed or
# re-assigned. Every value is read from a result table named in the comment on
# its line; the S8 tables come from the sensitivity units
# analysis/scripts/sens_*.R. New names start with si_ (tables and values) or
# .si_ (helpers), and none of them is used above.

.si_p <- function(p) ifelse(is.na(p), "–",
                            ifelse(p < 5e-5, "< 0.0001",
                                   ifelse(p < 0.01, formatC(p, format = "f", digits = 4),
                                          formatC(p, format = "f", digits = 3))))
.si_ci <- function(est, lo, hi, d = 2) sprintf("%s [%s, %s]", fm(est, d), fm(lo, d), fm(hi, d))
.si_or_dash <- function(x, d) ifelse(is.na(x), "–", f(x, d))
.si_list <- function(x) paste(x, collapse = "、")          # "5、10、15、20"
.si_read <- function(...) readr::read_csv(.res(...), show_col_types = FALSE)

# ---- S3.1 the controlled gradient models: parameters ------------------------
.si_gsim <- readRDS(.res("gradients", "gradient_sim.rds"))     # results/gradients/gradient_sim.rds
.si_gfam <- gradient_families()                                 # the order of spec$steps (gradients.R)
stopifnot(length(.si_gsim$spec$steps) == length(.si_gfam), setequal(unique(.si_gsim$curves$family), .si_gfam))
# gradient names as in the text and Fig. 3 (GRADIENTS[[f]]$label are the internal names)
.si_gname <- c(polarity = "Unidirectional to opposed", dispersion = "In-plane spread",
               filling = "Out-of-plane spread", radial = "Centripetal to centrifugal", plunge = "Inclination")
.si_gfromto <- c(polarity = "unidirectional → opposed", dispersion = "one axis → all directions in the plane",
                 filling = "one plane → all directions in space", radial = "centripetal → centrifugal",
                 plunge = "parallel → perpendicular")
stopifnot(setequal(names(.si_gname), .si_gfam), setequal(names(.si_gfromto), .si_gfam))
si_tbl_s3_gradients <- do.call(rbind, lapply(seq_along(.si_gfam), function(i) {
  fam <- .si_gfam[i]; st <- .si_gsim$spec$steps[[i]]; g <- GRADIENTS[[fam]]
  xs <- sort(unique(.si_gsim$curves$x[.si_gsim$curves$family == fam]))
  stopifnot(isTRUE(all.equal(sort(st), xs)), isTRUE(all.equal(st, g$steps)))
  data.frame(gradient = .si_gname[[fam]], target = g$target, from_to = .si_gfromto[[fam]],
             varied = g$axis_label,
             range = sprintf("%s–%s", format(g$display(st[1])), format(g$display(st[length(st)]))),
             steps = length(st))
}))                                                             # results/gradients/gradient_sim.rds
si_grad_n_matrix <- .si_gsim$spec$N_MATRIX                       # results/gradients/gradient_sim.rds
si_grad_r_real   <- .si_gsim$spec$R_REAL                         # results/gradients/gradient_sim.rds
si_grad_d_draws  <- .si_gsim$spec$D_DRAWS                        # results/gradients/gradient_sim.rds
si_grad_seed     <- .si_gsim$spec$seed                           # results/gradients/gradient_sim.rds
si_grad_n_real   <- GRADIENT_N                                   # scars of one realisation (R/gradient_generator.R)

# ---- S4.1 gradient responses ----------------------------------------------
# GRR of SPI, ER, IR (response_matrix.csv); change of CPI and PRA along each
# gradient = max - min of the step medians at 20 scars (the rule of
# fig_gradients.R), from gradient_curves.csv; radial and plunge checked against
# fig_gradients_cells.csv
.si_gchg <- function(fam, p) { m <- grad$median[grad$family == fam & grad$parameter == p]; max(m) - min(m) }
.si_grr  <- function(fam, p) resp$R_star[resp$gradient == fam & resp$parameter == p]
si_tbl_s4_gradients <- data.frame(
  gradient = unname(.si_gname[.si_gfam]),
  target   = vapply(.si_gfam, function(fm) GRADIENTS[[fm]]$target, ""),
  GRR_SPI  = vapply(.si_gfam, .si_grr, 0, p = "SPI"),            # results/response_matrix/response_matrix.csv
  GRR_ER   = vapply(.si_gfam, .si_grr, 0, p = "ER"),             # results/response_matrix/response_matrix.csv
  GRR_IR   = vapply(.si_gfam, .si_grr, 0, p = "IR"),             # results/response_matrix/response_matrix.csv
  d_CPI    = vapply(.si_gfam, .si_gchg, 0, p = "CPI"),           # results/gradients/gradient_curves.csv
  d_PRA    = vapply(.si_gfam, .si_gchg, 0, p = "PRA"),           # results/gradients/gradient_curves.csv
  row.names = NULL)
.si_fc <- function(fam, p) fig2_cells$value[fig2_cells$block == "change" & fig2_cells$gradient == fam &
                                              fig2_cells$parameter == p]
stopifnot(nrow(si_tbl_s4_gradients) == 5L, !anyNA(si_tbl_s4_gradients),
          isTRUE(all.equal(c(.si_gchg("radial", "CPI"), .si_gchg("plunge", "CPI"),
                             .si_gchg("radial", "PRA"), .si_gchg("plunge", "PRA")),
                           c(.si_fc("radial", "CPI"), .si_fc("plunge", "CPI"),
                             .si_fc("radial", "PRA"), .si_fc("plunge", "PRA")))))

# ---- S4.3 the idealised virtual cores, model by model ------------------------
si_im_rar <- .si_read("ideal_models", "ideal_models_rarefied.csv")   # results/ideal_models/ideal_models_rarefied.csv
.si_im_label <- c(IM_cylindrical_unipolar_cortical = "Cylindrical, unidirectional",
                  IM_cylindrical_bipolar = "Cylindrical, opposed",
                  IM_conical_unipolar_cortical = "Conical, unidirectional",
                  IM_Multiplatform = "Multiplatform", IM_discoid_unifacial = "Discoid, unifacial",
                  IM_discoid = "Discoid, bifacial", IM_Levallois_preferential = "Levallois, preferential",
                  IM_Levallois_convergent = "Levallois, convergent", IM_Levallois_laminar = "Levallois, laminar")
.si_imr <- si_im_rar[match(.im_ids, si_im_rar$ID), ]
stopifnot(identical(names(.si_im_label), .im_ids), identical(im_tab$ID, .im_ids), !anyNA(.si_imr$ID),
          identical(as.integer(.si_imr$n_scar), as.integer(im_tab$n)))
si_tbl_s4_ideal <- data.frame(
  model = unname(.si_im_label[.im_ids]), n = im_tab$n,            # results/fabric/fabric.csv
  SPI = .sm(im_tab$SPI, im_tab$v_SPI), ER = .sm(im_tab$ER, im_tab$v_ER),
  IR = .sm(im_tab$IR, im_tab$v_IR),                               # results/fabric, results/verdicts
  rSPI = f(.si_imr$rarefied_SPI), rER = f(.si_imr$rarefied_ER), rIR = f(.si_imr$rarefied_IR),
  CPI_mean = .si_or_dash(unname(im_cpimean), 1), CPI_GMD = .si_or_dash(unname(im_cpigmd), 1),
  PRA_mean = .si_or_dash(unname(im_pramean), 1), PRA_GMD = .si_or_dash(unname(im_pragmd), 1))
                                                                  # results/angle_summary/cpi_pra_ideal_models.csv

# ---- S5.2 the experimental cores against the random intervals, by type --------
.si_ve <- verd[verd$assemblage == "EXP" & verd$type %in% TYPOLOGY_ORDER, ]      # results/verdicts/verdicts.csv
si_tbl_s5_exp <- do.call(rbind, lapply(TYPOLOGY_ORDER, function(ty) {
  d <- .si_ve[.si_ve$type == ty, ]
  data.frame(type = ty, cores = length(unique(d$specimen)),
             SPI = sum(d$is_signal[d$parameter == "SPI"]), ER = sum(d$is_signal[d$parameter == "ER"]),
             IR = sum(d$is_signal[d$parameter == "IR"]), any = sum(tapply(d$is_signal, d$specimen, any)))
}))
si_tbl_s5_exp <- rbind(si_tbl_s5_exp,
                       data.frame(type = "All", t(colSums(si_tbl_s5_exp[, -1])), check.names = FALSE))
stopifnot(si_tbl_s5_exp$cores[si_tbl_s5_exp$type == "All"] == n_exp,
          all(table(.si_ve$specimen) == 3L),
          si_tbl_s5_exp$any[si_tbl_s5_exp$type == "Discoid"] == 0L)

# ---- S6.2 drift of the CPI and PRA core summaries with the scars kept ---------
.si_ang_sum <- c("CPI_mean", "CPI_GMD", "CPI_median", "CPI_IQR", "PRA_mean", "PRA_GMD", "PRA_median", "PRA_IQR")
si_tbl_s6_angle_drift <- si_tbl_angle_bias[si_tbl_angle_bias$summary %in% .si_ang_sum, ]   # results/angle_bias/angle_bias_by_class.csv
si_tbl_s6_angle_drift <- si_tbl_s6_angle_drift[order(match(si_tbl_s6_angle_drift$class, CLASS_ORDER),
                                                     match(si_tbl_s6_angle_drift$summary, .si_ang_sum)), ]
si_s6_m <- sort(unique(abias$m))                                  # results/angle_bias/angle_bias_by_class.csv
stopifnot(nrow(si_tbl_s6_angle_drift) == 2L * length(.si_ang_sum),
          identical(names(si_tbl_s6_angle_drift), c("class", "summary", "cores", "mean_full",
                                                    paste0("drift_m", si_s6_m))))

# ---- S6.5 false positives of the spherical-harmonic descriptor ----------------
.si_fp_rows <- data.frame(
  features = c("NP_dir", "NP_dir", "PM", "PM", "PM_dir", "PM_start1", "PM_diff1"),
  covariates = c("none", "n", "none", "n", "none", "none", "none"),
  label = c("Power spectrum (Xiao et al., 2027)",
            "  the same, scar count as covariate",
            "Rarefied SP-SPHARM, full version (22 features)", "  the same, scar count as covariate",
            "Rarefied SP-SPHARM, direction-only version (6 features)",
            "22 features and start_1", "22 features and diff_1"))
.si_fp_cell <- function(feat, cov, m) {
  r <- pm_fp_tab[pm_fp_tab$features == feat & pm_fp_tab$covariates == cov & pm_fp_tab$m == m, ]
  stopifnot(nrow(r) == 1L)
  sprintf("%s (%s)", pc(r$rate), pc(r$mc_se))
}                                                                 # results/sh_false_pos/pm_null_rates.csv
si_s6_fp_m <- sort(unique(pm_fp_tab$m))                           # results/sh_false_pos/pm_null_rates.csv
si_tbl_s6_sh_fp <- data.frame(label = .si_fp_rows$label,
                              m1 = mapply(.si_fp_cell, .si_fp_rows$features, .si_fp_rows$covariates, si_s6_fp_m[1]),
                              m2 = mapply(.si_fp_cell, .si_fp_rows$features, .si_fp_rows$covariates, si_s6_fp_m[2]),
                              row.names = NULL)
si_s6_fp_datasets <- unique(pm_fp_tab$datasets)                   # results/sh_false_pos/pm_null_rates.csv
si_s6_fp_perm     <- unique(pm_fp_tab$permutations)               # results/sh_false_pos/pm_null_rates.csv
stopifnot(length(si_s6_fp_m) == 2L, length(si_s6_fp_datasets) == 1L, length(si_s6_fp_perm) == 1L,
          nrow(pm_fp_tab) == 14L)

# ---- S7.2 Liang Bua, the full results (lines >= 5 mm) ------------------------
.si_lbt <- .si_read("liangbua_groups", "lb_group_tests.csv")       # results/liangbua_groups/lb_group_tests.csv
.si_lbd <- .si_read("liangbua_groups", "lb_d_ci.csv")              # results/liangbua_groups/lb_d_ci.csv
.si_lbs <- .si_read("liangbua_subsets", "lb_subset_tests.csv")     # results/liangbua_subsets/lb_subset_tests.csv
.si_lbc <- .si_read("liangbua_subsets", "lb_subset_cores.csv")     # results/liangbua_subsets/lb_subset_cores.csv
.si_sll <- .si_read("sens_scar_length", "lb.csv")                  # results/sens_scar_length/lb.csv (T = 5 = main)
.si_t <- function(v, col) .si_lbt[[col]][.si_lbt$sample == "lin2024" & .si_lbt$variable == v]
# the scar count has no bootstrap interval in liangbua_groups.R; sens_scar_length.R
# draws it with the same seed at T = 5, where every other row reproduces
# liangbua_groups.R and liangbua_subsets.R exactly (checked in that unit)
.si_n5 <- .si_sll[.si_sll$T == LB_CUTOFF_MM & .si_sll$variable == "n", ]
stopifnot(nrow(.si_n5) == 1L,
          abs(.si_n5$d - (.si_t("n", "mean_Hf") - .si_t("n", "mean_Hs")) /
                sqrt((.si_t("n", "sd_Hf")^2 + .si_t("n", "sd_Hs")^2) / 2)) < 1e-12)
# Mann-Whitney p of the rarefied values at each k: wilcox.test(H. sapiens, H. floresiensis),
# as liangbua_groups.R, on the per-core values of lb_subset_cores.csv
.si_mw <- function(k, v) {
  d <- .si_lbc[.si_lbc$k == k, ]
  suppressWarnings(stats::wilcox.test(d[[v]][d$group == GROUP_ORDER[2]], d[[v]][d$group == GROUP_ORDER[1]])$p.value)
}
stopifnot(abs(.si_mw(3, "rarefied_IR") - .si_t("rarefied_IR", "p_mw")) < 1e-12,
          abs(.si_mw(3, "rarefied_ER") - .si_t("rarefied_ER", "p_mw")) < 1e-12)
.si_lb_raw <- function(v, label, dd) data.frame(
  variable = label, k = "–", mean_Hf = f(.si_t(v, "mean_Hf"), if (v == "n") 1 else 3),
  mean_Hs = f(.si_t(v, "mean_Hs"), if (v == "n") 1 else 3),
  d = .si_ci(dd$d, dd$lo, dd$hi), t_df = sprintf("%s (%s)", fm(.si_t(v, "t")), f(.si_t(v, "df"), 1)),
  p_welch = .si_p(.si_t(v, "p_welch")), p_holm = "–", p_mw = .si_p(.si_t(v, "p_mw")))
.si_dd <- function(v) { r <- .si_lbd[.si_lbd$variable == v, ]; list(d = r$d, lo = r$ci_lo, hi = r$ci_hi) }
si_tbl_s7_lb <- rbind(
  .si_lb_raw("n", "Scar count", list(d = .si_n5$d, lo = .si_n5$d_ci_lo, hi = .si_n5$d_ci_hi)),
  .si_lb_raw("IR", "Raw IR", .si_dd("IR")),
  .si_lb_raw("ER", "Raw ER", .si_dd("ER")),
  do.call(rbind, lapply(c("rarefied_IR", "rarefied_ER"), function(v) {
    # Welch p adjusted by Holm's method over the four subset sizes of this index (added 2026-12-04)
    rk <- .si_lbs[.si_lbs$variable == v & .si_lbs$k %in% 3:6, ]
    stopifnot(nrow(rk) == 4L, setequal(rk$k, 3:6))
    p_holm <- stats::setNames(stats::p.adjust(rk$p_welch, method = "holm"), rk$k)
    do.call(rbind, lapply(3:6, function(k) {
    r <- .si_lbs[.si_lbs$variable == v & .si_lbs$k == k, ]
    stopifnot(nrow(r) == 1L)
    data.frame(variable = if (v == "rarefied_IR") "Rarefied IR" else "Rarefied ER", k = as.character(k),
               mean_Hf = f(r$mean_Hf, 3), mean_Hs = f(r$mean_Hs, 3), d = .si_ci(r$d_signed, r$ci_lo, r$ci_hi),
               t_df = sprintf("%s (%s)", fm(r$t), f(r$df, 1)),
               p_welch = .si_p(r$p_welch), p_holm = .si_p(p_holm[[as.character(k)]]), p_mw = .si_p(.si_mw(k, v)))
  }))
  })))
# k = 3 of liangbua_subsets.R is the rarefied row of liangbua_groups.R
stopifnot(nrow(si_tbl_s7_lb) == 11L,
          abs(.si_lbs$d_signed[.si_lbs$variable == "rarefied_IR" & .si_lbs$k == 3] -
                .si_lbd$d[.si_lbd$variable == "rarefied_IR"]) < 1e-12)
si_lb_n_boot <- unique(.si_lbd$B)                                # results/liangbua_groups/lb_d_ci.csv

# ---- S8 sensitivity analyses ---------------------------------------------------
# The SI shows two S8 figures (fig_sens_descriptor.R and fig_sens_spi.R); the
# full tables stay in results/sens_*/. Kept here: the settings that the text names,
# the values that the captions and the text quote, and the list of scars with
# CPI < 90 deg.
# Round 3 (2026-11-13, late) regrouped S8 by measure; the S8.x labels in the
# comments below are those of rounds 1-2. Old -> new: S8.1 scar length -> S8.1
# (setting, CPI/PRA), S8.2 (directional indices), S8.3 (descriptor); S8.2
# direction error -> S8.1; S8.3 truncation -> S8.1 (CPI/PRA), S8.3 (descriptor);
# S8.4 reference frame -> S8.1; S8.5 SPI weighting -> S8.2; S8.6 degree L ->
# S8.3; S8.7 cap -> S8.2. The overview table (si_tbl_s8_overview) was dropped,
# and the agreement matrix is shown as tbl-s8-robust (end of this file).

# S8.1 scar length threshold (sens_scar_length.R)
.si_lc <- .si_read("sens_scar_length", "counts.csv")              # results/sens_scar_length/counts.csv
.si_lv <- .si_read("sens_scar_length", "verdicts.csv")            # results/sens_scar_length/verdicts.csv
.si_lo <- .si_read("sens_scar_length", "spharm_overall.csv")      # results/sens_scar_length/spharm_overall.csv
si8_T <- sort(unique(.si_lc$T))
si8_lb_kmax  <- tapply(.si_sll$k_max, .si_sll$T, unique)          # results/sens_scar_length/lb.csv
si8_lb_T_k46 <- si8_T[si8_lb_kmax[as.character(si8_T)] > 3]       # T at which k = 4.. are drawn
si8_lb_T_k3  <- si8_T[si8_lb_kmax[as.character(si8_T)] == 3]      # T at which only k = 3 is allowed
.si_ld <- .si_lv[.si_lv$type == "Discoid", ]
si8_len_disc_beyond   <- unique(.si_ld$beyond)                    # results/sens_scar_length/verdicts.csv
si8_len_disc_cores    <- unique(.si_ld$cores)                     # results/sens_scar_length/verdicts.csv
si8_len_cores         <- unique(.si_lo$cores)                     # results/sens_scar_length/spharm_overall.csv
si8_len_wd_p_max      <- max(.si_lo$wd_p)                         # results/sens_scar_length/spharm_overall.csv
si8_len_pairs_sig_min <- min(.si_lo$pairs_holm_sig)               # results/sens_scar_length/spharm_overall.csv
si8_len_pairs         <- unique(.si_lo$pairs)                     # results/sens_scar_length/spharm_overall.csv
# checked: Discoid beyond the random interval in none of its cores, and the
# type test and every pair significant, at every T
stopifnot(identical(si8_T, c(0, 5, 10)), nrow(.si_ld) == length(si8_T), nrow(.si_lo) == length(si8_T),
          length(si8_len_disc_beyond) == 1L, length(si8_len_disc_cores) == 1L, si8_len_disc_beyond == 0,
          length(si8_len_cores) == 1L, length(si8_len_pairs) == 1L,
          si8_len_wd_p_max < 0.05, si8_len_pairs_sig_min == si8_len_pairs,
          setequal(names(si8_lb_kmax), as.character(si8_T)),
          length(si8_lb_T_k46) + length(si8_lb_T_k3) == length(si8_T), all(si8_lb_kmax >= 3))

# S8.2 direction recording error (sens_angle_jitter.R)
.si_jl <- .si_read("sens_angle_jitter", "jitter_levdisc.csv")     # results/sens_angle_jitter/jitter_levdisc.csv
.si_jr <- .si_read("sens_angle_jitter", "jitter_realized.csv")    # results/sens_angle_jitter/jitter_realized.csv
si8_sigma   <- sort(unique(.si_jl$sigma[.si_jl$sigma > 0]))
si8_jit_rep <- unique(.si_jl$replicates[.si_jl$sigma > 0])
.si_jr <- .si_jr[match(si8_sigma, .si_jr$sigma), ]
si8_defl_med <- .si_jr$deflection_median                          # results/sens_angle_jitter/jitter_realized.csv
si8_defl_q90 <- .si_jr$deflection_q90                             # results/sens_angle_jitter/jitter_realized.csv
stopifnot(identical(si8_sigma, c(5, 10, 15, 20)), length(si8_jit_rep) == 1L, !anyNA(.si_jr$sigma))

# S8.3 truncated starting points (sens_start_truncation.R, sens_sh_start_truncation.R;
# figure fig_sens_descriptor.R a)
.si_tl <- .si_read("sens_start_truncation", "trunc_levdisc.csv")        # results/sens_start_truncation/trunc_levdisc.csv
.si_ts <- .si_read("sens_start_truncation", "trunc_class_shift.csv")    # results/sens_start_truncation/trunc_class_shift.csv
.si_eo <- .si_read("sens_sh_start_truncation", "sh_trunc_overall.csv")  # results/sens_sh_start_truncation/sh_trunc_overall.csv
.si_e0 <- .si_read("sens_sh_start_truncation", "sh_trunc_f0.csv")       # results/sens_sh_start_truncation/sh_trunc_f0.csv
si8_f         <- sort(unique(.si_tl$f[.si_tl$f > 0]))
si8_trunc_rep <- unique(.si_tl$replicates[.si_tl$f > 0])
si8_sh_rep    <- unique(.si_eo$replicates[.si_eo$f > 0])
si8_sh_perm   <- unique(.si_e0$n_perm)
# mean change of the CPI mean of each class at the largest f (replicate means of
# the class mean change, averaged over the replicates); PRA does not move
.si_ts5 <- .si_ts[.si_ts$f == max(si8_f) & .si_ts$measure == "CPI_mean", ]
si8_trunc_cpi_shift  <- stats::setNames(.si_ts5$mean_shift_avg, .si_ts5$class)   # results/sens_start_truncation/trunc_class_shift.csv
si8_shtrunc_wd_p_max <- max(.si_eo$wd_p_max)                      # results/sens_sh_start_truncation/sh_trunc_overall.csv
stopifnot(identical(si8_f, c(0.1, 0.2, 0.3, 0.5)), length(si8_trunc_rep) == 1L, length(si8_sh_rep) == 1L,
          length(si8_sh_perm) == 1L, setequal(names(si8_trunc_cpi_shift), c("Levallois", "Discoid")),
          all(si8_trunc_cpi_shift < 0),                               # the text says "降低"
          all(.si_ts$mean_shift_avg[startsWith(.si_ts$measure, "PRA")] == 0),
          all(.si_eo$pct_wd_p_lt_05 == 100), si8_shtrunc_wd_p_max < 0.05)

# S8.4 reference frame of CPI and PRA (sens_reference_frame.R, sens_cpi_below90.R)
.si_hl <- .si_read("sens_reference_frame", "frame_levdisc.csv")         # results/sens_reference_frame/frame_levdisc.csv
.si_hd <- .si_read("sens_reference_frame", "frame_core_detail.csv")     # results/sens_reference_frame/frame_core_detail.csv
si8_shift     <- sort(as.numeric(sub("shift_", "", unique(.si_hl$setting[grepl("^shift_", .si_hl$setting)]))))
si8_tilt      <- sort(as.numeric(sub("tilt_", "", unique(.si_hl$setting[grepl("^tilt_", .si_hl$setting)]))))
si8_frame_rep <- unique(.si_hl$replicates[grepl("^(shift|tilt)_", .si_hl$setting)])
si8_n_sdg_periph <- length(unique(.si_hd$ID[.si_hd$class == "SDG peripheral"]))   # results/sens_reference_frame/frame_core_detail.csv
stopifnot(setequal(unique(.si_hl$setting),
                   c("baseline", paste0("shift_", si8_shift), paste0("tilt_", si8_tilt),
                     "centre_landmarks_a1", "centre_vertices_a2", "centre_starts_b")),
          length(si8_frame_rep) == 1L, si8_n_sdg_periph == 13L)
# the core whose CPI mean moves most under a 5% centre shift (97.5% quantile of |change|)
.si_hd5 <- .si_hd[.si_hd$setting == "shift_5", ]
.si_hd5 <- .si_hd5[order(-.si_hd5$abs_chg_q975_CPI_mean), ]
si8_frame_top_id     <- .si_hd5$ID[1]                              # results/sens_reference_frame/frame_core_detail.csv
si8_frame_top_chg    <- .si_hd5$abs_chg_q975_CPI_mean[1]           # results/sens_reference_frame/frame_core_detail.csv
si8_frame_next_chg   <- .si_hd5$abs_chg_q975_CPI_mean[2]           # results/sens_reference_frame/frame_core_detail.csv
si8_frame_n_scar_top <- .si_hd5$n_scar[1]                          # results/sens_reference_frame/frame_core_detail.csv
.si_c90 <- .si_read("sens_cpi_below90", "cpi_below90.csv")         # results/sens_cpi_below90/cpi_below90.csv
si8_n_cpi90 <- nrow(.si_c90)
.si_xyz <- function(x, y, z) sprintf("(%s, %s, %s)", f(x, 3), f(y, 3), f(z, 3))
si_tbl_s8_cpi90 <- data.frame(
  ID = .si_c90$ID, scar = sprintf("%d (%s)", .si_c90$scar, .si_c90$Scar_ID), class = .si_c90$class,
  CPI = f(.si_c90$CPI, 1), PRA = f(.si_c90$PRA, 1), L = f(.si_c90$L, 1), rR = f(.si_c90$r_over_R, 2),
  start = .si_xyz(.si_c90$wb_Start_X, .si_c90$wb_Start_Y, .si_c90$wb_Start_Z),
  end = .si_xyz(.si_c90$wb_End_X, .si_c90$wb_End_Y, .si_c90$wb_End_Z))
stopifnot(all(.si_c90$n_cross == 1L))

# S8.5 length weighting of SPI (sens_spi_weighting.R): the figure only, no values quoted

# S8.6 highest spherical harmonic degree (sens_sh_degree.R; figure fig_sens_descriptor.R b)
.si_fo <- .si_read("sens_sh_degree", "sh_degree_overall.csv")      # results/sens_sh_degree/sh_degree_overall.csv
si8_L <- .si_fo$L
si8_deg_wd_p_max <- max(.si_fo$wd_p)                               # results/sens_sh_degree/sh_degree_overall.csv
stopifnot(identical(as.integer(si8_L), 4:8), all(.si_fo$features == 4L * .si_fo$L - 2L),
          .si_fo$features[.si_fo$L == PM_LMAX] == length(PM_FEATURES), si8_deg_wd_p_max < 0.05)

# S8.7 cap on combinations (sens_rarefied_cap.R)
.si_gm <- .si_read("sens_rarefied_cap", "cap_max.csv")             # results/sens_rarefied_cap/cap_max.csv
.si_gl <- .si_read("sens_rarefied_cap", "cap_lb_tests.csv")        # results/sens_rarefied_cap/cap_lb_tests.csv
si8_cap_max <- max(.si_gm$max_abs_SPI, .si_gm$max_abs_ER, .si_gm$max_abs_IR)   # results/sens_rarefied_cap/cap_max.csv
.si_g6 <- .si_gl[.si_gl$k == 6 & .si_gl$index == "rarefied_IR", ]
si8_cap_lb_p6 <- stats::setNames(.si_g6$p_welch, .si_g6$version)   # results/sens_rarefied_cap/cap_lb_tests.csv
stopifnot(nrow(.si_g6) == 2L, setequal(names(si8_cap_lb_p6), c("capped", "full")))

# ---- S9 the random-interval lookup scar_baseline() (R/scar_baseline.R) -------
# the range of n it covers: the table it interpolates in; above it the function stops
.si_bt <- .baseline_data("table")                                 # results/baseline/ (via R/scar_baseline.R)
if ("null" %in% names(.si_bt)) .si_bt <- .si_bt[.si_bt$null == "isotropic", ]
si_base_nmin <- min(.si_bt$n)
si_base_nmax <- max(.si_bt$n)
stopifnot(all(tapply(.si_bt$n, .si_bt$parameter, min) == si_base_nmin),
          all(tapply(.si_bt$n, .si_bt$parameter, max) == si_base_nmax))

# ---- SI round 2 (2026-11-13, night): agreement matrix, tables, wording -----------
# Read from the existing results/ files only; no sensitivity unit is rerun.

# S8.0 the agreement matrix (fig_sens_agreement.R): replicates per setting, and how
# many replicates can lie below a stored 2.5% quantile (type 7), which bounds the
# cells drawn as ranges
.si_ag <- .si_read("fig_sens_agreement", "fig_sens_agreement_values.csv")   # results/fig_sens_agreement/fig_sens_agreement_values.csv
.si_q025_k <- function(n) floor(1 + 0.025 * (n - 1))
si8_agree_k_jit   <- .si_q025_k(si8_jit_rep)                       # 25 of 1000 replicates
si8_agree_k_frame <- .si_q025_k(si8_frame_rep)                     # 5 of 200 replicates
.si_agr <- .si_ag[!.si_ag$exact, ]
stopifnot(nrow(.si_ag) == 95L,
          # the ranges: column 4 under the direction error and the tilts, column 5 under the direction error
          setequal(paste(.si_agr$group, .si_agr$column),
                   c("Direction recording error PRA_GMD", "Direction recording error SDG", "Reference frame PRA_GMD")),
          all(grepl("^Plane tilted", .si_agr$row[.si_agr$group == "Reference frame"])),
          all(.si_ag$main[.si_ag$group == "Truncated starting points" & .si_ag$column == "SDG"] == "—"))

# S8.1 Liang Bua under the three scar-length thresholds (tbl-s8-len-lb):
# d [95% CI]; Welch p, from results/sens_scar_length/lb.csv (T = 5 = the main text)
.si_lbv <- c(n = "Scar count", IR = "Raw IR", ER = "Raw ER",
             rarefied_IR_k3 = "Rarefied IR (k = 3)", rarefied_ER_k3 = "Rarefied ER (k = 3)")
.si_lbcell <- function(v, t) {
  r <- .si_sll[.si_sll$T == t & .si_sll$variable == v, ]
  stopifnot(nrow(r) == 1L)
  sprintf("%s; %s", .si_ci(r$d, r$d_ci_lo, r$d_ci_hi), sub("^= ", "", fp(r$p_welch)))
}
si_tbl_s8_len_lb <- data.frame(variable = unname(.si_lbv),
                               T0 = vapply(names(.si_lbv), .si_lbcell, "", t = 0),
                               T5 = vapply(names(.si_lbv), .si_lbcell, "", t = 5),
                               T10 = vapply(names(.si_lbv), .si_lbcell, "", t = 10), row.names = NULL)
si8_lb_kmax_T10 <- si8_lb_kmax[["10"]]                             # results/sens_scar_length/lb.csv
stopifnot(LB_CUTOFF_MM == 5, si8_lb_kmax_T10 == 3L,
          # T = 5 reproduces the main text (lb_d_ci.csv)
          abs(.si_sll$d[.si_sll$T == 5 & .si_sll$variable == "IR"] - .si_lbd$d[.si_lbd$variable == "IR"]) < 1e-12)

# S8.4 the smallest CPI mean of the 13 Sandinggai cores classified as centripetal under each
# setting, and the core it comes from (random settings: over all replicates)
.si_fr <- readr::read_csv(.res("sens_reference_frame", "frame_cpi_mean_reps.csv"), show_col_types = FALSE,
                          name_repair = "minimal")                 # results/sens_reference_frame/frame_cpi_mean_reps.csv
.si_sdg_ids <- unique(.si_hd$ID[.si_hd$class == "SDG peripheral"])
.si_fmin <- do.call(rbind, lapply(unique(.si_fr$setting), function(s) {
  m <- as.matrix(.si_fr[.si_fr$setting == s, .si_sdg_ids])
  j <- which(m == min(m), arr.ind = TRUE)[1, "col"]
  data.frame(setting = s, min = min(m), ID = .si_sdg_ids[j], replicates = nrow(m))
}))
.si_fm <- function(s) { d <- .si_fmin[match(s, .si_fmin$setting), ]; paste(sprintf("%s°（%s）", f(d$min, 1), d$ID), collapse = "、") }
si8_fmin_base   <- .si_fm("baseline")
si8_fmin_shift  <- .si_fm(paste0("shift_", si8_shift))
si8_fmin_tilt   <- .si_fm(paste0("tilt_", si8_tilt))
si8_fmin_centre <- .si_fm(c("centre_landmarks_a1", "centre_vertices_a2", "centre_starts_b"))
# distance of the alternative centres from the area centroid, Sandinggai, median, / mean outline radius
.si_ho <- .si_read("sens_reference_frame", "frame_alt_centre_offset.csv")   # results/sens_reference_frame/frame_alt_centre_offset.csv
.si_ho <- .si_ho[.si_ho$class == "SDG peripheral", ]
si8_off_sdg <- stats::setNames(.si_ho$offset_over_Rbar_median, .si_ho$centre)
stopifnot(length(.si_sdg_ids) == 13L, nrow(.si_fmin) == 9L, all(.si_fmin$min > 90),
          setequal(names(si8_off_sdg), c("c_landmarks", "c_vertices", "c_starts")),
          si8_off_sdg[["c_landmarks"]] < si8_off_sdg[["c_vertices"]], si8_off_sdg[["c_landmarks"]] < si8_off_sdg[["c_starts"]])

# S8.5 order of the EXP types by the two SPIs, and Kendall's tau (sens_spi_weighting.R)
.si_at <- .si_read("sens_spi_weighting", "spi_type_summary.csv")   # results/sens_spi_weighting/spi_type_summary.csv
.si_ak <- .si_read("sens_spi_weighting", "spi_kendall.csv")        # results/sens_spi_weighting/spi_kendall.csv
.si_zh <- c(Unidirectional = "单向", Bidirectional = "双向", Levallois = "Levallois",
            Discoid = "盘状", Multiplatform = "多台面")
.si_ae <- .si_at[.si_at$assemblage == "EXP", ]
.si_ord <- function(col) .si_ae$type[order(.si_ae[[col]])]
.si_o <- lapply(c(mu = "rank_mean_unit", mw = "rank_mean_weighted", du = "rank_median_unit",
                  dw = "rank_median_weighted"), .si_ord)
si8_spi_mid_unit     <- paste(.si_zh[.si_o$mu[2:4]], collapse = " > ")
si8_spi_mid_weighted <- paste(.si_zh[.si_o$mw[2:4]], collapse = " > ")
si8_tau     <- stats::setNames(.si_ak$tau_means, .si_ak$assemblage)     # results/sens_spi_weighting/spi_kendall.csv
si8_tau_med <- stats::setNames(.si_ak$tau_medians, .si_ak$assemblage)   # results/sens_spi_weighting/spi_kendall.csv
# the text says: unidirectional first and discoid last in both versions, by mean and by
# median; the middle three in another order; the same order by mean and by median
stopifnot(nrow(.si_ae) == 5L, identical(.si_o$mu, .si_o$du), identical(.si_o$mw, .si_o$dw),
          .si_o$mu[1] == "Unidirectional", .si_o$mw[1] == "Unidirectional",
          .si_o$mu[5] == "Discoid", .si_o$mw[5] == "Discoid", !identical(.si_o$mu[2:4], .si_o$mw[2:4]),
          setequal(names(si8_tau), c("EXP", "SDG")))

# S8.3 / S8.6 the floor of the Holm-adjusted permutation p (caption of fig-sens-descriptor)
.si_fpw <- .si_read("sens_sh_degree", "sh_degree_pairwise.csv")    # results/sens_sh_degree/sh_degree_pairwise.csv
si8_p_floor      <- 1 / (N_PERM_ALL + 1)
si8_p_floor_holm <- si8_p_floor * si8_len_pairs
stopifnot(si8_len_pairs == 10L, abs(min(.si_fpw$p_holm) - si8_p_floor_holm) < 1e-12)

# S7.1 Sandinggai core by core: CPI and PRA as core mean and GMD (cpi_pra_descriptive.csv)
# in place of the CPI median, the share > 135 deg and the PRA median (IQR) of si_tbl_sdg
.si_cpd <- .si_read("angle_summary", "cpi_pra_descriptive.csv")    # results/angle_summary/cpi_pra_descriptive.csv
.si_cpd <- .si_cpd[.si_cpd$assemblage == "SDG", ]
.si_ang <- function(v, d = 1) { x <- .si_cpd[[v]][match(si_tbl_sdg$ID, .si_cpd$ID)]; ifelse(is.na(x), "–", f(x, d)) }
si_tbl_sdgcores <- si_tbl_sdg[, setdiff(names(si_tbl_sdg), c("CPI", "share", "PRA"))]
si_tbl_sdgcores$CPI_mean <- .si_ang("CPI_mean"); si_tbl_sdgcores$CPI_GMD <- .si_ang("CPI_GMD")
si_tbl_sdgcores$PRA_mean <- .si_ang("PRA_mean"); si_tbl_sdgcores$PRA_GMD <- .si_ang("PRA_GMD")
stopifnot(nrow(.si_cpd) == 13L, all(.si_cpd$ID %in% si_tbl_sdg$ID),
          sum(si_tbl_sdgcores$CPI_mean != "–") == 13L,
          identical(si_tbl_sdgcores$CPI_mean != "–", si_tbl_sdg$CPI != "–"))   # the same peripheral cores

# S7.1 Sandinggai by type, without the "CPI majority" column
si_tbl_sdgtype2 <- si_tbl_sdgtype[, setdiff(names(si_tbl_sdgtype), "cpi")]

# S9 the worked example: the Reading column in the wording of the main text
.si_rd <- c(organised = "more concentrated than random", `inside: cannot judge` = "not detected")
stopifnot(all(si_tbl_worked$reading %in% names(.si_rd)))
si_tbl_worked2 <- si_tbl_worked
si_tbl_worked2$reading <- unname(.si_rd[si_tbl_worked$reading])

# ---- SI round 3 (2026-11-13, late): tbl-s8-robust ----------------------------------
# The agreement matrix of fig_sens_agreement.R as a table (S8.1), cell by cell the
# same: the shares of the random settings from its values file; the p and the
# Sandinggai minimum of the fixed settings recomputed from the sensitivity results
# (fp(), f()) and checked against the text of the figure. Cells below 95% or with a
# cross are bold. Shares are whole percentages except where 200 replicates give a
# half (99.5%), as in the figure.
.si_rb_cols <- c(CPI_mean = "CPI mean: no detectable difference", CPI_GMD = "CPI GMD: no detectable difference",
                 PRA_mean = "PRA mean: no detectable difference", PRA_GMD = "PRA GMD: Levallois higher",
                 SDG = "Sandinggai: all cores CPI mean > 90°")
.si_rb_al <- .si_read("sens_scar_length", "angles_levdisc.csv")     # results/sens_scar_length/angles_levdisc.csv
.si_rb_as <- .si_read("sens_scar_length", "angles_sdg_ranges.csv")  # results/sens_scar_length/angles_sdg_ranges.csv
.si_rb_centre <- c(`Centre = landmark mean` = "centre_landmarks_a1",
                   `Centre = outline vertex mean` = "centre_vertices_a2",
                   `Centre = scar-start centroid` = "centre_starts_b")
# p and Levallois - Discoid of columns 1-4, and the smallest CPI mean of column 5,
# for a fixed setting (a scar-length threshold or an alternative centre)
.si_rb_fixed <- function(group, row) {
  if (group == "Scar length threshold") {
    t <- as.numeric(sub("^T = ([0-9.]+) mm.*$", "\\1", row))
    d <- .si_rb_al[.si_rb_al$T == t, ][match(SENS_MEAS, .si_rb_al$measure[.si_rb_al$T == t]), ]
    out <- list(p = d$p, diff = d$diff,
                min = .si_rb_as$min[.si_rb_as$T == t & .si_rb_as$quantity == "CPI_mean"])
  } else {
    s <- .si_rb_centre[[row]]
    d <- .si_hl[.si_hl$setting == s, ][match(SENS_MEAS, .si_hl$measure[.si_hl$setting == s]), ]
    out <- list(p = d$p_median, diff = d$diff_median, min = .si_fmin$min[.si_fmin$setting == s])
  }
  stopifnot(length(out$p) == 4L, !anyNA(out$p), !anyNA(out$diff), length(out$min) == 1L)
  out
}
.si_rb_pct <- function(x) ifelse(abs(x - round(x)) < 1e-9, sprintf("%d%%", as.integer(round(x))), sprintf("%.1f%%", x))
.si_rb_cell <- function(i) {
  r <- .si_ag[i, ]
  k <- match(r$column, names(.si_rb_cols))
  if (r$kind == "na") {
    txt <- "—"; bold <- FALSE
  } else if (r$kind == "random") {
    txt <- if (r$exact) .si_rb_pct(r$agree_lo) else
      paste0(sub("%$", "", .si_rb_pct(r$agree_lo)), "–", .si_rb_pct(r$agree_hi))
    bold <- r$agree_hi < 95
    stopifnot(txt == r$main, (r$agree_lo < 95) == bold)          # a range never spans the 95% line
  } else {
    v <- .si_rb_fixed(r$group, r$row)
    ok <- if (k <= 3) v$p[k] >= 0.05 else if (k == 4) v$p[4] < 0.05 && v$diff[4] > 0 else v$min > 90
    # the value only ("p = 0.096", "p < 0.001", "min 131.0°"); bold where the conclusion fails
    txt <- if (k <= 4) paste0("p ", fp(v$p[k])) else paste0("min ", f(v$min, 1), "°")
    bold <- !ok
    stopifnot(txt == r$sub, ok == (r$main == "✓"))               # the text and the mark of the figure
  }
  stopifnot(bold == (r$fill %in% c("partial", "disagree")))      # its colour
  if (bold) paste0("**", txt, "**") else txt
}
.si_rb_ag <- .si_ag
.si_rb_ag$cell <- vapply(seq_len(nrow(.si_ag)), .si_rb_cell, "")
.si_rb_groups <- unique(.si_rb_ag$group)
si_tbl_s8_robust <- do.call(rbind, lapply(.si_rb_groups, function(g) {
  a <- .si_rb_ag[.si_rb_ag$group == g, ]
  rows <- unique(a$row)
  body <- t(vapply(rows, function(x) {
    b <- a[a$row == x, ]
    b$cell[match(names(.si_rb_cols), b$column)]
  }, character(length(.si_rb_cols))))
  rbind(data.frame(perturbation = paste0("**", g, "**"), matrix("", 1, length(.si_rb_cols),
                                                              dimnames = list(NULL, names(.si_rb_cols)))),
        data.frame(perturbation = rows, matrix(body, nrow(body), dimnames = list(NULL, names(.si_rb_cols)))))
}))
rownames(si_tbl_s8_robust) <- NULL
si8_robust_colnames <- c("Perturbation", unname(.si_rb_cols))
stopifnot(identical(.si_rb_groups, c("Scar length threshold", "Direction recording error",
                                     "Truncated starting points", "Reference frame")),
          nrow(si_tbl_s8_robust) == length(.si_rb_groups) + 19L,
          identical(setdiff(si_tbl_s8_robust$perturbation, paste0("**", .si_rb_groups, "**")), unique(.si_rb_ag$row)),
          !anyNA(as.matrix(si_tbl_s8_robust)),
          si_tbl_s8_robust$perturbation[2] == "T = 0 mm (main analysis)")
# the group label of the results files, as worded in the text (2026-11-25)
.si_rb_len <- si_tbl_s8_robust$perturbation == "**Scar length threshold**"
stopifnot(sum(.si_rb_len) == 1L)
si_tbl_s8_robust$perturbation[.si_rb_len] <- "**Scar-length cutoff**"

# ---- S7.1 reproduction with spharmlithic (tbl-repro), added 2026-11-17 ---------
# results/check_package_equivalence/si_repro_table.csv is written outside the
# targets pipeline by analysis/scripts/check_package_equivalence.R (row 4 from
# make_public_outlines.R; run that first). One row per table row; the Cores and
# Agreement columns are built from it here.
.si_rp <- .si_read("check_package_equivalence", "si_repro_table.csv")  # results/check_package_equivalence/si_repro_table.csv
stopifnot(identical(as.integer(.si_rp$row), 1:7), !anyNA(.si_rp$max_abs_diff), !anyNA(.si_rp$n_cores_text),
          !anyNA(.si_rp$n_calls_changed[3]), !anyNA(unlist(.si_rp[6, c("p_pair_max_diff", "n_sig_project", "n_sig_package")])))
# decimal places of agreement: floor(-log10(max |difference|)), at most 13
.si_rp_dp <- function(x) if (x == 0) 13L else min(13L, as.integer(floor(-log10(x))))
.si_rp_ident <- function(x) sprintf("Identical to at least %d decimal places", .si_rp_dp(x))
.si_rp_agree <- function(i) {
  r <- .si_rp[i, ]
  switch(as.character(r$row),
    "3" = if (r$n_calls_changed == 0) "Identical bounds; every core falls on the same side of the interval"
          else sprintf("%s; %d core–index calls fall on a different side of the interval",
                       .si_rp_ident(r$max_abs_diff), as.integer(r$n_calls_changed)),
    "4" = .si_rp_ident(r$max_abs_diff),
    "6" = paste0(if (r$max_abs_diff < 1e-12) "Identical statistics and overall *p* values"
                 else paste0(.si_rp_ident(r$max_abs_diff), " for the statistics and overall *p* values"),
                 ". Pairwise *p* values differ by up to ", f(r$p_pair_max_diff, 3),
                 " because the random permutations differ; ",
                 if (r$n_sig_project == 10 && r$n_sig_package == 10) "all ten pairs are significant in both"
                 else sprintf("%d of 10 pairs are significant in the analysis reported here and %d with spharmlithic",
                              as.integer(r$n_sig_project), as.integer(r$n_sig_package))),
    "7" = if (r$max_abs_diff < 1e-12) "Identical when the same bootstrap seed is used"
          else paste0(.si_rp_ident(r$max_abs_diff), " when the same bootstrap seed is used"),
    .si_rp_ident(r$max_abs_diff))
}
si_tbl_repro <- data.frame(
  result = c(paste0("Raw SPI, ER and IR (Sections ", mt_n("sec-results-indices"), ", ",
                    mt_n("sec-results-scarcount"), ", ", mt_n("sec-results-liangbua"), "; Figs ",
                    mt_n("fig-gradients"), ", ", mt_n("fig-scarcount"), "a and ", mt_n("fig-liangbua"), "; ",
                    si("tbl-s7-lb"), ")"),
             paste0("Rarefied SPI, ER and IR, subsets of 3–6 scars (Sections ", mt_n("sec-results-scarcount"),
                    ", ", mt_n("sec-results-liangbua"), "; Figs ", mt_n("fig-scarcount"), "b, ",
                    mt_n("fig-scarcount"), "c and ", mt_n("fig-liangbua"), "; ", si("tbl-s7-lb"), ")"),
             paste0("Random reference intervals and the cores beyond them (Sections ", mt_n("sec-results-cpipra"),
                    ", ", mt_n("sec-results-scarcount"), "; ", mt("fig-scarcount"), "a; Tables ",
                    si_n("tbl-baseline"), " and ", si_n("tbl-s5-exp"), ")"),
             paste0("CPI and PRA of each scar, and their core means and GMDs (Sections ", mt_n("sec-results-cpipra"),
                    ", ", mt_n("sec-results-scarcount"), "; Figs ", mt_n("fig-angles"), " and ",
                    mt_n("fig-scarcount"), "b; Tables ", si_n("tbl-s6-drift"), ", ", si_n("tbl-sdgcores"), " and ",
                    si_n("tbl-s8-robust"), ")"),
             "Rarefied SP-SPHARM, direction-only and full versions",
             "*W*~d~\\* tests among core types",
             paste0("Welch tests and standardised mean differences with bootstrap intervals (Sections ",
                    mt_n("sec-results-cpipra"), ", ", mt_n("sec-results-liangbua"), "; ",
                    mt("fig-liangbua"), "; Tables ", si_n("tbl-angles"), " and ", si_n("tbl-s7-lb"), ")")),
  fun = c("`spi_ei_batch()`", "`spi_ei_batch()`", "`random_interval()`, `spi_ei_batch()`",
          "`cpi_pra_per_scar()`, `cpi_pra_batch()`", "`spharm_rarefied()`", "`compare_groups()`",
          "`compare_indices()`"),
  cores = .si_rp$n_cores_text,
  agreement = vapply(seq_len(nrow(.si_rp)), .si_rp_agree, ""),
  stringsAsFactors = FALSE)
si_repro_colnames <- c("Result (where reported)", "spharmlithic function", "Cores", "Agreement")
# 2026-12-03: SP-SPHARM moved to a separate paper; its two rows leave the table
si_tbl_repro <- si_tbl_repro[!si_tbl_repro$fun %in% c("`spharm_rarefied()`", "`compare_groups()`"), ]
stopifnot(nrow(si_tbl_repro) == 5L)

# ---- Sandinggai, the factor tests of JAMT (sdg_jamt_check.R), added 2026-11-20 ------
# Core type (Core_type_Li_merged with the levels of fewer than 3 cores dropped,
# as in JAMT: 6 levels, 48 cores), raw material and layer (49 cores), each in
# its own model; PERMANOVA (adonis2) and W*d on the published form (NP_dir,
# power spectrum, all pairs), the direction pair means (PM_dir) and the 22
# SP-SPHARM features (PM). Written by analysis/scripts/sdg_jamt_check.R.
.sj  <- .si_read("sdg_jamt", "sdg_jamt_tests.csv")                  # results/sdg_jamt/sdg_jamt_tests.csv
.sjc <- .si_read("sdg_jamt", "sdg_jamt_scar_counts.csv")            # results/sdg_jamt/sdg_jamt_scar_counts.csv
.sjt <- .si_read("sdg_jamt", "sdg_jamt_scar_count_tests.csv")       # results/sdg_jamt/sdg_jamt_scar_count_tests.csv
.sj_get <- function(feat, fac, col) {
  v <- .sj[[col]][.sj$features == feat & .sj$factor == fac]
  stopifnot(length(v) == 1L, !is.na(v))
  v
}
sdg_jamt_r2_np     <- .sj_get("NP_dir", "core_type", "permanova_R2")   # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_r2_pmdir  <- .sj_get("PM_dir", "core_type", "permanova_R2")   # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_r2_pm     <- .sj_get("PM", "core_type", "permanova_R2")       # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_p_np      <- .sj_get("NP_dir", "core_type", "permanova_p")    # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_p_pmdir   <- .sj_get("PM_dir", "core_type", "permanova_p")    # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_p_pm      <- .sj_get("PM", "core_type", "permanova_p")        # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_wdp_np    <- .sj_get("NP_dir", "core_type", "wd_p")           # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_wdp_pmdir <- .sj_get("PM_dir", "core_type", "wd_p")           # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_wdp_pm    <- .sj_get("PM", "core_type", "wd_p")               # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_n_type    <- as.integer(.sj_get("NP_dir", "core_type", "n_cores"))  # results/sdg_jamt/sdg_jamt_tests.csv
sdg_jamt_kw_p_type <- .sjt$kw_p[.sjt$factor == "core_type"]            # results/sdg_jamt/sdg_jamt_scar_count_tests.csv
.sj_all <- .sjc[.sjc$factor == "core_type" & .sjc$level == "all", ]    # results/sdg_jamt/sdg_jamt_scar_counts.csv
sdg_jamt_scar_min  <- .sj_all$scars_min                                # results/sdg_jamt/sdg_jamt_scar_counts.csv
sdg_jamt_scar_max  <- .sj_all$scars_max                                # results/sdg_jamt/sdg_jamt_scar_counts.csv
sdg_jamt_scar_med  <- .sj_all$scars_median                             # results/sdg_jamt/sdg_jamt_scar_counts.csv
# the 48 cores of the core-type test, from the Sandinggai summary
.sj_n48 <- sdg_cores$n[sdg_cores$core_type %in% .sjc$level[.sjc$factor == "core_type"]]
stopifnot(nrow(.sj) == 9L, !anyNA(.sj), sdg_jamt_n_type == 48L,
          all(.sj$n_cores[.sj$factor == "core_type"] == sdg_jamt_n_type),
          all(.sj$n_cores[.sj$factor != "core_type"] == n_sdg),
          length(sdg_jamt_kw_p_type) == 1L, !is.na(sdg_jamt_kw_p_type),
          nrow(.sj_all) == 1L, .sj_all$n_cores == sdg_jamt_n_type, length(.sj_n48) == sdg_jamt_n_type,
          sdg_jamt_scar_min == min(.sj_n48), sdg_jamt_scar_max == max(.sj_n48),
          sdg_jamt_scar_med == stats::median(.sj_n48))
.sj_feat <- c(NP_dir = "Power spectrum", PM_dir = "Rarefied SP-SPHARM, direction-only",
              PM = "Rarefied SP-SPHARM, full")
.sj_fac  <- c(core_type = "Core type", raw_material = "Raw material", layer = "Layer")
stopifnot(setequal(.sj$features, names(.sj_feat)), setequal(.sj$factor, names(.sj_fac)))
.sj_o <- .sj[order(match(.sj$features, names(.sj_feat)), match(.sj$factor, names(.sj_fac))), ]
si_tbl_sdg_jamt <- data.frame(                                         # results/sdg_jamt/sdg_jamt_tests.csv
  Features      = unname(.sj_feat[.sj_o$features]),
  Factor        = unname(.sj_fac[.sj_o$factor]),
  Cores         = as.integer(.sj_o$n_cores),
  R2            = f(.sj_o$permanova_R2, 3),
  `pseudo-F`    = f(.sj_o$permanova_F, 2),
  `PERMANOVA p` = .si_p(.sj_o$permanova_p),
  `W*d p`       = .si_p(.sj_o$wd_p),
  check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
# column headers for kable(col.names = ), in the markup of the other SI tables
si_sdg_jamt_colnames <- c("Features", "Factor", "Cores", "*R*^2^", "Pseudo-*F*", "PERMANOVA *p*",
                          "*W*~d~\\* *p*")
stopifnot(nrow(si_tbl_sdg_jamt) == 9L, !anyNA(as.matrix(si_tbl_sdg_jamt)),
          length(si_sdg_jamt_colnames) == ncol(si_tbl_sdg_jamt))
# the text (main text, Discussion; SI, Sandinggai comparisons): core types do not differ in scar
# count, and the power spectrum and the pair means give almost the same R2 for core type
stopifnot(sdg_jamt_kw_p_type > 0.05, abs(sdg_jamt_r2_np - sdg_jamt_r2_pmdir) < 0.01)

# ---------------------------------------------------------------------------
# 12. Values added in response to the story review (2026-11-22)
# ---------------------------------------------------------------------------

# Liang Bua ER: Holm adjustment over the four subset sizes k = 3-6 (Discussion 5.2)
lb_rer_p_all    <- c(lb_rer_p, lb_rer_p_k4, lb_rer_p_k5, lb_rer_p_k6)   # results/liangbua_groups, liangbua_subsets
lb_rer_holm_min <- min(p.adjust(lb_rer_p_all, method = "holm"))
stopifnot(length(lb_rer_p_all) == 4L, !anyNA(lb_rer_p_all))

# Liang Bua IR and ER: ranges of the unadjusted and Holm-adjusted Welch p over
# k = 3-6, and |d| at k = 3 and k = 6 (Results 4.4; Discussion 5.3), added 2026-12-04
lb_rir_p_all    <- c(lb_rir_p, lb_rir_p_k4, lb_rir_p_k5, lb_rir_p_k6)   # results/liangbua_groups, liangbua_subsets
lb_rir_holm     <- p.adjust(lb_rir_p_all, method = "holm")
lb_rer_holm     <- p.adjust(lb_rer_p_all, method = "holm")
lb_rir_p_min    <- min(lb_rir_p_all);  lb_rir_p_max    <- max(lb_rir_p_all)
lb_rir_holm_min <- min(lb_rir_holm);   lb_rir_holm_max <- max(lb_rir_holm)
lb_rer_p_min    <- min(lb_rer_p_all);  lb_rer_p_max    <- max(lb_rer_p_all)
lb_rer_holm_max <- max(lb_rer_holm)
stopifnot(length(lb_rir_p_all) == 4L, !anyNA(lb_rir_p_all),
          lb_rir_p_min > 0.05,                                  # IR "not detected ... at any subset size"
          lb_rer_holm_min == min(lb_rer_holm),
          abs(lb_d_ir_k6) > abs(lb_d_ir_rar),                   # "|d| rose from k = 3 to k = 6"
          abs(lb_d_er_k6) > abs(lb_d_er_rar))

# Liang Bua at the highest scar-length threshold (S8.1; Discussion 5.1 and 5.2)
lb_T_high <- max(si8_T)                                               # results/sens_scar_length/counts.csv
.lbT <- function(v, col) {
  r <- .si_sll[.si_sll$T == lb_T_high & .si_sll$variable == v, ]
  stopifnot(nrow(r) == 1L)
  r[[col]]
}
lb_er_d_Thi   <- .lbT("ER", "d")                                      # results/sens_scar_length/lb.csv
lb_er_p_Thi   <- .lbT("ER", "p_welch")                                # results/sens_scar_length/lb.csv
lb_rer_d_Thi  <- .lbT("rarefied_ER_k3", "d")                          # results/sens_scar_length/lb.csv
lb_rer_p_Thi  <- .lbT("rarefied_ER_k3", "p_welch")                    # results/sens_scar_length/lb.csv
lb_ir_d_Thi   <- .lbT("IR", "d")                                      # results/sens_scar_length/lb.csv
lb_ir_p_Thi   <- .lbT("IR", "p_welch")                                # results/sens_scar_length/lb.csv
lb_rir_p_Thi  <- .lbT("rarefied_IR_k3", "p_welch")                    # results/sens_scar_length/lb.csv
stopifnot(lb_T_high == 10, all(c(lb_er_p_Thi, lb_rer_p_Thi, lb_ir_p_Thi, lb_rir_p_Thi) > 0.05))

# SP-SPHARM, the 10 pairs of EXP core types: largest Holm-adjusted p; LDA leave-one-out by type
pm_holm_max <- max(pm_pw_tab$p_holm)                                  # results/sh_type_test/pm_type_pairwise.csv
.lda_t <- .lda_acc[.lda_acc$set == "pm" & .lda_acc$type != "all", ]
lda_loo_lev_pct   <- pc(.lda_t$leave_one_out[.lda_t$type == "Levallois"], 0)          # results/fig_sh_lda/fig_sh_lda_accuracy.csv
lda_loo_other_rng <- rg(100 * .lda_t$leave_one_out[.lda_t$type != "Levallois"], 0)    # results/fig_sh_lda/fig_sh_lda_accuracy.csv
stopifnot(nrow(.lda_t) == 5L, sum(.lda_t$type == "Levallois") == 1L)

# Random inward reference for mean CPI, and start-point concentration (analysis/scripts/cpi_reference.R)
cr     <- .rd("cpi_reference", "cpi_reference.csv")                   # results/cpi_reference/cpi_reference.csv
cr_sum <- .rd("cpi_reference", "cpi_reference_summary.csv")           # results/cpi_reference/cpi_reference_summary.csv
.crs <- function(s, col) { v <- cr_sum[[col]][cr_sum$sample == s]; stopifnot(length(v) == 1L); v }
cr_step     <- unique(cr_sum$inward_step)                             # results/cpi_reference/cpi_reference_summary.csv
cr_step_lo  <- unique(cr_sum$step_lo); cr_step_hi <- unique(cr_sum$step_hi)
cr_n_dir    <- unique(cr_sum$n_dir);   cr_n_rep   <- unique(cr_sum$n_rep)
cr_grid_deg <- 360 / cr_n_dir
cr_disc_beyond <- .crs("EXP Discoid", "beyond");   cr_disc_n <- .crs("EXP Discoid", "cores")
cr_lev_beyond  <- .crs("EXP Levallois", "beyond"); cr_lev_n  <- .crs("EXP Levallois", "cores")
cr_sdg_beyond  <- .crs("SDG peripheral", "beyond"); cr_sdg_n <- .crs("SDG peripheral", "cores")
cr_sdgc_beyond <- .crs("SDG centripetal", "beyond"); cr_sdgc_n <- .crs("SDG centripetal", "cores")
# the count of Sandinggai cores beyond the reference at the other two steps, and of all EXP cores
cr_sdg_beyond_sens <- range(c(.crs("SDG peripheral", "beyond_step05"), .crs("SDG peripheral", "beyond_step25"),
                              cr_sdg_beyond))
cr_exp_beyond_min  <- min(vapply(c("beyond", "beyond_step05", "beyond_step25"), function(b)
  .crs("EXP Discoid", b) + .crs("EXP Levallois", b), numeric(1)))
cr_exp_n <- cr_disc_n + cr_lev_n
.cr_sdg <- cr[cr$assemblage == "SDG", ]
cr_sdg_ref_rng   <- rg(.cr_sdg$ref_mean, 0)                           # results/cpi_reference/cpi_reference.csv
cr_sdg_above_ref <- sum(.cr_sdg$CPI_mean > .cr_sdg$ref_mean)          # results/cpi_reference/cpi_reference.csv
cr_sdg_sign_p    <- binom.test(cr_sdg_above_ref, nrow(.cr_sdg), 0.5)$p.value
# Sandinggai cores, with fewer scars, have wider reference intervals than the
# experimental cores (Results 4.2), added 2026-12-04
cr_halfwidth_med_sdg <- median(.cr_sdg$ref_hi - .cr_sdg$ref_mean)    # results/cpi_reference/cpi_reference.csv
cr_halfwidth_med_exp <- median(cr$ref_hi[cr$assemblage == "EXP"] - cr$ref_mean[cr$assemblage == "EXP"])
stopifnot(cr_halfwidth_med_sdg > cr_halfwidth_med_exp, cr_sdg_beyond < cr_sdg_n)
cr_n_open        <- sum(cr$n_open)
# start-point concentration against rarefied SPI, Sandinggai peripheral cores (Spearman)
cr_conc_rho_sdg <- .crs("SDG peripheral", "rho_conc_spi")             # results/cpi_reference/cpi_reference_summary.csv
cr_conc_p_sdg   <- .crs("SDG peripheral", "p_conc_spi")
cr_conc_rng_sdg <- paste(fm(min(.cr_sdg$start_conc), 2), "to", fm(max(.cr_sdg$start_conc), 2))
cr_half_arc     <- (2 / pi)^2          # expected concentration for starts spread evenly over half the outline
# the stricter variant: centre-facing directions only (CPI >= 90 deg)
cr_sdg_beyond_cf  <- .crs("SDG peripheral", "beyond_cf")
cr_exp_beyond_cf  <- .crs("EXP Discoid", "beyond_cf") + .crs("EXP Levallois", "beyond_cf")
cr_sdg_above_ref_cf <- .crs("SDG peripheral", "above_ref_cf")
cr_sdg_sign_p_cf  <- binom.test(cr_sdg_above_ref_cf, cr_sdg_n, 0.5)$p.value
cr_sdg_beyond_all <- range(c(cr_sdg_beyond_sens, cr_sdg_beyond_cf))   # every reference variant
cr_exp_beyond_all_min <- min(cr_exp_beyond_min, cr_exp_beyond_cf)
# start-point concentration against rarefied SPI on the experimental cores
cr_conc_rho_lev <- .crs("EXP Levallois", "rho_conc_spi"); cr_conc_p_lev <- .crs("EXP Levallois", "p_conc_spi")
cr_conc_rho_disc <- .crs("EXP Discoid", "rho_conc_spi");  cr_conc_p_disc <- .crs("EXP Discoid", "p_conc_spi")
# the prose depends on these
stopifnot(cr_disc_beyond == cr_disc_n, cr_lev_beyond == cr_lev_n, cr_sdg_above_ref == cr_sdg_n,
          .crs("SDG peripheral", "above_ref") == cr_sdg_above_ref,
          cr_sdg_sign_p < 0.001,
          lb_rer_holm_min > 0.05,
          cr_conc_p_lev > 0.05, cr_conc_p_disc > 0.05, pm_holm_max < 0.05)
stopifnot(cr_sdg_n == sum(cpi_desc$assemblage == "SDG"), cr_disc_n == n_disc, cr_lev_n == n_lev, cr_n_open == 0L,
          cr_sdgc_n == cr_sdg_n,                       # since 2026-12-04 the Sandinggai cores are the centripetal ones only
          isTRUE(all.equal(sort(.cr_sdg$CPI_mean), sort(cpi_desc$CPI_mean[cpi_desc$assemblage == "SDG"]))))

# Sandinggai, Sections 2.4 and 4.2: CPI and PRA of the cores classified as centripetal (since
# 2026-12-04 the only Sandinggai cores of cpi_desc), read across cores
.sdg_pe <- merge(cpi_desc[cpi_desc$assemblage == "SDG", ],
                 sdg_cores[, c("ID", "core_type", "rarefied_SPI")], by = "ID")   # angle_summary + sandinggai_summary
.sdg_cent <- .sdg_pe$ID[.sdg_pe$core_type %in% c("Unifacial_centripetal", "Bifacial_centripetal")]
sdg_n_med       <- median(.sdg_pe$n_scar)
sdg_cpi_gmd_med <- median(.sdg_pe$CPI_GMD)
.sdg_scar <- .rd("scar_angles", "sdg_cpi_pra_per_scar.csv")                     # results/scar_angles/sdg_cpi_pra_per_scar.csv
.sdg_scar <- .sdg_scar[.sdg_scar$ID %in% .sdg_pe$ID, ]
.mix <- function(x, lo, hi) any(x <= lo, na.rm = TRUE) && any(x >= hi, na.rm = TRUE)
.sdg_mix     <- tapply(.sdg_scar$CPI, .sdg_scar$ID, .mix, lo = 120, hi = 165)   # near-edge and near-centre removals on one core
.sdg_mix_pra <- tapply(.sdg_scar$PRA, .sdg_scar$ID, .mix, lo = 15, hi = 45)     # near-parallel and steep removals on one core
sdg_n_mixed      <- sum(.sdg_mix)
sdg_n_mixed_c    <- sum(.sdg_mix[names(.sdg_mix) %in% .sdg_cent])
sdg_n_mixed_pra  <- sum(.sdg_mix_pra)
sdg_share135_med <- median(tapply(.sdg_scar$CPI, .sdg_scar$ID, function(x) mean(x > 135, na.rm = TRUE)))
.sdg_ct          <- cor.test(.sdg_pe$rarefied_SPI, .sdg_pe$CPI_mean, method = "spearman", exact = FALSE)
sdg_rho_spi_cpi  <- unname(.sdg_ct$estimate)
sdg_p_spi_cpi    <- .sdg_ct$p.value
sdg_n_cent <- nrow(.sdg_pe)                                      # Section 2.4
sdg_n_uc   <- sum(.sdg_pe$core_type == "Unifacial_centripetal")
sdg_n_bc   <- sum(.sdg_pe$core_type == "Bifacial_centripetal")
stopifnot(sdg_n_cent == cr_sdgc_n, length(.sdg_cent) == cr_sdgc_n, sdg_n_uc + sdg_n_bc == sdg_n_cent,
          length(unique(.sdg_scar$ID)) == sdg_n_cent)

# S: random inward reference for mean CPI, core by core (supplementary table tbl-cpiref)
cr_sdg_beyond_s05 <- .crs("SDG peripheral", "beyond_step05")          # results/cpi_reference/cpi_reference_summary.csv
cr_sdg_beyond_s25 <- .crs("SDG peripheral", "beyond_step25")
cr_lev_beyond_cf  <- .crs("EXP Levallois", "beyond_cf")
cr_disc_beyond_cf <- .crs("EXP Discoid", "beyond_cf")
.cr_type <- ifelse(cr$assemblage == "SDG", SDG_ABBR[cr$class],
                   cpi_desc$type[match(cr$ID, cpi_desc$ID)])
.cr_sign <- function(b) ifelse(b, "^+^", "")
si_tbl_cpiref <- data.frame(                                          # results/cpi_reference/cpi_reference.csv
  Assemblage = ifelse(cr$assemblage == "SDG", "Sandinggai", "Experimental"),
  Core       = ifelse(cr$assemblage == "SDG", cr$ID, short_id(cr$ID)),
  Type       = unname(.cr_type),
  n          = as.integer(cr$n_cpi),
  CPI_mean   = paste0(f(cr$CPI_mean, 1), .cr_sign(cr$beyond)),
  ref_mean   = f(cr$ref_mean, 1),
  ref_int    = sprintf("%s–%s", f(cr$ref_lo, 1), f(cr$ref_hi, 1)),
  p_upper    = .si_p(cr$p_upper),
  ref_hi_cf  = paste0(f(cr$ref_hi_cf, 1), ifelse(cr$beyond_cf, "^\\*^", "")),
  conc       = fm(cr$start_conc, 2),
  rar_SPI    = f(cr$rarefied_SPI, 2),
  stringsAsFactors = FALSE, row.names = NULL)
si_tbl_cpiref <- si_tbl_cpiref[order(si_tbl_cpiref$Assemblage, si_tbl_cpiref$Type, si_tbl_cpiref$Core), ]
rownames(si_tbl_cpiref) <- NULL
si_cpiref_colnames <- c("Assemblage", "Core", "Type", "n", "CPI mean", "Reference mean",
                        "Reference 95% interval", "*p*", "Centre-facing upper bound",
                        "Start-point concentration", "Rarefied SPI")
stopifnot(nrow(si_tbl_cpiref) == cr_exp_n + cr_sdg_n, !anyNA(as.matrix(si_tbl_cpiref)),
          sum(grepl("^+^", si_tbl_cpiref$CPI_mean, fixed = TRUE)) == cr_disc_beyond + cr_lev_beyond + cr_sdg_beyond,
          sum(grepl("^\\*^", si_tbl_cpiref$ref_hi_cf, fixed = TRUE)) == cr_disc_beyond_cf + cr_lev_beyond_cf + cr_sdg_beyond_cf,
          length(si_cpiref_colnames) == ncol(si_tbl_cpiref))

# ---------------------------------------------------------------------------
# 13. Rarefied SP-SPHARM, direction-only and full versions (2026-11-25)
# ---------------------------------------------------------------------------

# R2 by group (between-group / total sum of squares of the Euclidean distances, as adonis2) with the
# direction-only version (dir_1-dir_6), the full version (22 features) and the 16 features the full
# version adds, and the share of the total variance carried by those 16 (analysis/scripts/pm_feature_groups.R)
.pm_r2 <- .rd("pm_feature_groups", "pm_r2.csv")                      # results/pm_feature_groups/pm_r2.csv
.pm_r2_ds <- c(experimental = "Experimental cores", sandinggai = "Sandinggai", liangbua = "Liang Bua")
stopifnot(identical(.pm_r2$dataset, names(.pm_r2_ds)), !anyNA(.pm_r2),
          identical(as.integer(.pm_r2$n_groups), c(5L, 6L, 2L)),
          identical(as.integer(.pm_r2$n_cores), as.integer(c(n_exp, sdg_jamt_n_type, pm_lb_tab$n_cores))),
          grepl("^H\\. floresiensis [0-9]+, H\\. sapiens [0-9]+$", .pm_r2$groups[3]),
          # the Sandinggai R2 of the main text (sdg_jamt_check.R) and of this table agree
          abs(.pm_r2$r2_dir[2] - sdg_jamt_r2_pmdir) < 1e-10, abs(.pm_r2$r2_full[2] - sdg_jamt_r2_pm) < 1e-10)
# supplementary table tbl-pm-r2
si_tbl_pm_r2 <- data.frame(                                           # results/pm_feature_groups/pm_r2.csv
  dataset  = unname(.pm_r2_ds[.pm_r2$dataset]),
  groups   = c(paste(.pm_r2$n_groups[1], "core types"), paste(.pm_r2$n_groups[2], "core types"),
               "*H. floresiensis* vs *H. sapiens*"),
  cores    = as.integer(.pm_r2$n_cores),
  r2_dir   = f(.pm_r2$r2_dir, 3),
  r2_full  = f(.pm_r2$r2_full, 3),
  share_16 = pc(.pm_r2$var_share_16, 0),
  stringsAsFactors = FALSE, row.names = NULL)
si_pm_r2_colnames <- c("Data set", "Groups", "Cores", "*R*^2^, direction-only",
                       "*R*^2^, full", "Variance share of added features (%)")
stopifnot(nrow(si_tbl_pm_r2) == 3L, !anyNA(as.matrix(si_tbl_pm_r2)),
          length(si_pm_r2_colnames) == ncol(si_tbl_pm_r2))

# statements of the text (main text, Section 3.3, the Liang Bua results and the Discussion; SI, the
# comparisons with the two forms of SP-SPHARM)
.pm_sig_full <- pm_pw_tab$pair[pm_pw_tab$p_holm <= 0.05]
.pm_sig_dir  <- .pm_pwd$pair[.pm_pwd$p_holm <= 0.05]
.pm_r2_arch  <- .pm_r2[.pm_r2$dataset %in% c("sandinggai", "liangbua"), ]
stopifnot(
  # all 10 pairs of experimental core types differ with the full version
  pm_pairs_sig == pm_pairs_total,
  # multiplatform cores are separated from Levallois and bidirectional cores only with the full version
  setequal(setdiff(.pm_sig_full, .pm_sig_dir), c("Levallois - Multiplatform", "Bidirectional - Multiplatform")),
  # at Sandinggai and at Liang Bua the full version explains less than the direction-only version, the
  # 16 added features explain less than the directions, and they carry more than half of the variance
  nrow(.pm_r2_arch) == 2L,
  all(.pm_r2_arch$r2_full < .pm_r2_arch$r2_dir),
  all(.pm_r2_arch$r2_other16 < .pm_r2_arch$r2_dir),
  all(.pm_r2_arch$var_share_16 > 0.5),
  # no W*d test across the Sandinggai core types is significant, nor either version at Liang Bua
  all(c(sdg_jamt_wdp_np, sdg_jamt_wdp_pmdir, sdg_jamt_wdp_pm) >= 0.05),
  pm_lb_p_dir > 0.05, pm_lb_p > 0.05)
