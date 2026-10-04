# paper/_analysis.R -- every number the manuscript and supplementary report.
#
# manuscript.qmd and supplementary_1.qmd hold prose, figures and tables only.
# Every value they report is read or derived here from the tables the scripts
# under R/ wrote to results/, and referenced inline as `r name`, so a claim and
# the output behind it cannot drift apart and both documents report the same
# numbers. Nothing is simulated here: run R/run_all.R first.
#
#   source(here::here("paper", "_analysis.R"))

source(here::here("R", "utils", "utils.R"))       # settings, palette, filters, io
source(here::here("R", "rarefied", "rarefied_indices.R"))
source(here::here("R", "null_model", "scar_baseline.R"))   # rarefied_random_level()
suppressPackageStartupMessages(library(dplyr))

# ---------------------------------------------------------------------------
# 1. Reporting helpers
# ---------------------------------------------------------------------------

# fixed decimals, so 0.50 prints as "0.50"
f <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
# a share as a percentage
pc <- function(x, digits = 1) formatC(100 * x, format = "f", digits = digits)
# a p value: "< 0.001" below the floor, "= 0.018" above it
fp <- function(p, digits = 3) {
  floor_p <- 10^(-digits)
  ifelse(p < floor_p, paste0("< ", formatC(floor_p, format = "f", digits = digits)),
         paste0("= ", formatC(p, format = "f", digits = digits)))
}
# a range "a–b"
rg <- function(x, digits = 1, fun = f) paste0(fun(min(x), digits), "–", fun(max(x), digits))

.res <- function(...) here::here("results", ...)
.rd  <- function(...) readr::read_csv(.res(...), show_col_types = FALSE)
.rdc <- function(...) readr::read_csv(.res(...), comment = "#", show_col_types = FALSE)
short_id <- function(id) sub("_.*$", "", id)

# ---------------------------------------------------------------------------
# 2. The result tables
# ---------------------------------------------------------------------------

fabric      <- .rd("params", "fabric.csv")
cpi         <- .rd("params", "cpi.csv")
pra         <- .rd("params", "pra.csv")
cpi_desc    <- .rd("params", "cpi_pra_descriptive.csv")
cpi_sum     <- .rd("params", "cpi_pra_descriptive_summary.csv")
ir_pra     <- .rd("params", "ir_pra_check.csv")

base_tab    <- .rdc("baseline", "baseline_table.csv")
base_q      <- .rd("baseline", "null_quantiles.csv")
worked      <- .rd("baseline", "worked_example.csv")
verd        <- .rd("verdicts", "verdicts.csv")

grad        <- .rd("gradients", "gradient_curves.csv")
resp        <- .rd("gradients", "response_matrix.csv")

bis_bounds  <- .rd("null_model", "bispec_null_bounds.csv")
bis_sum     <- .rd("null_model", "bispec_null_summary.csv")
bis_part    <- .rd("null_model", "bispec_partial_dbrda.csv")
bis_verd    <- .rd("verdicts", "bispectrum_verdicts.csv")
bis_type    <- .rd("verdicts", "bispectrum_by_type.csv")
bis_only    <- .rd("verdicts", "bispectrum_only_cores.csv")
sdg_cores   <- .rd("verdicts", "sdg_cores.csv")
sdg_type    <- .rd("verdicts", "sdg_by_type.csv")

bias        <- .rd("rarefied", "scar_count_bias.csv")
eff         <- .rd("rarefied", "effect_size_rarefied.csv")
fpg         <- .rd("rarefied", "false_positive_groups.csv")
fpsd        <- .rd("rarefied", "false_positive_sd.csv")
mchk        <- .rd("rarefied", "check_rarefied_indices.csv")
demo        <- .rd("rarefied", "rarefaction_demo_by_type.csv")

# ---------------------------------------------------------------------------
# 3. Settings
# ---------------------------------------------------------------------------

SEED        <- PROJECT_SEED            # R/utils/settings.R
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
# where the IR implied by a centripetal plunge peaks: tan^2(theta) = 1/2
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
# (R/rarefied/04_rarefaction_demo.R): cores per type, and the mean offset of
# the raw value at k = 5 from k = 15, per type and index
demo_cores  <- with(demo[demo$k == 5L & demo$index == "SPI", ], setNames(cores, type))
demo_k5_raw <- with(demo[demo$k == 5L, ], tapply(offset_raw, list(type, index), identity))
demo_rarefied_max <- max(abs(demo$offset_rarefied))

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
# 7. 3.3 Combined reading with the bispectrum
# ---------------------------------------------------------------------------

bt_all   <- bis_type[bis_type$type == "All", ]
bis_det  <- bt_all$bispectrum_detected
par_det  <- bt_all$parameters_detected
both_det <- bt_all$both
bis_only_n <- bt_all$bispectrum_only
par_only_n <- bt_all$parameters_only
par_not    <- n_exp - par_det
bis_only_by_type <- bis_type %>% filter(type != "All", bispectrum_only > 0)
bs <- function(q) bis_sum$value[bis_sum$quantity == q]
bis_fp      <- bs("false positives, pooled")
bis_fp_lo   <- bs("false positives, 95% CI low"); bis_fp_hi <- bs("false positives, 95% CI high")
bis_fp_n    <- bs("false positives, cores scored")
bis_spread6 <- bs("spread at n = 6 relative to n = 20 (median over features)")
bis_expected_false <- par_not * bis_fp

# the bispectrum-only cores, read parameter by parameter
bo <- bis_only %>% mutate(short = short_id(ID))
bo_er_below <- bo$short[bo$ER_verdict == "below"]
bo_spi_ir_in  <- all(bo$SPI_verdict == "indistinguishable" & bo$IR_verdict == "indistinguishable")
bo_all_in      <- bo$short[bo$SPI_verdict == "indistinguishable" &
                             bo$ER_verdict == "indistinguishable" &
                             bo$IR_verdict == "indistinguishable"]
bo_lev <- bo %>% filter(type == "Levallois")
bo_lev_cpi   <- bo_lev$CPI_median
bo_lev_share <- bo_lev$share_cpi_gt135
disc_bis_det <- sum(bis_verd$bispectrum_detected[bis_verd$type == "Discoid"])
disc_par_det <- sum(bis_verd$parameters_detected[bis_verd$type == "Discoid"])
n_disc_bis   <- bis_verd$n[bis_verd$type == "Discoid"]   # scar counts of the discoid cores

bp <- function(q) bis_part$value[bis_part$quantity == q]
wd_part_stat <- bp("W*d | covariates, statistic")
wd_part_p    <- bp("W*d | covariates, p (Freedman-Lane)")
wd_type_stat <- bp("W*d Typology alone, statistic")
wd_type_p    <- bp("W*d Typology alone, p")
cov_share    <- bp("covariates, share of total inertia")
typ_partial  <- bp("Typology | covariates, share of what covariates leave (partial)")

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

source(here::here("R", "null_model", "gradient_generator.R"))   # standalone, base R
source(here::here("R", "rarefied", "rarefied_models.R"))        # the simulation models
n_im       <- sum(fabric$block == "IM")
n_sdg_L2   <- sum(read_sdg_core_types()$layer == 2L)
grad_steps <- max(grad$step)
grad_n     <- unique(grad$n)
grad_draws <- unique(grad$n_draws)
grad_real  <- readRDS(.res("gradients", "gradient_sim.rds"))$spec$R_REAL
stopifnot(length(grad_n) == 1L, length(grad_draws) == 1L)

.const <- function(file, name) {
  l <- grep(paste0("^", name, "\\s*<-"), readLines(here::here(file)), value = TRUE)
  as.numeric(sub("^[^<]*<-\\s*([0-9.]+).*$", "\\1", l[1]))
}
bis_h        <- .const("R/null_model/bispec_common.R", "BANDWIDTH")
bis_kappa    <- 1 / bis_h^2
bis_kappa_rs <- .const("R/null_model/bispec_common.R", "RESAMPLE_KAPPA")
bis_deg      <- .rd("null_model", "bispec_analytic_degree.csv")
bis_feat     <- .rd("null_model", "bispec_analytic_features.csv")
bis_ratio_dev <- max(abs(bis_deg$ratio_corr[bis_deg$in_features] - 1))
bis_cor_min  <- min(bis_feat$cor_corr)
bis_chisq    <- unique(bis_bounds$chisq28_975)
bis_fp_per_n <- unique(bis_bounds$fp_n)
bis_disp_F   <- bp("residual dispersion (betadisper), F")
bis_disp_p   <- bp("residual dispersion (betadisper), p")

spi_val      <- .rd("baseline", "spi_analytic_validation.csv")
spi_val_zmax <- max(abs(spi_val$z[spi_val$role == "table"]))

bias_cores   <- unique(bias$n_cores); bias_maxcomb <- unique(bias$max_comb)
eff_cores    <- unique(eff$n_cores)
fp_pool      <- unique(fpg$pool_size); fp_group <- unique(fpg$n_group)
fp_rep       <- unique(fpg$n_rep)

# the sentence of 3.2 that says which parameter detects the bidirectional cores
bi_none_ids <- bi$specimen[!(bi$er_hi | bi$ir_lo | bi$spi_hi)]
bi_none_bis <- all(bis_verd$bispectrum_detected[match(bi_none_ids, bis_verd$ID)])
bi_sentence <- local({
  parts <- c(if (bi_er) sprintf("ER（%d 件高于随机区间）", bi_er),
             if (bi_ir)   sprintf("IR（%d 件低于随机区间）", bi_ir))
  txt <- paste0("它们的组织由 ", paste(parts, collapse = "与 "), "读出")
  if (length(bi_none_ids))
    txt <- paste0(txt, sprintf("；另有 %d 件（%s）三个参数都在随机区间内%s",
                               length(bi_none_ids), paste(short_id(bi_none_ids), collapse = "、"),
                               if (bi_none_bis) "，只由双谱检出（3.3）" else ""))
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

# S4: the bispectrum bound per scar count, three blocks side by side
.bb <- bis_bounds %>% transmute(n, bound, fp = 100 * fp_rate)
.k  <- ceiling(nrow(.bb) / 3)
.blk <- function(i) { d <- .bb[seq((i - 1) * .k + 1, min(i * .k, nrow(.bb))), ]
  d[seq_len(.k), ] }
si_tbl_bis <- dplyr::bind_cols(.blk(1), .blk(2), .blk(3), .name_repair = "minimal")
si_tbl_bis[] <- lapply(si_tbl_bis, function(x) x)
names(si_tbl_bis) <- make.unique(names(si_tbl_bis))

# S5: the partial tests
si_tbl_partial <- tibble::tibble(
  Test = c("W*d, after covariates (Freedman–Lane)", "", "W*d, types alone", "",
           "dbRDA, after covariates", "", "", "", "dbRDA, types alone", "",
           "Residual dispersion (betadisper)", ""),
  Statistic = c("W*d", "p", "W*d", "p",
                "covariates, share of total", "types, share of the rest", "F", "p",
                "F", "p", "F", "p"),
  Value = c(f(wd_part_stat), fp(wd_part_p, 4), f(wd_type_stat), fp(wd_type_p, 4),
            paste0(pc(cov_share), "%"), paste0(pc(typ_partial), "%"),
            f(bp("Typology | covariates, F")), fp(bp("Typology | covariates, p"), 4),
            f(bp("Typology alone, F")), fp(bp("Typology alone, p"), 4),
            f(bis_disp_F), fp(bis_disp_p, 4)))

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
bo_type_text  <- paste(sprintf("%s %d", TYPE_ZH[bis_only_by_type$type],
                               bis_only_by_type$bispectrum_only), collapse = "、")
bo_er_text <- paste(bo_er_below, collapse = " 与 ")
stopifnot(bo_spi_ir_in, disc_bis_det == 0L, disc_par_det == 0L,
          length(bo_all_in) + length(bo_er_below) == bis_only_n)
