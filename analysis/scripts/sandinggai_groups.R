# sandinggai_groups.R -- the four structural groups of the Sandinggai cores and
# the peripheral cores against the experimental ones. Groups from the core type
# (Core_type_Li_merged): Unifacial_unidirection ->
# Unifacial polar; Bifacial_adjacent, Bifacial_independent -> Bifacial polar;
# Multifacial -> Multifacial; Unifacial_centripetal, Bifacial_centripetal,
# Core_on_flake -> Peripheral. Welch ANOVA among the three non-peripheral groups
# for rarefied SPI, ER, IR and n, pairwise Welch t with Holm correction; the
# multifacial cores read against the random interval; the 13 peripheral cores
# classified as centripetal against EXP Discoid and EXP Levallois, core by core
# (Welch t): share of scars
# with CPI > 135, CPI and PRA medians, PRA IQR, and mean and Gini mean
# difference of CPI and PRA.
#
# Input : results/sandinggai_summary/sdg_cores.csv, results/angle_summary/
#         cpi_pra_descriptive.csv, data/raw/SDG_core_metric.xlsx
# Output: results/sandinggai_groups/sdg_groups_rule.csv, sdg_groups_summary.csv,
#         sdg_groups_welch.csv, sdg_groups_multifacial.csv, sdg_peripheral_vs_exp.csv
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- function(f) file.path(results_dir("sandinggai_groups"), f)

GROUP_OF <- c(Unifacial_unidirection = "Unifacial polar", Bifacial_adjacent = "Bifacial polar",
              Bifacial_independent = "Bifacial polar", Multifacial = "Multifacial",
              Unifacial_centripetal = "Peripheral", Bifacial_centripetal = "Peripheral",
              Core_on_flake = "Peripheral")
GROUPS <- c("Unifacial polar", "Bifacial polar", "Multifacial", "Peripheral")

sc  <- utils::read.csv(here::here("results", "sandinggai_summary", "sdg_cores.csv"), stringsAsFactors = FALSE)
met <- sdg_sample()
mm  <- met[match(sc$ID, met$ID), ]
stopifnot(nrow(sc) == 49L, !anyNA(mm$ID), all(sc$core_type %in% names(GROUP_OF)))
d <- data.frame(ID = sc$ID, layer = sc$layer, original_type = sc$core_type,
                structural_group = unname(GROUP_OF[sc$core_type]),
                raw_material = sc$raw_material, blank = mm$blank, n_scar = sc$n,
                organization_sheet = mm$organization,
                rSPI = sc$rarefied_SPI, rER = sc$rarefied_ER, rIR = sc$rarefied_IR,
                SPI_verdict = sc$SPI_verdict, ER_verdict = sc$ER_verdict, IR_verdict = sc$IR_verdict,
                stringsAsFactors = FALSE)
d <- d[order(match(d$structural_group, GROUPS), d$original_type, d$ID), ]

rule <- do.call(rbind, lapply(names(GROUP_OF), function(t) {
  x <- d[d$original_type == t, ]
  data.frame(original_type = t, structural_group = GROUP_OF[[t]], cores = nrow(x),
             organization_sheet = paste(names(table(x$organization_sheet)), table(x$organization_sheet),
                                        sep = " ", collapse = "; "))
}))
utils::write.csv(rule, OUT("sdg_groups_rule.csv"), row.names = FALSE)

# ---- per-group summary -------------------------------------------------------------
summ <- do.call(rbind, lapply(GROUPS, function(g) {
  x <- d[d$structural_group == g, ]
  data.frame(structural_group = g, cores = nrow(x), chert = sum(x$raw_material == "chert"),
             sandstone = sum(x$raw_material == "sandstone"), flake_blank = sum(x$blank %in% "flake"),
             scars_min = min(x$n_scar), scars_max = max(x$n_scar), scars_mean = mean(x$n_scar),
             rSPI_mean = mean(x$rSPI), rSPI_min = min(x$rSPI), rSPI_max = max(x$rSPI),
             rER_mean = mean(x$rER), rER_min = min(x$rER), rER_max = max(x$rER),
             rIR_mean = mean(x$rIR), rIR_min = min(x$rIR), rIR_max = max(x$rIR))
}))
utils::write.csv(summ, OUT("sdg_groups_summary.csv"), row.names = FALSE)

# ---- Welch ANOVA among the three non-peripheral groups, Holm pairwise -----------------
VARS <- c(rSPI = "rarefied SPI", rER = "rarefied ER", rIR = "rarefied IR", n_scar = "scar count")
welch_tab <- function(x, groups) {
  g <- factor(x$structural_group, levels = groups)
  do.call(rbind, lapply(names(VARS), function(v) {
    ow <- stats::oneway.test(x[[v]] ~ g, var.equal = FALSE)
    pr <- utils::combn(groups, 2, simplify = FALSE)
    tt <- lapply(pr, function(p) stats::t.test(x[[v]][g == p[1]], x[[v]][g == p[2]]))
    praw <- vapply(tt, `[[`, 1, "p.value"); ph <- stats::p.adjust(praw, "holm")
    rbind(data.frame(variable = VARS[[v]], comparison = sprintf("Welch ANOVA, %d groups", length(groups)),
                     statistic = unname(ow$statistic), df1 = unname(ow$parameter[1]),
                     df2 = unname(ow$parameter[2]), p = ow$p.value, p_holm = NA),
          data.frame(variable = VARS[[v]], comparison = vapply(pr, paste, "", collapse = " vs "),
                     statistic = vapply(tt, function(t) unname(t$statistic), 1),
                     df1 = vapply(tt, function(t) unname(t$parameter), 1), df2 = NA, p = praw, p_holm = ph))
  }))
}
w3 <- welch_tab(d[d$structural_group != "Peripheral", ], GROUPS[1:3])
utils::write.csv(w3, OUT("sdg_groups_welch.csv"), row.names = FALSE)

# ---- multifacial cores against the random interval of their own n ------------------
mf <- d[d$structural_group == "Multifacial", ]
out1 <- mf$SPI_verdict != "indistinguishable" | mf$ER_verdict != "indistinguishable" | mf$IR_verdict != "indistinguishable"
mfc <- data.frame(quantity = c(
  "multifacial cores", "at least one of SPI, ER, IR outside the random interval (above or below)",
  "all three inside", "SPI above and ER above", "ER above, SPI not above", "outside on SPI or IR only (not ER above)",
  "sandstone cores", "sandstone cores with at least one outside", "chert cores", "chert cores with at least one outside"),
  value = c(nrow(mf), sum(out1), sum(!out1),
            sum(mf$SPI_verdict == "above" & mf$ER_verdict == "above"),
            sum(mf$ER_verdict == "above" & mf$SPI_verdict != "above"),
            sum(out1 & mf$ER_verdict != "above"),
            sum(mf$raw_material == "sandstone"), sum(out1 & mf$raw_material == "sandstone"),
            sum(mf$raw_material == "chert"), sum(out1 & mf$raw_material == "chert")))
utils::write.csv(mfc, OUT("sdg_groups_multifacial.csv"), row.names = FALSE)

# ---- the 13 peripheral cores classified as centripetal against EXP Discoid and EXP Levallois
cp <- utils::read.csv(here::here("results", "angle_summary", "cpi_pra_descriptive.csv"), stringsAsFactors = FALSE)
pe_ids <- d$ID[d$structural_group == "Peripheral" & d$original_type != "Core_on_flake"]
sdg_pe <- cp[cp$assemblage == "SDG", ]
stopifnot(length(pe_ids) == 13L, setequal(sdg_pe$ID, pe_ids))
MEAS <- c(share_cpi_gt135 = "share of scars with CPI > 135", CPI_median = "CPI median (deg)",
          PRA_median = "PRA median (deg)", PRA_IQR = "PRA interquartile range (deg)",
          CPI_mean = "CPI mean (deg)", CPI_GMD = "CPI Gini mean difference (deg)",
          PRA_mean = "PRA mean (deg)", PRA_GMD = "PRA Gini mean difference (deg)")
res <- do.call(rbind, lapply(c("Discoid", "Levallois"), function(cl) {
  ex <- cp[cp$assemblage == "EXP" & cp$class == cl, ]
  do.call(rbind, lapply(names(MEAS), function(m) {
    a <- sdg_pe[[m]]; b <- ex[[m]]; stopifnot(!anyNA(a), !anyNA(b))
    tt <- stats::t.test(a, b)
    data.frame(measure = MEAS[[m]], control = paste("EXP", cl), n_sdg = length(a), n_exp = length(b),
               mean_sdg = mean(a), sd_sdg = stats::sd(a), mean_exp = mean(b), sd_exp = stats::sd(b),
               median_sdg = stats::median(a), median_exp = stats::median(b),
               t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
  }))
}))
utils::write.csv(res, OUT("sdg_peripheral_vs_exp.csv"), row.names = FALSE)
