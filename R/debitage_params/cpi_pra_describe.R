# R/debitage_params/cpi_pra_describe.R
# -----------------------------------------------------------------------------
# CPI and PRA read descriptively, core by core -- the form the framework uses
# since 2026-09-30. Each per-scar angle has a direct technological meaning, so
# the readings are reported as they are.
#
#   CPI   the median of the per-scar angles, and the number and share of scars
#         with CPI > 135 deg (among scars with a defined CPI)
#   PRA   the median and the interquartile range of the per-scar angles
#
# SAMPLE. The 26 EXP peripheral cores (Discoid and Levallois) and the 18 SDG
# cores that carry a peripheral outline: 13 centripetal (unifacial and
# bifacial) and 5 core-on-flake, typed from data/raw/SDG_core_metric.xlsx. The
# per-scar angles are the ones the parameter scripts already wrote -- cpi.R
# (EXP) and sdg_cpi_pra.R (SDG) -- so nothing is recomputed, and the median of
# each core is checked against the per-core table it came with.
#
# SUMMARY. Pooled over scars within a type: the share of scars with CPI < 135
# deg in the EXP Discoid and Levallois cores; the share with CPI > 135 deg over
# the five EXP Discoid cores; per EXP class, the range and median of the core
# medians of CPI, the median of the core medians of PRA and of the core IQRs of
# PRA; and, per SDG type, how many cores have more than half of their scars
# above 135 deg.
#
# THE IR CHECK. CPI and PRA both rest on the fitted outline; IR does not. If
# the scars of a core run round the rim towards the centre at plunges theta_i,
# the orientation tensor averaged over azimuth is diag(c/2, c/2, s) with
# c = mean(cos^2 theta_i) and s = mean(sin^2 theta_i) = 1 - c, so the IR it
# implies is min(2s/c, c/(2s)) -- highest (1) at tan^2 theta = 1/2, i.e. 35.3
# deg. That value is computed from each core's per-scar PRA and set against its
# observed IR (fabric.csv) over the 26 EXP peripheral cores (Spearman). A
# correlation says PRA tracks the real inclination of the scars rather than an
# artefact of the fitted plane.
#
# Input : results/params/{cpi,cpi_per_scar,sdg_cpi_pra,sdg_cpi_pra_per_scar,
#                         fabric}.csv
#         data/raw/SDG_core_metric.xlsx
# Output: results/params/cpi_pra_descriptive.csv          one row per core
#         results/params/cpi_pra_descriptive_summary.csv  the pooled readings
#         results/params/ir_pra_check.csv                the IR check, per core
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages(library(dplyr))

CPI_CUT <- 135
TOL     <- 1e-9
.rd <- function(f) readr::read_csv(here::here("results", "params", f), show_col_types = FALSE)

exp_scar <- .rd("cpi_per_scar.csv") %>% filter(block == "EXP") %>%
  transmute(assemblage = "EXP", ID, type = subtype, class = cls, CPI, PRA)
# SDG: the 49-core sample (JAMT Table 1; sdg_sample() in R/utils/filters.R),
# with core type and raw material from SDG_core_metric.xlsx
sdg_types <- sdg_sample()
sdg_scar <- filter_sdg(.rd("sdg_cpi_pra_per_scar.csv") %>% select(ID, CPI, PRA)) %>%
  mutate(assemblage = "SDG",
         type = sdg_types$core_type[match(ID, sdg_types$ID)],
         class = type,
         raw_material = sdg_types$raw_material[match(ID, sdg_types$ID)])
scar <- bind_rows(exp_scar, sdg_scar)

core <- scar %>%
  group_by(assemblage, ID, class, type, raw_material) %>%
  summarise(n_scar = n(),
            n_cpi = sum(!is.na(CPI)),
            CPI_median = median(CPI, na.rm = TRUE),
            n_cpi_gt135 = sum(CPI > CPI_CUT, na.rm = TRUE),
            share_cpi_gt135 = n_cpi_gt135 / n_cpi,
            PRA_median = median(PRA),
            PRA_IQR = IQR(PRA), .groups = "drop") %>%
  arrange(assemblage, class, type, ID)

# the medians must be the ones the per-core tables carry
ref <- bind_rows(.rd("cpi.csv") %>% filter(block == "EXP") %>% select(ID, CPI),
                 .rd("sdg_cpi_pra.csv") %>% select(ID, CPI))
d <- abs(core$CPI_median - ref$CPI[match(core$ID, ref$ID)])
stopifnot(!anyNA(d), max(d) <= TOL, sum(core$assemblage == "EXP") == 26L,
          sum(core$assemblage == "SDG") == 18L, !anyNA(core$type))

save_result(core, "cpi_pra_descriptive.csv", "params")

# ---- summaries ----------------------------------------------------------------------
share_below <- scar %>% filter(assemblage == "EXP", !is.na(CPI)) %>%
  group_by(class) %>%
  summarise(n_scar = n(), n_lt135 = sum(CPI < CPI_CUT), .groups = "drop") %>%
  transmute(quantity = paste0("EXP ", class, ": share of scars with CPI < 135"),
            group = class, count = n_lt135, of = n_scar, value = n_lt135 / n_scar)
disc_above <- scar %>% filter(assemblage == "EXP", class == "Discoid", !is.na(CPI)) %>%
  summarise(count = sum(CPI > CPI_CUT), of = n()) %>%
  transmute(quantity = "EXP Discoid (5 cores pooled): share of scars with CPI > 135",
            group = "Discoid", count, of, value = count / of)
sdg_major <- core %>% filter(assemblage == "SDG") %>%
  group_by(type) %>%
  summarise(count = sum(share_cpi_gt135 > 0.5), of = n(), .groups = "drop") %>%
  transmute(quantity = paste0("SDG ", type, ": cores with more than half their scars at CPI > 135"),
            group = type, count, of, value = count / of)
exp_core <- core %>% filter(assemblage == "EXP")
by_class <- bind_rows(lapply(c("Discoid", "Levallois", "All"), function(k) {
  d <- if (k == "All") exp_core else exp_core[exp_core$class == k, ]
  tibble::tibble(
    quantity = paste0("EXP ", k, ": ", c("lowest core median of CPI",
                                         "highest core median of CPI",
                                         "median of the core medians of CPI",
                                         "median of the core medians of PRA",
                                         "median of the core IQRs of PRA")),
    group = k, count = NA_integer_, of = nrow(d),
    value = c(min(d$CPI_median), max(d$CPI_median), median(d$CPI_median),
              median(d$PRA_median), median(d$PRA_IQR)))
}))
summ <- bind_rows(share_below, disc_above, by_class, sdg_major)
save_result(summ, "cpi_pra_descriptive_summary.csv", "params")

# ---- the IR check -------------------------------------------------------------------
fab <- .rd("fabric.csv")
ir_chk <- exp_scar %>%
  group_by(ID, class) %>%
  summarise(c2 = mean(cos(PRA * pi / 180)^2), s2 = mean(sin(PRA * pi / 180)^2),
            .groups = "drop") %>%
  mutate(IR_from_PRA = pmin(2 * s2 / c2, c2 / (2 * s2)),
         IR = fab$IR[match(ID, fab$ID)])
stopifnot(nrow(ir_chk) == 26L, !anyNA(ir_chk$IR))
ct <- suppressWarnings(stats::cor.test(ir_chk$IR, ir_chk$IR_from_PRA,
                                       method = "spearman", exact = TRUE))
ir_chk$spearman_rho <- unname(ct$estimate)
ir_chk$spearman_p   <- ct$p.value
save_result(ir_chk, "ir_pra_check.csv", "params")
cat(sprintf("\n  IR against the IR implied by PRA, 26 EXP peripheral cores: Spearman rho = %.3f, p = %.4f\n",
            ct$estimate, ct$p.value))

cat("=== CPI and PRA, descriptive ===\n")
print(as.data.frame(core %>% mutate(across(c(CPI_median, share_cpi_gt135, PRA_median, PRA_IQR),
                                          ~ round(.x, 3)))), row.names = FALSE)
cat("\n")
print(as.data.frame(summ), row.names = FALSE, digits = 4)
