# angle_summary.R -- CPI and PRA read descriptively, core by core: CPI median
# and the number and share of scars with CPI > 135 deg, PRA median and IQR;
# the mean and Gini mean difference (GMD) of each angle; then the pooled
# readings per EXP class and per Sandinggai type. Mean and GMD of the ideal
# models of the two peripheral classes, model by model.
#
# Samples: the 26 EXP peripheral cores and the 13 Sandinggai cores classified as
# centripetal with an outline (12 unifacial, 1 bifacial), types from SDG_core_metric.xlsx.
#
# Input : results/scar_angles/cpi_per_scar.csv, sdg_cpi_pra_per_scar.csv;
#         data/raw/SDG_core_metric.xlsx
# Output: results/angle_summary/cpi_pra_descriptive.csv (one row per core),
#         cpi_pra_descriptive_summary.csv (the pooled readings),
#         cpi_pra_ideal_models.csv (one row per peripheral ideal model)
# Seed  : none

source("analysis/scripts/setup.R")
OUT <- "angle_summary"

CPI_CUT <- 135
read_angles <- function(f) readr::read_csv(here::here("results", "scar_angles", f),
                                           show_col_types = FALSE)

exp_scar <- read_angles("cpi_per_scar.csv") %>% filter(block == "EXP") %>%
  transmute(assemblage = "EXP", ID, type = subtype, class = cls, CPI, PRA)
sdg_types <- sdg_sample()
sdg_scar <- filter_sdg(read_angles("sdg_cpi_pra_per_scar.csv") %>% select(ID, CPI, PRA)) %>%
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
            PRA_IQR = IQR(PRA),
            CPI_mean = mean(CPI, na.rm = TRUE), CPI_GMD = gini_md(CPI),
            PRA_mean = mean(PRA), PRA_GMD = gini_md(PRA), .groups = "drop") %>%
  arrange(assemblage, class, type, ID)
stopifnot(sum(core$assemblage == "EXP") == 26L, sum(core$assemblage == "SDG") == 13L,
          !anyNA(core$type))
save_result(core, "cpi_pra_descriptive.csv", OUT)

# ---- pooled readings -------------------------------------------------------------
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
save_result(summ, "cpi_pra_descriptive_summary.csv", OUT)

# ---- ideal models of the two peripheral classes ---------------------------------
im <- read_angles("cpi_per_scar.csv") %>% filter(block == "IM") %>%
  group_by(ID, class = cls, type = subtype) %>%
  summarise(n_scar = n(), n_cpi = sum(!is.na(CPI)),
            CPI_mean = mean(CPI, na.rm = TRUE), CPI_GMD = gini_md(CPI),
            PRA_mean = mean(PRA), PRA_GMD = gini_md(PRA),
            CPI_median = median(CPI, na.rm = TRUE), PRA_median = median(PRA),
            .groups = "drop") %>%
  arrange(class, type, ID)
stopifnot(nrow(im) > 0L, !anyNA(im[c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")]))
save_result(im, "cpi_pra_ideal_models.csv", OUT)
