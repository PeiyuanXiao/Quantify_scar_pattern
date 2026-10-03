# R/null_model/37_bispec_only_cores.R
# -----------------------------------------------------------------------------
# The EXP cores the bispectrum detects but SPI, ER and IR do not (class
# "bispectrum only" in stage 33), read parameter by parameter.
#
# For each core: SPI, ER and IR with the three-way verdict against the
# random interval of its own n (stage 14 verdicts.csv -- "above", "below" or
# "indistinguishable", so an ER BELOW or an IR ABOVE its interval shows as
# such). The peripheral cores also carry the angle readings of
# R/debitage_params/cpi_pra_describe.R.
#
# Input : results/verdicts/{bispectrum_verdicts,verdicts}.csv (33, 14)
#         results/params/cpi_pra_descriptive.csv
# Output: results/verdicts/bispectrum_only_cores.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

vd <- readr::read_csv(here::here("results", "verdicts", "bispectrum_verdicts.csv"),
                      show_col_types = FALSE)
ids <- sort(vd$ID[vd$class == "bispectrum only"])

ver <- readr::read_csv(here::here("results", "verdicts", "verdicts.csv"),
                       show_col_types = FALSE) %>%
  filter(specimen %in% ids, parameter %in% NULL_PARAMS)
cp <- readr::read_csv(here::here("results", "params", "cpi_pra_descriptive.csv"),
                      show_col_types = FALSE)

tab <- ver %>%
  select(ID = specimen, type, n, parameter, value, band_lower95, band_upper95, verdict) %>%
  pivot_wider(names_from = parameter,
              values_from = c(value, band_lower95, band_upper95, verdict),
              names_glue = "{parameter}_{.value}") %>%
  left_join(cp %>% select(ID, CPI_median, n_cpi_gt135, n_cpi, share_cpi_gt135,
                          PRA_median, PRA_IQR), by = "ID") %>%
  arrange(ID)
tab <- tab[, c("ID", "type", "n",
               unlist(lapply(NULL_PARAMS, function(p)
                 paste0(p, c("_value", "_band_lower95", "_band_upper95", "_verdict")))),
               "CPI_median", "n_cpi_gt135", "n_cpi", "share_cpi_gt135",
               "PRA_median", "PRA_IQR")]
readr::write_csv(tab, here::here("results", "verdicts", "bispectrum_only_cores.csv"))

cat("=== 37: the bispectrum-only cores ===\n")
print(as.data.frame(tab %>% transmute(
  ID = sub("_.*$", "", ID), type, n,
  SPI = sprintf("%.3f %s", SPI_value, SPI_verdict),
  ER = sprintf("%.3f %s", ER_value, ER_verdict),
  IR = sprintf("%.3f %s", IR_value, IR_verdict),
  CPI = ifelse(is.na(CPI_median), "-", sprintf("%.1f, %d/%d > 135", CPI_median, n_cpi_gt135, n_cpi)),
  PRA = ifelse(is.na(PRA_median), "-", sprintf("%.1f (IQR %.1f)", PRA_median, PRA_IQR)))),
  row.names = FALSE)
cat(sprintf("  wrote %s\n", fs_rel(here::here("results", "verdicts", "bispectrum_only_cores.csv"))))
