# R/null_model/38_sdg_summary.R
# -----------------------------------------------------------------------------
# The Sandinggai sample, core by core and type by type.
#
# SAMPLE. The 49 cores of JAMT Table 1: Layers 3 and 4, Handaxe and Pick
# excluded (sdg_sample() in R/utils/filters.R gives the selection and its
# reasons). Core type and raw material come from SDG_core_metric.xlsx.
#
# PER CORE (sdg_cores.csv)
#   n                     scars entering SPI / ER / IR (fabric's n_used)
#   SPI, ER, IR       raw value and three-way verdict against the band at
#                         the core's own n (stage 14's verdicts.csv)
#   rarefied_*            rarefied indices, rarefied_indices() with its defaults
#                         (m = 3, at most 2000 combinations, its fixed seed)
#   CPI, PRA              descriptive readings for the cores with an outline
#                         (R/debitage_params/cpi_pra_describe.R)
#
# PER TYPE (sdg_by_type.csv), plus an "All" row: cores; median, minimum and
# maximum scar count; cores with fewer than 10 scars; for each of SPI, ER
# and IR the cores above, inside and below their band; cores inside on all
# three, and how many of those have fewer than 10 scars; and, for types with an
# outline, cores with more than half their scars at CPI > 135 deg.
#
# Input : results/verdicts/verdicts.csv (14)
#         results/params/cpi_pra_descriptive.csv
#         data/raw/Scar_orientation_data.xlsx, data/raw/SDG_core_metric.xlsx
# Output: results/verdicts/sdg_cores.csv
#         results/verdicts/sdg_by_type.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

t0 <- proc.time()[["elapsed"]]
VER <- function(f) here::here("results", "verdicts", f)
sdg <- sdg_sample()

ver <- readr::read_csv(VER("verdicts.csv"), show_col_types = FALSE) %>%
  filter(assemblage == "SDG")
stopifnot(setequal(unique(ver$specimen), sdg$ID))

wide <- ver %>%
  select(ID = specimen, n, parameter, value, verdict) %>%
  pivot_wider(names_from = parameter, values_from = c(value, verdict),
              names_glue = "{parameter}_{.value}")

# rarefied indices, from the scar table as delivered
raw <- read_scar_orientation()
rar <- do.call(rbind, lapply(sdg$ID, function(id)
  rarefied_indices(raw[raw$ID == id, , drop = FALSE])))
rar <- tibble::tibble(ID = sdg$ID, rarefied_SPI = rar$rarefied_SPI,
                      rarefied_ER = rar$rarefied_ER, rarefied_IR = rar$rarefied_IR,
                      n_comb = rar$n_comb, comb_enumerated = rar$enumerated,
                      n_scar_rarefied = rar$n_scar)

cp <- readr::read_csv(here::here("results", "params", "cpi_pra_descriptive.csv"),
                      show_col_types = FALSE) %>%
  filter(assemblage == "SDG") %>%
  select(ID, CPI_median, n_cpi, n_cpi_gt135, share_cpi_gt135, PRA_median, PRA_IQR)

cores <- sdg %>%
  select(ID, layer, core_type, raw_material) %>%
  left_join(wide, by = "ID") %>%
  left_join(rar, by = "ID") %>%
  left_join(cp, by = "ID") %>%
  mutate(core_type = factor(core_type, levels = SDG_TYPE_ORDER),
         all_three_inside = SPI_verdict == "indistinguishable" &
                            ER_verdict == "indistinguishable" &
                            IR_verdict == "indistinguishable") %>%
  arrange(core_type, layer, ID) %>%
  mutate(core_type = as.character(core_type))
stopifnot(all(cores$n == cores$n_scar_rarefied))
readr::write_csv(cores, VER("sdg_cores.csv"))

# ---- by type ---------------------------------------------------------------------------
count_v <- function(v, what) sum(v == what)
summ <- function(d) tibble::tibble(
  n_cores = nrow(d),
  scars_median = stats::median(d$n), scars_min = min(d$n), scars_max = max(d$n),
  n_lt10 = sum(d$n < 10),
  SPI_above = count_v(d$SPI_verdict, "above"),
  SPI_inside = count_v(d$SPI_verdict, "indistinguishable"),
  SPI_below = count_v(d$SPI_verdict, "below"),
  ER_above = count_v(d$ER_verdict, "above"),
  ER_inside = count_v(d$ER_verdict, "indistinguishable"),
  ER_below = count_v(d$ER_verdict, "below"),
  IR_above = count_v(d$IR_verdict, "above"),
  IR_inside = count_v(d$IR_verdict, "indistinguishable"),
  IR_below = count_v(d$IR_verdict, "below"),
  all_three_inside = sum(d$all_three_inside),
  all_three_inside_lt10 = sum(d$all_three_inside & d$n < 10),
  n_with_outline = sum(!is.na(d$CPI_median)),
  cpi_gt135_majority = sum(d$share_cpi_gt135 > 0.5, na.rm = TRUE))

by_type <- bind_rows(
  bind_rows(lapply(SDG_TYPE_ORDER, function(t)
    bind_cols(tibble::tibble(core_type = t), summ(cores[cores$core_type == t, ])))),
  bind_cols(tibble::tibble(core_type = "All"), summ(cores)))
readr::write_csv(by_type, VER("sdg_by_type.csv"))

cat("=== 38: the Sandinggai sample (JAMT Table 1) ===\n")
cat(sprintf("  %d cores (layer 3: %d, layer 4: %d); scars median %g, range %d-%d; %d with fewer than 10; %d with the minimum\n",
            nrow(cores), sum(cores$layer == 3), sum(cores$layer == 4),
            stats::median(cores$n), min(cores$n), max(cores$n),
            sum(cores$n < 10), sum(cores$n == min(cores$n))))
cat(sprintf("  inside on all three direction parameters: %d (of which %d with fewer than 10 scars)\n",
            sum(cores$all_three_inside), sum(cores$all_three_inside & cores$n < 10)))
cat(sprintf("  cores with an outline: %d; more than half their scars at CPI > 135: %d\n",
            sum(!is.na(cores$CPI_median)), sum(cores$share_cpi_gt135 > 0.5, na.rm = TRUE)))
cat("\n")
print(as.data.frame(by_type), row.names = FALSE)
cat(sprintf("\n  wrote %s\n  wrote %s\n  38 runtime: %.1f s\n", fs_rel(VER("sdg_cores.csv")),
            fs_rel(VER("sdg_by_type.csv")), proc.time()[["elapsed"]] - t0))
