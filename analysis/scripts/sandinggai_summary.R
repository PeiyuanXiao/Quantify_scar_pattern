# sandinggai_summary.R -- the 49 Sandinggai cores (Table 1 of Xiao et al. 2026;
# sdg_sample()), core by core and type by type. Per core: n, the raw SPI, ER,
# IR and their verdicts at the core's own n, the rarefied indices
# (rarefied_indices(), defaults), and the CPI / PRA readings of the cores with
# an outline. Per type
# and for all: cores, scar counts, cores above / inside / below the random
# interval, cores inside on all three, and cores with more than half their
# scars at CPI > 135 deg.
#
# Input : results/verdicts/verdicts.csv, results/angle_summary/cpi_pra_descriptive.csv,
#         data/raw/Scar_orientation_data.xlsx, data/raw/SDG_core_metric.xlsx
# Output: results/sandinggai_summary/sdg_cores.csv, sdg_by_type.csv
# Seed  : RAREFIED_SEED inside rarefied_indices() (the stream is restored)

source("analysis/scripts/setup.R")
OUT <- "sandinggai_summary"
sdg <- sdg_sample()

ver <- readr::read_csv(here::here("results", "verdicts", "verdicts.csv"), show_col_types = FALSE) %>%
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

cp <- readr::read_csv(here::here("results", "angle_summary", "cpi_pra_descriptive.csv"),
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
save_result(cores, "sdg_cores.csv", OUT)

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
save_result(by_type, "sdg_by_type.csv", OUT)
