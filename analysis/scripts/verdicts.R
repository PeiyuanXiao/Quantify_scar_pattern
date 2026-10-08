# verdicts.R -- a three-way verdict for SPI, ER and IR of every specimen (EXP,
# the 49 Sandinggai cores, the ideal models) against the 95% random interval of
# its own scar count, written beside the raw value: "above", "below" or
# "indistinguishable"; is_signal = past the bound on the organised side (SPI,
# ER above; IR below). bound is that one-sided bound.
#
# Input : results/fabric/fabric.csv, results/baseline/,
#         data/raw/SDG_core_metric.xlsx
# Output: results/verdicts/verdicts.csv (one row per specimen x parameter)
# Seed  : none

source("analysis/scripts/setup.R")

fabric <- filter_sdg(readr::read_csv(here::here("results", "fabric", "fabric.csv"),
                                     show_col_types = FALSE))
sdg    <- sdg_sample()

# core type: EXP merged typology; SDG recorded type; ideal models read off the name
im_pattern <- function(id, typology) {
  s <- tolower(paste(id, typology))
  dplyr::case_when(
    grepl("discoid", s)                    ~ "Discoid",
    grepl("levallois", s)                  ~ "Levallois",
    grepl("bipolar|bidirectional", s)      ~ "Bidirectional",
    grepl("unipolar|unidirectional", s)    ~ "Unidirectional",
    grepl("multi", s)                      ~ "Multiplatform",
    grepl("biface", s)                     ~ "Biface",
    TRUE                                   ~ as.character(typology))
}

type_of <- function(block, id, typology) {
  dplyr::case_when(
    block == "SDG" ~ sdg$core_type[match(id, sdg$ID)],
    block == "IM"  ~ im_pattern(id, typology),
    TRUE           ~ merge_levallois(typology))
}
raw_of <- function(id) sdg$raw_material[match(id, sdg$ID)]   # NA off SDG

grab <- function(tb, par) {
  d <- tb[!is.na(tb[[par]]) & !is.na(tb$n_used), ]
  tibble::tibble(specimen = d$ID, assemblage = d$block,
                 type = type_of(d$block, d$ID, d$Typology),
                 raw_material = raw_of(d$ID),
                 n = as.numeric(d$n_used), parameter = par, value = d[[par]])
}

long <- dplyr::bind_rows(
  grab(fabric, "SPI"), grab(fabric, "ER"), grab(fabric, "IR"))
long <- long[long$n >= 3, ]          # the baseline is undefined below 3 vectors

one <- function(par, value, n) {
  r <- scar_baseline(par, value, n)
  lo <- unname(r$band95[["lower05"]]); hi <- unname(r$band95[["upper95"]])
  verdict <- if (value > hi) "above" else if (value < lo) "below" else
    "indistinguishable"
  side <- r$signal_side
  bound <- switch(side, above = hi, below = lo,
                  either = if (value >= r$null_median) hi else lo)
  is_signal <- switch(side,
                      above  = verdict == "above",
                      below  = verdict == "below",
                      either = verdict != "indistinguishable")
  tibble::tibble(baseline = r$null_median, bound = bound,
                 band_lower95 = lo, band_upper95 = hi, pct = r$percentile,
                 verdict = verdict, signal_side = side, is_signal = is_signal,
                 baseline_lookup = r$source)
}

ver <- dplyr::bind_rows(Map(one, long$parameter, long$value, long$n))
out <- dplyr::bind_cols(long, ver)

TYPE_ORDER <- c(TYPOLOGY_ORDER, "Biface", SDG_TYPE_ORDER)
out <- out %>%
  mutate(assemblage = factor(assemblage, levels = c("EXP", "SDG", "IM")),
         parameter = factor(parameter, levels = NULL_PARAMS)) %>%
  arrange(assemblage, parameter, factor(type, levels = TYPE_ORDER), specimen) %>%
  mutate(assemblage = as.character(assemblage),
         parameter = as.character(parameter))

save_result(out, "verdicts.csv", "verdicts")
