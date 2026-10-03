# R/null_model/14_verdicts.R
# -----------------------------------------------------------------------------
# TASK 1 -- a baseline verdict for every specimen x parameter, in EXP, SDG and
# the ideal models, written BESIDE the raw values and never instead of them.
#
# Raw values are what the published literature reports and what any other study
# can be compared with, so they are carried through untouched. The verdict
# columns carry the interpretation. Both travel together in every file here.
#
# THE VERDICT IS THREE-WAY, and deliberately so:
#   "above"             value past the upper edge of the 95% null band
#   "below"             value past the lower edge
#   "indistinguishable" inside the band
# It records WHICH WAY a value departs, not whether the departure is the
# parameter's signal side. That distinction matters for exactly the cases this
# study cares about: an ideal discoid's SPI sits BELOW its baseline, because
# alternating removals cancel the resultant. A two-way "signal / not" would
# file that under "not", beside genuinely random cores. `is_signal` is kept as
# a separate column for the signal-side reading, and it is checked row by row
# against scar_baseline()'s own verdict so the two cannot disagree.
#
# `bound` is the relevant ONE-SIDED bound, as the brief specifies: the upper
# edge for SPI and ER, the lower edge for IR. Both edges are always in
# band_lower95 / band_upper95.
#
# n is each parameter's own n_used, from fabric.csv.
#
# CPI AND PRA GET NO VERDICT: they are read descriptively
# (R/debitage_params/cpi_pra_describe.R).
#
# Output: results/verdicts/verdicts.csv              long, one row per
#                                                    specimen x parameter
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

t0 <- proc.time()[["elapsed"]]

VER_DIR <- function(...) {
  p <- here::here("results", "verdicts", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

.rdp <- function(f) readr::read_csv(here::here("results", "params", f),
                                    show_col_types = FALSE)
# THE SANDINGGAI SAMPLE is filtered here, before any verdict: the 49 cores of
# JAMT Table 1 (Layers 3 and 4; Handaxe, Pick and Layer 2 excluded). The
# selection and its reasons are at sdg_sample() in R/utils/filters.R.
fabric <- filter_sdg(.rdp("fabric.csv"))
sdg    <- sdg_sample()

# ---- core type ---------------------------------------------------------------
# EXP: the merged typology the main analysis uses. SDG: the recorded core type
# of SDG_core_metric.xlsx (Core_type_Li_merged), with its raw material beside
# it. Ideal models: the reduction pattern read off the model name, so they can
# sit beside the EXP column of the same pattern.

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

# ---- verdicts ----------------------------------------------------------------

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
                 lookup_verdict = r$verdict, baseline_lookup = r$source)
}

ver <- dplyr::bind_rows(Map(one, long$parameter, long$value, long$n))
out <- dplyr::bind_cols(long, ver)

# the three-way verdict and scar_baseline()'s two-way one must agree on every row
agree <- out$is_signal == (out$lookup_verdict == "non-random")
if (!all(agree)) {
  stop("three-way verdict disagrees with scar_baseline() on ", sum(!agree),
       " rows, e.g. ", paste(head(paste(out$specimen, out$parameter)[!agree], 3),
                             collapse = "; "), call. = FALSE)
}
out$lookup_verdict <- NULL

TYPE_ORDER <- c(TYPOLOGY_ORDER, "Biface", SDG_TYPE_ORDER)
out <- out %>%
  mutate(assemblage = factor(assemblage, levels = c("EXP", "SDG", "IM")),
         parameter = factor(parameter, levels = NULL_PARAMS)) %>%
  arrange(assemblage, parameter, factor(type, levels = TYPE_ORDER), specimen) %>%
  mutate(assemblage = as.character(assemblage),
         parameter = as.character(parameter))

readr::write_csv(out, VER_DIR("verdicts.csv"))

cat(sprintf("  14 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
