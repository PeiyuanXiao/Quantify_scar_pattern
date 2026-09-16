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
# edge for SPI, Elong, P_gird and CPI, the lower edge for Iso. PRA has no
# organised end and is judged two-sided, so its `bound` is the edge on the side
# the value actually lies. Both edges are always in band_lower95 / band_upper95.
#
# n is each parameter's OWN n_used: SPI, Elong and Iso from fabric.csv, P_gird
# from p_gird.csv, CPI and PRA from cpi.csv / pra.csv. They differ on some
# specimens and the baseline has to be read at the n that produced the value.
#
# Output: results/verdicts/verdicts.csv              long, the deliverable
#         results/verdicts/params_with_verdicts.csv  wide, raw + added columns
#         results/verdicts/verdict_crosstab.csv      parameter x type
#         results/verdicts/verdict_cleanliness.csv   how mixed the cells are
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(spharmlithic)
})

t0 <- proc.time()[["elapsed"]]

VER_DIR <- function(...) {
  p <- here::here("results", "verdicts", ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

.rdp <- function(f) readr::read_csv(here::here("results", "params", f),
                                    show_col_types = FALSE)
fabric <- .rdp("fabric.csv"); pgird <- .rdp("p_gird.csv")
cpi    <- .rdp("cpi.csv");    pra   <- .rdp("pra.csv")

# ---- core type ---------------------------------------------------------------
# EXP: the merged typology the main analysis uses. SDG: no label exists anywhere
# in the project, so it is named as such rather than guessed. Ideal models: the
# reduction pattern read off the model name, so they can sit beside the EXP
# column of the same pattern.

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
    block == "SDG" ~ "SDG (no type label)",
    block == "IM"  ~ im_pattern(id, typology),
    TRUE           ~ merge_levallois(typology))
}

grab <- function(tb, par) {
  d <- tb[!is.na(tb[[par]]) & !is.na(tb$n_used), ]
  tibble::tibble(specimen = d$ID, assemblage = d$block,
                 type = type_of(d$block, d$ID, d$Typology),
                 n = as.numeric(d$n_used), parameter = par, value = d[[par]])
}

long <- dplyr::bind_rows(
  grab(fabric, "SPI"), grab(fabric, "Elong"), grab(fabric, "Iso"),
  grab(pgird, "P_gird"), grab(cpi, "CPI"), grab(pra, "PRA"))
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
                 pkg_verdict = r$verdict, baseline_lookup = r$source)
}

ver <- dplyr::bind_rows(Map(one, long$parameter, long$value, long$n))
out <- dplyr::bind_cols(long, ver)

# the three-way verdict and the package's two-way one must agree on every row
agree <- out$is_signal == (out$pkg_verdict == "non-random")
if (!all(agree)) {
  stop("three-way verdict disagrees with scar_baseline() on ", sum(!agree),
       " rows, e.g. ", paste(head(paste(out$specimen, out$parameter)[!agree], 3),
                             collapse = "; "), call. = FALSE)
}
out$pkg_verdict <- NULL

TYPE_ORDER <- c(TYPOLOGY_ORDER, "Biface", "SDG (no type label)")
out <- out %>%
  mutate(assemblage = factor(assemblage, levels = c("EXP", "SDG", "IM")),
         parameter = factor(parameter, levels = PARAMS)) %>%
  arrange(assemblage, parameter, factor(type, levels = TYPE_ORDER), specimen) %>%
  mutate(assemblage = as.character(assemblage),
         parameter = as.character(parameter))

readr::write_csv(out, VER_DIR("verdicts.csv"))

# ---- wide: raw values first, the added set after -----------------------------

raw_wide <- fabric %>%
  transmute(specimen = ID, assemblage = block,
            type = type_of(block, ID, Typology),
            n_fabric = n_used, SPI, Elong, Iso) %>%
  left_join(pgird %>% transmute(specimen = ID, n_pgird = n_used, P_gird),
            by = "specimen") %>%
  left_join(cpi %>% transmute(specimen = ID, n_ring = n_used, CPI),
            by = "specimen") %>%
  left_join(pra %>% transmute(specimen = ID, PRA), by = "specimen")

added <- out %>%
  select(specimen, parameter, baseline, bound, pct, verdict) %>%
  pivot_wider(names_from = parameter,
              values_from = c(baseline, bound, pct, verdict),
              names_glue = "{parameter}_{.value}")
added <- added[, c("specimen", unlist(lapply(PARAMS, function(p)
  intersect(paste0(p, c("_baseline", "_bound", "_pct", "_verdict")),
            names(added)))))]

wide <- dplyr::left_join(raw_wide, added, by = "specimen")
# the guarantee the brief asks for, checked rather than asserted
for (p in PARAMS) {
  src <- out[out$parameter == p, c("specimen", "value")]
  m <- match(src$specimen, wide$specimen)
  stopifnot(isTRUE(all.equal(wide[[p]][m], src$value)))
}
readr::write_csv(wide, VER_DIR("params_with_verdicts.csv"))

# ---- cross-tabulation --------------------------------------------------------

ct <- out %>%
  group_by(assemblage, parameter, type) %>%
  summarise(n_spec = dplyr::n(), median_n = stats::median(n),
            n_above = sum(verdict == "above"),
            n_indist = sum(verdict == "indistinguishable"),
            n_below = sum(verdict == "below"),
            n_signal = sum(is_signal), .groups = "drop") %>%
  mutate(p_above = n_above / n_spec, p_indist = n_indist / n_spec,
         p_below = n_below / n_spec, p_signal = n_signal / n_spec,
         purity = pmax(p_above, p_indist, p_below)) %>%
  arrange(factor(assemblage, levels = c("EXP", "SDG", "IM")),
          factor(parameter, levels = PARAMS),
          factor(type, levels = TYPE_ORDER))
readr::write_csv(ct, VER_DIR("verdict_crosstab.csv"))

# ---- how clean is the pattern? -----------------------------------------------
# A cell is MIXED when its signal share sits between 0.2 and 0.8 -- i.e. no
# verdict holds for four specimens in five. Cells with fewer than three
# specimens are not scored at all: one or two cores cannot be clean or mixed.

MIN_CELL <- 3L
clean <- ct %>%
  filter(n_spec >= MIN_CELL, assemblage != "IM") %>%
  mutate(state = dplyr::case_when(p_signal >= 0.8 ~ "clean: signal",
                                  p_signal <= 0.2 ~ "clean: no signal",
                                  TRUE            ~ "mixed")) %>%
  group_by(assemblage) %>%
  summarise(cells_scored = dplyr::n(),
            clean_signal = sum(state == "clean: signal"),
            clean_no_signal = sum(state == "clean: no signal"),
            mixed = sum(state == "mixed"),
            share_mixed = mixed / cells_scored,
            mixed_cells = paste(paste(parameter, type, sep = " x ")[state == "mixed"],
                                collapse = "; "),
            .groups = "drop")
readr::write_csv(clean, VER_DIR("verdict_cleanliness.csv"))

cat(sprintf("  14 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
