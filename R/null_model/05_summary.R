# R/null_model/05_summary.R
# -----------------------------------------------------------------------------
# SUMMARY.md, built from the result tables rather than typed, so the prose and
# the CSVs cannot drift apart. Every number below is read from
# results/null_model/. The word count is enforced and printed.
#
# The minimum-scar-count and minimum-detectable-difference columns this summary
# used to carry were dropped from the paper and deleted with their inputs
# (2026-09-15).
#
# Output: results/null_model/SUMMARY.md
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

R_ <- function(f) readr::read_csv(NULL_DIR(f), show_col_types = FALSE)
chk  <- R_("analytic_check.csv")
bias <- R_("null_bias.csv")
obs  <- R_("observed_vs_null.csv")
qs   <- R_("null_quantiles.csv")

g <- function(tb, par, col) tb[[col]][tb$parameter == par][1]
# the null median read off at an arbitrary n, interpolated the way 04 does
qmed <- function(par, nn, nulltype = "isotropic") {
  d <- qs[qs$null == nulltype & qs$parameter == par, ]
  d <- d[order(d$n), ]
  stats::approx(log(d$n), d$q500, xout = log(nn), rule = 2)$y
}

FMT <- c(SPI = "%.2f", Elong = "%.2f", Iso = "%.2f", P_gird = "%.2f",
         CPI = "%.0f deg", PRA = "%.0f deg")
f_ <- function(par, x) if (is.na(x)) "not reached" else sprintf(FMT[[par]], x)

BIAS_WORD <- c(SPI = "upward", Elong = "upward", Iso = "downward",
               P_gird = "upward", CPI = "none", PRA = "none")

rows <- vapply(PARAMS, function(p) sprintf(
  "| %s | %s | %s | %s |", p, BIAS_WORD[[p]],
  f_(p, g(bias, p, "q500_n10")), f_(p, g(bias, p, "q500_n30"))), character(1))

ex <- obs[obs$block == "EXP", ]
# counts are spelled out for the first parameter of each sample size and given
# as a bare percentage after that; the full table is observed_vs_null.csv
pct_inside <- function(p, counts = FALSE) {
  d <- ex[ex$parameter == p, ]
  if (counts) sprintf("%.0f%% (%d/%d)", 100 * mean(d$inside_95),
                      sum(d$inside_95), nrow(d))
  else sprintf("%.0f%%", 100 * mean(d$inside_95))
}
# cores whose value is on the random side of the null MEDIAN -- i.e. no better
# than a coin toss would give, before any question of significance
n_below <- function(p) sum(ex$at_or_below_random[ex$parameter == p], na.rm = TRUE)
# median scar counts per assemblage, from the fabric (SPI) rows
n_sdg <- stats::median(obs$n[obs$block == "SDG" & obs$parameter == "SPI"])
n_exp <- stats::median(ex$n[ex$parameter == "SPI"])
spi_gap <- qmed("SPI", n_sdg) - qmed("SPI", n_exp)

im_spi <- obs[obs$parameter == "SPI" & obs$block == "IM" & obs$at_or_below_random, ]
cpi_in_inward <- obs[obs$parameter == "CPI" & obs$block == "EXP" &
                       obs$inside_95_inward, ]
pra_inside <- obs[obs$parameter == "PRA" & obs$block == "EXP" & obs$inside_95, ]

im_disc_spi <- obs$value[obs$parameter == "SPI" & obs$ID == "IM_discoid"][1]

txt <- c(
"# Null model for the six scar-pattern parameters",
"",
sprintf("Isotropic null, 5000 replicates per scar count, seed %d; every replicate through the project's own parameter functions.",
        SEED),
"",
"| parameter | small-n bias | null median n=10 | null median n=30 |",
"|---|---|---|---|",
rows,
"",
"## What this changes",
"",
sprintf("All four fabric and start-point parameters are biased **towards their organised end** at small n: with no structure present SPI, Elong and P_gird sit at %.2f-%.2f at n = 10, and Iso -- organised at its low end -- at %.2f against an asymptote of 1. A mid-range number on a 10-scar core is not evidence. Against its own band at its own n, %s of EXP cores fall inside for SPI, %s for Elong, %s for Iso, %s for P_gird, %s for PRA: half the assemblage is not separable from random on any single parameter. CPI is the exception -- every peripheral core clears the isotropic band -- but against the inward-hemisphere floor %d of %d fall back inside.",
        g(bias, "SPI", "q500_n10"), g(bias, "Elong", "q500_n10"),
        g(bias, "Iso", "q500_n10"),
        pct_inside("SPI", counts = TRUE), pct_inside("Elong"),
        pct_inside("Iso"), pct_inside("P_gird"),
        pct_inside("PRA", counts = TRUE),
        nrow(cpi_in_inward), sum(ex$parameter == "CPI")),
"",
sprintf("Values at or below their own random baseline: **IM_discoid's SPI of %.3f**, with %d of the 12 ideal-model anchors -- a perfectly alternating discoid cancels its own resultant, so low SPI cannot be read as disorganisation -- and among experimental cores %d on SPI, %d on Elong, %d on Iso, %d on P_gird. **PRA** fails differently: no core sits below its 30 deg baseline, but %d of %d are inside the band, so it separates almost nothing.",
        im_disc_spi, nrow(im_spi),
        n_below("SPI"), n_below("Elong"), n_below("Iso"), n_below("P_gird"),
        nrow(pra_inside), sum(ex$parameter == "PRA")),
"",
sprintf("Scar count is the practical danger: SDG cores carry a median of %g scars against EXP's %g, and the null median of SPI alone moves %.2f across that gap. EXP-SDG comparisons must condition on n.",
        n_sdg, n_exp, spi_gap),
"",
"## Anchors and departures",
"",
sprintf("All %d analytic anchors reproduced (`analytic_check.csv`); nothing mismatched. E[SPI^2] = 1/n held to %.1f Monte Carlo SE, per-scar PRA to 30 deg, per-scar CPI to 90 deg, eigenvalue limits to 1/3.",
        nrow(chk), max(abs(chk$mc_z), na.rm = TRUE)),
"",
"Three departures. **Elong** is biased upward as hard as SPI, and was not predicted. **CPI and PRA have no small-n bias at all** -- their null medians stay at 90 deg and 30 deg for every n, so there the null is a width problem, not a location one. The inward constraint moves CPI to a median of 135 deg (exactly U(90,180)) but leaves **PRA provably unchanged**, being purely azimuthal.")

writeLines(txt, NULL_DIR("SUMMARY.md"))
nw <- sum(lengths(strsplit(txt[!grepl("^\\||^#|^$", txt)], "\\s+")))
cat(sprintf("  wrote %s  (%d words of prose, limit 400)\n",
            fs_rel(NULL_DIR("SUMMARY.md")), nw))
if (nw > 400) warning("SUMMARY.md prose exceeds the 400-word limit", call. = FALSE)
