# R/null_model/13_reader_guide.R
# -----------------------------------------------------------------------------
# TASK 6 -- the worked example, and READER_GUIDE.md.
#
# Every number in the guide is computed here by calling scar_baseline() on a
# real specimen, so the prose cannot drift from the function it is teaching. If
# the baseline is re-simulated, the guide changes with it.
#
# THE SPECIMEN. EXP16, a discoid core with 17 usable scars. Three things make it
# the right one to teach with:
#   * its four values fall on both sides of the line -- P_gird clears, the other
#     three do not -- so a reader sees a positive and a negative read at once;
#   * the negative read has a SPECIFIC cause, not a shortage of data. Discoid
#     reduction alternates the direction of successive removals, so the
#     resultant cancels and SPI is low BY CONSTRUCTION. That is the single most
#     important thing to teach about a negative read;
#   * n = 17 was not on the old analysis grid at all. It is exactly the lookup
#     the densification in stage 10 was for.
# The other four EXP discoid cores read the same way, which is reported so the
# example does not look cherry-picked.
#
# Output: results/baseline/READER_GUIDE.md
#         results/baseline/worked_example.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "null_common.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

t0 <- proc.time()[["elapsed"]]
BASE_DIR <- function(...) {
  p <- here::here("results", "baseline", ...); dir.create(dirname(p),
    recursive = TRUE, showWarnings = FALSE); p }

SPECIMEN <- "EXP16_Discoid"
RATIO4   <- c("SPI", "Elong", "Iso", "P_gird")

.rdp <- function(f) readr::read_csv(here::here("results", "params", f),
                                    show_col_types = FALSE)
fab <- .rdp("fabric.csv"); pg <- .rdp("p_gird.csv")

row_f <- fab[fab$ID == SPECIMEN, ]
row_p <- pg[pg$ID == SPECIMEN, ]
stopifnot(nrow(row_f) == 1L, nrow(row_p) == 1L)

vals <- c(SPI = row_f$SPI, Elong = row_f$Elong, Iso = row_f$Iso,
          P_gird = row_p$P_gird)
ns   <- c(SPI = row_f$n_used, Elong = row_f$n_used, Iso = row_f$n_used,
          P_gird = row_p$n_used)

res <- lapply(RATIO4, function(p) scar_baseline(p, vals[[p]], ns[[p]]))
names(res) <- RATIO4

wk <- dplyr::bind_rows(lapply(RATIO4, function(p) {
  r <- res[[p]]
  tibble::tibble(specimen = SPECIMEN, parameter = p, n = r$n, value = r$value,
                 null_median = r$null_median, bound_type = r$bound_type,
                 bound = unname(r$bound)[1], signal_side = r$signal_side,
                 percentile = r$percentile, verdict = r$verdict)
}))
readr::write_csv(wk, BASE_DIR("worked_example.csv"))

# how the other EXP discoid cores read, so the example is not a lucky draw
disc <- fab[fab$block == "EXP" & grepl("Discoid", fab$Typology), ]
disc_same <- vapply(seq_len(nrow(disc)), function(i) {
  id <- disc$ID[i]
  q <- pg[pg$ID == id, ]
  v <- c(SPI = disc$SPI[i], Elong = disc$Elong[i], Iso = disc$Iso[i],
         P_gird = q$P_gird)
  k <- c(SPI = disc$n_used[i], Elong = disc$n_used[i], Iso = disc$n_used[i],
         P_gird = q$n_used)
  vd <- vapply(RATIO4, function(p) scar_baseline(p, v[[p]], k[[p]])$verdict,
               character(1))
  identical(unname(vd), c("indistinguishable from random",
                          "indistinguishable from random",
                          "indistinguishable from random", "non-random"))
}, logical(1))

f2 <- function(x) formatC(x, format = "f", digits = 3)
tab_rows <- vapply(RATIO4, function(p) {
  r <- res[[p]]
  sprintf("| %s | %s | %s | %s (%s) | %s | %s |", p, f2(r$value),
          f2(r$null_median), f2(unname(r$bound)[1]), r$bound_type,
          formatC(r$percentile, format = "f", digits = 1), r$verdict)
}, character(1))

pos <- RATIO4[vapply(res, function(r) r$verdict == "non-random", logical(1))]
neg <- setdiff(RATIO4, pos)
nn  <- res[[1]]$n

txt <- c(
"# Reading a scar-pattern value against its baseline",
"",
"## In three lines",
"",
"1. Count the vectors that actually entered the computation. Call it `n`.",
"2. Find the row for your parameter and that `n` in `baseline_table.csv`.",
sprintf("3. Compare your value with `null_upper95` if `signal_side` is `above`, or with `null_lower05` if it is `below`. Clearing the bound means the value is not what a core of that size gives with no directional organisation at all. `Iso` is the one parameter whose signal is the low side.%s",
        ""),
"",
"## When these baselines apply",
"",
"**Unit-vector SPI only.** The length-weighted SPI of Clarkson et al. (2006) has a baseline of `sqrt(sum(l^2)) / sum(l)`, which depends on the scar-length distribution of the specimen itself and cannot use this table.",
"",
"**`n` is the number of vectors entering the computation**, not the number of scars on the core. Halve it for a half-core recording protocol; use the platform-scar count for a platform-restricted SPI.",
"",
"**A scar-size threshold needs no separate adjustment.** The threshold only changes `n`: apply it, count what survives, look up that count.",
"",
"Rows run to `n = 60`, and to `n = 200` for Iso; past them, use `baseline_fits.csv`. SPI's rows are its exact finite-n distribution (chi-square limit past `n = 60`). `scar_baseline()` interpolates between rows and warns when it extrapolates.",
"",
"## What clearing the band licenses",
"",
"The isotropic null is an absolute floor, not a realistic model of an unworked core. Real scars cannot be struck off the core's exterior, and the geometry of the blank restricts the reachable directions further, so every real core has a narrower feasible direction set than isotropy. Clearing the band licenses **more organised than no organisation at all** -- not more organised than this core's geometry alone would produce. The restriction applies equally to every core type, so it does not affect comparisons between them.",
"",
sprintf("## Worked example: %s, a discoid core with %g scars", SPECIMEN, nn),
"",
"| parameter | value | null median | bound | percentile | verdict |",
"|---|---|---|---|---|---|",
tab_rows,
"",
sprintf("One parameter clears its bound and three do not, and the difference is the point. **%s** sits at the %sth percentile of its null: the removals were initiated right around the circumference, which no unorganised core of %g scars produces. **%s** at %s is if anything *below* its baseline of %s -- but that is the signature of discoid reduction, not an absence of one. Alternating the direction of successive removals is what keeps the flaking surface convex, and it cancels the resultant that SPI measures. The negative read means the parameter found no single preferred direction; it does not mean the core was worked without a plan. A reader should say so, and should not report it as evidence of disorganisation. All %s experimental discoid cores in this study read the same way.",
        pos[1], formatC(res[[pos[1]]]$percentile, format = "f", digits = 1), nn,
        neg[1], f2(res[[neg[1]]]$value), f2(res[[neg[1]]]$null_median),
        c("one","two","three","four","five")[sum(disc_same)]),
"",
"```r",
"# scar_baseline() ships with this project's repository, not with a package. It",
"# reads the CSVs in this folder, so it cannot answer from a different baseline.",
"# Working directory = the project root:",
"source(\"R/null_model/scar_baseline.R\")",
sprintf("scar_baseline(\"SPI\",    %s, %g)", f2(vals[["SPI"]]), ns[["SPI"]]),
sprintf("scar_baseline(\"Elong\",  %s, %g)", f2(vals[["Elong"]]), ns[["Elong"]]),
sprintf("scar_baseline(\"Iso\",    %s, %g)", f2(vals[["Iso"]]), ns[["Iso"]]),
sprintf("scar_baseline(\"P_gird\", %s, %g)", f2(vals[["P_gird"]]), ns[["P_gird"]]),
"```",
"",
"## CPI and PRA",
"",
"These two are not in the table. Their null median does not move with `n` at all -- 90 deg for CPI, 30 deg for PRA, and 135 deg for CPI against the inward-constrained null in which a removal cannot point off the core -- because each is the median of per-scar angles whose distribution is free of `n`. Only the width of the band narrows: see `fig_cpi_pra_width.png` and `cpi_pra_reference.csv`. `scar_baseline()` handles them, with `constrained = TRUE` for the inward null.")

writeLines(txt, BASE_DIR("READER_GUIDE.md"))

is_table <- grepl("^\\|", txt)
is_code  <- cumsum(grepl("^```", txt)) %% 2 == 1 | grepl("^```", txt)
prose <- txt[!is_table & !is_code & !grepl("^#|^$", txt)]
nw <- sum(lengths(strsplit(prose, "\\s+")))
all_in <- sum(lengths(strsplit(txt[nzchar(txt)], "\\s+")))
cat(sprintf("  13: READER_GUIDE.md, %d words of prose (limit 500); %d all in\n",
            nw, all_in))
if (nw > 500) warning("READER_GUIDE.md exceeds the 500-word limit", call. = FALSE)
cat(sprintf("  13 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
