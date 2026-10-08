# worked_example.R -- the worked example of the reader guide: EXP16, a discoid
# core with 17 scars, read against the random interval of each of SPI, ER and
# IR at its own scar count (scar_baseline()).
#
# Input : results/fabric/fabric.csv, results/baseline/
# Output: results/worked_example/worked_example.csv
# Seed  : none

source("analysis/scripts/setup.R")

SPECIMEN <- "EXP16_Discoid"

fab <- readr::read_csv(here::here("results", "fabric", "fabric.csv"), show_col_types = FALSE)
row_f <- fab[fab$ID == SPECIMEN, ]
stopifnot(nrow(row_f) == 1L)

vals <- c(SPI = row_f$SPI, ER = row_f$ER, IR = row_f$IR)
ns   <- c(SPI = row_f$n_used, ER = row_f$n_used, IR = row_f$n_used)

res <- lapply(NULL_PARAMS, function(p) scar_baseline(p, vals[[p]], ns[[p]]))
names(res) <- NULL_PARAMS

wk <- dplyr::bind_rows(lapply(NULL_PARAMS, function(p) {
  r <- res[[p]]
  tibble::tibble(specimen = SPECIMEN, parameter = p, n = r$n, value = r$value,
                 null_median = r$null_median, bound_type = r$bound_type,
                 bound = unname(r$bound)[1], signal_side = r$signal_side,
                 percentile = r$percentile, verdict = r$verdict)
}))
save_result(wk, "worked_example.csv", "worked_example")
