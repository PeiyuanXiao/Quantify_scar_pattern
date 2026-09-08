# R/debitage_params/rbar.R
# -----------------------------------------------------------------------------
# Rbar -- directional concentration of the removals.
#
#   v_hat_i = (E_i - S_i) / |E_i - S_i|         unit removal direction
#   Rbar    = | mean_i(v_hat_i) |               0 .. 1
#
# Rbar is the resultant length of the unit removal directions, so it is POLAR:
# v_hat and -v_hat cancel. Rbar -> 1 when every removal runs the same way,
# Rbar -> 0 both when directions are isotropic and when they are balanced in
# opposed pairs. It needs no alignment and is invariant under any SO(3)
# rotation of the specimen.
#
# Archaeological question: did the knapper work the core from ONE direction?
# High Rbar is the signature of unidirectional reduction; the opposed-pair
# ambiguity at the low end is what Iso (R/debitage_params/iso.R) resolves.
#
# Ported from: direction_stats() in psi_pd_test.py:119 and param_matrix.py:97
#              (identical definitions), now at the project root pending a
#              ruling on their diagnostics.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/rbar.csv, figures/params/rbar.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

rbar_of <- function(sp) {
  if (sp$n_kept < 1) return(NA_real_)
  sqrt(sum(colMeans(sp$v_hat)^2))
}

tbl <- bind_rows(lapply(specs, function(sp) {
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_kept,
                 Rbar = rbar_of(sp))
}))

cat("=== Rbar -- directional concentration |mean(v_hat)| ===\n")
cat(sprintf("  %d specimens (%s); %d scars read, %d dropped as zero-length\n",
            nrow(tbl),
            paste(sprintf("%s %d", names(table(tbl$block)), table(tbl$block)),
                  collapse = ", "),
            sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))

save_result(tbl, "rbar.csv", "params")

exp_tbl <- filter_exp(tbl)
cat("\n  EXP by core type (median [IQR]):\n")
exp_tbl %>%
  group_by(Typology) %>%
  summarise(n = n(),
            median = median(Rbar),
            IQR = IQR(Rbar), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

kw <- kruskal.test(Rbar ~ Typology, data = exp_tbl)
cat(sprintf("\n  Kruskal-Wallis Rbar ~ Typology: chi2 = %.3f, df = %d, p = %.4g\n",
            kw$statistic, kw$parameter, kw$p.value))

fig <- param_figure(tbl, "Rbar",
                    label = expression(bar(R) == group("|", bar(hat(bolditalic(v))), "|")))
save_figure(fig, "rbar.png", "params", width = 8.4, height = 4.4)
