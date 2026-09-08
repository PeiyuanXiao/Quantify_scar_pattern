# R/debitage_params/iso.R
# -----------------------------------------------------------------------------
# Iso -- isotropy of the removal-direction fabric.
#
#   v_hat_i = (E_i - S_i) / |E_i - S_i|
#   T       = mean_i( v_hat_i v_hat_i^T )       direction orientation tensor
#   eig(T)  = lam1 >= lam2 >= lam3,  sum = 1
#   Iso     = lam3 / lam1                        0 .. 1
#
# T is an AXIAL quantity: it is blind to the sign of v_hat, so opposed removals
# reinforce rather than cancel. That is exactly why Iso complements the polar
# Rbar. Iso -> 1 when the directions fill the sphere evenly, Iso -> 0 when they
# collapse onto a single axis or a plane. Invariant under any SO(3) rotation.
#
# Archaeological question: are the removals organised on a small number of
# axes, or scattered? Low Iso with low Rbar is the bidirectional/opposed
# signature that Rbar alone cannot see; high Iso is genuinely unstructured
# (multiplatform) flaking.
#
# Ported from: direction_stats() in psi_pd_test.py:119 and param_matrix.py:97
#              (identical definitions).
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/iso.csv, figures/params/iso.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

iso_of <- function(sp) {
  if (sp$n_kept < 1) return(c(lam1 = NA_real_, lam2 = NA_real_,
                              lam3 = NA_real_, Iso = NA_real_))
  e <- eig_desc(orientation_tensor(sp$v_hat))
  c(lam1 = e$lam[1], lam2 = e$lam[2], lam3 = e$lam[3],
    Iso = e$lam[3] / e$lam[1])
}

tbl <- bind_rows(lapply(specs, function(sp) {
  v <- iso_of(sp)
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_kept,
                 lam1 = v[["lam1"]], lam2 = v[["lam2"]], lam3 = v[["lam3"]],
                 Iso = v[["Iso"]])
}))

cat("=== Iso -- direction-fabric isotropy lam3/lam1 of T = mean(v_hat v_hat^T) ===\n")
cat(sprintf("  %d specimens; %d scars read, %d dropped as zero-length\n",
            nrow(tbl), sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))

save_result(tbl, "iso.csv", "params")

exp_tbl <- filter_exp(tbl)
cat("\n  EXP by core type (median [IQR]):\n")
exp_tbl %>%
  group_by(Typology) %>%
  summarise(n = n(),
            median = median(Iso),
            IQR = IQR(Iso), .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

kw <- kruskal.test(Iso ~ Typology, data = exp_tbl)
cat(sprintf("\n  Kruskal-Wallis Iso ~ Typology: chi2 = %.3f, df = %d, p = %.4g\n",
            kw$statistic, kw$parameter, kw$p.value))

fig <- param_figure(tbl, "Iso",
                    label = expression(Iso == lambda[3] / lambda[1]))
save_figure(fig, "iso.png", "params", width = 8.4, height = 4.4)
