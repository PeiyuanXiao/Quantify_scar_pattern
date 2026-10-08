# ir_pra_check.R -- does PRA track the real inclination of the scars? If the
# scars of a core run round the rim towards the centre at plunges theta_i, the
# orientation tensor averaged over azimuth is diag(c/2, c/2, s), c =
# mean(cos^2 theta_i), s = 1 - c, so the IR it implies is min(2s/c, c/(2s)).
# That value, from the per-scar PRA of each EXP peripheral core, is set against
# the observed IR (Spearman, 26 cores).
#
# Input : results/scar_angles/cpi_per_scar.csv, results/fabric/fabric.csv
# Output: results/ir_pra_check/ir_pra_check.csv (one row per core)
# Seed  : none

source("analysis/scripts/setup.R")

exp_scar <- readr::read_csv(here::here("results", "scar_angles", "cpi_per_scar.csv"),
                            show_col_types = FALSE) %>%
  filter(block == "EXP") %>%
  transmute(assemblage = "EXP", ID, type = subtype, class = cls, CPI, PRA)
fab <- readr::read_csv(here::here("results", "fabric", "fabric.csv"), show_col_types = FALSE)

ir_chk <- exp_scar %>%
  group_by(ID, class) %>%
  summarise(c2 = mean(cos(PRA * pi / 180)^2), s2 = mean(sin(PRA * pi / 180)^2),
            .groups = "drop") %>%
  mutate(IR_from_PRA = pmin(2 * s2 / c2, c2 / (2 * s2)),
         IR = fab$IR[match(ID, fab$ID)])
stopifnot(nrow(ir_chk) == 26L, !anyNA(ir_chk$IR))
ct <- suppressWarnings(stats::cor.test(ir_chk$IR, ir_chk$IR_from_PRA,
                                       method = "spearman", exact = TRUE))
ir_chk$spearman_rho <- unname(ct$estimate)
ir_chk$spearman_p   <- ct$p.value
save_result(ir_chk, "ir_pra_check.csv", "ir_pra_check")
cat(sprintf("  IR against the IR implied by PRA, 26 EXP peripheral cores: Spearman rho = %.3f, p = %.4f\n",
            ct$estimate, ct$p.value))
