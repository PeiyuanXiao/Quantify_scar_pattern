# liang_bua/R/run_all.R -- the Liang Bua study, in order. From the project root:
#   "F:/R/R-4.6.1/bin/x64/Rscript.exe" liang_bua/R/run_all.R
# Needs the main project's results/baseline/ and results/null_model/ (stages
# 10b and 31-32, 35 of R/null_model/) to exist. 06 caches its replicates
# (liang_bua/results/design_power_sims.rds; about 17 min on 12 workers).
for (f in c("01_read_vectors.R", "02_lin2024_replication.R", "03_parameters.R",
            "04_bispectrum.R", "04b_nn_diagnostic.R", "05_exp_reference.R", "06_design_power.R",
            "07_figures.R")) {
  cat(sprintf("\n######## %s ########\n", f))
  source(here::here("liang_bua", "R", f), local = new.env())
}
