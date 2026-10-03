# shuidonggou12/R/run_all.R -- the Shuidonggou locality 12 study, in order. From
# the project root:
#   "F:/R/R-4.6.1/bin/x64/Rscript.exe" shuidonggou12/R/run_all.R
# Needs the main project's results/baseline/ and results/null_model/ (stages
# 10b and 31-32 of R/null_model/) to exist.
for (f in c("01_read_vectors.R", "02_cao2025_replication.R", "03_parameters.R",
            "04_platform_readings.R", "05_bispectrum.R", "06_reduction.R",
            "07_figures.R")) {
  cat(sprintf("\n######## %s ########\n", f))
  source(here::here("shuidonggou12", "R", f), local = new.env())
}
