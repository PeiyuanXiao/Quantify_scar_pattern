# R/utils/utils.R -- single entry point for the shared layer.
#
#   source(here::here("R", "utils", "utils.R"))
#
# Loads, in dependency order:
#   palette.R   typology order and colours
#   filters.R   the EXP filtering convention (the only implementation)
#   io.R        project-relative paths, data readers, result/figure writers
#   geometry.R  v / L / v_hat / c / r / r_hat derivation, orientation tensors,
#               align_svd
#   plotting.R  the shared parameter figure

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

.spharm_utils_dir <- here::here("R", "utils")
for (.spharm_f in c("palette.R", "filters.R", "io.R",
                    "geometry.R", "plotting.R")) {
  source(file.path(.spharm_utils_dir, .spharm_f))
}
rm(.spharm_f, .spharm_utils_dir)
