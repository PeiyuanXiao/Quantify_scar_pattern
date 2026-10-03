# R/utils/utils.R -- single entry point for the shared layer.
#
#   source(here::here("R", "utils", "utils.R"))
#
# Loads, in dependency order:
#   settings.R  the project seed and the permutation count
#   palette.R   typology order and colours
#   filters.R   the EXP filtering convention (the only implementation)
#   io.R        project-relative paths, data readers, result/figure writers
#   geometry.R  v / L / v_hat / c / r / r_hat derivation, orientation tensors,
#               align_svd
#   iges.R      peripheral outline curves, and registering scars onto them
#
# Then, IF IT IS STILL PRESENT, the temporary model-processing module
# R/model_processing/pose.R, which overrides io.R's inert pose-repair hook with
# the real one. It is sourced last because it needs both io.R's path helpers
# and iges.R's outline functions. The source is guarded on the file existing,
# so deleting R/model_processing/ when every model has been exported in its
# digitising pose needs no edit anywhere: the override just stops happening and
# the reader falls back to io.R's identity stub.

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

.spharm_utils_dir <- here::here("R", "utils")
for (.spharm_f in c("settings.R", "palette.R", "filters.R", "io.R",
                    "geometry.R", "iges.R")) {
  source(file.path(.spharm_utils_dir, .spharm_f))
}
rm(.spharm_f, .spharm_utils_dir)

.spharm_pose <- here::here("R", "model_processing", "pose.R")
if (file.exists(.spharm_pose)) source(.spharm_pose)
rm(.spharm_pose)
