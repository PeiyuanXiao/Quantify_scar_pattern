# paper/_packages.R -- packages attached for the manuscript and supplementary.
#
# manuscript.qmd and supplementary.qmd call ggplot(), mutate(), tribble() and
# friends directly in their chunks, so the rendering session needs these on the
# search path. The analysis scripts under R/ attach what they need themselves;
# this file exists only for the two Quarto documents.
#
#   source(here::here("paper", "_packages.R"))

suppressPackageStartupMessages({
  library(here)       # project-relative paths
  library(readr)      # read_csv for the results/ tables
  library(readxl)     # the raw recording sheet
  library(dplyr)      # data manipulation
  library(tidyr)      # wide/long reshaping
  library(tibble)     # tribble() in the table chunks
  library(forcats)    # factor ordering in figures
  library(ggplot2)    # graphics
  library(patchwork)  # multi-panel composition
  library(scales)     # axis and colour-scale transformation
  library(knitr)      # kable and document rendering
})

# Packages used by the analysis but not attached here, called with `::` where
# needed: vegan (PERMANOVA/PERMDISP/PCoA), MicEco (Wd* test), gsl (Wigner 3j),
# RVAideMemoire (pairwise post hoc), ggridges (per-scar distributions).
