# paper/_packages.R -- packages attached for the manuscript and supplementary.
#
# manuscript.qmd and supplementary_1.qmd call ggplot(), mutate(), tribble() and
# friends directly in their chunks, so the rendering session needs these on the
# search path. The analysis scripts under R/ attach what they need themselves;
# this file exists only for the Quarto documents.
#
#   source(here::here("paper", "_packages.R"))

suppressPackageStartupMessages({
  library(here)       # project-relative paths
  library(readr)      # read_csv for the results/ tables
  library(readxl)     # the raw recording sheet
  library(dplyr)      # data manipulation
  library(tidyr)      # wide/long reshaping
  library(tibble)     # tribble() in the table chunks
  library(ggplot2)    # graphics
  library(patchwork)  # multi-panel composition
  library(scales)     # axis and colour-scale transformation
  library(knitr)      # kable and document rendering
  library(targets)    # tar_read() for pre-computed pipeline targets
})

# Packages used by the analysis but not attached here, called with `::` where
# needed: spharmlithic (SPI, ER, IR), WdStar (W*d test).
