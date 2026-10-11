# setup.R -- the loading entry of every analysis unit: attaches the packages the
# units use and sources every function and constant file of R/ (in any order;
# none of them runs code on loading). Run from the project root:
#
#   source("analysis/scripts/setup.R")

suppressPackageStartupMessages({
  library(here)
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
})

local(for (f in list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE))
  source(f))
