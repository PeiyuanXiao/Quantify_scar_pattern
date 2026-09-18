# paper/_analysis.R -- every number the manuscript and supplementary report.
#
# The rule this file exists to enforce: manuscript.qmd and supplementary.qmd
# hold prose, figures and tables only. Nothing is computed inside a chunk that
# is not first computed here, so that a claim in the text and the value behind
# it cannot drift apart, and so that both documents report the same numbers.
#
#   source(here::here("paper", "_analysis.R"))
#
# It reads the tables that the analysis scripts under R/ have already written
# to results/. It does not rerun the analysis: run the scripts in the order
# given in README.md first. Reading, not recomputing, is deliberate -- the
# bispectrum tests take ~10 min and must not be triggered by a render.

source(here::here("R", "utils", "utils.R"))   # palette, filters, io, geometry, plotting

# ---------------------------------------------------------------------------
# 1. Reporting helpers
# ---------------------------------------------------------------------------

# A number at a fixed number of decimals, for inline `r f(x, 2)` references.
# formatC, not round, so that 0.50 prints as "0.50" and not as "0.5".
f <- function(x, digits = 2) formatC(x, format = "f", digits = digits)

# A p value in the form the text uses: "< 0.001" below the reporting floor,
# "= 0.032" above it. Returns the operator too, so the text reads
# "*p* `r fp(p)`" in every case.
fp <- function(p, digits = 3) {
  floor_p <- 10^(-digits)
  ifelse(p < floor_p,
         paste0("< ", formatC(floor_p, format = "f", digits = digits)),
         paste0("= ", formatC(p, format = "f", digits = digits)))
}

# Non-breaking indent for the sub-rows of a grouped kable.
IND <- "  "

# ---------------------------------------------------------------------------
# 2. The result tables written by R/
# ---------------------------------------------------------------------------
# One object per file under results/. Names match the file names so that a
# value in the text can be traced back to the script that produced it.

.res <- function(...) here::here("results", ...)
.rd  <- function(...) readr::read_csv(.res(...), show_col_types = FALSE)

# -- the debitage parameters, R/debitage_params/ -------------------------------
# fabric.csv carries SPI, Elong and Iso in one table: all three are read off
# the same unit removal directions, so R/debitage_params/fabric.R computes them
# together (it replaced rbar.R and iso.R on 2026-09-08).
fabric        <- .rd("params", "fabric.csv")
p_gird        <- .rd("params", "p_gird.csv")
pra           <- .rd("params", "pra.csv")
pra_scar      <- .rd("params", "pra_per_scar.csv")
cpi           <- .rd("params", "cpi.csv")
cpi_scar      <- .rd("params", "cpi_per_scar.csv")

# The archaeological cores read with the same two angles, beside the POOLED EXP
# Discoid reference (R/debitage_params/sdg_cpi_pra.R). `grp` is "SDG" or
# "Discoid"; no type is assigned to an SDG specimen. Both angles stay
# continuous -- there is no binned share anywhere in these tables. The `_dunn`
# table holds one row per SDG core per parameter: Dunn's z against the
# reference, signed so that positive means the SDG core reads higher, with the
# Holm-adjusted p over the 13 comparisons.
sdg_ring      <- .rd("params", "sdg_cpi_pra.csv")
sdg_ring_scar <- .rd("params", "sdg_cpi_pra_per_scar.csv")
sdg_ring_dunn <- .rd("params", "sdg_cpi_pra_dunn.csv")

# The same cores split into their two flaking surfaces on the rim plane
# (R/debitage_params/sdg_faces.R). Face A is the face carrying more scars, so
# it is "the more heavily flaked face of this core" and not a fixed side; the
# normal's sign is arbitrary. `minor_share` is 0 for a core whose scars all
# sit on one face.
sdg_faces      <- .rd("params", "sdg_faces.csv")
sdg_faces_scar <- .rd("params", "sdg_faces_per_scar.csv")

# -- the bispectrum, R/bispectrum/01_bispectrum_features.R --------------------
bis_dir       <- .rd("bispectrum", "direction_bispectrum_features.csv")
bis_morph     <- .rd("bispectrum", "morphology_bispectrum_features.csv")
bis_permanova <- .rd("bispectrum", "bispectrum_permanova_summary.csv")
bis_pairwise  <- .rd("bispectrum", "bispectrum_pairwise_pvalues.csv")
pcoa_dir      <- .rd("bispectrum", "pcoa_scores_direction.csv")
pcoa_morph    <- .rd("bispectrum", "pcoa_scores_morphology.csv")

# -- the three-way comparison, R/bispectrum/02_bispectrum_tests.R -------------
global_tests  <- .rd("combined", "global_test_summary.csv")
pairwise_p    <- .rd("combined", "pairwise_pvalues.csv")
weight_scan   <- .rd("combined", "weight_scan.csv")
start_scar    <- .rd("combined", "startpoint_and_scarpattern.csv")
start_ilr     <- .rd("combined", "startpoint_pgr_ilr.csv")
rho_descr     <- .rd("combined", "spearman_startpoint_vs_descriptors.csv")
rho_spectra   <- .rd("combined", "spearman_startpoint_vs_spectra.csv")

# -- port verification, R/verify/ ---------------------------------------------
port_verify   <- .rd("verify", "port_verification.csv")
regression    <- .rd("verify", "regression_checks.csv")

# ---------------------------------------------------------------------------
# 3. Settings the supplementary has to report
# ---------------------------------------------------------------------------
# SCAR_LEN_MIN and GAP_MAX come from R/utils/filters.R, sourced
# above, and are used here as they stand. The seed and the permutation counts
# are set inside the bispectrum scripts, so they are mirrored here; if either
# script changes, change the value here too.

SEED           <- 42L    # set.seed(42) in both R/bispectrum/ scripts
N_PERM_FEATURES <- 999L  # N_PERM in R/bispectrum/01_bispectrum_features.R
N_PERM_TESTS    <- 9999L # N_PERM in R/bispectrum/02_bispectrum_tests.R

# ---------------------------------------------------------------------------
# 4. Sample sizes
# ---------------------------------------------------------------------------
# Quoted in the abstract, the methods and the figure captions. Derived, never
# typed as literals, so that they follow the data if the sample changes.

# The EXP convention of R/utils/filters.R, applied here exactly as the analysis
# scripts apply it: EXP specimens only, Biface dropped, Levallois subtypes
# merged. p_gird carries every specimen, including the ideal models, so the
# count has to be taken after filtering and not from nrow().
p_gird_exp      <- filter_exp(p_gird)
n_core_exp      <- nrow(p_gird_exp)
n_typology      <- nlevels(droplevels(p_gird_exp$Typology))

# The peripheral sample of CPI and PRA holds the ideal models alongside the
# experimental cores, so both counts are needed: the second is the
# archaeological claim, the first is what the table has rows for.
n_periph_all    <- nrow(cpi)
n_periph_exp    <- sum(block_of(cpi$ID) == "EXP")

lmax_direction  <- 6L                                   # R/bispectrum/01, direction
lmax_morphology <- 8L                                   # R/bispectrum/01, morphology

# ---------------------------------------------------------------------------
# 5. Derived quantities reported in the text
# ---------------------------------------------------------------------------
# Add one block per claim, named for what the text calls it. Keep the block
# beside the claim it supports and comment what it is for -- these names are
# read in the manuscript as `r name`, far from their definition.

# TODO: quantities for the Results section go here.
