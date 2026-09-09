# R/debitage_params/fabric.R
# -----------------------------------------------------------------------------
# The removal-direction FABRIC: three parameters read off the same set of unit
# removal directions, all computed by the spharmlithic package.
#
#   v_hat_i = (E_i - S_i) / |E_i - S_i|         unit removal direction
#   T       = mean_i( v_hat_i v_hat_i^T )       orientation (fabric) tensor
#   eig(T)  = lam1 >= lam2 >= lam3,  sum = 1
#
#   SPI   = | mean_i(v_hat_i) |       0 .. 1   POLAR   spharmlithic::compute_SPI
#   Elong = 1 - lam2 / lam1           0 .. 1   AXIAL   spharmlithic::compute_EI $E
#   Iso   = lam3 / lam1               0 .. 1   AXIAL   spharmlithic::compute_EI $I
#
# SPI is the Scar Pattern Index of Clarkson et al. (2006) in its unit-vector
# (unweighted) form, which is what Bretzke & Conard (2012) use. This project
# called it `Rbar` until 2026-09-09; the name changed, the quantity never did.
#
# WHY THE THREE BELONG IN ONE SCRIPT. They are three readings of one object.
# SPI is the resultant length of the unit directions, so it is polar: v_hat and
# -v_hat cancel. Elong and Iso come from the eigenvalues of T, which is blind to
# the sign of v_hat, so opposed removals reinforce rather than cancel. Feeding
# one v_hat matrix to all three keeps the reading consistent by construction;
# when they lived in rbar.R and iso.R each script rebuilt it separately.
#
#   SPI high,  Elong high            unidirectional
#   SPI ~ 0,   Elong high            bidirectional / opposed -- the case SPI
#                                    alone cannot distinguish from isotropy
#   SPI ~ 0,   Elong low, Iso high   genuinely unstructured (multiplatform)
#   Elong low, Iso low               directions spread within a plane (girdle)
#
# Elong and Iso are not redundant: Elong asks whether the distribution collapses
# onto ONE AXIS, Iso whether it fills the sphere. A girdle fabric -- directions
# spread over a plane -- is low on both, and neither alone separates it from the
# linear case.
#
# All three are SO(3) invariants: they need no alignment and cannot be
# contaminated by an ill-conditioned reference axis.
#
# DELEGATION TO spharmlithic. The definitions are not reimplemented here.
# compute_SPI() with unit vectors and lengths = NULL is exactly |mean(v_hat)|:
# its denominator sum(|v_i|) is n when the rows are unit, so it reduces to
# |sum(v_hat)| / n. compute_EI() builds T and returns 1 - lam2/lam1 and
# lam3/lam1 from its eigenvalues. Checked against the former in-project code
# over all 126 specimens: max |SPI difference| = 2.2e-16, and Iso and all three
# eigenvalues agree to the last bit. The Python port check in
# R/verify/01_verify_port.R (tolerance 1e-6) therefore still applies unchanged,
# and on the run of 2026-09-08 it reproduced its 2026-09-05 figures exactly.
#
# HISTORY. Merged from rbar.R and iso.R on 2026-09-08 and rewritten onto
# spharmlithic; Elong is new at the same time. `Rbar` was renamed to `SPI`
# throughout on 2026-09-09 -- a naming change only, no definition and no value
# moved. Both originals were ported from direction_stats() in psi_pd_test.py:119
# and param_matrix.py:97 (identical definitions), which is still what
# results/python_reference/params_python.csv is generated from. Everything under
# archive/ keeps the `Rbar` column name, because those files are the recorded
# ground truth; tools/make_python_reference.py maps `SPI` onto them.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/params/fabric.csv
#         figures/params/spi.png, elong.png, iso.png   one parameter each
#         figures/params/fabric.png                     the three side by side
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(spharmlithic)
})

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# One specimen -> the three parameters and the eigenvalues behind two of them.
# The guard is n_kept < 1, as in the originals: a specimen needs at least one
# usable direction and nothing more is required for any of the three to be
# defined. The smallest retained count in this sample is 3.
fabric_of <- function(sp) {
  out <- c(SPI = NA_real_, Elong = NA_real_, Iso = NA_real_,
           lam1 = NA_real_, lam2 = NA_real_, lam3 = NA_real_)
  if (sp$n_kept < 1) return(out)
  V  <- sp$v_hat
  ei <- compute_EI(V[, 1], V[, 2], V[, 3])
  c(SPI   = compute_SPI(V[, 1], V[, 2], V[, 3]),
    Elong = ei$E,
    Iso   = ei$I,
    lam1  = ei$lambda1, lam2 = ei$lambda2, lam3 = ei$lambda3)
}

tbl <- bind_rows(lapply(specs, function(sp) {
  v <- fabric_of(sp)
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_kept,
                 SPI = v[["SPI"]], Elong = v[["Elong"]], Iso = v[["Iso"]],
                 lam1 = v[["lam1"]], lam2 = v[["lam2"]], lam3 = v[["lam3"]])
}))

# --- console report -----------------------------------------------------------

PARAMS <- c(SPI   = "|mean(v_hat)|, polar concentration",
            Elong = "1 - lam2/lam1, axial concentration on one axis",
            Iso   = "lam3/lam1, axial fill of the sphere")

cat("=== Removal-direction fabric, via spharmlithic ",
    as.character(utils::packageVersion("spharmlithic")), " ===\n", sep = "")
cat(sprintf("  %d specimens (%s); %d scars read, %d dropped as zero-length\n",
            nrow(tbl),
            paste(sprintf("%s %d", names(table(tbl$block)), table(tbl$block)),
                  collapse = ", "),
            sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))
for (nm in names(PARAMS)) cat(sprintf("  %-5s  %s\n", nm, PARAMS[[nm]]))

save_result(tbl, "fabric.csv", "params")

exp_tbl <- filter_exp(tbl)

cat(sprintf("\n  EXP by core type (n = %d), median [IQR]:\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(Typology) %>%
  summarise(n = n(),
            SPI_median   = median(SPI),   SPI_IQR   = IQR(SPI),
            Elong_median = median(Elong), Elong_IQR = IQR(Elong),
            Iso_median   = median(Iso),   Iso_IQR   = IQR(Iso),
            .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

cat("\n  Kruskal-Wallis, parameter ~ Typology over the EXP sample:\n")
kw_tbl <- bind_rows(lapply(names(PARAMS), function(nm) {
  kw <- kruskal.test(exp_tbl[[nm]], exp_tbl$Typology)
  tibble::tibble(parameter = nm, chi2 = as.numeric(kw$statistic),
                 df = as.integer(kw$parameter), p = kw$p.value)
}))
print(as.data.frame(kw_tbl), row.names = FALSE, digits = 4)

# SPI and Elong agree on the unidirectional case and part company on the
# opposed one, so the rank correlation between them is the point of carrying
# both. Reported, not asserted.
cat("\n  Spearman between the three, EXP sample:\n")
print(round(cor(exp_tbl[, c("SPI", "Elong", "Iso")],
                method = "spearman"), 3))

# --- figures ------------------------------------------------------------------
# One figure per parameter in the shared param_figure() layout (EXP by core
# type, the ideal models beside it), then the three EXP panels together as one
# plate. set.seed fixes the jitter so a rerun reproduces the same image.

LABELS <- list(
  SPI   = expression(SPI == group("|", bar(hat(bolditalic(v))), "|")),
  Elong = expression(E == 1 - lambda[2] / lambda[1]),
  Iso   = expression(Iso == lambda[3] / lambda[1]))

FIG_NAMES <- c(SPI = "spi.png", Elong = "elong.png", Iso = "iso.png")

for (nm in names(LABELS)) {
  set.seed(42L)
  save_figure(param_figure(tbl, nm, label = LABELS[[nm]]),
              FIG_NAMES[[nm]], "params", width = 8.4, height = 4.4)
}

# the combined plate: the EXP half of the three figures above, side by side
exp_panel <- function(value, label) {
  d <- exp_tbl
  d$.value <- d[[value]]
  ggplot(d, aes(Typology, .value)) +
    geom_boxplot(aes(fill = Typology), width = 0.6, alpha = 0.30,
                 outlier.shape = NA, colour = "grey30", linewidth = 0.4) +
    geom_jitter(aes(colour = Typology), width = 0.12, height = 0, size = 1.7) +
    scale_fill_typology(guide = "none") +
    scale_colour_typology(guide = "none") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = label) +
    theme_spharm() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
}

set.seed(42L)
fig_fabric <- exp_panel("SPI", LABELS$SPI) +
  exp_panel("Elong", LABELS$Elong) +
  exp_panel("Iso", LABELS$Iso) +
  patchwork::plot_layout(nrow = 1) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig_fabric, "fabric.png", "params", width = 10.5, height = 4.0)
