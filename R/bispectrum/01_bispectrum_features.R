# R/bispectrum/01_bispectrum_features.R  (was spharm_bispectrum_analysis.R)
# -----------------------------------------------------------------------------
# Rotation-invariant SPHARM BISPECTRUM + between-type PERMANOVA.
#
# Companion to spharm_analysis.R. That script ran PERMANOVA on the SPHARM
# POWER SPECTRUM (a degree-2 rotation invariant). The power spectrum throws
# away all phase relations between coefficients of different degrees. The
# BISPECTRUM is the natural degree-3 rotation invariant and recovers exactly
# those phase couplings, so it is a strictly richer shape/direction descriptor.
#
# Pipeline (mirrors spharm_analysis.R as closely as possible):
#   1. Load SPHARM coefficients (direction + morphology).
#   2. Convert the stored real SHTOOLS-style `cilm` coefficients to complex
#      a_lm, normalised to unit power over l>=1 (matching the power-spectrum
#      normalisation: the l=0 / monopole term is excluded).
#   3. Compute the bispectrum B(l1,l2,l3) for all admissible degree triples up
#      to a cut-off lmax (direction l<=6, morphology l<=8 -- the same degree
#      ranges the power-spectrum analysis used).
#   4. Filter to EXP specimens, drop Biface, merge Levallois subtypes, z-score.
#   5. Between-type test: PERMANOVA (adonis2) + PERMDISP (betadisper) +
#      pairwise PERMANOVA (Holm), identical to run_permanova() in the original.
#
# Bispectrum definition (rotationally invariant, real-valued):
#   B(l1,l2,l3) = Re[ i^(l1+l2+l3) *
#                     sum_{m1+m2+m3=0} W3j(l1,l2,l3,m1,m2,m3)
#                                      a_{l1 m1} a_{l2 m2} a_{l3 m3} ]
#   over triples 1 <= l1 <= l2 <= l3 <= lmax with |l1-l2| <= l3 <= l1+l2.
#   W3j is the Wigner-3j symbol; the i^(l1+l2+l3) factor makes the invariant
#   real for both even- and odd-perimeter triples (odd triples carry chirality
#   information). The construction is invariant under arbitrary SO(3) rotation,
#   exactly as the power spectrum is -- so types are compared on orientation-
#   free shape descriptors.
#
# Wigner-3j: computed with gsl::coupling_3j when the `gsl` package is available
# (set USE_GSL), otherwise a self-contained Racah-formula implementation. Both
# are checked against analytic values at startup.
#
# Inputs : data/raw/SPHARM_direction.csv, data/raw/SPHARM_morphology.csv
# Outputs: results/bispectrum/ (feature matrices + tidy test results + a log)
#          figures/bispectrum/ (the PERMANOVA panel + the PCoA ordination)
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)      # combine the result panels
  library(vegan)          # adonis2, betadisper, permutest
  library(RVAideMemoire)  # pairwise.perm.manova
})

set.seed(42)

# ==============================================================================
# Global parameters (kept consistent with spharm_analysis.R)
# ==============================================================================

# EXCLUDE_TYPES, LEVALLOIS_MERGE, TYPOLOGY_ORDER and TYPOLOGY_COLORS -- and the
# data readers -- now come from R/utils/ so that this script, the companion
# test script and the five parameter scripts share one implementation. The
# values are unchanged from the copy this script used to carry.
source(here::here("R", "utils", "utils.R"))

RES_DIR <- results_dir("bispectrum")
FIG_DIR <- figures_dir("bispectrum")

# tables and logs go to results/bispectrum/, figures to figures/bispectrum/
OUT <- function(f)
  file.path(if (grepl("\\.(png|pdf)$", f)) FIG_DIR else RES_DIR, f)

LMAX_DATA       <- 20L        # degrees stored in the files (power_l0..power_l20)
BISPEC_LMAX_DIR   <- 6L       # matches POWER_COLS_DIR  <- power_l1..l6
BISPEC_LMAX_MORPH <- 8L       # matches POWER_COLS_MORPH <- power_l1..l8

USE_GSL   <- requireNamespace("gsl", quietly = TRUE)  # auto: use gsl if present
N_PERM    <- 999

# ==============================================================================
# 1. Wigner-3j symbol  (+ startup self-test)
# ==============================================================================

# Self-contained Racah formula, log-gamma stabilised (valid well beyond l=20).
wigner3j_racah <- function(j1, j2, j3, m1, m2, m3) {
  if (m1 + m2 + m3 != 0)                       return(0)
  if (j3 < abs(j1 - j2) || j3 > j1 + j2)       return(0)
  if (abs(m1) > j1 || abs(m2) > j2 || abs(m3) > j3) return(0)
  lf  <- function(n) lgamma(n + 1)
  tri <- lf(j1 + j2 - j3) + lf(j1 - j2 + j3) + lf(-j1 + j2 + j3) - lf(j1 + j2 + j3 + 1)
  fac <- lf(j1 + m1) + lf(j1 - m1) + lf(j2 + m2) + lf(j2 - m2) + lf(j3 + m3) + lf(j3 - m3)
  pref <- 0.5 * (tri + fac)
  kmin <- max(0, j2 - j3 - m1, j1 - j3 + m2)
  kmax <- min(j1 + j2 - j3, j1 - m1, j2 + m2)
  if (kmax < kmin) return(0)
  k <- kmin:kmax
  denom <- lf(k) + lf(j1 + j2 - j3 - k) + lf(j1 - m1 - k) + lf(j2 + m2 - k) +
           lf(j3 - j2 + m1 + k) + lf(j3 - j1 - m2 + k)
  s <- sum((-1)^k * exp(pref - denom))
  ((-1)^(j1 - j2 - m3)) * s
}

if (USE_GSL) {
  # GSL takes TWICE each angular momentum / projection.
  wigner3j <- function(j1, j2, j3, m1, m2, m3)
    gsl::coupling_3j(2*j1, 2*j2, 2*j3, 2*m1, 2*m2, 2*m3)
  message("Wigner-3j provider: gsl::coupling_3j")
} else {
  wigner3j <- wigner3j_racah
  message("Wigner-3j provider: built-in Racah formula (install `gsl` to use GSL)")
}

# startup self-test against analytic values
local({
  chk <- function(got, want, lab)
    if (abs(got - want) > 1e-9) stop(sprintf("Wigner-3j self-test FAILED: %s", lab))
  chk(wigner3j(1, 1, 0, 0, 0, 0), -1 / sqrt(3),   "(1 1 0;0 0 0)")
  chk(wigner3j(2, 2, 2, 0, 0, 0), -sqrt(2 / 35),  "(2 2 2;0 0 0)")
  chk(wigner3j(1, 1, 2, 1, -1, 0), 1 / sqrt(30),  "(1 1 2;1 -1 0)")
  chk(wigner3j(2, 2, 0, 0, 0, 0),  1 / sqrt(5),   "(2 2 0;0 0 0)")
  message("Wigner-3j self-test passed.")
})

# ==============================================================================
# 2. cilm (real, SHTOOLS layout) -> complex a_lm
# ==============================================================================
# Stored layout (verified against the files):
#   coeff_k  with  k = component*441 + l*21 + m ,  m = 0..l
#   component 0 = cosine / +m part, component 1 = sine / -m part.
# Standard real -> complex transform (a_{l,-m} = (-1)^m conj(a_{lm})):
#   a_{l,0}  = c0(l,0)
#   a_{l,m}  =  (c0(l,m) - i c1(l,m)) / sqrt(2)        (m > 0)
#   a_{l,-m} = (-1)^m (c0(l,m) + i c1(l,m)) / sqrt(2)  (m > 0)

N_DATA <- LMAX_DATA + 1L                       # 21
# 1-based linear index into the complex a_lm vector for (l, m), m in -l..l
lm_index <- function(l, m) l * l + l + m + 1L
# 1-based column index of coeff_k (k 0-based) -> R data column / vector slot
cf_c0 <- function(l, m) 0L * 441L + l * N_DATA + m + 1L
cf_c1 <- function(l, m) 1L * 441L + l * N_DATA + m + 1L

# Pre-compute the (l>=1) power-index vectors once, for unit-power normalisation.
.pow_i0 <- integer(0); .pow_i1 <- integer(0)
for (l in 1:LMAX_DATA) for (m in 0:l) {
  .pow_i0 <- c(.pow_i0, cf_c0(l, m)); .pow_i1 <- c(.pow_i1, cf_c1(l, m))
}

cilm_to_complex <- function(cf, lmax = LMAX_DATA, normalize = TRUE) {
  if (normalize) {
    tot <- sum(cf[.pow_i0]^2 + cf[.pow_i1]^2)        # power over l>=1
    if (tot <= 0) stop("zero power spectrum; cannot normalise")
    cf <- cf / sqrt(tot)
  }
  A <- complex(length.out = (lmax + 1L)^2)
  for (l in 0:lmax) {
    A[lm_index(l, 0)] <- complex(real = cf[cf_c0(l, 0)], imaginary = 0)
    if (l >= 1) for (m in 1:l) {
      cc <- cf[cf_c0(l, m)]; ss <- cf[cf_c1(l, m)]
      A[lm_index(l,  m)] <- complex(real = cc, imaginary = -ss) / sqrt(2)
      A[lm_index(l, -m)] <- ((-1)^m) * complex(real = cc, imaginary = ss) / sqrt(2)
    }
  }
  A
}

# ==============================================================================
# 3. Bispectrum: pre-compute admissible triples + 3j weights once per lmax
# ==============================================================================

# i^L without floating residue (L integer)
i_pow <- function(L) switch(L %% 4L + 1L,
                            complex(real = 1,  imaginary = 0),
                            complex(real = 0,  imaginary = 1),
                            complex(real = -1, imaginary = 0),
                            complex(real = 0,  imaginary = -1))

build_triples <- function(lmax, lmin = 1L) {
  triples <- list()
  for (l1 in lmin:lmax) for (l2 in l1:lmax) {
    l3max <- min(l1 + l2, lmax)
    if (l2 > l3max) next
    for (l3 in l2:l3max) {
      if (l3 < abs(l1 - l2)) next
      i1 <- i2 <- i3 <- integer(0); w <- numeric(0)
      for (m1 in -l1:l1) for (m2 in -l2:l2) {
        m3 <- -(m1 + m2)
        if (abs(m3) > l3) next
        wv <- wigner3j(l1, l2, l3, m1, m2, m3)
        if (wv != 0) {
          i1 <- c(i1, lm_index(l1, m1))
          i2 <- c(i2, lm_index(l2, m2))
          i3 <- c(i3, lm_index(l3, m3))
          w  <- c(w, wv)
        }
      }
      triples[[length(triples) + 1L]] <- list(
        name = sprintf("B_%d_%d_%d", l1, l2, l3),
        i1 = i1, i2 = i2, i3 = i3, w = w, iL = i_pow(l1 + l2 + l3)
      )
    }
  }
  triples
}

bispectrum_features <- function(A, triples) {
  vapply(triples, function(tr) {
    s <- sum(tr$w * A[tr$i1] * A[tr$i2] * A[tr$i3])
    Re(tr$iL * s)
  }, numeric(1))
}

# build the full feature matrix (specimens x triples) for one data frame
compute_bispectrum_matrix <- function(df, lmax) {
  coeff_cols <- paste0("coeff_", 0:(2L * 441L - 1L))
  C <- as.matrix(df[, coeff_cols])
  triples <- build_triples(lmax)
  feat <- t(apply(C, 1, function(cf)
    bispectrum_features(cilm_to_complex(cf, lmax = lmax, normalize = TRUE), triples)))
  colnames(feat) <- vapply(triples, function(tr) tr$name, character(1))
  list(features = feat, triples = triples)
}

# ==============================================================================
# 4. Load data
# ==============================================================================

SPHARM_direction  <- read_spharm_direction()    # data/raw/SPHARM_direction.csv
SPHARM_morphology <- read_spharm_morphology()   # data/raw/SPHARM_morphology.csv

# morphology has no Typology column -> borrow it from the direction table by ID
if (!"Typology" %in% names(SPHARM_morphology)) {
  SPHARM_morphology <- SPHARM_morphology %>%
    left_join(SPHARM_direction %>% select(ID, Typology), by = "ID")
}

# ==============================================================================
# 5. Filtering helper (EXP, drop Biface, merge Levallois) -- mirrors original
# ==============================================================================

prepare_analysis <- function(df, lmax, label) {
  cat(sprintf("\n================  %s  (bispectrum, lmax = %d)  ================\n",
              label, lmax))
  bs <- compute_bispectrum_matrix(df, lmax)
  feat <- bs$features
  cat(sprintf("Bispectrum features (admissible triples 1<=l1<=l2<=l3<=%d): %d\n",
              lmax, ncol(feat)))

  meta <- tibble(ID = df$ID, Typology = df$Typology)
  keep <- str_starts(meta$ID, "EXP") & !(meta$Typology %in% EXCLUDE_TYPES)

  X_full   <- feat[keep, , drop = FALSE]
  typ_full <- meta$Typology[keep]
  typ_full <- ifelse(typ_full %in% LEVALLOIS_MERGE, "Levallois", typ_full)
  typ_full <- droplevels(factor(typ_full, levels = c(TYPOLOGY_ORDER)))

  ok  <- complete.cases(X_full) & !is.na(typ_full)
  X_full <- X_full[ok, , drop = FALSE]; typ_full <- droplevels(typ_full[ok])

  # drop (near-)constant features before z-scoring
  sds  <- apply(X_full, 2, sd)
  drop <- which(sds < 1e-12)
  if (length(drop)) {
    cat(sprintf("Dropping %d zero-variance triple(s): %s\n",
                length(drop), paste(colnames(X_full)[drop], collapse = ", ")))
    X_full <- X_full[, -drop, drop = FALSE]
  }
  Z <- scale(X_full)   # z-score each triple (as the power-spectrum analysis did)

  cat(sprintf("EXP specimens retained: %d, classes: %d, features used: %d\n",
              nrow(Z), nlevels(typ_full), ncol(Z)))
  print(table(typ_full))

  list(Z = Z, y = typ_full, features_all = feat, ids = df$ID)
}

# ==============================================================================
# 6. Between-type test  (identical to run_permanova() in spharm_analysis.R)
# ==============================================================================

run_permanova <- function(X, group_vec, label) {
  df_grp <- data.frame(Typology = group_vec)
  d      <- dist(X, method = "euclidean")

  set.seed(42)
  perm_global <- adonis2(X ~ Typology, data = df_grp,
                         method = "euclidean", permutations = N_PERM)
  cat(sprintf("\n--- PERMANOVA : %s ---\n", label)); print(perm_global)

  set.seed(42)
  disp      <- betadisper(d, group_vec)
  disp_test <- permutest(disp, permutations = N_PERM)
  cat(sprintf("\n--- PERMDISP : %s ---\n", label)); print(disp_test)

  set.seed(42)
  pairwise_res <- pairwise.perm.manova(d, group_vec, nperm = N_PERM, p.method = "holm")
  cat(sprintf("\n--- Pairwise PERMANOVA (Holm) : %s ---\n", label))
  print(pairwise_res$p.value)

  invisible(list(global = perm_global, disp = disp,
                 disp_test = disp_test, pairwise = pairwise_res))
}

# ==============================================================================
# 7. Run: direction + morphology bispectra
# ==============================================================================

log_path <- OUT("bispectrum_permanova_log.txt")
sink(log_path, split = TRUE)   # tee console output to a log file (closed at end)

an_dir   <- prepare_analysis(SPHARM_direction,  BISPEC_LMAX_DIR,   "DIRECTION (flake-scar)")
an_morph <- prepare_analysis(SPHARM_morphology, BISPEC_LMAX_MORPH, "MORPHOLOGY")

perm_dir   <- run_permanova(an_dir$Z,   an_dir$y,   "Bispectrum DIRECTION")
perm_morph <- run_permanova(an_morph$Z, an_morph$y, "Bispectrum MORPHOLOGY")

# ==============================================================================
# 8. Summary + save outputs
# ==============================================================================

cat("\n================  BISPECTRUM PERMANOVA summary  ================\n")
summ <- tibble(
  Dataset = c("Direction bispectrum", "Morphology bispectrum"),
  n_features = c(ncol(an_dir$Z), ncol(an_morph$Z)),
  R2 = c(perm_dir$global$R2[1],         perm_morph$global$R2[1]),
  F  = c(perm_dir$global$F[1],          perm_morph$global$F[1]),
  p  = c(perm_dir$global$`Pr(>F)`[1],   perm_morph$global$`Pr(>F)`[1]),
  PERMDISP_p = c(perm_dir$disp_test$tab$`Pr(>F)`[1],
                 perm_morph$disp_test$tab$`Pr(>F)`[1])
)
print(summ)
cat("\nNote: PERMDISP p < 0.05 means group dispersions differ, so a significant\n",
    "PERMANOVA may reflect spread (dispersion) rather than location (centroid)\n",
    "differences -- interpret alongside the original power-spectrum results.\n", sep = "")

# tidy pairwise p-value tables (long form)
pw_long <- function(res, ds) {
  pm <- res$pairwise$p.value
  as_tibble(as.table(pm), .name_repair = "minimal") %>%
    setNames(c("GroupA", "GroupB", "p_holm")) %>%
    filter(!is.na(p_holm)) %>% mutate(Dataset = ds, .before = 1)
}
pairwise_tbl <- bind_rows(pw_long(perm_dir,   "Direction bispectrum"),
                          pw_long(perm_morph, "Morphology bispectrum"))

# save
write_csv(summ,         OUT("bispectrum_permanova_summary.csv"))
write_csv(pairwise_tbl, OUT("bispectrum_pairwise_pvalues.csv"))

# full per-specimen feature matrices (all 126 specimens, incl. SDG/IM) for reuse
save_features <- function(an, df, name) {
  out <- as_tibble(an$features_all) %>% mutate(ID = df$ID, .before = 1)
  write_csv(out, OUT(paste0(name, "_bispectrum_features.csv")))
  saveRDS(out,   OUT(paste0(name, "_bispectrum_features.rds")))
}
save_features(an_dir,   SPHARM_direction,  "direction")
save_features(an_morph, SPHARM_morphology, "morphology")

# ==============================================================================
# 9. Visualisation: global PERMANOVA (top) + pairwise post-hoc bubbles (bottom)
#    Same aesthetic as the p_bubble panel in spharm_analysis.R.
# ==============================================================================

SIG_COLORS <- c("p ≤ 0.001" = "#802520",   # ***  (dark red)
                "p ≤ 0.01"  = "#B26538",   # **   (brown)
                "p ≤ 0.05"  = "#BA8530")   # *    (gold)

# --- (a) global PERMANOVA: R2 bar with F/p annotation ---
global_df <- summ %>%
  mutate(
    Dataset = factor(Dataset, levels = c("Direction bispectrum", "Morphology bispectrum")),
    lab     = sprintf("R² = %.3f\nF = %.2f, p = %.3f", R2, F, p)
  )

p_global <- ggplot(global_df, aes(x = Dataset, y = R2, fill = Dataset)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_text(aes(label = lab), vjust = -0.2, size = 3.3,
            color = "grey20", lineheight = 0.9) +
  scale_fill_manual(values = c("Direction bispectrum"  = "#1D9E75",
                               "Morphology bispectrum" = "#BA7517")) +
  scale_y_continuous(limits = c(0, max(global_df$R2) * 1.55),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = expression(PERMANOVA~R^2),
       title = "Global between-type test") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none",
        plot.title = element_text(size = 11, face = "bold"),
        axis.text.x = element_text(size = 10))

# --- (b) pairwise post-hoc bubble plot ---
pw_plot <- pairwise_tbl %>%
  mutate(
    Pair    = paste(GroupA, "–", GroupB),
    Dataset = factor(Dataset, levels = c("Direction bispectrum", "Morphology bispectrum"),
                     labels = c("Direction", "Morphology")),
    Sig = case_when(
      p_holm <= 0.001 ~ "p ≤ 0.001",
      p_holm <= 0.01  ~ "p ≤ 0.01",
      p_holm <= 0.05  ~ "p ≤ 0.05",
      TRUE            ~ "ns"),
    Sig  = factor(Sig, levels = c(names(SIG_COLORS), "ns")),
    star = recode(as.character(Sig), "p ≤ 0.001" = "***",
                  "p ≤ 0.01" = "**", "p ≤ 0.05" = "*", .default = "")
  ) %>%
  mutate(Pair = factor(Pair, levels = rev(sort(unique(Pair)))))

pw_sig <- filter(pw_plot, Sig != "ns")
pw_ns  <- filter(pw_plot, Sig == "ns")

p_pairwise <- ggplot(pw_plot, aes(x = Dataset, y = Pair)) +
  geom_point(data = pw_ns, shape = 21, size = 4.5,
             fill = NA, color = "grey70", stroke = 0.6) +
  geom_point(data = pw_sig, aes(fill = Sig, size = Sig),
             shape = 21, color = "white", stroke = 0.2, alpha = 0.85) +
  geom_text(data = pw_sig, aes(label = star),
            color = "#F5EDDC", size = 4, fontface = "bold") +
  scale_fill_manual(values = SIG_COLORS, limits = names(SIG_COLORS), name = NULL) +
  scale_size_manual(values = c("p ≤ 0.001" = 11, "p ≤ 0.01" = 9.5,
                               "p ≤ 0.05" = 8), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Pairwise post-hoc") +
  guides(fill = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(panel.grid.major = element_line(color = "grey85", linewidth = 0.3,
                                        linetype = "dashed"),
        panel.grid.minor = element_blank(),
        axis.text.x.top  = element_text(face = "bold", size = 10),
        axis.text.y      = element_text(size = 9),
        legend.position  = "bottom",
        plot.title       = element_text(size = 11, face = "bold"))

bispectrum_fig <- (p_global / p_pairwise) +
  plot_layout(heights = c(1, 2.4)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold")))

ggsave(OUT("bispectrum_permanova_figure.png"),
       bispectrum_fig, width = 7, height = 9, dpi = 600, bg = "white")

# ==============================================================================
# 10. Ordination scatter: PCoA (Euclidean) of the bispectrum features
#     Plotted on the SAME Euclidean distance the PERMANOVA partitions, so the
#     scatter literally shows the tested space (= PCA on the z-scored features).
#     PCoA is unsupervised and well-conditioned for any feature count; LDA is
#     avoided here because morphology has more features than specimens (p > n),
#     which makes the within-class covariance singular. Aesthetic mirrors the
#     run_lda_plot() panels in spharm_analysis.R.
# ==============================================================================

run_pcoa_plot <- function(Z, y, label) {
  d   <- dist(Z, method = "euclidean")
  mds <- cmdscale(d, k = 2, eig = TRUE)
  ev  <- mds$eig
  pct <- 100 * ev[1:2] / sum(ev[ev > 0])

  scores <- as.data.frame(mds$points) %>%
    setNames(c("Dim1", "Dim2")) %>%
    mutate(Typology = factor(y, levels = TYPOLOGY_ORDER))

  hull_df <- scores %>% group_by(Typology) %>%
    slice(chull(Dim1, Dim2)) %>% ungroup()
  cent_df <- scores %>% group_by(Typology) %>%
    summarise(Dim1 = mean(Dim1), Dim2 = mean(Dim2), .groups = "drop")

  p <- ggplot(scores, aes(Dim1, Dim2, color = Typology)) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, color = "grey50", linewidth = 0.35, linetype = "dashed") +
    geom_polygon(data = hull_df, aes(fill = Typology, group = Typology),
                 alpha = 0.18, color = NA) +
    geom_point(size = 2.1, alpha = 0.9, shape = 16) +
    geom_point(data = cent_df, shape = 21, size = 3.6, stroke = 1, fill = "white") +
    scale_color_manual(values = TYPOLOGY_COLORS) +
    scale_fill_manual(values  = TYPOLOGY_COLORS) +
    labs(x = sprintf("PCoA 1 (%.1f%%)", pct[1]),
         y = sprintf("PCoA 2 (%.1f%%)", pct[2]), title = label) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          plot.title = element_text(size = 11, face = "bold"),
          legend.title = element_blank())

  list(plot = p, scores = scores, pct = pct)
}

pcoa_dir   <- run_pcoa_plot(an_dir$Z,   an_dir$y,   "Direction bispectrum")
pcoa_morph <- run_pcoa_plot(an_morph$Z, an_morph$y, "Morphology bispectrum")

cat(sprintf("\nPCoA variance explained -- direction: %.1f%% + %.1f%% | morphology: %.1f%% + %.1f%%\n",
            pcoa_dir$pct[1], pcoa_dir$pct[2], pcoa_morph$pct[1], pcoa_morph$pct[2]))

pcoa_fig <- (pcoa_dir$plot + pcoa_morph$plot) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold"))) &
  theme(legend.position = "bottom")

ggsave(OUT("bispectrum_pcoa_ordination.png"),
       pcoa_fig, width = 11, height = 5.2, dpi = 600, bg = "white")

write_csv(pcoa_dir$scores   %>% mutate(Dataset = "Direction"),
          OUT("pcoa_scores_direction.csv"))
write_csv(pcoa_morph$scores %>% mutate(Dataset = "Morphology"),
          OUT("pcoa_scores_morphology.csv"))

cat(sprintf("\nSaved outputs to %s/ :\n", fs_rel(RES_DIR)),
    " - bispectrum_permanova_summary.csv\n",
    " - bispectrum_pairwise_pvalues.csv\n",
    " - direction_bispectrum_features.{csv,rds}\n",
    " - morphology_bispectrum_features.{csv,rds}\n",
    " - pcoa_scores_{direction,morphology}.csv\n",
    " - bispectrum_permanova_log.txt\n",
    sprintf("and to %s/ :\n", fs_rel(FIG_DIR)),
    " - bispectrum_permanova_figure.png\n",
    " - bispectrum_pcoa_ordination.png\n", sep = "")

sink()
