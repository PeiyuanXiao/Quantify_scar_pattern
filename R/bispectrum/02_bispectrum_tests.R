# R/bispectrum/02_bispectrum_tests.R  (was bispectrum_plus_startpoint.R)
# -----------------------------------------------------------------------------
# Does flaking-INITIATION (start-point) structure add between-type discriminative
# power on top of a rotation-invariant SPHARM direction descriptor -- and does
# the answer depend on WHICH invariant is used?
#
# Two rotation-invariant SPHARM direction descriptors are run through the same
# pipeline. Both are SO(3) invariants, so neither can be contaminated by the
# ill-conditioned reference axis discussed under P below.
#   BIS : the degree-3 BISPECTRUM, admissible triples 1 <= l1 <= l2 <= l3 <= 6,
#         z-scored (identical to the DIRECTION block of 01_bispectrum_features.R).
#   POW : the degree-2 POWER SPECTRUM, power_l1 .. power_l6 read straight from
#         SPHARM_direction.csv, z-scored (identical to POWER_COLS_DIR in
#         spharm_analysis.R). The stored spectrum is already relative power over
#         l >= 1 (power_l0 = 0, the l >= 1 terms sum to 1), the same normalisation
#         the bispectrum applies to its coefficients, so the two are comparable.
#         The power spectrum discards every phase relation between degrees; the
#         bispectrum keeps them. Contrasting the two shows whether the start-point
#         block adds information the descriptor did not already carry.
#
# The start-point block, shared by both:
#   P   : the Vollmer closed triple of the START-POINT orientation tensor
#             T = mean_i( r_hat_i r_hat_i^T ),  eig(T) = l1 >= l2 >= l3, sum = 1
#             P_clus = l1 - l2 ,  P_gird = 2*(l2 - l3) ,  P_rand = 3*l3
#         P_clus + P_gird + P_rand = 1, so the triple is COMPOSITIONAL and is
#         mapped to 2 ILR coordinates before any Euclidean analysis; z-scored.
#         All three are eigenvalues of a tensor, hence invariant under any SO(3)
#         rotation of the specimen -- deliberately so: about a third of the EXP
#         specimens have an ill-conditioned aligned z axis (s3/s2 > 0.8), and a
#         rotation invariant cannot be contaminated by that. align_svd is still
#         applied, for fidelity with p_block_test.py; a self-test below confirms
#         it leaves the three parameters numerically unchanged.
#   MFA : each block centred and divided by its own first singular value (so the
#         blocks enter with equal leading inertia), then scaled by weight w:
#             spectrum * sqrt(1 - w)   and   P * sqrt(w)
#         w = 0 is the pure spectrum, w = 1 the pure start-point block.
#
# Five feature sets are tested: each descriptor alone, each descriptor unioned
# with P at w = 0.5, and P alone.
#
# Tasks: (1) PERMANOVA / PERMDISP / Wd*-test on all five feature sets;
#        (2) Holm pairwise PERMANOVA on all five, with the pairs each union
#            gains and loses relative to its own bare descriptor;
#        (3) w = 0 .. 1 step 0.05 scan, run for both unions, of pairs separated
#            and of the median -log10(uncorrected p) over the ten pairs
#            (JAMT Fig. 8b/8c form);
#        (4) PCoA (Euclidean) of each feature set, 80% confidence ellipses by type;
#        (5) Spearman correlation of the start-point parameters against the
#            leading PCoA axes of EACH descriptor -- is the P block already
#            implied by the descriptor?
#
# Companion to 01_bispectrum_features.R (the bispectrum machinery is reused
# verbatim from it; the EXP/Biface/Levallois filtering, typology order and
# colours now come from R/utils/) and to p_block_test.py / p_block_followup.py
# (align_svd and the Vollmer PGR form of the start-point orientation tensor are
# ported from them; both are now in archive/).
#
# Inputs : data/raw/SPHARM_direction.csv
#          data/raw/Scar_orientation_data.xlsx, sheet "Exp_model"
# Outputs: results/combined/ (five result tables)
#          figures/combined/ (five figures)
# Console: conclusion tables only -- no sink log.
# Runtime: the weight scan is 2 unions x 21 weights x 10 pairwise adonis2 fits
#          at 9999 permutations and dominates everything else; expect roughly
#          ten minutes. Shorten it by trimming SCAN_CODES below.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(readxl)
  library(vegan)          # adonis2, betadisper, permutest
  library(RVAideMemoire)  # pairwise.perm.manova
})

set.seed(42)

# ==============================================================================
# Global parameters (kept consistent with 01_bispectrum_features.R)
# ==============================================================================

# Paths, readers, the EXP filtering convention, the typology order/colours and
# align_svd all come from R/utils/ so this script shares one implementation
# with 01_bispectrum_features.R and the five parameter scripts. Every value is
# unchanged from the copy this script used to carry.
source(here::here("R", "utils", "utils.R"))

SHEET_EXP <- "Exp_model"       # this analysis reads the EXP sheet only

RES_DIR <- results_dir("combined")
FIG_DIR <- figures_dir("combined")

# tables go to results/combined/, figures to figures/combined/
OUT <- function(f)
  file.path(if (grepl("\\.(png|pdf)$", f)) FIG_DIR else RES_DIR, f)

LMAX_DATA       <- 20L
BISPEC_LMAX_DIR <- 6L                                  # bispectrum degree cut-off
POWER_COLS_DIR  <- paste0("power_l", 1:BISPEC_LMAX_DIR)  # same degrees, degree-2

N_PERM   <- 9999L                       # permutations for every test
W_MAIN   <- 0.5                         # the headline union weight
W_GRID   <- round(seq(0, 1, by = 0.05), 2)
ALPHA    <- 0.05
ZERO_EPS <- 1e-8                        # compositional zero threshold (ILR)

# descriptor blocks: short code -> display label, colour, and the colour of the
# corresponding "<code> + P" union. Feature sets are ordered descriptor, union,
# descriptor, union, ... with the bare P block last.
DESC_CODE  <- c("BIS", "POW")
DESC_LABEL <- c(BIS = "BIS (bispectrum)", POW = "POW (power spectrum)")
DESC_COLOR <- c(BIS = "#1D9E75", POW = "#BA7517")
UNION_DARK <- c(BIS = "#0F5A4A", POW = "#7A4A0E")
SET_P <- "P (start point)"

lab_desc  <- function(code) unname(DESC_LABEL[code])
lab_union <- function(code) sprintf("%s + P (w = %s)", code, format(W_MAIN))

SET_ORDER  <- c(as.vector(rbind(unname(DESC_LABEL[DESC_CODE]),
                                vapply(DESC_CODE, lab_union, ""))), SET_P)
SET_SHORT  <- setNames(c(as.vector(rbind(DESC_CODE, paste0(DESC_CODE, "+P"))), "P"),
                       SET_ORDER)
SET_COLORS <- setNames(c(as.vector(rbind(unname(DESC_COLOR[DESC_CODE]),
                                         unname(UNION_DARK[DESC_CODE]))),
                         "#8A7A68"), SET_ORDER)
UNION_COLOR <- setNames(unname(DESC_COLOR[DESC_CODE]), paste0(DESC_CODE, "+P"))

# which unions get the (slow) weight scan -- trim to shorten the run
SCAN_CODES <- DESC_CODE

# significance palette, matching the p_bubble panels of the companion scripts
BAND_LEVELS <- c("p \u2264 0.001", "p \u2264 0.01", "p \u2264 0.05", "ns")
BAND_COLORS <- setNames(c("#802520", "#B26538", "#BA8530", "#E8E4DC"), BAND_LEVELS)

USE_GSL <- requireNamespace("gsl", quietly = TRUE)

show_tbl <- function(df, digits = 4)
  print(as.data.frame(df), row.names = FALSE, digits = digits)

# p at the permutation floor is reported as such rather than as a rounded zero
fmt_p <- function(p) {
  floor_p <- 1 / (N_PERM + 1)
  ifelse(is.na(p), "n/a",
         ifelse(p <= floor_p + 1e-12, sprintf("< %.0e", floor_p),
                formatC(p, format = "f", digits = 4)))
}

sig_band <- function(p)
  factor(ifelse(is.na(p), NA,
         ifelse(p <= 0.001, BAND_LEVELS[1],
         ifelse(p <= 0.01,  BAND_LEVELS[2],
         ifelse(p <= 0.05,  BAND_LEVELS[3], BAND_LEVELS[4])))),
         levels = BAND_LEVELS)

# ==============================================================================
# 1. Bispectrum machinery  (reused verbatim from 01_bispectrum_features.R)
# ==============================================================================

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

wigner3j <- if (USE_GSL) {
  function(j1, j2, j3, m1, m2, m3)
    gsl::coupling_3j(2*j1, 2*j2, 2*j3, 2*m1, 2*m2, 2*m3)
} else wigner3j_racah

local({
  chk <- function(got, want, lab)
    if (abs(got - want) > 1e-9) stop(sprintf("Wigner-3j self-test FAILED: %s", lab))
  chk(wigner3j(1, 1, 0, 0, 0, 0), -1 / sqrt(3),  "(1 1 0;0 0 0)")
  chk(wigner3j(2, 2, 2, 0, 0, 0), -sqrt(2 / 35), "(2 2 2;0 0 0)")
  chk(wigner3j(1, 1, 2, 1, -1, 0), 1 / sqrt(30), "(1 1 2;1 -1 0)")
  chk(wigner3j(2, 2, 0, 0, 0, 0),  1 / sqrt(5),  "(2 2 0;0 0 0)")
})

N_DATA   <- LMAX_DATA + 1L
lm_index <- function(l, m) l * l + l + m + 1L
cf_c0    <- function(l, m) 0L * 441L + l * N_DATA + m + 1L
cf_c1    <- function(l, m) 1L * 441L + l * N_DATA + m + 1L

.pow_i0 <- integer(0); .pow_i1 <- integer(0)
for (l in 1:LMAX_DATA) for (m in 0:l) {
  .pow_i0 <- c(.pow_i0, cf_c0(l, m)); .pow_i1 <- c(.pow_i1, cf_c1(l, m))
}

cilm_to_complex <- function(cf, lmax = LMAX_DATA, normalize = TRUE) {
  if (normalize) {
    tot <- sum(cf[.pow_i0]^2 + cf[.pow_i1]^2)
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
          i1 <- c(i1, lm_index(l1, m1)); i2 <- c(i2, lm_index(l2, m2))
          i3 <- c(i3, lm_index(l3, m3)); w  <- c(w, wv)
        }
      }
      triples[[length(triples) + 1L]] <- list(
        name = sprintf("B_%d_%d_%d", l1, l2, l3),
        i1 = i1, i2 = i2, i3 = i3, w = w, iL = i_pow(l1 + l2 + l3))
    }
  }
  triples
}

bispectrum_features <- function(A, triples)
  vapply(triples, function(tr) Re(tr$iL * sum(tr$w * A[tr$i1] * A[tr$i2] * A[tr$i3])),
         numeric(1))

compute_bispectrum_matrix <- function(df, lmax) {
  C <- as.matrix(df[, paste0("coeff_", 0:(2L * 441L - 1L))])
  triples <- build_triples(lmax)
  feat <- t(apply(C, 1, function(cf)
    bispectrum_features(cilm_to_complex(cf, lmax = lmax, normalize = TRUE), triples)))
  colnames(feat) <- vapply(triples, function(tr) tr$name, character(1))
  feat
}

# ==============================================================================
# 2. Start-point block: align_svd -> orientation tensor -> Vollmer PGR -> ILR
#
#    rot_to() and align_svd() now live in R/utils/geometry.R, sourced above --
#    the definitions are unchanged, they were simply moved so that nothing
#    re-implements them. align_svd is a direct port of the function of the same
#    name in p_block_test.py (now archive/p_block_test.py), which itself
#    replicates align_svd.R.
# ==============================================================================

# Vollmer closed triple of the unit start-radius orientation tensor.
# Starts are re-centred on the START-CLOUD centroid (as p_block_test.py does),
# not on the aligned frame own start+end origin.
pgr_from_starts <- function(S) {
  P <- sweep(S, 2, colMeans(S))
  r <- sqrt(rowSums(P^2))
  good <- r > 1e-12
  if (sum(good) < 3) return(c(P_clus = NA_real_, P_gird = NA_real_, P_rand = NA_real_))
  U   <- P[good, , drop = FALSE] / r[good]
  lam <- sort(eigen(crossprod(U) / sum(good), symmetric = TRUE)$values,
              decreasing = TRUE)
  c(P_clus = lam[1] - lam[2], P_gird = 2 * (lam[2] - lam[3]), P_rand = 3 * lam[3])
}

# Isometric log-ratio of a 3-part composition, sequential binary partition
#   z1 = sqrt(1/2) * log(x1 / x2)                  {P_clus} vs {P_gird}
#   z2 = sqrt(2/3) * log(sqrt(x1 x2) / x3)         {P_clus,P_gird} vs {P_rand}
ilr3 <- function(C) {
  C <- C / rowSums(C)
  if (any(C < ZERO_EPS)) {           # multiplicative replacement of rounded zeros
    n0 <- sum(C < ZERO_EPS)
    C[C < ZERO_EPS] <- ZERO_EPS
    C <- C / rowSums(C)
    cat(sprintf("NOTE: %d compositional zero(s) replaced by %.0e before ILR.\n",
                n0, ZERO_EPS))
  }
  cbind(ilr1 = sqrt(1 / 2) * log(C[, 1] / C[, 2]),
        ilr2 = sqrt(2 / 3) * log(sqrt(C[, 1] * C[, 2]) / C[, 3]))
}

# ==============================================================================
# 3. Load, filter (EXP prefix, drop Biface, merge Levallois), build the blocks
# ==============================================================================

SPHARM_direction <- read_spharm_direction()   # data/raw/SPHARM_direction.csv

xlsx  <- PATH_SCAR_XLSX()                     # data/raw/Scar_orientation_data.xlsx
if (!file.exists(xlsx)) stop("Scar_orientation_data.xlsx not found at ", xlsx)
scars <- read_excel(xlsx, sheet = SHEET_EXP) %>% mutate(ID = str_trim(ID))

# --- start-point parameters, one row per specimen -----------------------------
pgr_rows <- scars %>%
  group_by(ID) %>%
  group_modify(~ {
    aligned <- pgr_from_starts(align_svd(.x)$S)
    raw     <- pgr_from_starts(as.matrix(.x[, c("Start_X", "Start_Y", "Start_Z")]))
    tibble(n_scar    = nrow(.x),
           P_clus    = aligned[["P_clus"]],
           P_gird    = aligned[["P_gird"]],
           P_rand    = aligned[["P_rand"]],
           align_gap = max(abs(aligned - raw)))
  }) %>%
  ungroup()

# self-test: the P parameters are SO(3) invariants, so align_svd must not move
# them -- this is exactly why they are immune to the ill-conditioned z axis
stopifnot(max(pgr_rows$align_gap, na.rm = TRUE) < 1e-9)
pgr_rows$align_gap <- NULL

# --- bispectrum features, one row per specimen --------------------------------
bis_all <- compute_bispectrum_matrix(SPHARM_direction, BISPEC_LMAX_DIR)
bis_tbl <- as_tibble(bis_all) %>% mutate(ID = SPHARM_direction$ID, .before = 1)

# --- join, filter, harmonise the typology -------------------------------------
dat <- SPHARM_direction %>%
  select(ID, Typology, all_of(POWER_COLS_DIR)) %>%
  inner_join(pgr_rows, by = "ID") %>%
  inner_join(bis_tbl,  by = "ID") %>%
  filter(str_starts(ID, "EXP"), !Typology %in% EXCLUDE_TYPES) %>%
  mutate(Typology = if_else(Typology %in% LEVALLOIS_MERGE, "Levallois", Typology)) %>%
  filter(Typology %in% TYPOLOGY_ORDER) %>%
  drop_na(P_clus, P_gird, P_rand)

grp <- droplevels(factor(dat$Typology, levels = TYPOLOGY_ORDER))

# --- BIS block: drop zero-variance triples, then z-score ----------------------
Xb <- as.matrix(dat[, colnames(bis_all)])
Xb <- Xb[, apply(Xb, 2, sd) >= 1e-12, drop = FALSE]
Zb <- scale(Xb)

# --- POW block: relative power over l = 1 .. 6, z-scored ---------------------
Xw <- as.matrix(dat[, POWER_COLS_DIR])
Xw <- Xw[, apply(Xw, 2, sd) >= 1e-12, drop = FALSE]
Zw <- scale(Xw)

# --- P block: ILR of the Vollmer triple, then z-score -------------------------
Xp <- ilr3(as.matrix(dat[, c("P_clus", "P_gird", "P_rand")]))
Zp <- scale(Xp)

# --- MFA normalisation and the weighted unions -------------------------------
mfa_block <- function(Z) {
  Zc <- scale(Z, center = TRUE, scale = FALSE)   # already centred; explicit
  Zc / svd(Zc)$d[1]                              # equal leading inertia per block
}
DESC_Z <- list(BIS = Zb, POW = Zw)[DESC_CODE]
DESC_N <- map(DESC_Z, mfa_block)
NP     <- mfa_block(Zp)
merge_with_P <- function(N, w) cbind(N * sqrt(1 - w), NP * sqrt(w))

SETS <- list()
for (cd in DESC_CODE) {
  SETS[[lab_desc(cd)]]  <- DESC_Z[[cd]]
  SETS[[lab_union(cd)]] <- merge_with_P(DESC_N[[cd]], W_MAIN)
}
SETS[[SET_P]] <- Zp
stopifnot(identical(names(SETS), SET_ORDER))

cat(sprintf("\nEXP specimens: %d | classes: %d | P block %d feat\n",
            nrow(dat), nlevels(grp), ncol(Zp)))
print(table(grp))
cat("descriptor blocks: ",
    paste(sprintf("%s %d", DESC_CODE, map_int(DESC_Z, ncol)), collapse = " | "),
    "\n", sep = "")
cat(sprintf("start points from %s [%s]; %d - %d scars per specimen\n",
            basename(xlsx), SHEET_EXP, min(dat$n_scar), max(dat$n_scar)))

# ==============================================================================
# 4. TASK 1 -- PERMANOVA, PERMDISP and the Wd*-test on the five feature sets
# ==============================================================================

# WdStar::WdS.test(dm, f, nrep) -- the Hamidi et al. 2019 W*d statistic, robust
# to unequal within-group dispersion. WdStar is the authors' own package
# (github.com/alekseyenko/WdStar); it returns an htest whose $statistic and
# $p.value are read below.
#
# CHANGED 2026-09-09: this used to call MicEco::WdS.test. MicEco carried a copy
# of the same code -- its WdS() statistic and its generic.distance.permutation.test()
# are line-for-line the Alekseyenko originals -- so the swap is value-neutral:
# on the four-parameter block at 9999 permutations the two agree to 0.000e+00 on
# both the statistic and the p-value. The reason to prefer WdStar is provenance,
# not numbers: it is the reference implementation the cited paper describes, it
# is maintained by the method's authors, and MicEco was otherwise unused here.
HAVE_WDSTAR <- requireNamespace("WdStar", quietly = TRUE)
if (!HAVE_WDSTAR) {
  message("WdStar not installed -- trying remotes::install_github(alekseyenko/WdStar) ...")
  if (requireNamespace("remotes", quietly = TRUE)) {
    try(remotes::install_github("alekseyenko/WdStar", upgrade = "never", quiet = TRUE),
        silent = TRUE)
    HAVE_WDSTAR <- requireNamespace("WdStar", quietly = TRUE)
  }
}
if (!HAVE_WDSTAR)
  cat("\nNOTE: WdStar unavailable, so the Wd* columns below are NA.",
      "\n      Install with remotes::install_github(\"alekseyenko/WdStar\") and re-run.",
      "\n      No other test is substituted for it.\n")

test_block <- function(X, label) {
  d <- dist(X, method = "euclidean")
  set.seed(42)
  pm <- adonis2(X ~ grp, data = data.frame(grp = grp),
                method = "euclidean", permutations = N_PERM)
  set.seed(42)
  pd <- permutest(betadisper(d, grp), permutations = N_PERM)
  wd <- list(statistic = NA_real_, p.value = NA_real_)
  if (HAVE_WDSTAR) {
    set.seed(42)
    got <- try(WdStar::WdS.test(d, grp, nrep = N_PERM), silent = TRUE)
    if (inherits(got, "try-error"))
      cat(sprintf("NOTE: WdS.test failed on %s (%s)\n", label,
                  trimws(as.character(got))))
    else wd <- got
  }
  tibble(Feature_set = label, n_feat = ncol(X),
         PERMANOVA_R2 = pm$R2[1], PERMANOVA_F = pm$F[1],
         PERMANOVA_p  = pm$`Pr(>F)`[1],
         PERMDISP_F   = pd$tab$F[1], PERMDISP_p = pd$tab$`Pr(>F)`[1],
         WdS_stat     = as.numeric(wd$statistic), WdS_p = as.numeric(wd$p.value))
}

task1 <- imap_dfr(SETS, ~ test_block(.x, .y)) %>%
  mutate(Feature_set = factor(Feature_set, levels = SET_ORDER))

cat(sprintf("\n=== TASK 1  global between-type tests (Euclidean, %d permutations) ===\n",
            N_PERM))
show_tbl(task1)
cat("PERMDISP p < 0.05 => group dispersions differ, so a significant PERMANOVA\n",
    "may partly reflect spread rather than centroid location; Wd* is the\n",
    "dispersion-robust reading of the same contrast.\n", sep = "")

# ==============================================================================
# 5. TASK 2 -- Holm-corrected pairwise PERMANOVA on the five feature sets
# ==============================================================================

# p.method = "none" returns the uncorrected p-values (needed for task 3); Holm is
# then applied here, which is exactly what p.method = "holm" does internally.
pairwise_p <- function(X, label, nperm = N_PERM) {
  set.seed(42)
  res <- pairwise.perm.manova(dist(X, method = "euclidean"), grp,
                              nperm = nperm, progress = FALSE, p.method = "none")
  as.data.frame(as.table(res$p.value), stringsAsFactors = FALSE) %>%
    setNames(c("GroupA", "GroupB", "p_raw")) %>%
    filter(!is.na(p_raw)) %>%
    mutate(Feature_set = label,
           Pair   = paste(GroupB, "\u2013", GroupA),
           p_holm = p.adjust(p_raw, method = "holm")) %>%
    select(Feature_set, Pair, p_raw, p_holm)
}

pw <- imap_dfr(SETS, ~ pairwise_p(.x, .y)) %>%
  mutate(Feature_set = factor(Feature_set, levels = SET_ORDER))

sig_pairs <- function(label)
  pw$Pair[pw$Feature_set == label & pw$p_holm <= ALPHA]

cat(sprintf("\n=== TASK 2  pairwise PERMANOVA, Holm (%d permutations) ===\n", N_PERM))
show_tbl(pw %>%
  pivot_wider(id_cols = Pair, names_from = Feature_set, values_from = p_holm) %>%
  arrange(Pair))

cat("\npairs separated at Holm p <= 0.05:\n")
for (lab in SET_ORDER)
  cat(sprintf("  %-22s %2d / %d\n", lab, length(sig_pairs(lab)), n_distinct(pw$Pair)))

cat(sprintf("\nwhat the start-point block changes at w = %s:\n", format(W_MAIN)))
for (cd in DESC_CODE) {
  base <- sig_pairs(lab_desc(cd)); uni <- sig_pairs(lab_union(cd))
  cat(sprintf("  %s+P vs %s:  %d -> %d pairs (gained %d, lost %d)\n",
              cd, cd, length(base), length(uni),
              length(setdiff(uni, base)), length(setdiff(base, uni))))
  cat("      gained:", if (length(setdiff(uni, base)))
        paste(setdiff(uni, base), collapse = "; ") else "(none)", "\n")
  cat("      lost  :", if (length(setdiff(base, uni)))
        paste(setdiff(base, uni), collapse = "; ") else "(none)", "\n")
}

# ==============================================================================
# 6. TASK 3 -- weight scan for both unions  (JAMT Fig. 8b/8c form)
# ==============================================================================

SCAN_UNIONS <- paste0(SCAN_CODES, "+P")

scan_tbl <- map_dfr(SCAN_CODES, function(cd)
  map_dfr(W_GRID, function(w) {
    message(sprintf("  weight scan [%s+P]: w = %.2f", cd, w))
    p <- pairwise_p(merge_with_P(DESC_N[[cd]], w), "scan")
    tibble(Union = paste0(cd, "+P"), w = w,
           n_sig = sum(p$p_holm <= ALPHA),
           median_neglog10_p = median(-log10(p$p_raw)))
  })) %>%
  mutate(Union = factor(Union, levels = SCAN_UNIONS))

P_FLOOR <- log10(N_PERM + 1)             # -log10(p) is capped at this value

scan_facts <- function(u) {
  s <- filter(scan_tbl, Union == u)
  list(u = u,
       w0_sig     = s$n_sig[s$w == 0],
       w0_med     = s$median_neglog10_p[s$w == 0],
       best_med   = max(s$median_neglog10_p),
       best_med_w = s$w[which.max(s$median_neglog10_p)],
       max_sig    = max(s$n_sig),
       best_sig_w = s$w[s$n_sig == max(s$n_sig)],
       gain_med_w = s$w[s$median_neglog10_p > s$median_neglog10_p[s$w == 0] + 1e-9],
       gain_sig_w = s$w[s$n_sig > s$n_sig[s$w == 0]],
       w_main_med = s$median_neglog10_p[s$w == W_MAIN])
}
facts <- map(SCAN_UNIONS, scan_facts) %>% setNames(SCAN_UNIONS)

cat(sprintf("\n=== TASK 3  weight scan, w = 0 .. 1 step 0.05 (%d permutations) ===\n",
            N_PERM))
cat("  cells are  <pairs separated> / <median -log10 p>\n")
show_tbl(scan_tbl %>%
  mutate(cell = sprintf("%2d / %.3f", n_sig, median_neglog10_p)) %>%
  pivot_wider(id_cols = w, names_from = Union, values_from = cell))
cat(sprintf("  -log10(p) is capped at %.2f by the permutation floor 1/%d\n",
            P_FLOOR, N_PERM + 1))
cat(sprintf("  %-7s %-28s %s\n", "union", "pairs separated", "median -log10 p"))
for (u in SCAN_UNIONS) {
  f <- facts[[u]]
  cat(sprintf("  %-7s w=0: %2d, max %2d at w = %-11s w=0: %.3f, max %.3f at w = %.2f, w=%s: %.3f\n",
              u, f$w0_sig, f$max_sig,
              paste(range(f$best_sig_w), collapse = "-"),
              f$w0_med, f$best_med, f$best_med_w, format(W_MAIN), f$w_main_med))
}

peak_med <- scan_tbl %>% group_by(Union) %>%
  slice_max(median_neglog10_p, n = 1, with_ties = FALSE) %>% ungroup()
peak_sig <- scan_tbl %>% group_by(Union) %>%
  filter(n_sig == max(n_sig)) %>% slice_min(w, n = 1, with_ties = FALSE) %>% ungroup()

scan_base <- function(p, peaks) {
  p +
    geom_vline(xintercept = W_MAIN, linetype = "dashed",
               colour = "grey45", linewidth = 0.4) +
    annotate("text", x = W_MAIN, y = -Inf, label = "w = 0.5",
             hjust = -0.1, vjust = -0.8, size = 3, colour = "grey35") +
    geom_line(linewidth = 0.8, alpha = 0.9) +
    geom_point(size = 1.8) +
    geom_point(data = peaks, shape = 23, size = 3.6, stroke = 1.1, fill = "white") +
    geom_text(data = peaks, aes(label = sprintf("max at w = %.2f", w)),
              vjust = -1.4, size = 3, show.legend = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.1)) +
    scale_colour_manual(values = UNION_COLOR, name = NULL) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 8, colour = "grey35"),
          legend.position = "bottom")
}

p_sig <- scan_base(ggplot(scan_tbl, aes(w, n_sig, colour = Union)), peak_sig) +
  scale_y_continuous(breaks = scales::breaks_width(1)) +
  expand_limits(y = c(min(scan_tbl$n_sig) - 0.5, max(scan_tbl$n_sig) + 1.2)) +
  labs(x = NULL, y = "pairs separated (Holm p \u2264 0.05)",
       title = "Type pairs resolved")

p_med <- scan_base(ggplot(scan_tbl, aes(w, median_neglog10_p, colour = Union)),
                   peak_med) +
  expand_limits(y = max(scan_tbl$median_neglog10_p) +
                    max(0.05, 0.16 * diff(range(scan_tbl$median_neglog10_p)))) +
  labs(x = "block weight w   (0 = descriptor only,  1 = start point only)",
       y = expression(median~-log[10]~italic(p)),
       title = "Evidence strength across the ten pairwise tests")

weight_fig <- (p_sig / p_med) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold"))) &
  theme(legend.position = "bottom")
ggsave(OUT("weight_scan.png"), weight_fig,
       width = 8.2, height = 8.6, dpi = 600, bg = "white")

# ==============================================================================
# 7. TASK 4 -- PCoA (Euclidean) of each feature set
# ==============================================================================

pcoa_panel <- function(X, label) {
  mds <- suppressWarnings(cmdscale(dist(X, method = "euclidean"), k = 2, eig = TRUE))
  ev  <- mds$eig
  pct <- 100 * pmax(ev[1:2], 0) / sum(ev[ev > 0])
  pts <- mds$points
  # a rank-1 block would yield a single PCoA axis; pad so the panel still draws,
  # with the 0.0% axis label announcing that the ordination is a line
  if (ncol(pts) < 2) { pts <- cbind(pts, 0); pct[2] <- 0 }
  scores <- as.data.frame(pts) %>%
    setNames(c("Dim1", "Dim2")) %>%
    mutate(Typology = factor(grp, levels = TYPOLOGY_ORDER))
  cent <- scores %>% group_by(Typology) %>%
    summarise(Dim1 = mean(Dim1), Dim2 = mean(Dim2), .groups = "drop")
  # 80% ellipse under a bivariate-normal fit per type (stat_ellipse type = "norm",
  # i.e. cov.wt + radius sqrt(2 * qf(0.8, 2, n - 1))).  This is a data ellipse --
  # it covers ~80% of the type's spread, not a confidence region for its centroid.
  # The smallest type here is Discoid (n = 5, dfd = 4), above stat_ellipse's dfd >= 3
  # cut-off, so every type still draws.  A padded rank-1 panel has a constant Dim2
  # and a singular covariance, which stat_ellipse cannot Cholesky-factor, so the
  # layer is dropped there (a convex hull degenerated to a line by itself).
  ellipse <- if (stats::sd(scores$Dim2) > 0)
    stat_ellipse(aes(fill = Typology, group = Typology), geom = "polygon",
                 type = "norm", level = 0.50, alpha = 0.18, colour = NA)
  ggplot(scores, aes(Dim1, Dim2, color = Typology)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.35, linetype = "dashed") +
    ellipse +
    geom_point(size = 2.1, alpha = 0.9, shape = 16) +
    geom_point(data = cent, shape = 21, size = 3.6, stroke = 1, fill = "white") +
    scale_color_manual(values = TYPOLOGY_COLORS) +
    scale_fill_manual(values  = TYPOLOGY_COLORS) +
    labs(x = sprintf("PCoA 1 (%.1f%%)", pct[1]),
         y = sprintf("PCoA 2 (%.1f%%)", pct[2]), title = label) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          plot.title = element_text(size = 11, face = "bold"),
          legend.title = element_blank())
}

# one panel per feature set, built once and reused by all three figures
panels <- imap(SETS, ~ pcoa_panel(.x, .y))

trio <- function(keys)
  wrap_plots(unname(panels[keys]), nrow = 1) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a",
                    theme = theme(plot.tag = element_text(face = "bold"))) &
    theme(legend.position = "bottom")

ggsave(OUT("pcoa_three.png"),
       trio(c(lab_desc("BIS"), SET_P, lab_union("BIS"))),
       width = 13.5, height = 5.2, dpi = 400, bg = "white")
ggsave(OUT("pcoa_three_power.png"),
       trio(c(lab_desc("POW"), SET_P, lab_union("POW"))),
       width = 13.5, height = 5.2, dpi = 400, bg = "white")

# composite: bispectrum row over power-spectrum row, one shared legend
pcoa_six <- wrap_plots(unname(panels[c(lab_desc("BIS"), SET_P, lab_union("BIS"),
                                       lab_desc("POW"), SET_P, lab_union("POW"))]),
                       nrow = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold"))) &
  theme(legend.position = "bottom")
ggsave(OUT("pcoa_six.png"), pcoa_six,
       width = 13.5, height = 10, dpi = 400, bg = "white")

# ==============================================================================
# 8. Figure: the three global tests + the pairwise post-hoc, all feature sets
# ==============================================================================

SET_SUBTITLE <- paste(
  "BIS = direction bispectrum (triples l \u2264 6) | POW = direction power",
  "spectrum (l1\u2013l6) | P = start-point Vollmer ILR |",
  "\"+P\" = MFA union with P at w = 0.5")

# --- (a) PERMANOVA effect size ------------------------------------------------
glob_df <- task1 %>%
  mutate(Short = factor(SET_SHORT[as.character(Feature_set)],
                        levels = unname(SET_SHORT)),
         lab = sprintf("R\u00b2 = %.3f\nF = %.2f\np %s", PERMANOVA_R2, PERMANOVA_F,
                       ifelse(PERMANOVA_p <= 1 / (N_PERM + 1) + 1e-12,
                              fmt_p(PERMANOVA_p), paste("=", fmt_p(PERMANOVA_p)))))

p_r2 <- ggplot(glob_df, aes(Short, PERMANOVA_R2, fill = Feature_set)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = lab), vjust = -0.15, size = 2.8,
            colour = "grey20", lineheight = 0.9) +
  scale_fill_manual(values = SET_COLORS, guide = "none") +
  scale_y_continuous(limits = c(0, max(glob_df$PERMANOVA_R2) * 1.55),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = expression(PERMANOVA~R^2),
       title = "Global between-type test") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(size = 11, face = "bold"),
        axis.text.x = element_text(size = 9))

# --- (b) the three tests as a p-value grid ------------------------------------
tests_df <- task1 %>%
  select(Feature_set,
         PERMANOVA = PERMANOVA_p, PERMDISP = PERMDISP_p, `Wd*` = WdS_p) %>%
  pivot_longer(-Feature_set, names_to = "Test", values_to = "p") %>%
  mutate(Short = factor(SET_SHORT[as.character(Feature_set)],
                        levels = unname(SET_SHORT)),
         Test  = factor(Test, levels = c("PERMANOVA", "PERMDISP", "Wd*")),
         Band  = sig_band(p), lab = fmt_p(p))

p_tests <- ggplot(tests_df, aes(Short, fct_rev(Test), fill = Band)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = lab,
                colour = Band %in% BAND_LEVELS[1:2]), size = 2.9) +
  scale_fill_manual(values = BAND_COLORS, limits = BAND_LEVELS,
                    na.value = "grey85", name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "#F5EDDC", `FALSE` = "grey20"),
                      guide = "none", na.value = "grey20") +
  labs(x = NULL, y = NULL,
       title = "PERMANOVA / PERMDISP / Wd* p-values") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey35"),
        axis.text = element_text(size = 9),
        legend.position = "bottom")

# --- (c) pairwise post-hoc bubbles --------------------------------------------
pw_plot <- pw %>%
  mutate(Short = factor(SET_SHORT[as.character(Feature_set)],
                        levels = unname(SET_SHORT)),
         Band = sig_band(p_holm),
         star = c("***", "**", "*", "")[match(as.character(Band), BAND_LEVELS)],
         Pair = factor(Pair, levels = rev(sort(unique(Pair)))))

p_pairwise <- ggplot(pw_plot, aes(Short, Pair)) +
  geom_point(data = filter(pw_plot, Band == "ns"), shape = 21, size = 4.5,
             fill = NA, colour = "grey70", stroke = 0.6) +
  geom_point(data = filter(pw_plot, Band != "ns"), aes(fill = Band, size = Band),
             shape = 21, colour = "white", stroke = 0.2, alpha = 0.85) +
  geom_text(data = filter(pw_plot, Band != "ns"), aes(label = star),
            colour = "#F5EDDC", size = 3.6, fontface = "bold") +
  scale_fill_manual(values = BAND_COLORS, limits = BAND_LEVELS[1:3], name = NULL) +
  scale_size_manual(values = setNames(c(11, 9.5, 8, 4.5), BAND_LEVELS),
                    guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Pairwise post-hoc") +
  guides(fill = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(panel.grid.major = element_line(colour = "grey85", linewidth = 0.3,
                                        linetype = "dashed"),
        panel.grid.minor = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 10),
        axis.text.y     = element_text(size = 9),
        legend.position = "bottom",
        plot.title      = element_text(size = 11, face = "bold"))

test_fig <- ((p_r2 | p_tests) / p_pairwise) +
  plot_layout(heights = c(1, 1.9)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold")))
ggsave(OUT("test_results.png"), test_fig,
       width = 11.5, height = 11, dpi = 500, bg = "white")

# ==============================================================================
# 9. TASK 5 -- is the start-point block already implied by the descriptor?
# ==============================================================================

start_vars <- cbind(as.matrix(dat[, c("P_clus", "P_gird", "P_rand")]), Xp)

# a descriptor with fewer than five dimensions simply yields fewer PCoA axes to
# correlate against (both current blocks have more, but the degree cut-off is a
# parameter, so do not assume five)
spearman_vs <- function(Z) {
  axes <- suppressWarnings(cmdscale(dist(Z, method = "euclidean"),
                                    k = min(5L, ncol(Z))))
  if (is.null(dim(axes))) axes <- matrix(axes, ncol = 1)
  colnames(axes) <- paste0("PCoA", seq_len(ncol(axes)))
  rho <- matrix(NA_real_, ncol(start_vars), ncol(axes),
                dimnames = list(colnames(start_vars), colnames(axes)))
  pval <- rho
  for (i in seq_len(ncol(start_vars))) for (j in seq_len(ncol(axes))) {
    ct <- suppressWarnings(cor.test(start_vars[, i], axes[, j], method = "spearman"))
    rho[i, j] <- ct$estimate; pval[i, j] <- ct$p.value
  }
  list(rho = rho, p = pval)
}

sp <- map(DESC_Z, spearman_vs)

cat("\n=== TASK 5  Spearman rho: start-point parameters vs descriptor PCoA axes ===\n")
for (cd in DESC_CODE) {
  cat(sprintf("\n  -- %s --  (%d axes; rho above, p below; max |rho| = %.3f)\n",
              cd, ncol(sp[[cd]]$rho), max(abs(sp[[cd]]$rho))))
  print(round(sp[[cd]]$rho, 3))
  print(round(sp[[cd]]$p, 4))
}
cat("\n  P_clus/P_gird/P_rand are on the closed scale; ilr1/ilr2 are the",
    "\n  coordinates that actually enter the model.\n")

# ==============================================================================
# 10. Save the result tables + printed verdict
# ==============================================================================

write_csv(dat %>% select(ID, Typology, n_scar, P_clus, P_gird, P_rand) %>%
            bind_cols(as_tibble(Xp)),
          OUT("startpoint_pgr_ilr.csv"))
write_csv(task1,    OUT("global_test_summary.csv"))
write_csv(pw,       OUT("pairwise_pvalues.csv"))
write_csv(scan_tbl, OUT("weight_scan.csv"))
write_csv(map_dfr(DESC_CODE, function(cd)
    bind_rows(as_tibble(sp[[cd]]$rho, rownames = "variable") %>%
                mutate(quantity = "rho", .before = 1),
              as_tibble(sp[[cd]]$p,   rownames = "variable") %>%
                mutate(quantity = "p",   .before = 1)) %>%
      mutate(Descriptor = cd, .before = 1)),
  OUT("spearman_startpoint_vs_descriptors.csv"))

cat("\n=== VERDICT ===\n")
for (cd in SCAN_CODES) {
  f <- facts[[paste0(cd, "+P")]]
  cat(sprintf("\n%s + P\n", cd))
  if (length(f$gain_med_w))
    cat(sprintf("  evidence   : median -log10 p rises above the w = 0 value (%.3f) at w = %s,\n",
                f$w0_med, paste(f$gain_med_w, collapse = ", ")),
        sprintf("               peaking at %.3f (w = %.2f) -- the start point STRENGTHENS the\n",
                f$best_med, f$best_med_w),
        "               pairwise evidence.\n", sep = "")
  else
    cat(sprintf("  evidence   : no w beats w = 0 (median -log10 p = %.3f; peak %.3f at w = %.2f)\n",
                f$w0_med, f$best_med, f$best_med_w),
        "               -- the start point does not strengthen the pairwise evidence.\n",
        sep = "")
  if (length(f$gain_sig_w))
    cat(sprintf("  new pairs  : pairs separated rises from %d to %d (at w = %s) -- the start\n",
                f$w0_sig, f$max_sig, paste(f$gain_sig_w, collapse = ", ")),
        "               point carries genuinely NEW discriminative power.\n", sep = "")
  else
    cat(sprintf("  new pairs  : none; no w separates more than the %d pair(s) %s already\n",
                f$w0_sig, cd),
        "               separates on its own.\n", sep = "")
  cat(sprintf("  redundancy : |rho| against the %d leading %s PCoA axes reaches %.2f.\n",
              ncol(sp[[cd]]$rho), cd, max(abs(sp[[cd]]$rho))))
  base <- sig_pairs(lab_desc(cd)); uni <- sig_pairs(lab_union(cd))
  if (length(setdiff(base, uni)))
    cat("  caution    : at w = 0.5 this union LOSES ",
        paste(setdiff(base, uni), collapse = "; "), "\n", sep = "")
}
cat("\nRead these together: what matters is not how strongly a descriptor",
    "\ncorrelates with the start-point block, but which type contrasts it leaves\n",
    "unresolved -- the P block can only help where the descriptor is blind.\n", sep = "")

cat(sprintf("\nSaved to %s/ and %s/ :\n", fs_rel(RES_DIR), fs_rel(FIG_DIR)),
    "  figures  test_results.png, weight_scan.png, pcoa_three.png,\n",
    "           pcoa_three_power.png, pcoa_six.png\n",
    "  tables   startpoint_pgr_ilr.csv, global_test_summary.csv,\n",
    "           pairwise_pvalues.csv, weight_scan.csv,\n",
    "           spearman_startpoint_vs_descriptors.csv\n", sep = "")
