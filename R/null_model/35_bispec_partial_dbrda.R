# R/null_model/35_bispec_partial_dbrda.R
# -----------------------------------------------------------------------------
# Does the bispectrum still separate the reduction types once the scar count
# and SPI, ER and IR are taken out?
#
# The bispectrum pools all the directional information, part of which the
# three direction parameters already read. A partial test removes what n and
# the three parameters explain and asks whether Typology explains any of the
# rest. If it does, the bispectrum carries information the three do not.
#
# FEATURES -- exactly those of the stage-33 verdicts: the 28 non-zero triples to
# l = 6, closed form with the kappa = 50 resampling factor, NOT normalised to
# unit power. The features of each core are recomputed here through the same
# path and checked against 33 by reproducing its D^2 on every core. Then:
#   z     = (x - mean_null(n)) / sd_null(n)   the own n of the core, from the
#                                             fits of stage 32
#   slog  = sign(z) * log(1 + |z|)            unidirectional cores sit 10^4
#                                             SD out; untransformed they would
#                                             dominate every distance
# The 28 slog values enter a Euclidean distance as they are.
#
# COVARIATES, raw values: n (scars entering the computation), SPI, ER, IR
# (fabric.csv). CPI and PRA exist only on the 26 peripheral cores and are left
# out.
#
# GROUPS: the 5 merged types, 58 EXP cores.
#
# TESTS
#   partial   dbrda(X ~ Typology + Condition(n + SPI + ER + IR)),
#             Euclidean; anova(), 9999 permutations, vegan's default
#             reduced-model permutation
#   reference dbrda(X ~ Typology), the same, no conditioning
#   dispersion  each feature regressed on the four covariates (with intercept),
#             betadisper() on the Euclidean distances of the residuals,
#             permutest(), 9999 permutations
#   W*d       the dispersion-robust Welch-type test (WdStar) on the same
#             residuals, Freedman-Lane and plain; see its section below
#
# Proportions are of the total inertia. The partial model's Typology share is
# given both ways: of the total (semi-partial) and of what the covariates leave
# (partial).
#
# PERMUTATIONS: N_PERM (R/utils/settings.R), each test from the seed SEED + 3500.
#
# Input : data/raw/Scar_orientation_data.xlsx
#         results/null_model/bispec_null_fits.rds (32)
#         results/verdicts/bispectrum_verdicts.csv (33, the D^2 check)
#         results/params/fabric.csv
# Output: results/null_model/bispec_zlog_features.csv
#         results/null_model/bispec_partial_dbrda.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "bispec_common.R"))

suppressPackageStartupMessages(library(vegan))

t0 <- proc.time()[["elapsed"]]

SEED_T <- SEED + 3500L

fits <- readRDS(NULL_DIR("bispec_null_fits.rds"))
stopifnot(identical(fits$features, FEATURES))
WEIGHT <- fits$weight

# --- the 58 cores and their features, as in 33 -----------------------------------------
specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, `[[`, "", "Typology")))
ids  <- meta$ID
n_of <- vapply(ids, function(i) specs[[i]]$n_kept, 1L)
stopifnot(length(ids) == 58L, nlevels(droplevels(meta$Typology)) == 5L)

X_raw <- do.call(rbind, lapply(ids, function(i) core_features(specs[[i]]$v_hat, WEIGHT)))

# identical to 33: its D^2 must come back on every core
v33 <- utils::read.csv(here::here("results", "verdicts", "bispectrum_verdicts.csv"))
d2  <- vapply(seq_along(ids), function(r)
  mahal2(X_raw[r, , drop = FALSE], fits$fits[[as.character(n_of[[r]])]]), 1)
d2_33 <- v33$D2[match(ids, v33$ID)]
if (anyNA(d2_33) || max(abs(d2 - d2_33) / d2_33) > 1e-10)
  stop("features differ from those of the stage-33 verdicts")

Z <- t(vapply(seq_along(ids), function(r) {
  f <- fits$fits[[as.character(n_of[[r]])]]
  (X_raw[r, ] - f$mean) / f$sd
}, numeric(length(FEATURES))))
X <- sign(Z) * log1p(abs(Z))
colnames(X) <- FEATURES

# --- covariates ----------------------------------------------------------------------------
.rdp <- function(f) readr::read_csv(here::here("results", "params", f), show_col_types = FALSE)
fab <- .rdp("fabric.csv")
dat <- data.frame(Typology = droplevels(meta$Typology), n_scar = as.numeric(n_of),
                  SPI   = fab$SPI[match(ids, fab$ID)],
                  ER = fab$ER[match(ids, fab$ID)],
                  IR   = fab$IR[match(ids, fab$ID)])
COVS <- c("n_scar", "SPI", "ER", "IR")
stopifnot(!anyNA(dat), all(fab$n_used[match(ids, fab$ID)] == n_of))

readr::write_csv(dplyr::bind_cols(tibble::tibble(ID = ids), dat, tibble::as_tibble(X)),
                 NULL_DIR("bispec_zlog_features.csv"))

# --- partial dbRDA and the unconditioned reference ----------------------------------------------
m_part <- dbrda(X ~ Typology + Condition(n_scar + SPI + ER + IR),
                data = dat, distance = "euclidean")
m_type <- dbrda(X ~ Typology, data = dat, distance = "euclidean")
set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
set.seed(SEED_T); a_type <- anova(m_type, permutations = N_PERM)

tot  <- m_part$tot.chi
cond <- m_part$pCCA$tot.chi
typ  <- m_part$CCA$tot.chi
stopifnot(isTRUE(all.equal(tot, m_type$tot.chi)))

# --- dispersion of the covariate residuals ----------------------------------------------------
R_res <- stats::lm.fit(cbind(1, as.matrix(dat[, COVS])), X)$residuals
set.seed(SEED_T)
bd  <- betadisper(stats::dist(R_res), dat$Typology)
pdt <- permutest(bd, permutations = N_PERM)

# --- the Welch-type W*d test (WdStar), added 2026-09-28 ------------------------------------------
# The residual dispersions differ by type (above), so the partial F may partly
# reflect spread rather than location. W*d (Hamidi et al. 2019) is the
# dispersion-robust counterpart. WdStar takes a distance matrix and a factor
# only -- no covariates -- so the partial version is built on the residuals R_res
# of the four-covariate regression, two ways:
#   Freedman-Lane  permute the rows of R_res (the reduced-model residuals), add
#                  back the reduced-model fit, re-residualise on the covariates,
#                  recompute WdS(). The fit is annihilated, so the permuted
#                  statistic is WdS on (I - H) P R_res. The standard permutation
#                  for a partial test; primary.
#   plain          WdStar::WdS.test() on dist(R_res), labels permuted freely.
#                  Ignores that residuals are not exactly exchangeable.
# plus W*d on the unconditioned features as the reference.
HQ <- qr(cbind(1, as.matrix(dat[, COVS])))
wd_obs <- WdStar::WdS(stats::dist(R_res), dat$Typology)
set.seed(SEED_T)
wd_perm <- vapply(seq_len(N_PERM), function(b)
  WdStar::WdS(stats::dist(qr.resid(HQ, R_res[sample.int(nrow(R_res)), , drop = FALSE])),
              dat$Typology), 1)
wd_fl_p <- (1 + sum(wd_perm >= wd_obs)) / (N_PERM + 1)
set.seed(SEED_T); wd_plain <- WdStar::WdS.test(stats::dist(R_res), dat$Typology, nrep = N_PERM)
set.seed(SEED_T); wd_type  <- WdStar::WdS.test(stats::dist(X), dat$Typology, nrep = N_PERM)
stopifnot(isTRUE(all.equal(as.numeric(wd_plain$statistic), as.numeric(wd_obs))))

res <- tibble::tibble(
  quantity = c("covariates, share of total inertia",
               "Typology | covariates, share of total (semi-partial)",
               "Typology | covariates, share of what covariates leave (partial)",
               "Typology | covariates, F", "Typology | covariates, p",
               "Typology alone, share of total", "Typology alone, F", "Typology alone, p",
               "residual dispersion (betadisper), F", "residual dispersion (betadisper), p",
               "W*d | covariates, statistic",
               "W*d | covariates, p (Freedman-Lane)",
               "W*d | covariates, p (plain, WdS.test on residuals)",
               "W*d Typology alone, statistic", "W*d Typology alone, p"),
  value = c(cond / tot, typ / tot, typ / (tot - cond),
            a_part$F[1], a_part$`Pr(>F)`[1],
            m_type$CCA$tot.chi / tot, a_type$F[1], a_type$`Pr(>F)`[1],
            pdt$tab$F[1], pdt$tab$`Pr(>F)`[1],
            wd_obs, wd_fl_p, as.numeric(wd_plain$p.value),
            as.numeric(wd_type$statistic), as.numeric(wd_type$p.value)))
readr::write_csv(res, NULL_DIR("bispec_partial_dbrda.csv"))

# --- report ---------------------------------------------------------------------------------------
cat("=== partial tests, bispectrum (28 features, z vs own-n null, signed log) ===\n")
cat(sprintf("  58 EXP cores, 5 types; covariates n, SPI, ER, IR; %d permutations\n",
            N_PERM))
cat("  features reproduce the D^2 of stage 33 on every core\n\n")
print(a_part)
cat("\n  reference, no conditioning:\n")
print(a_type)
cat("\n  residual dispersion:\n"); print(pdt$tab)
cat("\n"); print(as.data.frame(res), row.names = FALSE, digits = 4)
cat(sprintf("  wrote %s\n  wrote %s\n", fs_rel(NULL_DIR("bispec_zlog_features.csv")),
            fs_rel(NULL_DIR("bispec_partial_dbrda.csv"))))
cat(sprintf("  35 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
