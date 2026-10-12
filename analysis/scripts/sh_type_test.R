# sh_type_test.R -- do the five EXP core types differ in the pair-mean spectrum
# (11 features: dir_1..dir_6, start_2..start_6; R/pair_mean.R), and does the
# difference go beyond the rarefied SPI, ER and IR? On the 58 EXP cores,
# Euclidean distances, N_PERM permutations.
#   overall: partial dbRDA conditioned on the rarefied indices and dbRDA alone;
#     residual dispersion (betadisper) on the covariate residuals; W*d after the
#     rarefied indices (Freedman-Lane, and WdS.test on the residuals); W*d of
#     the types alone
#   split: directions 3-6 (dir_3..dir_6) and starts 2-6 (start_2..start_6),
#     each W*d after the rarefied indices (Freedman-Lane, and on the residuals)
#   pairwise: the 10 pairs of types, two-group W*d without covariates
#     (Freedman-Lane with an intercept-only design), Holm over the 10 pairs
# Rarefied indices: rarefied_indices(m = 3) with its default seed.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/sh_type_test/pm_type_test.csv, pm_type_pairwise.csv
# Seed  : SEED + 3500 before every permutation test of the overall and split
#         tests; SEED + 3600 + pair index for the permutations of each pair

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(vegan))
OUT <- "sh_type_test"
SEED_T <- SEED + 3500L

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(length(ids) == 58L, all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)))
X <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
              numeric(length(PM_FEATURES))))
rar <- do.call(rbind, lapply(ids, function(i) rarefied_indices(list(v_hat = specs[[i]]$v_hat), m = 3L)))
dat <- data.frame(Typology = droplevels(meta$Typology), rarefied_SPI = rar$rarefied_SPI,
                  rarefied_ER = rar$rarefied_ER, rarefied_IR = rar$rarefied_IR)
COVS <- c("rarefied_SPI", "rarefied_ER", "rarefied_IR")
stopifnot(!anyNA(X), !anyNA(dat))
HQ <- qr(cbind(1, as.matrix(dat[, COVS])))

QUANT <- c("rarefied SPI, ER, IR, share of total inertia",
           "Typology | rarefied SPI, ER, IR, share of total (semi-partial)",
           "Typology | rarefied SPI, ER, IR, share of what they leave (partial)",
           "Typology | rarefied SPI, ER, IR, F", "Typology | rarefied SPI, ER, IR, p",
           "Typology alone, share of total", "Typology alone, F", "Typology alone, p",
           "residual dispersion (betadisper), F", "residual dispersion (betadisper), p",
           "W*d | rarefied SPI, ER, IR, statistic", "W*d | rarefied SPI, ER, IR, p (Freedman-Lane)",
           "W*d | rarefied SPI, ER, IR, p (plain, WdS.test on residuals)",
           "W*d Typology alone, statistic", "W*d Typology alone, p")
WD_COV <- QUANT[11:13]

# W*d of the types after the rarefied indices: statistic, Freedman-Lane p,
# WdS.test p on the residuals
wd_cov <- function(X) {
  R_res <- qr.resid(HQ, X)
  wd_obs <- WdStar::WdS(stats::dist(R_res), dat$Typology)
  set.seed(SEED_T)
  wd_perm <- vapply(seq_len(N_PERM), function(b)
    WdStar::WdS(stats::dist(qr.resid(HQ, R_res[sample.int(nrow(R_res)), , drop = FALSE])), dat$Typology), 1)
  set.seed(SEED_T); wd_plain <- WdStar::WdS.test(stats::dist(R_res), dat$Typology, nrep = N_PERM)
  c(wd_obs, (1 + sum(wd_perm >= wd_obs)) / (N_PERM + 1), as.numeric(wd_plain$p.value))
}

type_test <- function(X) {
  m_part <- dbrda(X ~ Typology + Condition(rarefied_SPI + rarefied_ER + rarefied_IR), data = dat,
                  distance = "euclidean")
  m_type <- dbrda(X ~ Typology, data = dat, distance = "euclidean")
  set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
  set.seed(SEED_T); a_type <- anova(m_type, permutations = N_PERM)
  tot <- m_part$tot.chi; cond <- m_part$pCCA$tot.chi; typ <- m_part$CCA$tot.chi
  R_res <- qr.resid(HQ, X)
  set.seed(SEED_T); pdt <- permutest(betadisper(stats::dist(R_res), dat$Typology), permutations = N_PERM)
  set.seed(SEED_T); wd_type <- WdStar::WdS.test(stats::dist(X), dat$Typology, nrep = N_PERM)
  c(cond / tot, typ / tot, typ / (tot - cond), a_part$F[1], a_part$`Pr(>F)`[1],
    m_type$CCA$tot.chi / tot, a_type$F[1], a_type$`Pr(>F)`[1], pdt$tab$F[1], pdt$tab$`Pr(>F)`[1],
    wd_cov(X), as.numeric(wd_type$statistic), as.numeric(wd_type$p.value))
}

SPLIT <- list("directions 3-6 (dir_3..dir_6)" = paste0("dir_", 3:6),
              "starts 2-6 (start_2..start_6)" = paste0("start_", 2:6))
tab <- rbind(
  data.frame(features = "all 11 (dir_1..dir_6, start_2..start_6)", quantity = QUANT, value = type_test(X)),
  do.call(rbind, lapply(names(SPLIT), function(s)
    data.frame(features = s, quantity = paste0(s, ": ", WD_COV), value = wd_cov(X[, SPLIT[[s]], drop = FALSE])))))
save_result(tab, "pm_type_test.csv", OUT)

# ---- pairwise ----------------------------------------------------------------------
typ <- dat$Typology
pairs <- utils::combn(levels(typ), 2)
pw <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
  a <- pairs[1, k]; b <- pairs[2, k]
  sel <- typ %in% c(a, b); g1 <- typ[sel] == a
  set.seed(SEED + 3600L + k); perms <- replicate(N_PERM, sample.int(sum(sel)))
  r <- fl_p(X[sel, , drop = FALSE], matrix(1, sum(sel), 1), g1, perms)
  data.frame(pair = paste(a, "-", b), n_a = sum(g1), n_b = sum(!g1), stat = r[["stat"]], p = r[["p"]])
}))
pw$p_holm <- stats::p.adjust(pw$p, "holm")
stopifnot(nrow(pw) == 10L)
save_result(pw, "pm_type_pairwise.csv", OUT)

print(tab, digits = 4, row.names = FALSE)
print(pw, digits = 4, row.names = FALSE)
cat(sprintf("  pairs with Holm p <= 0.05: %d of %d\n", sum(pw$p_holm <= 0.05), nrow(pw)))