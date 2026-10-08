# sh_type_test.R -- does core type still explain F2 (direction + start-position
# power spectrum, 12 features, each z against random cores of the same n,
# signed log) after n, SPI, ER and IR? On the 58 EXP cores: partial dbRDA and
# dbRDA alone, residual dispersion (betadisper) on the covariate residuals,
# W*d after the covariates (Freedman-Lane) and on the residuals, W*d of the
# types alone. Euclidean distances, N_PERM permutations.
#
# Input : data/raw/Scar_orientation_data.xlsx, results/fabric/fabric.csv,
#         results/sh_null_norm/power_null_fits.rds
# Output: results/sh_type_test/f2_s8_type_test.csv
# Seed  : SEED + 3500 before every permutation test

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(vegan))

pnul <- readRDS(here::here("results", "sh_null_norm", "power_null_fits.rds"))
WEIGHT <- pnul$weight
slogp <- function(U) slog_z(power_rows(sh_coef(U, nrow(U), WEIGHT)), nrow(U), pnul$MU, pnul$SD)[1, ]

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
ids <- meta$ID
stopifnot(all(vapply(ids, function(i) all(specs[[i]]$good), TRUE)))
n_of <- vapply(ids, function(i) specs[[i]]$n_kept, 1L)
F1e <- do.call(rbind, lapply(ids, function(i) slogp(specs[[i]]$v_hat)))
Fpe <- do.call(rbind, lapply(ids, function(i) slogp(specs[[i]]$r_hat)))
fab <- utils::read.csv(here::here("results", "fabric", "fabric.csv"))
dat <- data.frame(Typology = droplevels(meta$Typology), n_scar = as.numeric(n_of),
                  SPI = fab$SPI[match(ids, fab$ID)], ER = fab$ER[match(ids, fab$ID)], IR = fab$IR[match(ids, fab$ID)])
COVS <- c("n_scar", "SPI", "ER", "IR")
QUANT <- c("covariates, share of total inertia", "Typology | covariates, share of total (semi-partial)",
           "Typology | covariates, share of what covariates leave (partial)", "Typology | covariates, F",
           "Typology | covariates, p", "Typology alone, share of total", "Typology alone, F", "Typology alone, p",
           "residual dispersion (betadisper), F", "residual dispersion (betadisper), p",
           "W*d | covariates, statistic", "W*d | covariates, p (Freedman-Lane)",
           "W*d | covariates, p (plain, WdS.test on residuals)", "W*d Typology alone, statistic", "W*d Typology alone, p")

type_test <- function(X) {
  SEED_T <- SEED + 3500L
  m_part <- dbrda(X ~ Typology + Condition(n_scar + SPI + ER + IR), data = dat, distance = "euclidean")
  m_type <- dbrda(X ~ Typology, data = dat, distance = "euclidean")
  set.seed(SEED_T); a_part <- anova(m_part, permutations = N_PERM)
  set.seed(SEED_T); a_type <- anova(m_type, permutations = N_PERM)
  tot <- m_part$tot.chi; cond <- m_part$pCCA$tot.chi; typ <- m_part$CCA$tot.chi
  R_res <- stats::lm.fit(cbind(1, as.matrix(dat[, COVS])), X)$residuals
  set.seed(SEED_T); pdt <- permutest(betadisper(stats::dist(R_res), dat$Typology), permutations = N_PERM)
  HQ <- qr(cbind(1, as.matrix(dat[, COVS])))
  wd_obs <- WdStar::WdS(stats::dist(R_res), dat$Typology)
  set.seed(SEED_T)
  wd_perm <- vapply(seq_len(N_PERM), function(b)
    WdStar::WdS(stats::dist(qr.resid(HQ, R_res[sample.int(nrow(R_res)), , drop = FALSE])), dat$Typology), 1)
  set.seed(SEED_T); wd_plain <- WdStar::WdS.test(stats::dist(R_res), dat$Typology, nrep = N_PERM)
  set.seed(SEED_T); wd_type  <- WdStar::WdS.test(stats::dist(X), dat$Typology, nrep = N_PERM)
  c(cond / tot, typ / tot, typ / (tot - cond), a_part$F[1], a_part$`Pr(>F)`[1],
    m_type$CCA$tot.chi / tot, a_type$F[1], a_type$`Pr(>F)`[1], pdt$tab$F[1], pdt$tab$`Pr(>F)`[1],
    wd_obs, (1 + sum(wd_perm >= wd_obs)) / (N_PERM + 1), as.numeric(wd_plain$p.value),
    as.numeric(wd_type$statistic), as.numeric(wd_type$p.value))
}
s8_F2 <- type_test(cbind(F1e, Fpe))
utils::write.csv(data.frame(quantity = QUANT, value = s8_F2),
                 file.path(results_dir("sh_type_test"), "f2_s8_type_test.csv"), row.names = FALSE)
print(data.frame(quantity = QUANT, F2 = s8_F2), digits = 4, row.names = FALSE)
