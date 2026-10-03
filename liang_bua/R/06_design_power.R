# liang_bua/R/06_design_power.R
# -----------------------------------------------------------------------------
# What can a sample built like the Liang Bua one detect? Experimental cores of
# known reduction type are cut down to the Liang Bua design -- 10 cores against
# 11, carrying exactly the scar counts of the H. floresiensis and the H. sapiens
# cores -- and every test of 02-04 is run on them. Repeated R_SIM times per
# design, the share of p < 0.05 is
#   * under a NULL design (both groups from the same EXP type): the false
#     positive rate each test has under the scar-count imbalance of the site;
#   * under an ALTERNATIVE design (two EXP types): its power to see a known
#     technological difference at this sample size and these scar counts.
#
# ONE REPLICATE. Group A takes the 10 H. floresiensis scar counts, group B the
# 11 H. sapiens ones, each in random order. For each count k, a core of the
# type of that group is drawn at random among the EXP cores with at least k
# scars (with replacement across slots), and k of its scars are drawn at random
# without replacement. The synthetic cores then go through the chain of the
# real ones: raw SPI / ER / IR, rarefied indices, bispectrum D^2 and
# signed-log z against random cores of the same scar count.
#
# TESTS (p of each, per replicate):
#   Mann-Whitney on raw IR and raw ER   the tests of Lin et al. (2024)
#   Welch t on raw IR                      the same, means
#   Welch t on rarefied SPI, ER, IR     the framework group comparison
#   W*d, group, bispectrum                  as 04
#   W*d, group | n + SPI + ER + IR, Freedman-Lane, bispectrum   as 04
# Permutations N_PERM. Seeds SEED_LB + 100000 + 1000 d + r for design d,
# replicate r, so any replicate can be regenerated alone.
#
# DESIGNS (A gets the H. floresiensis counts, B the H. sapiens counts):
#   null  Levallois / Levallois, Multiplatform / Multiplatform
#   alt.  Multiplatform / Bidirectional, Multiplatform / Levallois,
#         Multiplatform / Unidirectional
# Discoid (5 cores, at most 18 scars) cannot fill the larger counts.
#
# Cached: liang_bua/results/design_power_sims.rds; delete it to rerun.
# Output: liang_bua/results/design_power.csv   rejection rate per design x test
#         liang_bua/results/design_power_calibration.csv
#                      share of null replicates with p at or below the p
#                      observed at Liang Bua (03, 04), per test
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))
suppressPackageStartupMessages(library(parallel))

R_SIM   <- 200L
WORKERS <- max(1L, min(12L, parallel::detectCores() - 2L))
ALPHA   <- 0.05
CACHE   <- LB_RES("design_power_sims.rds")

DESIGNS <- tibble::tribble(
  ~design,                              ~kind,         ~A,              ~B,
  "Levallois / Levallois",              "null",        "Levallois",     "Levallois",
  "Multiplatform / Multiplatform",      "null",        "Multiplatform", "Multiplatform",
  "Multiplatform / Bidirectional",      "alternative", "Multiplatform", "Bidirectional",
  "Multiplatform / Levallois",          "alternative", "Multiplatform", "Levallois",
  "Multiplatform / Unidirectional",     "alternative", "Multiplatform", "Unidirectional")

TESTS <- c("MW raw IR", "MW raw ER", "Welch raw IR",
           "Welch rarefied SPI", "Welch rarefied ER", "Welch rarefied IR",
           "W*d bispectrum", "W*d bispectrum | n + SPI + ER + IR")

# --- inputs ------------------------------------------------------------------------------
specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, `[[`, "", "Typology")))
EXP_V    <- lapply(stats::setNames(meta$ID, meta$ID), function(i) specs[[i]]$v_hat)
EXP_TYPE <- stats::setNames(as.character(meta$Typology), meta$ID)
EXP_N    <- vapply(EXP_V, nrow, 1L)

par  <- readr::read_csv(LB_RES("lb_parameters.csv"), show_col_types = FALSE)
N_HF <- par$n[par$group == GROUP_ORDER[1]]
N_HS <- par$n[par$group == GROUP_ORDER[2]]
for (t in unique(c(DESIGNS$A, DESIGNS$B)))
  if (sum(EXP_TYPE == t & EXP_N >= max(N_HF, N_HS)) < 1L)
    stop("no ", t, " core has enough scars for the largest Liang Bua count")

FITS <- readRDS(NULL_DIR("bispec_null_fits.rds"))
stopifnot(identical(FITS$features, FEATURES))
FITS_SLIM <- lapply(FITS$fits, function(f) f[c("mean", "sd", "vec", "val", "bound")])
WEIGHT <- FITS$weight

# --- one replicate ---------------------------------------------------------------------------
one_rep <- function(d, r) {
  set.seed(SEED_LB + 100000L + 1000L * d + r)
  synth <- function(type, counts) lapply(sample(counts), function(k) {
    pool <- names(EXP_V)[EXP_TYPE == type & EXP_N >= k]
    V <- EXP_V[[pool[sample.int(length(pool), 1L)]]]
    V[sample.int(nrow(V), k), , drop = FALSE]
  })
  U   <- c(synth(DESIGNS$A[d], N_HF), synth(DESIGNS$B[d], N_HS))
  grp <- factor(rep(c("A", "B"), c(length(N_HF), length(N_HS))))
  n   <- vapply(U, nrow, 1L)
  fb  <- t(vapply(U, par_fabric, numeric(3)))
  rar <- do.call(rbind, lapply(U, function(u) rarefied_indices(list(v_hat = u))))
  X   <- t(vapply(seq_along(U), function(i) {
    f <- FITS_SLIM[[as.character(n[i])]]
    z <- (core_features(U[[i]], WEIGHT)[1, ] - f$mean) / f$sd
    sign(z) * log1p(abs(z))
  }, numeric(length(FEATURES))))
  a <- grp == "A"
  mw <- function(v) suppressWarnings(stats::wilcox.test(v[!a], v[a])$p.value)
  wt <- function(v) stats::t.test(v[a], v[!a])$p.value
  p_wd <- as.numeric(WdStar::WdS.test(stats::dist(X), grp, nrep = N_PERM)$p.value)
  C  <- cbind(1, n, fb)
  HQ <- qr(C)
  Rr <- qr.resid(HQ, X)
  obs <- WdStar::WdS(stats::dist(Rr), grp)
  perm <- vapply(seq_len(N_PERM), function(b)
    WdStar::WdS(stats::dist(qr.resid(HQ, Rr[sample.int(nrow(Rr)), , drop = FALSE])), grp), 1)
  p_fl <- (1 + sum(perm >= obs)) / (N_PERM + 1)
  stats::setNames(c(mw(fb[, "IR"]), mw(fb[, "ER"]), wt(fb[, "IR"]),
                    wt(rar$rarefied_SPI), wt(rar$rarefied_ER), wt(rar$rarefied_IR),
                    p_wd, p_fl), TESTS)
}

# --- run, or read the cache --------------------------------------------------------------------
if (file.exists(CACHE)) {
  sims <- readRDS(CACHE)
  if (!identical(sims$designs, DESIGNS) || sims$r_sim != R_SIM || sims$n_perm != N_PERM)
    stop("design_power_sims.rds was made with other settings; delete it to rerun")
  cat("  read the cache ", fs_rel(CACHE), "\n", sep = "")
} else {
  t0 <- proc.time()[["elapsed"]]
  jobs <- expand.grid(r = seq_len(R_SIM), d = seq_len(nrow(DESIGNS)))
  cl <- parallel::makeCluster(WORKERS)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  root <- here::here()
  parallel::clusterExport(cl, "root", envir = environment())
  invisible(parallel::clusterEvalQ(cl, {
    setwd(root)
    suppressMessages(source(here::here("liang_bua", "R", "00_common.R")))
    NULL
  }))
  parallel::clusterExport(cl, c("one_rep", "DESIGNS", "TESTS", "EXP_V", "EXP_TYPE",
                                "EXP_N", "N_HF", "N_HS", "FITS_SLIM", "WEIGHT"),
                          envir = environment())   # run_all.R sources into a local env
  P <- parallel::clusterMap(cl, one_rep, jobs$d, jobs$r, .scheduling = "dynamic",
                            USE.NAMES = FALSE)
  sims <- list(designs = DESIGNS, r_sim = R_SIM, n_perm = N_PERM,
               n_hf = N_HF, n_hs = N_HS, jobs = jobs, p = do.call(rbind, P),
               seed_rule = "SEED_LB + 100000 + 1000 d + r")
  saveRDS(sims, CACHE)
  cat(sprintf("  %d replicates on %d workers, %.1f min; wrote %s\n", nrow(jobs), WORKERS,
              (proc.time()[["elapsed"]] - t0) / 60, fs_rel(CACHE)))
}

# --- rejection rates -----------------------------------------------------------------------------
out <- dplyr::bind_rows(lapply(seq_len(nrow(DESIGNS)), function(d) {
  P <- sims$p[sims$jobs$d == d, , drop = FALSE]
  dplyr::bind_rows(lapply(TESTS, function(t) {
    k <- sum(P[, t] < ALPHA); ci <- stats::binom.test(k, nrow(P))$conf.int
    tibble::tibble(design = DESIGNS$design[d], kind = DESIGNS$kind[d], test = t,
                   replicates = nrow(P), rejected = k, rate = k / nrow(P),
                   ci_lo = ci[1], ci_hi = ci[2])
  }))
}))
lb_write(out, "design_power.csv")

# --- the observed Liang Bua p values, read against the two null designs -------------------------
# Share of null replicates (same type, Liang Bua scar counts) whose p is at most
# the p observed on the real cores: how often a difference this clear arises
# from the scar-count imbalance alone. Resolution 1 / R_SIM.
gt <- readr::read_csv(LB_RES("lb_group_tests.csv"), show_col_types = FALSE) %>%
  filter(sample == "lin2024")
bt <- readr::read_csv(LB_RES("lb_bispectrum_tests.csv"), show_col_types = FALSE) %>%
  filter(sample == "lin2024")
gp <- function(v, col) gt[[col]][gt$variable == v]
p_obs <- c("MW raw IR" = gp("IR", "p_mw"), "MW raw ER" = gp("ER", "p_mw"),
           "Welch raw IR" = gp("IR", "p_welch"),
           "Welch rarefied SPI" = gp("rarefied_SPI", "p_welch"),
           "Welch rarefied ER" = gp("rarefied_ER", "p_welch"),
           "Welch rarefied IR" = gp("rarefied_IR", "p_welch"),
           "W*d bispectrum" = bt$p[bt$test == "W*d, group alone"],
           "W*d bispectrum | n + SPI + ER + IR" =
             bt$p[bt$test == "W*d, group | n + SPI + ER + IR (Freedman-Lane)"])
stopifnot(identical(names(p_obs), TESTS), !anyNA(p_obs))
calib <- dplyr::bind_rows(lapply(which(DESIGNS$kind == "null"), function(d) {
  P <- sims$p[sims$jobs$d == d, , drop = FALSE]
  tibble::tibble(design = DESIGNS$design[d], test = TESTS, p_liang_bua = unname(p_obs),
                 share_null_at_or_below = vapply(TESTS, function(t) mean(P[, t] <= p_obs[[t]]), 1))
}))
lb_write(calib, "design_power_calibration.csv")

cat("\n=== 06  the Liang Bua design: share of p < 0.05 ===\n")
print(as.data.frame(out %>% select(design, test, rate) %>%
  tidyr::pivot_wider(names_from = design, values_from = rate)), row.names = FALSE, digits = 2)
cat("\n  observed Liang Bua p against the null designs (share of null replicates with p <= it):\n")
print(as.data.frame(calib %>% tidyr::pivot_wider(names_from = design,
                                                 values_from = share_null_at_or_below)),
      row.names = FALSE, digits = 3)
