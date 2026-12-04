# sens_scar_length.R -- sensitivity (supplementary S8.1): how far the results
# depend on short scars. Rerun of the first-round analysis of 2026-10-11 on the
# current code: 22 SP-SPHARM features, no Sandinggai group comparison, Liang
# Bua rarefied at k = 3..6.
#
# Only scars longer than T are kept (L = |End - Start|, mm). EXP and SDG:
# T = 0 (main analysis), 5, 10, scars with L > T. Liang Bua: T = 0, 5 (main
# analysis), 10 through liangbua_select(scars, cutoff = T, polyline = FALSE),
# which keeps L >= T (no line is exactly 5 or 10 mm). Start centroid, v_hat and
# r_hat are recomputed from the kept scars (derive_scar_vectors()). A core left
# with fewer than 3 scars leaves the analysis and is counted in (1).
#
#   (1) scars and cores kept; fewest scars on a core; the largest subset size
#       k every retained core allows (= fewest scars among the retained cores)
#   (2) EXP single-core verdicts (rule of verdicts.R): at least one of SPI, ER,
#       IR beyond the random interval of the same n on the concentrated side
#   (3) CPI / PRA: EXP Levallois vs Discoid, core mean and GMD of each angle
#       (ring_angle_summary()), Welch t, Levallois minus Discoid (tbl-angles);
#       SDG peripheral cores (18): range of CPI mean, CPI GMD, PRA mean, PRA GMD
#       and of rarefied SPI (m = 3)
#   (4) descriptor: the 58 EXP cores, pair_mean_features() (22), W*d of the
#       five types and the 10 pairs (Freedman-Lane, intercept only, Holm), as
#       sh_type_test.R, N_PERM permutations, no covariate
#   (5) Liang Bua: scar count, raw IR and ER, rarefied IR and ER at k = 3..k_max
#       (k_max = fewest scars among the retained cores, at most 6). Group means,
#       signed Cohen d (H. floresiensis minus H. sapiens) with the stratified
#       bootstrap 95% interval of liangbua_groups.R, Welch p; Mann-Whitney p for
#       the raw values and the scar count
# Reproduction: T = 0 (EXP, SDG) must reproduce fabric.csv / verdicts.csv,
# cpi_pra_descriptive.csv and the Levallois - Discoid Welch tests,
# sdg_cores.csv rarefied SPI, pm_type_test.csv and pm_type_pairwise.csv;
# Liang Bua T = 5 must reproduce lb_group_tests.csv, lb_d_ci.csv and
# lb_subset_tests.csv. The script stops at the first failure.
#
# Input : data/raw/Scar_orientation_data.xlsx, SDG_core_metric.xlsx; results/fabric,
#         verdicts, scar_angles, angle_summary, sandinggai_summary, sh_type_test,
#         liangbua_vectors, liangbua_groups, liangbua_subsets
# Output: results/sens_scar_length/counts.csv, verdicts.csv, angles_levdisc.csv,
#         angles_sdg_ranges.csv, spharm_overall.csv, spharm_pairwise.csv, lb.csv
# Seed  : as sh_type_test.R: SEED + 3500 before each overall W*d test, SEED +
#         3600 + k before the permutations of pair k (the same permutations as
#         the main analysis, so that T = 0 reproduces it); RAREFIED_SEED inside
#         rarefied_indices(); Liang Bua bootstrap SEED_LB + 20 once per T, as
#         liangbua_groups.R

source("analysis/scripts/setup.R")
OUT <- "sens_scar_length"

T_SET <- c(0, 5, 10)                 # EXP and SDG; 0 = main analysis
T_LB  <- c(0, 5, 10)                 # Liang Bua; LB_CUTOFF_MM = 5 = main analysis
K_MAX_LB <- 6L
N_BOOT <- 9999L                      # as liangbua_groups.R
SEED_T <- SEED + 3500L

# ---- data ------------------------------------------------------------------------------
raw <- read_scar_orientation()
raw$L <- sqrt(rowSums((as.matrix(raw[, c("End_X", "End_Y", "End_Z")]) -
                       as.matrix(raw[, c("Start_X", "Start_Y", "Start_Z")]))^2))
specs0 <- specimen_vectors(raw)
meta <- filter_exp(tibble::tibble(ID = names(specs0), Typology = vapply(specs0, `[[`, "", "Typology")))
ids_exp  <- meta$ID
type_exp <- droplevels(meta$Typology)
sdg      <- sdg_sample()
ids_sdg  <- sdg$ID
cp_desc  <- sens_read("angle_summary", "cpi_pra_descriptive.csv")
ids_pe_exp <- cp_desc$ID[cp_desc$assemblage == "EXP"]
ids_lev  <- cp_desc$ID[cp_desc$assemblage == "EXP" & cp_desc$class == "Levallois"]
ids_disc <- cp_desc$ID[cp_desc$assemblage == "EXP" & cp_desc$class == "Discoid"]
ids_pe_sdg <- cp_desc$ID[cp_desc$assemblage == "SDG"]
SDG_PE_TYPES <- c("Unifacial_centripetal", "Bifacial_centripetal")   # classified as centripetal
ids_pe_sdg_rar <- sdg$ID[sdg$core_type %in% SDG_PE_TYPES]   # the set of the text's rarefied SPI range
stopifnot(length(ids_exp) == 58L, length(ids_sdg) == 49L, length(ids_lev) == 21L, length(ids_disc) == 5L,
          length(ids_pe_sdg) == 13L, setequal(ids_pe_sdg, ids_pe_sdg_rar))

SPECS <- lapply(T_SET, function(T) specimen_vectors(raw[raw$L > T & raw$ID %in% c(ids_exp, ids_sdg), , drop = FALSE]))
names(SPECS) <- T_SET
n_of <- function(sp, ids) vapply(ids, function(i) if (is.null(sp[[i]])) 0L else as.integer(sp[[i]]$n_kept), 1L)
sens_check(all(vapply(c(ids_exp, ids_sdg), function(i)
  identical(SPECS[["0"]][[i]]$v_hat, specs0[[i]]$v_hat) &&
  identical(SPECS[["0"]][[i]]$r_hat, specs0[[i]]$r_hat), TRUE)),
  "T = 0 keeps the vectors of the main analysis (v_hat, r_hat identical)")

# ---- Liang Bua cores at each T -----------------------------------------------------
lb_scars <- sens_read("liangbua_vectors", "lb_scars.csv")
lb_cores <- sens_read("liangbua_vectors", "lb_cores.csv")
stopifnot(!any(lb_scars$L %in% T_LB))
LB_U <- lapply(T_LB, function(T) {
  sel <- liangbua_select(lb_scars, cutoff = T, polyline = FALSE)
  lapply(lb_cores$core, function(cr) liangbua_vhat(sel[sel$core == cr, ]))
})
names(LB_U) <- T_LB

# ---- (1) scars and cores kept ----------------------------------------------------------
cnt_row <- function(T, a, n_t, n_0) {
  ok <- n_t >= 3L
  data.frame(T = T, group = a, scars_retained = sum(n_t), scars_total = sum(n_0),
             cores_retained = sum(ok), cores_total = length(n_t),
             fewest_scars_all = min(n_t), fewest_scars_retained = if (any(ok)) min(n_t[ok]) else NA_integer_,
             k_max = if (any(ok)) min(n_t[ok]) else NA_integer_)
}
GROUPS <- c(list("EXP (all 58)" = ids_exp),
            stats::setNames(lapply(levels(type_exp), function(ty) ids_exp[type_exp == ty]),
                            paste("EXP", levels(type_exp))),
            list("EXP peripheral (26)" = ids_pe_exp, "SDG (all 49)" = ids_sdg, "SDG peripheral (18)" = ids_pe_sdg))
counts <- do.call(rbind, lapply(T_SET, function(T) do.call(rbind, lapply(names(GROUPS), function(g)
  cnt_row(T, g, n_of(SPECS[[as.character(T)]], GROUPS[[g]]), n_of(SPECS[["0"]], GROUPS[[g]]))))))
n_lb0 <- vapply(LB_U[["0"]], nrow, 1L)
counts <- rbind(counts, do.call(rbind, lapply(T_LB, function(T) {
  n_t <- vapply(LB_U[[as.character(T)]], nrow, 1L)
  do.call(rbind, lapply(GROUP_ORDER, function(g) {
    j <- lb_cores$group == g
    cnt_row(T, paste("Liang Bua", g), n_t[j], n_lb0[j])
  }))
})))
stopifnot(all(counts$cores_retained[counts$T == 0 & !startsWith(counts$group, "Liang")] ==
                counts$cores_total[counts$T == 0 & !startsWith(counts$group, "Liang")]))
save_result(counts, "counts.csv", OUT)
print(counts, row.names = FALSE)

# ---- (2) EXP single-core verdicts --------------------------------------------------------
is_signal_of <- function(par, value, n) {
  r <- scar_baseline(par, value, n)
  lo <- unname(r$band95[["lower05"]]); hi <- unname(r$band95[["upper95"]])
  verdict <- if (value > hi) "above" else if (value < lo) "below" else "indistinguishable"
  switch(r$signal_side, above = verdict == "above", below = verdict == "below",
         either = verdict != "indistinguishable")
}
core_verdict <- function(sp) {
  fb <- par_fabric(sp$v_hat)
  sig <- vapply(NULL_PARAMS, function(p) is_signal_of(p, fb[[p]], sp$n_kept), TRUE)
  c(fb, stats::setNames(as.numeric(sig), paste0(NULL_PARAMS, "_sig")))
}
fabric <- sens_read("fabric", "fabric.csv")
verd   <- sens_read("verdicts", "verdicts.csv")
verd_sig <- tapply(verd$is_signal, verd$specimen, any)
verdicts <- do.call(rbind, lapply(T_SET, function(T) {
  sp <- SPECS[[as.character(T)]]
  do.call(rbind, lapply(levels(type_exp), function(ty) {
    ids <- ids_exp[type_exp == ty]
    ok <- ids[n_of(sp, ids) >= 3L]
    v <- vapply(ok, function(i) core_verdict(sp[[i]]), numeric(6))
    sig <- v[c("SPI_sig", "ER_sig", "IR_sig"), , drop = FALSE] > 0
    if (T == 0) {
      fb <- fabric[match(ok, fabric$ID), ]
      sens_check(sens_near(v["SPI", ], fb$SPI) && sens_near(v["ER", ], fb$ER) && sens_near(v["IR", ], fb$IR) &&
              identical(unname(apply(sig, 2, any)), unname(as.logical(verd_sig[ok]))),
            sprintf("T = 0, EXP %s: SPI/ER/IR = fabric.csv, verdicts = verdicts.csv", ty))
    }
    data.frame(T = T, type = ty, cores_total = length(ids), cores = length(ok),
               beyond = sum(apply(sig, 2, any)), SPI_above = sum(sig["SPI_sig", ]),
               ER_above = sum(sig["ER_sig", ]), IR_below = sum(sig["IR_sig", ]))
  }))
}))
save_result(verdicts, "verdicts.csv", OUT)
print(verdicts, row.names = FALSE)

# ---- (3) CPI / PRA ------------------------------------------------------------------------
cps <- sens_read("scar_angles", "cpi_per_scar.csv")
cps <- cps[cps$block == "EXP", ]
sps <- filter_sdg(sens_read("scar_angles", "sdg_cpi_pra_per_scar.csv"))
ang_scar <- rbind(data.frame(ID = cps$ID, class = paste("EXP", cps$cls), CPI = cps$CPI, PRA = cps$PRA, L = cps$L),
                  data.frame(ID = sps$ID, class = "SDG peripheral", CPI = sps$CPI, PRA = sps$PRA, L = sps$L))
sens_check(setequal(unique(cps$ID), ids_pe_exp) && setequal(unique(sps$ID), ids_pe_sdg) &&
        all(vapply(unique(ang_scar$ID), function(i) sens_near(ang_scar$L[ang_scar$ID == i], specs0[[i]]$L), TRUE)),
      "per-scar CPI/PRA tables: 26 EXP + 13 SDG cores, lengths = scar table")
ang_cores <- function(T) {
  s <- ang_scar[ang_scar$L > T, ]
  do.call(rbind, lapply(unique(s$ID), function(i) {
    g <- s[s$ID == i, ]
    if (nrow(g) < 3L) return(NULL)
    v <- ring_angle_summary(g$CPI, g$PRA)
    data.frame(ID = i, class = g$class[1], n_scar = nrow(g), CPI_mean = v[["CPI_mean"]],
               CPI_GMD = v[["CPI_GMD"]], PRA_mean = v[["PRA_mean"]], PRA_GMD = v[["PRA_GMD"]])
  }))
}
rar_sdg_pe <- function(T) {
  sp <- SPECS[[as.character(T)]]
  ok <- ids_pe_sdg_rar[n_of(sp, ids_pe_sdg_rar) >= 3L]
  r <- do.call(rbind, lapply(ok, function(i) rarefied_indices(list(v_hat = sp[[i]]$v_hat), m = 3L)))
  data.frame(ID = ok, rarefied_SPI = r$rarefied_SPI)
}
sdg_cores0 <- sens_read("sandinggai_summary", "sdg_cores.csv")
lev_disc <- list(); sdg_rng <- list()
for (T in T_SET) {
  cores <- ang_cores(T)
  rr <- rar_sdg_pe(T)
  if (T == 0) {
    ref <- cp_desc[match(cores$ID, cp_desc$ID), ]
    sens_check(nrow(cores) == 39L && all(vapply(SENS_MEAS, function(m) sens_near(cores[[m]], ref[[m]]), TRUE)) &&
            identical(cores$n_scar, as.integer(ref$n_scar)),
          "T = 0: core CPI/PRA mean and GMD = cpi_pra_descriptive.csv (39 cores)")
    sens_check(sens_near(rr$rarefied_SPI, sdg_cores0$rarefied_SPI[match(rr$ID, sdg_cores0$ID)]) && nrow(rr) == 13L,
          "T = 0: rarefied SPI of the 13 SDG centripetal cores = sdg_cores.csv")
  }
  for (m in SENS_MEAS) {
    a <- cores[[m]][cores$class == "EXP Levallois"]; b <- cores[[m]][cores$class == "EXP Discoid"]
    tt <- stats::t.test(a, b)
    if (T == 0) {
      e <- function(cl) cp_desc[[m]][cp_desc$assemblage == "EXP" & cp_desc$class == cl]
      t0 <- stats::t.test(e("Levallois"), e("Discoid"))
      sens_check(sens_near(c(tt$p.value, tt$conf.int), c(t0$p.value, t0$conf.int)),
            sprintf("T = 0: Levallois - Discoid Welch test of %s = tbl-angles", m))
    }
    lev_disc[[length(lev_disc) + 1L]] <- data.frame(
      T = T, measure = m, n_lev = length(a), n_disc = length(b), mean_lev = mean(a), mean_disc = mean(b),
      diff = mean(a) - mean(b), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], p = tt$p.value)
  }
  s <- cores[cores$class == "SDG peripheral", ]
  sdg_rng[[length(sdg_rng) + 1L]] <- rbind(
    data.frame(T = T, quantity = SENS_MEAS, cores = nrow(s),
               min = vapply(SENS_MEAS, function(m) min(s[[m]]), 0), max = vapply(SENS_MEAS, function(m) max(s[[m]]), 0)),
    data.frame(T = T, quantity = "rarefied_SPI", cores = nrow(rr), min = min(rr$rarefied_SPI),
               max = max(rr$rarefied_SPI)))
}
lev_disc <- do.call(rbind, lev_disc); sdg_rng <- do.call(rbind, sdg_rng); rownames(sdg_rng) <- NULL
save_result(lev_disc, "angles_levdisc.csv", OUT)
save_result(sdg_rng, "angles_sdg_ranges.csv", OUT)
print(lev_disc, row.names = FALSE, digits = 4)
print(sdg_rng, row.names = FALSE, digits = 4)

# ---- (4) descriptor: the 58 EXP cores, as sh_type_test.R ------------------------------------
type_tests <- function(X, typ) {
  set.seed(SEED_T); wd <- WdStar::WdS.test(stats::dist(X), typ, nrep = N_PERM)
  pairs <- utils::combn(levels(typ), 2)
  pw <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    a <- pairs[1, k]; b <- pairs[2, k]
    sel <- typ %in% c(a, b); g1 <- typ[sel] == a
    set.seed(SEED + 3600L + k); perms <- replicate(N_PERM, sample.int(sum(sel)))
    r <- fl_p(X[sel, , drop = FALSE], matrix(1, sum(sel), 1), g1, perms)
    data.frame(pair = paste(a, "-", b), n_a = sum(g1), n_b = sum(!g1), stat = r[["stat"]], p = r[["p"]])
  }))
  pw$p_holm <- stats::p.adjust(pw$p, "holm")
  list(wd_stat = as.numeric(wd$statistic), wd_p = as.numeric(wd$p.value), pw = pw)
}
pm_main <- sens_read("sh_type_test", "pm_type_test.csv")
pw_main <- sens_read("sh_type_test", "pm_type_pairwise.csv")
sh_ov <- list(); sh_pw <- list()
for (T in T_SET) {
  sp <- SPECS[[as.character(T)]]
  ok <- n_of(sp, ids_exp) >= 3L
  ids <- ids_exp[ok]
  X <- t(vapply(ids, function(i) pair_mean_features(sp[[i]][c("v_hat", "r_hat")]), numeric(length(PM_FEATURES))))
  typ <- droplevels(type_exp[ok])
  stopifnot(!anyNA(X))
  r <- type_tests(X, typ)
  if (T == 0) {
    sens_check(sens_near(c(r$wd_stat, r$wd_p), c(pm_main$value[pm_main$quantity == "W*d Typology alone, statistic"],
                                       pm_main$value[pm_main$quantity == "W*d Typology alone, p"])),
          "T = 0: overall W*d statistic and p = pm_type_test.csv")
    sens_check(identical(r$pw$pair, pw_main$pair) && sens_near(r$pw$stat, pw_main$stat) && sens_near(r$pw$p, pw_main$p) &&
            sens_near(r$pw$p_holm, pw_main$p_holm),
          "T = 0: 10 pairwise W*d, p and Holm p = pm_type_pairwise.csv")
  }
  ld <- r$pw[r$pw$pair == "Levallois - Discoid", ]
  sh_ov[[length(sh_ov) + 1L]] <- data.frame(T = T, cores = nrow(X), features = ncol(X), wd_stat = r$wd_stat,
                                            wd_p = r$wd_p, pairs_holm_sig = sum(r$pw$p_holm <= 0.05),
                                            pairs = nrow(r$pw), levdisc_p = ld$p, levdisc_p_holm = ld$p_holm)
  sh_pw[[length(sh_pw) + 1L]] <- cbind(T = T, r$pw)
}
sh_ov <- do.call(rbind, sh_ov); sh_pw <- do.call(rbind, sh_pw)
save_result(sh_ov, "spharm_overall.csv", OUT)
save_result(sh_pw, "spharm_pairwise.csv", OUT)
print(sh_ov, row.names = FALSE, digits = 4)
print(sh_pw, row.names = FALSE, digits = 4)

# ---- (5) Liang Bua ----------------------------------------------------------------------
lb_tab <- list()
gt  <- sens_read("liangbua_groups", "lb_group_tests.csv")
dci <- sens_read("liangbua_groups", "lb_d_ci.csv")
sub <- sens_read("liangbua_subsets", "lb_subset_tests.csv")
for (T in T_LB) {
  U <- LB_U[[as.character(T)]]
  n <- vapply(U, nrow, 1L)
  ok <- n >= 3L
  k_max <- min(K_MAX_LB, min(n[ok]))
  K <- 3:k_max
  d <- data.frame(core = lb_cores$core, group = lb_cores$group, n = n)
  fb <- t(vapply(seq_along(U), function(i) if (ok[i]) par_fabric(U[[i]]) else rep(NA_real_, 3), numeric(3)))
  d$IR <- fb[, 3]; d$ER <- fb[, 2]
  for (k in K) {
    r <- do.call(rbind, lapply(seq_along(U), function(i)
      if (ok[i]) rarefied_indices(list(v_hat = U[[i]]), m = k) else
        data.frame(rarefied_SPI = NA, rarefied_ER = NA, rarefied_IR = NA)))
    d[[paste0("rarefied_IR_k", k)]] <- r$rarefied_IR
    d[[paste0("rarefied_ER_k", k)]] <- r$rarefied_ER
  }
  d <- d[ok, ]
  VARS <- c("n", "IR", "ER", paste0("rarefied_IR_k", K), paste0("rarefied_ER_k", K))
  i_hf <- which(d$group == GROUP_ORDER[1]); i_hs <- which(d$group == GROUP_ORDER[2])
  d_of <- function(a, b) vapply(VARS, function(v) sens_cohen_d(d[[v]][a], d[[v]][b]), numeric(1))
  set.seed(SEED_LB + 20L)
  boot <- vapply(seq_len(N_BOOT), function(b) {
    a <- i_hf[sample.int(length(i_hf), replace = TRUE)]
    h <- i_hs[sample.int(length(i_hs), replace = TRUE)]
    d_of(a, h)
  }, numeric(length(VARS)))
  ci <- apply(boot, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE, na.rm = TRUE)
  out <- do.call(rbind, lapply(seq_along(VARS), function(j) {
    v <- VARS[j]
    x <- d[[v]][i_hf]; y <- d[[v]][i_hs]
    tt <- stats::t.test(x, y, var.equal = FALSE)
    raw_v <- v %in% c("n", "IR", "ER")
    data.frame(T = T, scars = sum(d$n), cores_Hf = length(x), cores_Hs = length(y), k_max = k_max,
               variable = v, mean_Hf = mean(x), mean_Hs = mean(y), sd_Hf = stats::sd(x), sd_Hs = stats::sd(y),
               d = sens_cohen_d(x, y), d_ci_lo = ci[1, j], d_ci_hi = ci[2, j],
               boot_nonfinite = sum(!is.finite(boot[j, ])), p_welch = tt$p.value,
               p_mw = if (raw_v) suppressWarnings(stats::wilcox.test(y, x))$p.value else NA_real_)
  }))
  if (T == LB_CUTOFF_MM) {
    g <- function(v, col) gt[[col]][gt$sample == "lin2024" & gt$variable == v]
    o <- function(v) out[out$variable == v, ]
    for (v in c("n", "IR", "ER"))
      sens_check(sens_near(c(o(v)$mean_Hf, o(v)$mean_Hs, o(v)$p_welch, o(v)$p_mw),
                 c(g(v, "mean_Hf"), g(v, "mean_Hs"), g(v, "p_welch"), g(v, "p_mw"))),
            sprintf("Liang Bua T = 5: %s means, Welch p, Mann-Whitney p = lb_group_tests.csv", v))
    for (v in c("IR", "ER"))
      sens_check(sens_near(c(o(v)$d, o(v)$d_ci_lo, o(v)$d_ci_hi), unlist(dci[dci$variable == v, c("d", "ci_lo", "ci_hi")])),
            sprintf("Liang Bua T = 5: raw %s d and bootstrap CI = lb_d_ci.csv", v))
    for (k in 3:6) for (v in c("rarefied_IR", "rarefied_ER")) {
      s <- sub[sub$variable == v & sub$k == k, ]
      w <- o(paste0(v, "_k", k))
      sens_check(sens_near(c(w$mean_Hf, w$mean_Hs, w$p_welch, w$d, w$d_ci_lo, w$d_ci_hi),
                 c(s$mean_Hf, s$mean_Hs, s$p_welch, s$d_signed, s$ci_lo, s$ci_hi)),
            sprintf("Liang Bua T = 5: %s k = %d means, Welch p, d, CI = lb_subset_tests.csv", v, k))
    }
    for (v in c("rarefied_IR", "rarefied_ER"))
      sens_check(sens_near(c(o(paste0(v, "_k3"))$d, o(paste0(v, "_k3"))$d_ci_lo, o(paste0(v, "_k3"))$d_ci_hi),
                 unlist(dci[dci$variable == v, c("d", "ci_lo", "ci_hi")])),
            sprintf("Liang Bua T = 5: %s k = 3 d and CI = lb_d_ci.csv", v))
  }
  lb_tab[[length(lb_tab) + 1L]] <- out
}
lb_tab <- do.call(rbind, lb_tab)
save_result(lb_tab, "lb.csv", OUT)
print(lb_tab[, c("T", "scars", "k_max", "variable", "mean_Hf", "mean_Hs", "d", "d_ci_lo", "d_ci_hi",
                 "p_welch", "p_mw")], row.names = FALSE, digits = 3)
cat("  every reproduction check passed (EXP/SDG T = 0; Liang Bua T = 5)\n")
