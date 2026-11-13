# liangbua_subsets.R -- H. floresiensis (10 cores) against H. sapiens (11) on
# the Lin et al. sample (lines >= 5 mm), with the rarefied IR and ER read on
# subsets of k = 3, 4, 5 and 6 scars. Every core has at least 6 scars (checked:
# the unit stops otherwise). Each k uses the rule of liangbua_groups.R: all
# combinations of k scars, or MAX_COMB of them drawn at random under the fixed
# seed of rarefied_indices() when C(n, k) > MAX_COMB. For each k and index:
# group means and SDs, Welch t, and Cohen d (H. floresiensis minus H. sapiens)
# with a 95% percentile interval from the bootstrap of liangbua_groups.R
# (stratified by group, N_BOOT resamples).
#
# k = 3 is recomputed with this code and must equal the rarefied IR and ER rows
# of results/liangbua_groups/lb_group_tests.csv and lb_d_ci.csv exactly; the
# unit stops otherwise.
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv,
#         results/liangbua_groups/lb_group_tests.csv, lb_d_ci.csv
# Output: results/liangbua_subsets/lb_subset_cores.csv (one row per core and k),
#         results/liangbua_subsets/lb_subset_tests.csv (one row per k and index)
# Seed  : RAREFIED_SEED inside rarefied_indices() (the stream is restored);
#         SEED_LB + 20 once before the bootstrap, the seed of liangbua_groups.R,
#         so that the resamples are the same as there for every k

source("analysis/scripts/setup.R")
OUT <- "liangbua_subsets"

K_SUB    <- 3:6
MAX_COMB <- eval(formals(rarefied_indices)$max_comb)   # 2000, as liangbua_groups.R
N_BOOT   <- 9999L                                      # as liangbua_groups.R
SEED_BOOT <- SEED_LB + 20L                             # as liangbua_groups.R

scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)
sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)

U_of <- lapply(cores$core, function(cr) liangbua_vhat(sel[sel$core == cr, ]))
n_of <- vapply(U_of, nrow, integer(1))
if (any(n_of < max(K_SUB)))
  stop("cores with fewer than ", max(K_SUB), " scars: ",
       paste(cores$core[n_of < max(K_SUB)], collapse = ", "), call. = FALSE)

# ---- the rarefied indices of every core at every k -----------------------------------
per_core <- dplyr::bind_rows(lapply(K_SUB, function(k) dplyr::bind_rows(lapply(seq_along(U_of), function(i) {
  r <- rarefied_indices(list(v_hat = U_of[[i]]), m = k, max_comb = MAX_COMB)
  tibble::tibble(k = k, core = cores$core[i], group = cores$group[i], n = n_of[i],
                 n_comb = r$n_comb, enumerated = r$enumerated,
                 rarefied_SPI = r$rarefied_SPI, rarefied_ER = r$rarefied_ER,
                 rarefied_IR = r$rarefied_IR)
}))))
stopifnot(!anyNA(per_core$rarefied_ER), !anyNA(per_core$rarefied_IR))
save_result(per_core, "lb_subset_cores.csv", OUT)

# ---- Welch t and Cohen d per k and index ---------------------------------------------
IDX <- c("rarefied_IR", "rarefied_ER")
cohen_d_signed <- function(x, y) (mean(x) - mean(y)) / sqrt((stats::var(x) + stats::var(y)) / 2)
i_hf <- which(cores$group == GROUP_ORDER[1]); i_hs <- which(cores$group == GROUP_ORDER[2])
stopifnot(length(i_hf) == 10L, length(i_hs) == 11L)

# one column per (index, k), cores in the order of lb_cores.csv
wide <- do.call(cbind, lapply(K_SUB, function(k) {
  pk <- per_core[per_core$k == k, ]
  stopifnot(identical(pk$core, cores$core))
  m <- as.matrix(pk[, IDX]); colnames(m) <- paste0(IDX, "_k", k); m
}))
VARS <- colnames(wide)

tests <- dplyr::bind_rows(lapply(VARS, function(v) {
  x <- wide[i_hf, v]; y <- wide[i_hs, v]
  tt <- stats::t.test(x, y, var.equal = FALSE)
  tibble::tibble(variable = sub("_k[0-9]+$", "", v), k = as.integer(sub("^.*_k", "", v)),
                 mean_Hf = mean(x), mean_Hs = mean(y), sd_Hf = stats::sd(x), sd_Hs = stats::sd(y),
                 t = unname(tt$statistic), df = unname(tt$parameter), p_welch = tt$p.value,
                 d_signed = cohen_d_signed(x, y))
}))

# bootstrap stratified by group, the draws of liangbua_groups.R
d_of <- function(a, b) vapply(VARS, function(v) cohen_d_signed(wide[a, v], wide[b, v]), numeric(1))
set.seed(SEED_BOOT)
boot <- vapply(seq_len(N_BOOT), function(b) {
  a <- i_hf[sample.int(length(i_hf), replace = TRUE)]    # H. floresiensis first, then H. sapiens
  h <- i_hs[sample.int(length(i_hs), replace = TRUE)]
  d_of(a, h)
}, numeric(length(VARS)))
stopifnot(all(is.finite(boot)))
ci <- apply(boot, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
tests$ci_lo <- ci[1, ]; tests$ci_hi <- ci[2, ]; tests$B <- N_BOOT
# |d| as computed from the group means and SDs (the form of lb_d_ir_rar in paper/_analysis.R)
tests$d <- abs(tests$mean_Hf - tests$mean_Hs) / sqrt((tests$sd_Hf^2 + tests$sd_Hs^2) / 2)
stopifnot(all(abs(abs(tests$d_signed) - tests$d) < 1e-12))
tests$max_comb <- MAX_COMB
tests$n_enumerated <- vapply(seq_len(nrow(tests)), function(j)
  sum(per_core$enumerated[per_core$k == tests$k[j]]), integer(1))
tests$seed_boot <- SEED_BOOT

# ---- k = 3 against liangbua_groups.R ------------------------------------------------
old_t <- readr::read_csv(here::here("results", "liangbua_groups", "lb_group_tests.csv"), show_col_types = FALSE)
old_d <- readr::read_csv(here::here("results", "liangbua_groups", "lb_d_ci.csv"), show_col_types = FALSE)
chk <- dplyr::bind_rows(lapply(IDX, function(v) {
  o <- old_t[old_t$sample == "lin2024" & old_t$variable == v, ]
  od <- old_d[old_d$variable == v, ]
  stopifnot(nrow(o) == 1L, nrow(od) == 1L)
  nw <- tests[tests$variable == v & tests$k == 3L, ]
  d_old <- abs(o$mean_Hf - o$mean_Hs) / sqrt((o$sd_Hf^2 + o$sd_Hs^2) / 2)
  tibble::tibble(variable = v,
                 quantity = c("mean_Hf", "mean_Hs", "sd_Hf", "sd_Hs", "p_welch", "d", "d_signed", "ci_lo", "ci_hi"),
                 old = c(o$mean_Hf, o$mean_Hs, o$sd_Hf, o$sd_Hs, o$p_welch, d_old, od$d, od$ci_lo, od$ci_hi),
                 new = c(nw$mean_Hf, nw$mean_Hs, nw$sd_Hf, nw$sd_Hs, nw$p_welch, nw$d, nw$d_signed, nw$ci_lo, nw$ci_hi))
}))
# the old values were written to CSV and read back, which can move a double by one unit in the
# last place; the new values go through the same round trip before the exact comparison
csv_round_trip <- function(x) readr::read_csv(I(readr::format_csv(data.frame(x = x))),
                                              col_types = "d")$x
chk$new_in_memory <- chk$new
chk$new <- csv_round_trip(chk$new)
chk$diff <- chk$new - chk$old
print(as.data.frame(chk), digits = 17, row.names = FALSE)
if (!all(chk$diff == 0))
  stop("k = 3 does not reproduce results/liangbua_groups exactly; largest |difference| ",
       format(max(abs(chk$diff)), digits = 3), call. = FALSE)

save_result(tests, "lb_subset_tests.csv", OUT)
print(as.data.frame(tests[, c("variable", "k", "mean_Hf", "mean_Hs", "p_welch", "d", "ci_lo", "ci_hi", "n_enumerated")]),
      digits = 4, row.names = FALSE)
