# liangbua_groups.R -- H. floresiensis (10 cores) against H. sapiens (11) on the
# Lin et al. sample (lines >= 5 mm): the rarefied indices (m = 3, at most 2000
# combinations), the raw IR and ER (Mann-Whitney, as Lin et al.) and the scar
# count. Each row: group means and SDs, Welch t, and Mann-Whitney (W of H.
# sapiens). Cohen d of the raw and rarefied IR and ER, H. floresiensis minus
# H. sapiens, with a 95% percentile interval from a bootstrap stratified by
# group (each group resampled with replacement within itself, N_BOOT times).
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/liangbua_groups/lb_group_tests.csv, lb_d_ci.csv
# Seed  : RAREFIED_SEED inside rarefied_indices() (the stream is restored);
#         SEED_LB + 20 once before the bootstrap

source("analysis/scripts/setup.R")

scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)

sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
d <- dplyr::bind_rows(lapply(seq_len(nrow(cores)), function(i) {
  U  <- liangbua_vhat(sel[sel$core == cores$core[i], ])
  fb <- par_fabric(U)
  m3 <- rarefied_indices(list(v_hat = U), m = 3L)
  tibble::tibble(core = cores$core[i], group = cores$group[i], n = nrow(U),
                 IR = fb[["IR"]], ER = fb[["ER"]], rarefied_SPI = m3$rarefied_SPI,
                 rarefied_ER = m3$rarefied_ER, rarefied_IR = m3$rarefied_IR)
}))

welch <- function(d, v, reading, sample_name) {
  x <- d[[v]][d$group == GROUP_ORDER[1]]; y <- d[[v]][d$group == GROUP_ORDER[2]]
  tt <- stats::t.test(x, y, var.equal = FALSE)
  w <- suppressWarnings(stats::wilcox.test(y, x))   # W of H. sapiens, as Lin et al.
  tibble::tibble(sample = sample_name, reading = reading, variable = v,
                 mean_Hf = mean(x), mean_Hs = mean(y), sd_Hf = stats::sd(x), sd_Hs = stats::sd(y),
                 diff = mean(x) - mean(y), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2],
                 t = unname(tt$statistic), df = unname(tt$parameter), p_welch = tt$p.value,
                 W_mw = unname(w$statistic), p_mw = w$p.value)
}

tests <- dplyr::bind_rows(
  welch(d, "n", "scar count", "lin2024"),
  welch(d, "IR", "raw", "lin2024"),
  welch(d, "ER", "raw", "lin2024"),
  dplyr::bind_rows(lapply(NULL_PARAMS, function(p)
    welch(d, paste0("rarefied_", p), "rarefied indices (m = 3)", "lin2024"))))
save_result(tests, "lb_group_tests.csv", "liangbua_groups")

# ---- Cohen d and its bootstrap interval ---------------------------------------------
# d = (mean_Hf - mean_Hs) / sqrt((var_Hf + var_Hs) / 2), signed; |d| is cohen_d()
# of analysis/scripts/effect_size.R
N_BOOT <- 9999L
D_VARS <- c("IR", "ER", "rarefied_IR", "rarefied_ER")
cohen_d_signed <- function(x, y) (mean(x) - mean(y)) / sqrt((stats::var(x) + stats::var(y)) / 2)
i_hf <- which(d$group == GROUP_ORDER[1]); i_hs <- which(d$group == GROUP_ORDER[2])
d_of <- function(a, b) vapply(D_VARS, function(v) cohen_d_signed(d[[v]][a], d[[v]][b]), numeric(1))
d_obs <- d_of(i_hf, i_hs)
# |d| as computed from the group means and SDs of lb_group_tests.csv
d_tab <- vapply(D_VARS, function(v) {
  r <- tests[tests$variable == v, ]
  stopifnot(nrow(r) == 1L)
  abs(r$mean_Hf - r$mean_Hs) / sqrt((r$sd_Hf^2 + r$sd_Hs^2) / 2)
}, numeric(1))
stopifnot(all(abs(abs(d_obs) - d_tab) < 1e-12))

set.seed(SEED_LB + 20L)
boot <- vapply(seq_len(N_BOOT), function(b) {
  a <- i_hf[sample.int(length(i_hf), replace = TRUE)]    # H. floresiensis first, then H. sapiens
  h <- i_hs[sample.int(length(i_hs), replace = TRUE)]
  d_of(a, h)
}, numeric(length(D_VARS)))
stopifnot(all(is.finite(boot)))
ci <- apply(boot, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
dci <- tibble::tibble(variable = D_VARS, d = unname(d_obs), ci_lo = ci[1, ], ci_hi = ci[2, ], B = N_BOOT)
save_result(dci, "lb_d_ci.csv", "liangbua_groups")
print(as.data.frame(dci), digits = 4, row.names = FALSE)
