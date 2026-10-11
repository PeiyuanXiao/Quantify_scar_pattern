# liangbua_groups.R -- H. floresiensis (10 cores) against H. sapiens (11) on the
# Lin et al. sample (lines >= 5 mm): the rarefied indices (m = 3, at most 2000
# combinations), the raw IR and ER (Mann-Whitney, as Lin et al.) and the scar
# count. Each row: group means and SDs, Welch t, and Mann-Whitney (W of H.
# sapiens).
#
# Input : results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/liangbua_groups/lb_group_tests.csv
# Seed  : RAREFIED_SEED inside rarefied_indices() (the stream is restored)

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
