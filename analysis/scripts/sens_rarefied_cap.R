# sens_rarefied_cap.R -- sensitivity (supplementary S8.7): the cap on the
# number of combinations of the rarefied indices. Rerun of the first-round
# check of 2026-10-11, extended to every sample that the text reads rarefied
# values from.
#
# max_comb is read from the formals of the current rarefied_indices(). Every
# core with C(n, m) > max_comb: the values as used (max_comb combinations drawn
# under RAREFIED_SEED) against the full enumeration (max_comb = C(n, m)).
#   EXP 58 cores, m = 3          (scar-count analyses, false-positive checks)
#   Sandinggai 49 cores, m = 3   (sdg_cores.csv, the text's rarefied SPI range)
#   Liang Bua 21 cores (lines >= 5 mm), m = 3, 4, 5, 6 (liangbua_groups.R,
#                                 liangbua_subsets.R)
# Reported: per core the capped and full values and their difference; per
# sample and m the largest |difference| of each index; and, for Liang Bua, the
# group means, Welch p and signed Cohen d of rarefied IR and ER under the full
# enumeration beside the capped ones.
#
# Input : data/raw/Scar_orientation_data.xlsx, SDG_core_metric.xlsx;
#         results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/sens_rarefied_cap/cap_cores.csv, cap_max.csv, cap_lb_tests.csv
# Seed  : RAREFIED_SEED inside rarefied_indices() for the capped draw (the
#         stream is restored); the full enumeration has no random step

source("analysis/scripts/setup.R")
OUT <- "sens_rarefied_cap"

CAP <- eval(formals(rarefied_indices)$max_comb)
cat(sprintf("  current rarefied_indices() max_comb = %d\n", CAP))
IDX <- c("rarefied_SPI", "rarefied_ER", "rarefied_IR")

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
sdg   <- sdg_sample()
lb_scars <- sens_read("liangbua_vectors", "lb_scars.csv")
lb_cores <- sens_read("liangbua_vectors", "lb_cores.csv")
sel <- liangbua_select(lb_scars, LB_CUTOFF_MM, FALSE)

SETS <- c(
  lapply(stats::setNames(meta$ID, meta$ID), function(i) list(sample = "EXP", m = 3L, V = specs[[i]]$v_hat)),
  lapply(stats::setNames(sdg$ID, sdg$ID), function(i) list(sample = "SDG", m = 3L, V = specs[[i]]$v_hat)))
U_lb <- lapply(lb_cores$core, function(cr) liangbua_vhat(sel[sel$core == cr, ]))
for (k in 3:6) for (j in seq_along(U_lb))
  SETS[[paste0(lb_cores$core[j], "_m", k)]] <- list(sample = "Liang Bua", m = k, V = U_lb[[j]], core = lb_cores$core[j])

all_rows <- do.call(rbind, lapply(names(SETS), function(nm) {
  s <- SETS[[nm]]
  n <- nrow(s$V); tot <- choose(n, s$m)
  a <- rarefied_indices(list(v_hat = s$V), m = s$m)
  b <- if (tot > CAP) rarefied_indices(list(v_hat = s$V), m = s$m, max_comb = tot) else a
  stopifnot(isTRUE(b$enumerated))
  data.frame(sample = s$sample, core = if (is.null(s$core)) nm else s$core, m = s$m, n = n, combinations = tot,
             capped = tot > CAP,
             SPI_capped = a$rarefied_SPI, SPI_full = b$rarefied_SPI,
             ER_capped = a$rarefied_ER, ER_full = b$rarefied_ER,
             IR_capped = a$rarefied_IR, IR_full = b$rarefied_IR)
}))
for (v in c("SPI", "ER", "IR")) all_rows[[paste0(v, "_diff")]] <- all_rows[[paste0(v, "_capped")]] - all_rows[[paste0(v, "_full")]]
save_result(all_rows[all_rows$capped, ], "cap_cores.csv", OUT)

mx <- do.call(rbind, lapply(split(all_rows, list(all_rows$sample, all_rows$m), drop = TRUE), function(d) {
  cc <- d[d$capped, ]
  data.frame(sample = d$sample[1], m = d$m[1], cores = nrow(d), cores_capped = nrow(cc),
             n_range = if (nrow(cc)) paste(range(cc$n), collapse = "-") else NA_character_,
             max_abs_SPI = if (nrow(cc)) max(abs(cc$SPI_diff)) else 0,
             max_abs_ER = if (nrow(cc)) max(abs(cc$ER_diff)) else 0,
             max_abs_IR = if (nrow(cc)) max(abs(cc$IR_diff)) else 0)
}))
rownames(mx) <- NULL
save_result(mx, "cap_max.csv", OUT)
print(mx, row.names = FALSE, digits = 3)

# Liang Bua group statistics, capped against full
lbr <- all_rows[all_rows$sample == "Liang Bua", ]
lbr$group <- lb_cores$group[match(lbr$core, lb_cores$core)]
lbt <- do.call(rbind, lapply(3:6, function(k) do.call(rbind, lapply(c("IR", "ER"), function(v) {
  d <- lbr[lbr$m == k, ]
  one <- function(col) {
    x <- d[[col]][d$group == GROUP_ORDER[1]]; y <- d[[col]][d$group == GROUP_ORDER[2]]
    c(mean_Hf = mean(x), mean_Hs = mean(y), p_welch = stats::t.test(x, y)$p.value, d = sens_cohen_d(x, y))
  }
  a <- one(paste0(v, "_capped")); b <- one(paste0(v, "_full"))
  data.frame(k = k, index = paste0("rarefied_", v), version = c("capped", "full"), rbind(a, b), row.names = NULL)
}))))
save_result(lbt, "cap_lb_tests.csv", OUT)
print(lbt, row.names = FALSE, digits = 4)
