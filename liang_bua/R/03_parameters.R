# liang_bua/R/03_parameters.R
# -----------------------------------------------------------------------------
# The relations among scars (SPI, ER, IR) of the 21 Liang Bua cores, read
# as the framework reads them, and the plunge of each scar on the core plane.
#
# SINGLE CORE. SPI, ER and IR (spharmlithic, as R/debitage_params/fabric.R)
# against the 95% random interval of the same scar count (scar_baseline(),
# results/baseline/). Three-way verdict, as R/null_model/14_verdicts.R:
# "above" / "below" / "indistinguishable"; the organised side is SPI or ER
# above, IR below. Inside the interval = cannot be judged from these scars.
#
# GROUPS. H. floresiensis (10 cores) against H. sapiens (11) on the rarefied
# indices (rarefied_indices(), m = 3, at most 2000 combinations), Welch t, means
# reported. The raw values are tested too, only to show what the scar count
# does to them: the H. floresiensis cores carry more scars, and raw IR rises
# with the scar count even on random cores. Rarefied indices at m = 6 (6 scars
# per combination, the smallest scar count in the sample) are a check that
# uses more of each core.
#
# PLUNGE. Lin et al. read their isotropy ratio as the variability of scar
# plunge against the best-fit plane of the core. IR is an eigenvalue ratio of
# the orientation tensor and does not depend on any plane (checked below by
# rotating every core at random). The plunge reading is computed directly
# instead: per scar, asin(|v_hat . z|) on the plane Z = 0 of the delivered frame
# (the core plane of Lin et al.; see 01), 0 = along the plane, 90 = straight
# in -- the PRA formula with the core plane in place of the outline plane. Per
# core: median and IQR. Per-scar angles are read directly and compared between
# groups on raw values (Welch t), never against random.
#
# CORE SIZE AND REDUCTION. Volume and surface area (log), scar density SDI =
# scars per cm2 of surface, and the number of core rotations of the metadata,
# between groups (Welch t), primary sample only.
#
# SAMPLES. The Lin et al. sample (lines >= 5 mm) is the primary one; every
# line, and lines >= 5 mm plus the polyline, are run as checks (LB_SENSITIVITY).
#
# Output: liang_bua/results/lb_parameters.csv      per core, primary sample
#         liang_bua/results/lb_verdict_counts.csv  per group, primary sample
#         liang_bua/results/lb_group_tests.csv     every sample x reading
#         liang_bua/results/lb_frame_check.csv     IR vs plunge, rotation check
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))

scars <- read_lb_scars()
cores <- readr::read_csv(LB_RES("lb_cores.csv"), show_col_types = FALSE)
SIDE  <- c(SPI = "above", ER = "above", IR = "below")

verdict_of <- function(p, value, n) {
  b <- scar_baseline(p, value, n)
  v <- if (value > b$band95[["upper95"]]) "above"
       else if (value < b$band95[["lower05"]]) "below" else "indistinguishable"
  c(verdict = v, lo = b$band95[["lower05"]], hi = b$band95[["upper95"]],
    pct = b$percentile, median = b$null_median)
}

per_core <- function(sample) {
  sel <- lb_select(scars, sample$cutoff, sample$polyline)
  dplyr::bind_rows(lapply(seq_len(nrow(cores)), function(i) {
    U  <- lb_vhat(sel[sel$core == cores$core[i], ])
    n  <- nrow(U)
    fb <- par_fabric(U)
    m3 <- rarefied_indices(list(v_hat = U), m = 3L)
    m6 <- rarefied_indices(list(v_hat = U), m = 6L)
    pl <- asin(pmin(abs(U[, 3]), 1)) * 180 / pi
    row <- tibble::tibble(core = cores$core[i], group = cores$group[i], n = n,
                          SPI = fb[["SPI"]], ER = fb[["ER"]], IR = fb[["IR"]])
    for (p in NULL_PARAMS) {
      v <- verdict_of(p, fb[[p]], n)
      row[[paste0(p, "_verdict")]] <- v[["verdict"]]
      row[[paste0(p, "_lo")]]  <- as.numeric(v[["lo"]])
      row[[paste0(p, "_hi")]]  <- as.numeric(v[["hi"]])
      row[[paste0(p, "_pct")]] <- as.numeric(v[["pct"]])
      row[[paste0(p, "_null_median")]] <- as.numeric(v[["median"]])
    }
    row$organised <- row$SPI_verdict == "above" | row$ER_verdict == "above" |
                     row$IR_verdict == "below"
    dplyr::bind_cols(row,
      tibble::tibble(rarefied_SPI = m3$rarefied_SPI, rarefied_ER = m3$rarefied_ER,
                     rarefied_IR = m3$rarefied_IR, n_comb_rarefied = m3$n_comb,
                     rarefied_m6_SPI = m6$rarefied_SPI, rarefied_m6_ER = m6$rarefied_ER,
                     rarefied_m6_IR = m6$rarefied_IR,
                     plunge_median = stats::median(pl), plunge_IQR = stats::IQR(pl),
                     plunge_mean = mean(pl)))
  }))
}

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

# --- every sample --------------------------------------------------------------------
tabs  <- lapply(LB_SENSITIVITY, per_core)
tests <- dplyr::bind_rows(lapply(names(tabs), function(s) {
  d <- tabs[[s]]
  dplyr::bind_rows(
    welch(d, "n", "scar count", s),
    dplyr::bind_rows(lapply(NULL_PARAMS, function(p) welch(d, p, "raw", s))),
    dplyr::bind_rows(lapply(NULL_PARAMS, function(p)
      welch(d, paste0("rarefied_", p), "rarefied indices (m = 3)", s))),
    dplyr::bind_rows(lapply(NULL_PARAMS, function(p)
      welch(d, paste0("rarefied_m6_", p), "rarefied indices (m = 6)", s))),
    welch(d, "plunge_median", "plunge on the core plane", s),
    welch(d, "plunge_IQR", "plunge on the core plane", s))
}))

d <- tabs$lin2024
d <- dplyr::left_join(d, cores %>% select(core, ID, Object_ID, Context, delaTorre2011,
                                          Vol, SA, Platform_n), by = "core")

counts <- d %>%
  mutate(group = group_factor(group)) %>%
  group_by(group) %>%
  summarise(cores = dplyr::n(), scars = sum(n), n_median = stats::median(n),
            SPI_above = sum(SPI_verdict == "above"),
            ER_above = sum(ER_verdict == "above"),
            IR_below = sum(IR_verdict == "below"),
            IR_above = sum(IR_verdict == "above"),
            organised = sum(organised), .groups = "drop") %>%
  mutate(group = as.character(group))
counts <- dplyr::bind_rows(counts, counts %>% select(-group) %>%
  summarise(dplyr::across(c(cores, scars, SPI_above, ER_above, IR_below, IR_above,
                            organised), sum), n_median = stats::median(d$n)) %>%
  mutate(group = "All", .before = 1))

# --- IR and the plane: what the isotropy ratio does and does not read ----------------
# (1) rotate every core by a random rotation: IR and ER do not move, the
#     plunge on Z = 0 does; (2) across cores, how closely IR follows the plunge
#     IQR, and how closely the plunge IQR separates the groups compared with IR.
set.seed(SEED_LB + 1L)
sel <- lb_select(scars)
rot <- dplyr::bind_rows(lapply(cores$core, function(cc) {
  U <- lb_vhat(sel[sel$core == cc, ])
  Q <- qr.Q(qr(matrix(stats::rnorm(9), 3)))
  U2 <- U %*% t(Q)
  a <- par_fabric(U); b <- par_fabric(U2)
  tibble::tibble(core = cc, d_IR = abs(a[["IR"]] - b[["IR"]]),
                 d_ER = abs(a[["ER"]] - b[["ER"]]),
                 d_plunge_IQR = abs(stats::IQR(asin(abs(U[, 3])) * 180 / pi) -
                                    stats::IQR(asin(abs(U2[, 3])) * 180 / pi)))
}))
ct_iqr <- stats::cor.test(d$IR, d$plunge_IQR, method = "spearman", exact = FALSE)
ct_m3  <- stats::cor.test(d$rarefied_IR, d$plunge_IQR, method = "spearman", exact = FALSE)
ct_n   <- stats::cor.test(d$IR, d$n, method = "spearman", exact = FALSE)
ct_rot_raw <- stats::cor.test(d$IR, d$Platform_n, method = "spearman", exact = FALSE)
ct_rot_m3  <- stats::cor.test(d$rarefied_IR, d$Platform_n, method = "spearman", exact = FALSE)
ct_rot_n   <- stats::cor.test(d$n, d$Platform_n, method = "spearman", exact = FALSE)
pc_rot <- stats::lm(rarefied_IR ~ Platform_n + n, d)
frame <- tibble::tribble(
  ~quantity, ~value,
  "random rotation: largest change in IR",            max(rot$d_IR),
  "random rotation: largest change in ER",          max(rot$d_ER),
  "random rotation: largest change in plunge IQR (deg)", max(rot$d_plunge_IQR),
  "Spearman rho, IR vs plunge IQR",                   unname(ct_iqr$estimate),
  "p",                                                 ct_iqr$p.value,
  "Spearman rho, rarefied IR vs plunge IQR",           unname(ct_m3$estimate),
  "p",                                                 ct_m3$p.value,
  "Spearman rho, IR vs scar count",                   unname(ct_n$estimate),
  "p",                                                 ct_n$p.value,
  "Spearman rho, IR vs rotations",                    unname(ct_rot_raw$estimate),
  "p",                                                 ct_rot_raw$p.value,
  "Spearman rho, rarefied IR vs rotations",            unname(ct_rot_m3$estimate),
  "p",                                                 ct_rot_m3$p.value,
  "Spearman rho, scar count vs rotations",             unname(ct_rot_n$estimate),
  "p",                                                 ct_rot_n$p.value,
  "rarefied IR ~ rotations + n: rotations coefficient", coef(pc_rot)[["Platform_n"]],
  "p",                                                 summary(pc_rot)$coefficients["Platform_n", 4])

# core size and reduction intensity, primary sample: volume and surface area
# (log), SDI = scars per cm2 of surface (Clarkson 2013), core rotations
d$log_Vol <- log(d$Vol); d$log_SA <- log(d$SA); d$SDI <- d$n / (d$SA / 100)
tests <- dplyr::bind_rows(tests, dplyr::bind_rows(lapply(
  c("log_Vol", "log_SA", "SDI", "Platform_n"),
  function(v) welch(d, v, "core size and reduction", "lin2024"))))

lb_write(d, "lb_parameters.csv")
lb_write(counts, "lb_verdict_counts.csv")
lb_write(tests, "lb_group_tests.csv")
lb_write(frame, "lb_frame_check.csv")

cat("\n=== 03  SPI, ER, IR and plunge, Liang Bua ===\n")
cat("  single cores against the random interval of their own scar count:\n")
print(as.data.frame(counts), row.names = FALSE)
cat("\n  group tests, Lin et al. sample (H. floresiensis - H. sapiens):\n")
print(as.data.frame(tests %>% filter(sample == "lin2024") %>%
  transmute(reading, variable, mean_Hf, mean_Hs, diff, ci_lo, ci_hi, p_welch, p_mw)),
  row.names = FALSE, digits = 3)
cat("\n  the same tests in the two check samples (p, Welch):\n")
print(as.data.frame(tests %>% select(sample, reading, variable, p_welch) %>%
  tidyr::pivot_wider(names_from = sample, values_from = p_welch)), row.names = FALSE, digits = 3)
cat("\n  IR and the plane:\n")
print(as.data.frame(frame), row.names = FALSE, digits = 3)
