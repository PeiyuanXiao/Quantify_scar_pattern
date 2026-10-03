# liang_bua/R/02_lin2024_replication.R
# -----------------------------------------------------------------------------
# Reproduce every number Lin et al. (2024, JAS 167:105998, section 4) report for
# the 21 Liang Bua multiplatform cores, from the vector files alone.
#
# THEIR QUANTITIES (Benn 1994; McPherron 2018), on the unit directions of the
# scars of a core: T = mean(v_hat v_hat^T), eigenvalues S1 >= S2 >= S3,
#   elongation ratio  1 - S2/S1        (= ER of this project)
#   isotropy ratio    S3/S1            (= IR of this project)
#   scar pattern angle  acos(|sum v| / sum |v|) in degrees: Clarkson et al.
#                     (2006) on LENGTH-WEIGHTED vectors, whole core, no halves
# Mann-Whitney U as wilcox.test(H. sapiens, H. floresiensis); W is the rank sum
# statistic of the first sample, which is how the W values of the paper read
# (W = 17 for isotropy: the modern human cores rank low).
#
# THE SAMPLE that reproduces them: the NURBS line objects of each file with a
# start-to-end length of at least 5 mm (their "5 mm cut-off"); the one polyline
# per file left out. Other choices do not reproduce the paper (printed below).
#
# REGRESSIONS, as the supplement of the paper models them (transformations
# found by matching the reported F): isotropy and elongation on scar count +
# log(volume); isotropy on scar count alone; each on log(SDI), SDI = scar count
# / surface area (Clarkson 2013); isotropy on the number of core rotations
# (Platform_n), which the paper fits on 20 cores -- leaving out LBA12_168
# reproduces F, the coefficient, the adjusted R2 and the group medians 9 and 7.5.
#
# The values of the paper are typed in below as LITERATURE values (the
# targets); everything else is computed.
#
# Output: liang_bua/results/lin2024_core_values.csv   per core
#         liang_bua/results/lin2024_replication.csv   paper vs reproduced
#         liang_bua/results/lin2024_sample_choice.csv the other samples tried
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))

scars <- read_lb_scars()
cores <- readr::read_csv(LB_RES("lb_cores.csv"), show_col_types = FALSE)

lin_values <- function(g) {
  S <- as.matrix(g[, c("Start_X", "Start_Y", "Start_Z")])
  V <- as.matrix(g[, c("End_X", "End_Y", "End_Z")]) - S
  L <- sqrt(rowSums(V^2)); U <- V / L
  ev <- eigen(crossprod(U) / nrow(U), symmetric = TRUE, only.values = TRUE)$values
  spi_w <- sqrt(sum(colSums(V)^2)) / sum(L)
  c(n = nrow(U), elongation = 1 - ev[2] / ev[1], isotropy = ev[3] / ev[1],
    spi_weighted = spi_w, spa = acos(spi_w) * 180 / pi)
}
values_for <- function(cutoff, polyline) {
  sel <- lb_select(scars, cutoff, polyline)
  v <- t(vapply(cores$core, function(cc) lin_values(sel[sel$core == cc, ]), numeric(5)))
  dplyr::bind_cols(cores %>% select(ID, core, Object_ID, Context, group, delaTorre2011,
                                    Vol, SA, Platform_n),
                   tibble::as_tibble(v))
}
mw <- function(d, v) {
  hs <- d$group == "H. sapiens"
  w <- stats::wilcox.test(d[[v]][hs], d[[v]][!hs], exact = TRUE)
  c(W = unname(w$statistic), p = w$p.value)
}
ftest <- function(fit) {
  s <- summary(fit); f <- s$fstatistic
  c(F = unname(f[1]), df1 = unname(f[2]), df2 = unname(f[3]),
    p = unname(stats::pf(f[1], f[2], f[3], lower.tail = FALSE)), adjR2 = s$adj.r.squared)
}

# --- which sample reproduces the paper ---------------------------------------------
tries <- expand.grid(cutoff = c(0, 5, 10), polyline = c(FALSE, TRUE))
choice <- dplyr::bind_rows(lapply(seq_len(nrow(tries)), function(i) {
  d <- values_for(tries$cutoff[i], tries$polyline[i])
  tibble::tibble(cutoff_mm = tries$cutoff[i], polyline = tries$polyline[i],
                 scars = sum(d$n),
                 W_isotropy = mw(d, "isotropy")[["W"]], p_isotropy = mw(d, "isotropy")[["p"]],
                 W_elongation = mw(d, "elongation")[["W"]], p_elongation = mw(d, "elongation")[["p"]],
                 W_spa = mw(d, "spa")[["W"]], p_spa = mw(d, "spa")[["p"]],
                 isotropy_max = max(d$isotropy))
}))

# --- the reproduction on the Lin et al. sample ---------------------------------------
d <- values_for(LB_CUTOFF_MM, FALSE)
d$SDI <- d$n / d$SA
top2 <- order(d$isotropy, decreasing = TRUE)[1:2]
d_ex <- d[-top2, ]
d20  <- d[d$core != "LBA12_168", ]

r_ir   <- mw(d, "isotropy");   r_er <- mw(d, "elongation")
r_isoex <- mw(d_ex, "isotropy"); r_spa <- mw(d, "spa")
f_ir_nv <- ftest(stats::lm(isotropy ~ n + log(Vol), d))
f_er_nv <- ftest(stats::lm(elongation ~ n + log(Vol), d))
f_ir_n  <- ftest(stats::lm(isotropy ~ n, d))
f_ir_sd <- ftest(stats::lm(isotropy ~ log(SDI), d))
f_er_sd <- ftest(stats::lm(elongation ~ log(SDI), d))
fit_rot  <- stats::lm(isotropy ~ Platform_n, d20)
f_rot    <- ftest(fit_rot)
c_rot    <- summary(fit_rot)$coefficients
f_rot21  <- ftest(stats::lm(isotropy ~ Platform_n, d))
med_rot  <- tapply(d20$Platform_n, d20$group, stats::median)

rep <- tibble::tribble(
  ~quantity, ~paper, ~reproduced,
  "isotropy, Mann-Whitney W",                       17,    r_ir[["W"]],
  "isotropy, Mann-Whitney p",                       0.006, r_ir[["p"]],
  "elongation, Mann-Whitney W",                     82,    r_er[["W"]],
  "elongation, Mann-Whitney p",                     0.06,  r_er[["p"]],
  "isotropy, highest value",                        0.63,  d$isotropy[top2[1]],
  "isotropy, second highest value",                 0.56,  d$isotropy[top2[2]],
  "isotropy without those two, W",                  17,    r_isoex[["W"]],
  "isotropy without those two, p",                  0.03,  r_isoex[["p"]],
  "scar pattern angle, Mann-Whitney W",             53,    r_spa[["W"]],
  "scar pattern angle, Mann-Whitney p",             0.92,  r_spa[["p"]],
  "elongation ~ n + log(volume), F(2,18)",          0.16,  f_er_nv[["F"]],
  "elongation ~ n + log(volume), p",                0.85,  f_er_nv[["p"]],
  "isotropy ~ n + log(volume), F(2,18)",            2.88,  f_ir_nv[["F"]],
  "isotropy ~ n + log(volume), p",                  0.08,  f_ir_nv[["p"]],
  "isotropy ~ n, F(1,19)",                          5.49,  f_ir_n[["F"]],
  "isotropy ~ n, p",                                0.03,  f_ir_n[["p"]],
  "isotropy ~ log(SDI), F(1,19)",                   3.04,  f_ir_sd[["F"]],
  "isotropy ~ log(SDI), p",                         0.10,  f_ir_sd[["p"]],
  "elongation ~ log(SDI), F(1,19)",                 0.35,  f_er_sd[["F"]],
  "elongation ~ log(SDI), p",                       0.56,  f_er_sd[["p"]],
  "isotropy ~ rotations (20 cores), F(1,18)",       5.71,  f_rot[["F"]],
  "isotropy ~ rotations (20 cores), p",             0.03,  f_rot[["p"]],
  "isotropy ~ rotations (20 cores), coefficient",   0.04,  c_rot[2, 1],
  "isotropy ~ rotations (20 cores), coefficient SE", 0.02, c_rot[2, 2],
  "isotropy ~ rotations (20 cores), intercept",     -0.09, c_rot[1, 1],
  "isotropy ~ rotations (20 cores), intercept SE",  0.15,  c_rot[1, 2],
  "isotropy ~ rotations (20 cores), adjusted R2",   0.20,  f_rot[["adjR2"]],
  "rotations, median, H. floresiensis",             9,     med_rot[["H. floresiensis"]],
  "rotations, median, H. sapiens",                  7.5,   med_rot[["H. sapiens"]])
# a reported value is matched when the reproduced one rounds (or truncates) to
# it at the number of decimals the paper gives
dec <- function(x) { s <- format(x, scientific = FALSE); ifelse(grepl(".", s, fixed = TRUE),
  nchar(sub("^[^.]*[.]", "", s)), 0L) }
rep$decimals <- vapply(rep$paper, dec, 1L)
rep$match <- abs(round(rep$reproduced, rep$decimals) - rep$paper) < 1e-9 |
             abs(trunc(rep$reproduced * 10^rep$decimals) / 10^rep$decimals - rep$paper) < 1e-9

lb_write(d %>% select(-SDI), "lin2024_core_values.csv")
lb_write(rep, "lin2024_replication.csv")
lb_write(choice, "lin2024_sample_choice.csv")

cat("\n=== 02  Lin et al. (2024), Liang Bua section, reproduced ===\n")
print(as.data.frame(rep %>% mutate(reproduced = signif(reproduced, 4))), row.names = FALSE)
cat(sprintf("\n  %d of %d reported values reproduced\n", sum(rep$match), nrow(rep)))
cat(sprintf("  (the rotations regression with all 21 cores: F(1,19) = %.2f, p = %.3f)\n",
            f_rot21[["F"]], f_rot21[["p"]]))
cat("\n  other samples, for comparison (paper: W 17 / 82 / 53, top isotropy 0.63):\n")
print(as.data.frame(choice), row.names = FALSE, digits = 3)
