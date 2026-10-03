# R/null_model/32_bispec_null_bounds.R
# -----------------------------------------------------------------------------
# STEPS 3-5 of the bispectrum baseline -- a decision bound for every scar count,
# checked, summarised, tabulated and drawn.
#
# STEP 3. For each n, from its 5000 replicates: the mean, SD and covariance of
# the 28 features, the Mahalanobis D^2 of every replicate about that centre
# (each feature standardised by the random mean and SD of its n, then combined
# through the correlation between features), and the 97.5th percentile of D^2
# as the bound. D^2 is computed through the correlation matrix with a
# pseudo-inverse (eigenvalues below 1e-10 of the largest dropped; the rank kept
# is reported). The bound is the EMPIRICAL percentile, never chisq(28): the
# features are cubic in the coefficients, so D^2 has a far heavier tail than a
# chi-square, and the chi-square quantile is printed beside it only to show by
# how much.
#
# STEP 4b. False positives. The independent 1000-replicate batch of stage 31,
# which no fit has seen, is scored against the centre and bound of its n; the
# share above the bound should be about 2.5%. Reported per n with a binomial
# interval, and pooled.
#
# STEP 5.
#   1. baseline_table.csv gains a column bispectrum_bound: the D^2 bound at the
#      n of that row (empty past n = 60, where only IR is tabulated). It is
#      added by editing the lines of the file, so every existing byte -- which
#      scar_baseline() checks to the bit -- is left alone; rerunning 10b drops
#      the column, rerunning this stage puts it back.
#   2. How the random spread moves with n: sd_k(n) / sd_k(20), median over the
#      28 features k.
#   3. The figure: the bound against n, and the spread ratio against n.
#   4. The mean, SD, covariance, eigen-decomposition, bound and null D^2 of
#      every n are saved for stages 33 and 35.
#
# Input : results/null_model/bispec_null_sims.rds (31)
#         results/baseline/baseline_table.csv (10b)
# Output: results/null_model/bispec_null_fits.rds      per-n fits, for 33 and 35
#         results/null_model/bispec_null_bounds.csv    bound, false positives, per n
#         results/null_model/bispec_null_scaling.csv   spread against n = 20, per n
#         results/null_model/bispec_null_summary.csv   pooled false positives
#         results/baseline/baseline_table.csv          + bispectrum_bound
#         figures/null_model/fig_bispec_baseline.png
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "bispec_common.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

t0 <- proc.time()[["elapsed"]]

PROB  <- 0.975
N_REF <- 20L

sims <- readRDS(NULL_DIR("bispec_null_sims.rds"))
stopifnot(identical(sims$features, FEATURES))
N_BIS <- sims$n

# --- STEP 3 + 4b ------------------------------------------------------------------
fits <- vector("list", length(N_BIS)); names(fits) <- N_BIS
binci <- function(k, n) stats::binom.test(k, n)$conf.int
CHISQ <- stats::qchisq(PROB, df = length(FEATURES))
bounds <- vector("list", length(N_BIS))
for (i in seq_along(N_BIS)) {
  X  <- sims$main[[i]]$X; Xf <- sims$fp[[i]]$X
  f  <- null_fit(X)
  d2 <- mahal2(X, f)
  f$bound   <- unname(stats::quantile(d2, PROB))
  f$d2_null <- d2
  d2f <- mahal2(Xf, f)
  ci  <- binci(sum(d2f > f$bound), length(d2f))
  fits[[i]] <- f[c("mean", "sd", "cov", "cor", "vec", "val", "rank", "cond",
                   "bound", "d2_null")]
  bounds[[i]] <- tibble::tibble(n = N_BIS[i], bound = f$bound, chisq28_975 = CHISQ,
                                d2_median = stats::median(d2), rank = f$rank,
                                cond = f$cond, fp_n = length(d2f),
                                fp_above = sum(d2f > f$bound),
                                fp_rate = mean(d2f > f$bound),
                                fp_ci_lo = ci[1], fp_ci_hi = ci[2])
}
bounds <- dplyr::bind_rows(bounds)

# --- STEP 5.2  spread against n = 20 ------------------------------------------------
ref <- fits[[as.character(N_REF)]]
scaling <- dplyr::bind_rows(lapply(seq_along(N_BIS), function(i) {
  r <- fits[[i]]$sd / ref$sd
  tibble::tibble(n = N_BIS[i], sd_ratio_median = stats::median(r),
                 sd_ratio_min = min(r), sd_ratio_max = max(r))
}))

pci <- binci(sum(bounds$fp_above), sum(bounds$fp_n))
summary_tab <- tibble::tibble(
  quantity = c("false positives, pooled", "false positives, 95% CI low",
               "false positives, 95% CI high", "false positives, cores scored",
               "false positives, lowest per-n rate", "false positives, highest per-n rate",
               "bound, lowest", "bound, highest",
               "spread at n = 6 relative to n = 20 (median over features)"),
  value = c(sum(bounds$fp_above) / sum(bounds$fp_n), pci[1], pci[2],
            sum(bounds$fp_n), min(bounds$fp_rate), max(bounds$fp_rate),
            min(bounds$bound), max(bounds$bound),
            scaling$sd_ratio_median[scaling$n == 6]))

readr::write_csv(bounds,      NULL_DIR("bispec_null_bounds.csv"))
readr::write_csv(scaling,     NULL_DIR("bispec_null_scaling.csv"))
readr::write_csv(summary_tab, NULL_DIR("bispec_null_summary.csv"))
saveRDS(list(n = N_BIS, features = FEATURES, prob = PROB, weight = sims$weight,
             pinv_tol = PINV_TOL, fits = fits),
        NULL_DIR("bispec_null_fits.rds"))

# --- STEP 5.1  the column in the baseline table ---------------------------------------
# Line-level edit: the header comment gains a paragraph, the CSV header gains a
# field, and every data row gains the bound of its n. Nothing already there moves.
TAB_PATH <- here::here("results", "baseline", "baseline_table.csv")
lines <- readLines(TAB_PATH, encoding = "UTF-8")
is_c  <- startsWith(lines, "#")
hdr_i <- which(!is_c)[1]
fields <- strsplit(lines[hdr_i], ",", fixed = TRUE)[[1]]
col_at <- match("bispectrum_bound", fields)
MARK <- "# BISPECTRUM_BOUND."
body <- lines[seq.int(hdr_i, length(lines))]
body <- body[nzchar(body)]
if (!is.na(col_at)) {                       # rerun: strip the column first
  body <- vapply(strsplit(body, ",", fixed = TRUE),
                 function(x) paste(x[-col_at], collapse = ","), "")
}
comments <- lines[is_c]
if (any(startsWith(comments, MARK))) {      # rerun: drop the old paragraph
  k <- which(startsWith(comments, MARK))
  comments <- comments[seq_len(k - 2L)]     # and the "#" spacer above it
}
n_idx <- match("n", strsplit(body[1], ",", fixed = TRUE)[[1]])
row_n <- as.integer(vapply(strsplit(body[-1], ",", fixed = TRUE), `[`, "", n_idx))
bnd <- bounds$bound[match(row_n, bounds$n)]
bnd_txt <- ifelse(is.na(bnd), "", format(bnd, digits = 15, trim = TRUE))
body <- c(paste0(body[1], ",bispectrum_bound"), paste0(body[-1], ",", bnd_txt))
note <- c("#",
  paste(MARK, "The last column is not a bound on the parameter of the row:"),
  "# it is the decision bound for the 28-feature direction BISPECTRUM (not",
  "# normalised) of a core with that n -- the 97.5th percentile of the",
  "# Mahalanobis D^2 of 5000 random cores about their own mean and covariance",
  "# (R/null_model/31-32). It repeats across the parameter rows of one n and is",
  "# empty past n = 60. A core whose D^2, taken about the mean and covariance for",
  "# its own n (results/null_model/bispec_null_fits.rds), exceeds it is above",
  "# random. The bound is empirical; chisq(28) would put it far too low.")
raw_bytes <- readBin(TAB_PATH, "raw", file.size(TAB_PATH))
eol_c <- if (any(raw_bytes == as.raw(13L))) "\r\n" else "\n"
con <- file(TAB_PATH, open = "wb")
writeLines(c(comments, note), con, sep = eol_c)
writeLines(body, con, sep = "\n")
close(con)

# the rest of the table must still be exactly what scar_baseline() expects, and
# the column must be the bound of the verdicts
scar_baseline_reset()
invisible(.baseline_data("table"))
chk <- utils::read.csv(TAB_PATH, comment.char = "#")
stopifnot(all(abs(chk$bispectrum_bound[chk$n <= 60] -
                  bounds$bound[match(chk$n[chk$n <= 60], bounds$n)]) <
                1e-12 * max(bounds$bound)),
          all(is.na(chk$bispectrum_bound[chk$n > 60])))

# --- STEP 5.3  the figure ---------------------------------------------------------------
COL <- "#8A7A68"
p_bound <- ggplot(bounds, aes(n, bound)) +
  geom_line(linewidth = 0.7, colour = COL) + geom_point(size = 1.3, colour = COL) +
  scale_x_continuous(breaks = c(3, seq(10, 60, 10))) +
  expand_limits(y = 0) +
  labs(x = "Number of scars", y = expression(97.5*"% bound of "*italic(D)^2)) +
  theme_spharm()

p_ratio <- ggplot(scaling, aes(n, sd_ratio_median)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4,
             colour = COL_GUIDE) +
  geom_vline(xintercept = N_REF, linetype = "dotted", linewidth = 0.4,
             colour = COL_GUIDE) +
  geom_line(linewidth = 0.7, colour = COL) + geom_point(size = 1.3, colour = COL) +
  scale_x_continuous(breaks = c(3, seq(10, 60, 10))) +
  scale_y_log10() +
  labs(x = "Number of scars",
       y = expression("Random spread relative to "*italic(n)*" = 20")) +
  theme_spharm()

fig <- (p_bound | p_ratio) + plot_annotation(tag_levels = "a")
save_figure(fig, "fig_bispec_baseline.png", "null_model", width = 9, height = 3.8)

# --- report ------------------------------------------------------------------------------
cat("=== STEP 3  D^2 bound per scar count (97.5th percentile of 5000 random cores) ===\n")
show <- bounds %>% filter(n %in% c(3:10, 12, 15, 20, 25, 30, 40, 50, 60)) %>%
  transmute(n, bound, d2_median, rank,
            fp = sprintf("%.1f%% [%.1f, %.1f]", 100 * fp_rate, 100 * fp_ci_lo, 100 * fp_ci_hi))
print(as.data.frame(show), row.names = FALSE, digits = 4)
cat(sprintf("  chisq(28) 97.5%% = %.1f, for comparison only\n", CHISQ))
cat(sprintf("  covariance rank kept: %s; largest condition number %.1e\n",
            paste(unique(bounds$rank), collapse = ", "), max(bounds$cond)))
cat("\n=== STEP 4b  false positives on the independent batch (1000 per n) ===\n")
cat(sprintf("  pooled %.2f%% [%.2f, %.2f] over %d cores; per n %.1f%% - %.1f%%\n",
            100 * summary_tab$value[1], 100 * pci[1], 100 * pci[2], sum(bounds$fp_n),
            100 * min(bounds$fp_rate), 100 * max(bounds$fp_rate)))
cat(sprintf("  random spread at n = 6 relative to n = 20: %.1f\n",
            scaling$sd_ratio_median[scaling$n == 6]))
for (p in c(NULL_DIR("bispec_null_fits.rds"), NULL_DIR("bispec_null_bounds.csv"),
            NULL_DIR("bispec_null_scaling.csv"), NULL_DIR("bispec_null_summary.csv"),
            TAB_PATH))
  cat(sprintf("  wrote %s\n", fs_rel(p)))
cat(sprintf("  32 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
