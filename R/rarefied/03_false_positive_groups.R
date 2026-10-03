# R/rarefied/03_false_positive_groups.R
# -----------------------------------------------------------------------------
# How often does a group comparison find a difference that is only a difference
# in scar count? Raw values against rarefied indices, rank tests against
# Welch tests, for two and for four groups knapped identically.
#
# THE POOL. For each model of R/rarefied/rarefied_models.R (SPI, ER, IR; weak
# and strong: six cells, each read only on its own index) and every scar
# count n = 3..40, 1,500 cores are generated once. Each core carries its raw
# value (m = n) and its rarefied index (m = 3, at most 300 combinations).
# Seed per (cell, n) block: SEED_POOL + block index.
#
# THE DESIGNS. Every group has 30 cores. A core is drawn by drawing its scar
# count uniformly from the group's integer range and then one core of that
# count from the pool, both with replacement.
#   two groups    n 3-30  against  n 20-40
#   four groups   n 3-15, 3-30, 15-35, 20-40
# All groups come from the same model, so every significant result is a false
# positive. 2,000 replicate studies per cell and design, alpha = 0.05. Seed per
# (cell, design): SEED_REP + index.
#
# THE TESTS, on the raw value and on the rarefied index alike:
#   two groups    Wilcoxon rank-sum, and Welch t (t.test)
#   four groups   Kruskal-Wallis, and Welch's ANOVA (oneway.test, var.equal = FALSE)
#
# Also reported: the SD of the rarefied index at n = 3 and at n = 40 in each
# cell, and their ratio -- the spread difference a rank test mistakes for a
# location difference.
#
# ASSUMED, not recorded anywhere earlier (the original run of this table was
# not kept in the project): uniform draw of the scar count within a range, and
# draws with replacement from the pool. Everything else follows the brief of
# 2026-09-30.
#
# Output: results/rarefied/false_positive_groups.csv   rate per cell x design x value x test
#         results/rarefied/false_positive_sd.csv       rarefied-index SD at n = 3 and 40
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))
source(here::here("R", "rarefied", "rarefied_models.R"))

suppressPackageStartupMessages(library(dplyr))

SEED_POOL <- PROJECT_SEED + 300000L   # this module's two blocks of streams
SEED_REP  <- PROJECT_SEED + 400000L
N_POOL    <- 3:40
POOL_SIZE <- 1500L
MAX_COMB  <- 300L
N_GROUP   <- 30L
N_REP     <- 2000L
ALPHA     <- 0.05

DESIGNS <- list(
  two  = list(c(3L, 30L), c(20L, 40L)),
  four = list(c(3L, 15L), c(3L, 30L), c(15L, 35L), c(20L, 40L)))

cells <- expand.grid(organization = c("weak", "strong"), parameter = M_PARAMS,
                     stringsAsFactors = FALSE)[, c("parameter", "organization")]

t0 <- proc.time()[["elapsed"]]

# ---- 1. the pool ------------------------------------------------------------------
blk <- 0L
pool <- lapply(seq_len(nrow(cells)), function(ci) {
  par <- cells$parameter[ci]; lev <- M_MODELS[[par]]$level[[cells$organization[ci]]]
  gen <- M_MODELS[[par]]$gen
  rcol <- paste0("rarefied_", par)
  lapply(N_POOL, function(n) {
    b <- (ci - 1L) * length(N_POOL) + match(n, N_POOL)
    set.seed(SEED_POOL + b)
    v <- vapply(seq_len(POOL_SIZE), function(i) {
      core <- list(v_hat = gen(n, lev))
      c(raw      = rarefied_indices(core, m = n, seed = NULL)[[rcol]],   # m = n: raw
        rarefied = rarefied_indices(core, m = 3L, max_comb = MAX_COMB, seed = NULL)[[rcol]])
    }, numeric(2))
    list(raw = v["raw", ], rarefied = v["rarefied", ])
  })
})
cat(sprintf("pool: %d cells x %d scar counts x %d cores in %.0f s\n",
            nrow(cells), length(N_POOL), POOL_SIZE, proc.time()[["elapsed"]] - t0))

# ---- 2. the replicate studies ------------------------------------------------------
draw_group <- function(p, rng) {
  ns <- sample(seq(rng[1], rng[2]), N_GROUP, replace = TRUE)
  idx <- sample.int(POOL_SIZE, N_GROUP, replace = TRUE)
  k <- match(ns, N_POOL)
  list(raw      = mapply(function(a, b) p[[a]]$raw[b], k, idx),
       rarefied = mapply(function(a, b) p[[a]]$rarefied[b], k, idx))
}

pval <- function(design, y, g) {
  if (design == "two") {
    c(rank  = stats::wilcox.test(y ~ g)$p.value,
      welch = stats::t.test(y ~ g)$p.value)
  } else {
    c(rank  = stats::kruskal.test(y ~ g)$p.value,
      welch = stats::oneway.test(y ~ g, var.equal = FALSE)$p.value)
  }
}

rates <- list()
for (ci in seq_len(nrow(cells))) {
  for (di in seq_along(DESIGNS)) {
    dname <- names(DESIGNS)[di]; ranges <- DESIGNS[[di]]
    seed <- SEED_REP + (ci - 1L) * length(DESIGNS) + di
    set.seed(seed)
    P <- t(vapply(seq_len(N_REP), function(r) {
      gr <- lapply(ranges, function(rg) draw_group(pool[[ci]], rg))
      g <- factor(rep(seq_along(ranges), each = N_GROUP))
      c(raw      = pval(dname, unlist(lapply(gr, `[[`, "raw")), g),
        rarefied = pval(dname, unlist(lapply(gr, `[[`, "rarefied")), g))
    }, numeric(4)))
    rej <- colMeans(P < ALPHA)
    rates[[length(rates) + 1L]] <- tibble::tibble(
      parameter = cells$parameter[ci], organization = cells$organization[ci],
      design = dname,
      ranges = paste(vapply(ranges, paste, "", collapse = "-"), collapse = " vs "),
      value = sub("[.].*$", "", names(rej)),
      test = ifelse(sub("^.*[.]", "", names(rej)) == "rank",
                    ifelse(dname == "two", "Wilcoxon", "Kruskal-Wallis"),
                    ifelse(dname == "two", "Welch t", "Welch ANOVA")),
      rate = unname(rej),
      mc_se = sqrt(unname(rej) * (1 - unname(rej)) / N_REP),
      n_rep = N_REP, pool_size = POOL_SIZE, n_group = N_GROUP, seed = seed)
  }
}
rates <- bind_rows(rates)
save_result(rates, "false_positive_groups.csv", "rarefied")
cat(sprintf("replicate studies done in %.0f s\n", proc.time()[["elapsed"]] - t0))

# ---- 3. the spread of the rarefied index at n = 3 and n = 40 ---------------------------
sds <- bind_rows(lapply(seq_len(nrow(cells)), function(ci) tibble::tibble(
  parameter = cells$parameter[ci], organization = cells$organization[ci],
  sd_rarefied_n3  = stats::sd(pool[[ci]][[match(3L, N_POOL)]]$rarefied),
  sd_rarefied_n40 = stats::sd(pool[[ci]][[match(40L, N_POOL)]]$rarefied)))) %>%
  mutate(ratio = sd_rarefied_n3 / sd_rarefied_n40)
save_result(sds, "false_positive_sd.csv", "rarefied")

# ---- report ------------------------------------------------------------------------
cat("\nfalse-positive rate (share of 2000 studies with p < 0.05):\n")
print(as.data.frame(rates %>% select(parameter, organization, design, value, test, rate) %>%
  tidyr::pivot_wider(names_from = c(value, test), values_from = rate)),
  row.names = FALSE, digits = 3)
rng <- function(d) sprintf("%.1f%% - %.1f%%", 100 * min(d$rate), 100 * max(d$rate))
cat(sprintf("\n  rarefied + Welch:    %s\n", rng(rates %>% filter(value == "rarefied", grepl("Welch", test)))))
cat(sprintf("  rarefied + rank:     %s\n", rng(rates %>% filter(value == "rarefied", !grepl("Welch", test)))))
cat(sprintf("  raw, any test:       %s\n", rng(rates %>% filter(value == "raw"))))
cat(sprintf("  Monte Carlo SE of a 5%% rate over %d studies: %.2f%%\n",
            N_REP, 100 * sqrt(0.05 * 0.95 / N_REP)))
cat("\nrarefied-index SD at n = 3 and n = 40:\n")
print(as.data.frame(sds), row.names = FALSE, digits = 3)
