# false_pos_tests.R -- how often a group comparison finds a difference that is
# only a difference in scar count. Every group has 30 cores; a core is drawn by
# drawing its scar count uniformly from the range of its group and then one core
# of that count from the pool, both with replacement. Two groups: n 3-30 against
# 20-40; four groups: 3-15, 3-30, 15-35, 20-40. All groups come from one model,
# so every p < 0.05 is a false positive; 2000 replicate studies per cell and
# design. Tests on the raw value and on the rarefied index: Wilcoxon and Welch t
# (two groups), Kruskal-Wallis and Welch ANOVA (four groups).
#
# Input : results/false_pos_pool/pool.rds
# Output: results/false_pos_tests/false_positive_groups.csv
# Seed  : PROJECT_SEED + 400000 + index, one per (cell, design)

source("analysis/scripts/setup.R")

SEED_REP <- PROJECT_SEED + 400000L
N_GROUP  <- 30L
N_REP_FP <- 2000L
ALPHA    <- 0.05

pp <- readRDS(here::here("results", "false_pos_pool", "pool.rds"))
cells <- pp$cells; N_POOL <- pp$n; POOL_SIZE <- pp$pool_size; pool <- pp$pool

DESIGNS <- list(
  two  = list(c(3L, 30L), c(20L, 40L)),
  four = list(c(3L, 15L), c(3L, 30L), c(15L, 35L), c(20L, 40L)))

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
    P <- t(vapply(seq_len(N_REP_FP), function(r) {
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
      mc_se = sqrt(unname(rej) * (1 - unname(rej)) / N_REP_FP),
      n_rep = N_REP_FP, pool_size = POOL_SIZE, n_group = N_GROUP, seed = seed)
  }
}
rates <- bind_rows(rates)
save_result(rates, "false_positive_groups.csv", "false_pos_tests")
