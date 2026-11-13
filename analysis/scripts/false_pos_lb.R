# false_pos_lb.R -- the false-positive simulation of false_pos_tests.R in the
# design of the Liang Bua comparison. Generating models, pool, replicate count
# and tests are those of false_pos_tests.R (two-group design); two things
# change: the groups have 10 and 11 cores, and the scar counts of the cores in
# every replicate are the observed scar counts of the H. floresiensis and
# H. sapiens cores (lines >= 5 mm), one simulated core per observed core. Each
# simulated core is drawn with replacement from the pool cores of its scar
# count. All cores come from one model, so every p < 0.05 is a false positive.
# Raw value and rarefied index (m = 3), each read on the index of its model;
# Welch t and Wilcoxon (Mann-Whitney U, the test of Lin et al. 2024).
#
# Input : results/false_pos_pool/pool.rds,
#         results/liangbua_vectors/lb_scars.csv, lb_cores.csv
# Output: results/false_pos_lb/false_positive_lb.csv
# Seed  : SEED_LB + 30 + cell index, one per model cell

source("analysis/scripts/setup.R")
OUT <- "false_pos_lb"

SEED_FPLB <- SEED_LB + 30L
N_REP_FP  <- 2000L        # as false_pos_tests.R
ALPHA     <- 0.05         # as false_pos_tests.R

pp <- readRDS(here::here("results", "false_pos_pool", "pool.rds"))
cells <- pp$cells; N_POOL <- pp$n; POOL_SIZE <- pp$pool_size; pool <- pp$pool

# the observed scar counts, as liangbua_groups.R counts them
scars <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)
sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
n_obs <- vapply(cores$core, function(cr) nrow(liangbua_vhat(sel[sel$core == cr, ])), integer(1))
N_GROUPS <- lapply(GROUP_ORDER, function(g) unname(n_obs[cores$group == g]))   # H. floresiensis, H. sapiens
stopifnot(lengths(N_GROUPS) == c(10L, 11L), all(unlist(N_GROUPS) %in% N_POOL))

# the pool of a cell as two POOL_SIZE x length(N_POOL) matrices (core, scar count)
pool_mat <- lapply(pool, function(p) list(raw      = vapply(p, `[[`, numeric(POOL_SIZE), "raw"),
                                          rarefied = vapply(p, `[[`, numeric(POOL_SIZE), "rarefied")))

# one simulated core per observed core, of the same scar count
draw_group <- function(pm, ns) {
  ij <- cbind(sample.int(POOL_SIZE, length(ns), replace = TRUE), match(ns, N_POOL))
  list(raw = pm$raw[ij], rarefied = pm$rarefied[ij])
}

# the two-group tests of false_pos_tests.R
pval <- function(y, g) {
  ab <- split(y, g)
  c(rank  = stats::wilcox.test(ab[[1]], ab[[2]])$p.value,
    welch = stats::t.test(ab[[1]], ab[[2]])$p.value)
}

g <- factor(rep(seq_along(N_GROUPS), lengths(N_GROUPS)))
rates <- par_lapply(seq_len(nrow(cells)), function(ci) {
  seed <- SEED_FPLB + ci
  set.seed(seed)
  P <- t(vapply(seq_len(N_REP_FP), function(r) {
    gr <- lapply(N_GROUPS, function(ns) draw_group(pool_mat[[ci]], ns))
    c(raw      = pval(unlist(lapply(gr, `[[`, "raw")), g),
      rarefied = pval(unlist(lapply(gr, `[[`, "rarefied")), g))
  }, numeric(4)))
  rej <- colMeans(P < ALPHA)
  tibble::tibble(
    parameter = cells$parameter[ci], organization = cells$organization[ci],
    design = "Liang Bua",
    scar_counts = paste(vapply(N_GROUPS, function(ns) paste(sort(ns), collapse = " "), ""),
                        collapse = " vs "),
    value = sub("[.].*$", "", names(rej)),
    test = ifelse(sub("^.*[.]", "", names(rej)) == "rank", "Wilcoxon", "Welch t"),
    rate = unname(rej),
    mc_se = sqrt(unname(rej) * (1 - unname(rej)) / N_REP_FP),
    n_rep = N_REP_FP, pool_size = POOL_SIZE,
    n_Hf = length(N_GROUPS[[1]]), n_Hs = length(N_GROUPS[[2]]),
    scar_min_Hf = min(N_GROUPS[[1]]), scar_max_Hf = max(N_GROUPS[[1]]),
    scar_min_Hs = min(N_GROUPS[[2]]), scar_max_Hs = max(N_GROUPS[[2]]),
    seed = seed)
})
rates <- bind_rows(rates)
save_result(rates, "false_positive_lb.csv", OUT)
print(as.data.frame(rates[, c("parameter", "organization", "value", "test", "rate", "mc_se")]),
      digits = 3, row.names = FALSE)
