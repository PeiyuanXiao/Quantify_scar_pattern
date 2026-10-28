# false_pos_pool.R -- the pool of simulated cores the group false-positive tests
# draw from. For each model of rarefied_models.R (SPI, ER, IR; weak and strong:
# six cells, each read only on its own index) and every n = 3..40, 1500 cores,
# each with its raw value (m = n) and rarefied index (m = 3, at most 300
# combinations). Also the SD of the rarefied index at n = 3 and n = 40.
#
# Input : none
# Output: results/false_pos_pool/pool.rds (cell x n list of raw and rarefied
#         values), false_positive_sd.csv
# Seed  : PROJECT_SEED + 300000 + block index, one block per (cell, n)

source("analysis/scripts/setup.R")
OUT <- "false_pos_pool"

SEED_POOL <- PROJECT_SEED + 300000L
N_POOL    <- 3:40
POOL_SIZE <- 1500L
MAX_COMB  <- 300L

cells <- expand.grid(organization = c("weak", "strong"), parameter = M_PARAMS,
                     stringsAsFactors = FALSE)[, c("parameter", "organization")]

# one block per (cell, n), b = its row of `blocks`; all 228 in one parallel map
blocks <- expand.grid(n = N_POOL, ci = seq_len(nrow(cells)))
flat <- par_lapply(seq_len(nrow(blocks)), function(b) {
  ci <- blocks$ci[b]; n <- blocks$n[b]
  par <- cells$parameter[ci]; lev <- M_MODELS[[par]]$level[[cells$organization[ci]]]
  gen <- M_MODELS[[par]]$gen
  rcol <- paste0("rarefied_", par)
  set.seed(SEED_POOL + b)
  v <- vapply(seq_len(POOL_SIZE), function(i) {
    core <- list(v_hat = gen(n, lev))
    c(raw      = rarefied_indices(core, m = n, seed = NULL)[[rcol]],   # m = n: raw
      rarefied = rarefied_indices(core, m = 3L, max_comb = MAX_COMB, seed = NULL)[[rcol]])
  }, numeric(2))
  list(raw = v["raw", ], rarefied = v["rarefied", ])
})
pool <- lapply(seq_len(nrow(cells)), function(ci) flat[blocks$ci == ci])

pool_path <- file.path(results_dir(OUT), "pool.rds")
saveRDS(list(cells = cells, n = N_POOL, pool_size = POOL_SIZE, max_comb = MAX_COMB,
             pool = pool), pool_path)
cat(sprintf("  wrote %s\n", fs_rel(pool_path)))

sds <- bind_rows(lapply(seq_len(nrow(cells)), function(ci) tibble::tibble(
  parameter = cells$parameter[ci], organization = cells$organization[ci],
  sd_rarefied_n3  = stats::sd(pool[[ci]][[match(3L, N_POOL)]]$rarefied),
  sd_rarefied_n40 = stats::sd(pool[[ci]][[match(40L, N_POOL)]]$rarefied)))) %>%
  mutate(ratio = sd_rarefied_n3 / sd_rarefied_n40)
save_result(sds, "false_positive_sd.csv", OUT)
