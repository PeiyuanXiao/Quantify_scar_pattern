# scar_count_bias.R -- the false difference scar count makes between two groups
# knapped the same way, in the raw values and in the rarefied indices. For each
# model of rarefied_models.R (SPI, ER, IR; weak and strong) and every n = 3..40,
# 2000 cores: raw value (m = n) and rarefied index (m = 3, at most 100
# combinations); then the mean at n minus the mean at n = 20, same organisation.
#
# Input : none
# Output: results/scar_count_bias/scar_count_bias.csv (every n, with MC SEs)
# Seed  : PROJECT_SEED + 100000 + block index, one block per (index,
#         organisation, n)

source("analysis/scripts/setup.R")

SEED_BIAS <- PROJECT_SEED + 100000L
N_SCARS   <- 3:40
N_REF     <- 20L
N_CORES   <- 2000L
M         <- 3L
MAX_COMB  <- 100L

blocks <- expand.grid(n = N_SCARS, organization = c("weak", "strong"),
                      parameter = M_PARAMS, stringsAsFactors = FALSE)

sim <- bind_rows(par_lapply(seq_len(nrow(blocks)), function(b) {
  par <- blocks$parameter[b]; org <- blocks$organization[b]; n <- blocks$n[b]
  mod <- M_MODELS[[par]]
  lev <- mod$level[[org]]
  rcol <- paste0("rarefied_", par)
  set.seed(SEED_BIAS + b)
  v <- vapply(seq_len(N_CORES), function(i) {
    X <- mod$gen(n, lev)
    core <- list(v_hat = X)
    c(raw      = rarefied_indices(core, m = n, seed = NULL)[[rcol]],   # m = n: raw
      rarefied = rarefied_indices(core, m = M, max_comb = MAX_COMB, seed = NULL)[[rcol]])
  }, numeric(2))
  tibble::tibble(parameter = par, organization = org, level = lev, n = n,
                 method = c("raw", "rarefied"),
                 mean = rowMeans(v), sd = apply(v, 1, stats::sd),
                 n_cores = N_CORES, max_comb = MAX_COMB, seed = SEED_BIAS + b)
}))

res <- sim %>%
  group_by(parameter, organization, method) %>%
  mutate(ref_mean = mean[n == N_REF], ref_sd = sd[n == N_REF],
         diff = mean - ref_mean,
         se_diff = ifelse(n == N_REF, 0,
                          sqrt(sd^2 / n_cores + ref_sd^2 / n_cores))) %>%
  ungroup() %>%
  select(-ref_sd) %>%
  arrange(match(parameter, M_PARAMS), desc(organization),
          match(method, c("raw", "rarefied")), n)

save_result(res, "scar_count_bias.csv", "scar_count_bias")
