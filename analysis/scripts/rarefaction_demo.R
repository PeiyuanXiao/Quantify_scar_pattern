# rarefaction_demo.R -- the EXP cores with at least 15 scars read on fewer and
# fewer of their own scars. For each core and k = 3, 4, 5, 6, 8, 10, 12, 15: 200
# random draws of k scars; on each, SPI, ER, IR of the k scars (the raw value)
# and the rarefied indices of the same k scars (m = 3); means over the draws.
# Each core's mean at k minus its own mean at k = 15, then averaged over the
# cores of each type.
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/rarefaction_demo/rarefaction_demo_by_type.csv
# Seed  : PROJECT_SEED + 700000 + position of the core in the list

source("analysis/scripts/setup.R")

SEED_DEMO <- PROJECT_SEED + 700000L
N_MIN     <- 15L
K         <- c(3L, 4L, 5L, 6L, 8L, 10L, 12L, 15L)
K_REF     <- 15L
N_DRAW    <- 200L
INDICES   <- c("SPI", "ER", "IR")

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, `[[`, "", "Typology"),
                                   n = vapply(specs, function(s) nrow(s$v_hat), 0L)))
stopifnot(nrow(meta) == 58L)
meta <- meta[meta$n >= N_MIN, , drop = FALSE]

per_core <- bind_rows(par_lapply(seq_len(nrow(meta)), function(i) {
  id <- meta$ID[i]
  V  <- specs[[id]]$v_hat
  n  <- nrow(V)
  set.seed(SEED_DEMO + i)
  bind_rows(lapply(K, function(k) {
    d <- t(vapply(seq_len(N_DRAW), function(r) {
      core <- list(v_hat = V[sort(sample.int(n, k)), , drop = FALSE])
      raw <- rarefied_indices(core, m = k, seed = NULL)     # m = k: the raw value
      rar <- rarefied_indices(core, m = 3L, seed = NULL)    # every combination
      c(unlist(raw[paste0("rarefied_", INDICES)]), unlist(rar[paste0("rarefied_", INDICES)]))
    }, numeric(6)))
    colnames(d) <- c(paste0("raw_", INDICES), paste0("rarefied_", INDICES))
    tibble::as_tibble(as.list(colMeans(d))) %>%
      mutate(ID = id, type = as.character(meta$Typology[i]), n = n, k = k,
             n_draw = N_DRAW, seed = SEED_DEMO + i, .before = 1)
  }))
}))

# offsets from k = 15, core by core
per_core <- per_core %>%
  group_by(ID) %>%
  mutate(across(c(paste0("raw_", INDICES), paste0("rarefied_", INDICES)),
                ~ .x - .x[k == K_REF], .names = "offset_{.col}")) %>%
  ungroup()

by_type <- bind_rows(lapply(INDICES, function(p) {
  per_core %>%
    group_by(type, k) %>%
    summarise(index = p, cores = dplyr::n(),
              offset_raw = mean(.data[[paste0("offset_raw_", p)]]),
              offset_rarefied = mean(.data[[paste0("offset_rarefied_", p)]]),
              .groups = "drop")
})) %>%
  mutate(type = factor(type, levels = TYPOLOGY_ORDER),
         index = factor(index, levels = INDICES)) %>%
  arrange(index, type, k) %>%
  mutate(type = as.character(type), index = as.character(index))
save_result(by_type, "rarefaction_demo_by_type.csv", "rarefaction_demo")
