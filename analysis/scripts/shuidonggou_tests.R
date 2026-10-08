# shuidonggou_tests.R -- dolomite (37 cores) against chert (19) at Shuidonggou
# locality 12, by scar class: the rarefied indices (m = 3) of the platform,
# microblade and body scars and of all scars of a core (platform scars: SPI and
# ER), the raw 3-D ER of the platform scars, and the platform scar count. A set
# enters only with at least 3 scars. Welch t (means reported) and a label
# permutation (welch_mat()).
#
# Input : results/shuidonggou_vectors/sdg12_scars.csv, sdg12_cores.csv
# Output: results/shuidonggou_tests/sdg12_parameter_tests.csv
# Seed  : SEED_S12 + 1 before every permutation; RAREFIED_SEED inside
#         rarefied_indices()

source("analysis/scripts/setup.R")

scars <- readr::read_csv(here::here("results", "shuidonggou_vectors", "sdg12_scars.csv"),
                         show_col_types = FALSE)
cores <- readr::read_csv(here::here("results", "shuidonggou_vectors", "sdg12_cores.csv"),
                         show_col_types = FALSE) %>% filter(has_vectors)
SETS  <- list(platform = "p", microblade = "f", body = "b", all = c("p", "f", "b"))

rows <- list()
for (cc in cores$core) {
  g <- scars[scars$core == cc, ]
  for (s in names(SETS)) {
    gg <- g[g$class %in% SETS[[s]], , drop = FALSE]
    n  <- nrow(gg)
    r  <- tibble::tibble(core = cc, material = cores$material[cores$core == cc], set = s, n = n)
    if (n >= 3L) {
      U   <- unit_dirs(gg)
      fb  <- par_fabric(U)
      rar <- rarefied_indices(list(v_hat = U), m = 3L)
      r$ER <- fb[["ER"]]
      r$rarefied_SPI <- rar$rarefied_SPI; r$rarefied_ER <- rar$rarefied_ER
      r$rarefied_IR <- rar$rarefied_IR
    }
    rows[[length(rows) + 1L]] <- r
  }
}
par <- dplyr::bind_rows(rows)

tests <- list()
for (s in names(SETS)) {
  dd <- par %>% filter(set == s)
  if (s == "platform") tests[[length(tests) + 1L]] <- welch_mat(dd, "n", paste(s, "scars: count"))
  for (p in NULL_PARAMS) {
    if (s == "platform" && p == "IR") next
    if (s == "platform" && p == "ER")
      tests[[length(tests) + 1L]] <- welch_mat(dd, p, paste(s, "scars: raw"))
    tests[[length(tests) + 1L]] <- welch_mat(dd, paste0("rarefied_", p), paste(s, "scars: rarefied index"))
  }
}
tests <- dplyr::bind_rows(tests)
save_result(tests, "sdg12_parameter_tests.csv", "shuidonggou_tests")
