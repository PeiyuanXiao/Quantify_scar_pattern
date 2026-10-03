# liang_bua/R/05_exp_reference.R
# -----------------------------------------------------------------------------
# The Liang Bua cores beside the 58 experimental (EXP) cores of known reduction
# type of the main project, on the two readings that do not depend on the scar
# count: the rarefied indices (rarefied SPI, rarefied ER, rarefied IR), and the bispectrum
# features standardised against random cores of the own scar count.
#
# RAREFIED INDICES. rarefied_indices() on every EXP core (R/utils/filters.R
# convention: Biface out, Levallois merged), group means per EXP type beside
# the two Liang Bua groups. Each Liang Bua core is assigned to the EXP type
# whose mean is nearest, distances in units of the pooled within-type SD of the
# EXP cores.
#
# BISPECTRUM. The 28 signed-log z of the EXP cores are those of stage 35
# (results/null_model/bispec_zlog_features.csv), the Liang Bua ones from 04.
# Nearest EXP type centroid, Euclidean. A caution travels with it: the EXP
# cores carry more scars (Levallois median 26, Liang Bua 12), and an organised
# core moves further from random as its scar count grows, so the Liang Bua
# cores sit closer to the random origin than EXP cores of the same pattern
# would; the PCA of 07 shows this.
#
# Descriptive only: no test is run here.
#
# Output: liang_bua/results/exp_reference_means.csv    per EXP type and LB group
#         liang_bua/results/exp_reference_nearest.csv  per Liang Bua core
#         liang_bua/results/exp_reference_counts.csv   nearest type x group
#         liang_bua/results/exp_rarefied_indices.csv   rarefied indices, EXP
# -----------------------------------------------------------------------------

source(here::here("liang_bua", "R", "00_common.R"))

# --- EXP rarefied indices ----------------------------------------------------------
specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, `[[`, "", "Typology")))
stopifnot(nrow(meta) == 58L)
exp_rar <- dplyr::bind_rows(lapply(meta$ID, function(i) {
  v <- rarefied_indices(list(v_hat = specs[[i]]$v_hat))
  tibble::tibble(ID = i, type = as.character(meta$Typology[meta$ID == i]),
                 n = specs[[i]]$n_kept, rarefied_SPI = v$rarefied_SPI,
                 rarefied_ER = v$rarefied_ER, rarefied_IR = v$rarefied_IR)
}))

par <- readr::read_csv(LB_RES("lb_parameters.csv"), show_col_types = FALSE)
RAR <- c("rarefied_SPI", "rarefied_ER", "rarefied_IR")

means <- dplyr::bind_rows(
  exp_rar %>% mutate(type = factor(type, levels = TYPOLOGY_ORDER)) %>%
    group_by(set = "EXP", type) %>%
    summarise(cores = dplyr::n(), n_median = stats::median(n),
              dplyr::across(dplyr::all_of(RAR), mean), .groups = "drop") %>%
    mutate(type = as.character(type)),
  par %>% mutate(type = as.character(group_factor(group))) %>%
    group_by(set = "Liang Bua", type) %>%
    summarise(cores = dplyr::n(), n_median = stats::median(n),
              dplyr::across(dplyr::all_of(RAR), mean), .groups = "drop"))

# pooled within-type SD of the EXP cores, per parameter
psd <- vapply(RAR, function(v) {
  r <- exp_rar[[v]] - stats::ave(exp_rar[[v]], exp_rar$type)
  sqrt(sum(r^2) / (nrow(exp_rar) - length(unique(exp_rar$type))))
}, 1)
cen_rar <- as.matrix(means[means$set == "EXP", RAR]); rownames(cen_rar) <- means$type[means$set == "EXP"]
near_rar <- t(vapply(seq_len(nrow(par)), function(i) {
  x <- unlist(par[i, RAR])
  d <- sqrt(colSums(((t(cen_rar) - x) / psd)^2))
  c(type = names(which.min(d)), dist = min(d))
}, character(2)))

# --- bispectrum -----------------------------------------------------------------------
ez <- readr::read_csv(NULL_DIR("bispec_zlog_features.csv"), show_col_types = FALSE)
lbz <- readr::read_csv(LB_RES("lb_bispectrum_features.csv"), show_col_types = FALSE)
cen_b <- t(vapply(TYPOLOGY_ORDER, function(t)
  colMeans(as.matrix(ez[ez$Typology == t, FEATURES])), numeric(length(FEATURES))))
Y <- as.matrix(lbz[match(par$core, lbz$core), FEATURES])
near_b <- t(vapply(seq_len(nrow(Y)), function(i) {
  d <- sqrt(colSums((t(cen_b) - Y[i, ])^2))
  c(type = names(which.min(d)), dist = min(d),
    dist_origin = sqrt(sum(Y[i, ]^2)))
}, character(3)))
exp_origin <- tibble::tibble(type = ez$Typology,
                             dist_origin = sqrt(rowSums(as.matrix(ez[, FEATURES])^2)))

nearest <- tibble::tibble(core = par$core, group = par$group, n = par$n,
                          nearest_rarefied = near_rar[, "type"],
                          dist_rarefied = as.numeric(near_rar[, "dist"]),
                          nearest_bispectrum = near_b[, "type"],
                          dist_bispectrum = as.numeric(near_b[, "dist"]),
                          bispectrum_dist_from_random = as.numeric(near_b[, "dist_origin"]))
counts <- dplyr::bind_rows(
  nearest %>% count(reading = "rarefied indices", group, type = nearest_rarefied),
  nearest %>% count(reading = "bispectrum", group, type = nearest_bispectrum)) %>%
  tidyr::pivot_wider(names_from = group, values_from = n, values_fill = 0)

lb_write(means, "exp_reference_means.csv")
lb_write(nearest, "exp_reference_nearest.csv")
lb_write(counts, "exp_reference_counts.csv")
lb_write(exp_rar, "exp_rarefied_indices.csv")

cat("\n=== 05  Liang Bua beside the experimental cores ===\n")
print(as.data.frame(means), row.names = FALSE, digits = 3)
cat("\n  nearest EXP type, per Liang Bua group:\n")
print(as.data.frame(counts), row.names = FALSE)
cat("\n  distance of the bispectrum from random (median), EXP types and Liang Bua:\n")
print(as.data.frame(dplyr::bind_rows(
  exp_origin %>% group_by(type) %>% summarise(median = stats::median(dist_origin)),
  nearest %>% group_by(type = group) %>%
    summarise(median = stats::median(bispectrum_dist_from_random)))), row.names = FALSE, digits = 3)
