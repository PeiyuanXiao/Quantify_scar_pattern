# sens_spi_weighting.R -- sensitivity (supplementary S8.5): the length-weighted
# SPI against the unit-vector SPI of the text.
#
# Sample: the 58 EXP cores (filter_exp(), five types) and the 49 Sandinggai
# cores (sdg_sample(), the seven types of the original study). Every core whole,
# never split.
#   unit-vector SPI (the text):           |sum_i v_hat_i| / n
#   length-weighted SPI (Clarkson et al. 2006): |sum_i v_i| / sum_i |v_i|,
#     v_i = End - Start at its recorded length
# Both on the scars kept by derive_scar_vectors() (L > SCAR_LEN_MIN), as read
# by read_scar_orientation().
# Check: the unit-vector SPI equals SPI of results/fabric/fabric.csv.
#
# Input : data/raw/Scar_orientation_data.xlsx, SDG_core_metric.xlsx;
#         results/fabric/fabric.csv
# Output: results/sens_spi_weighting/spi_cores.csv, spi_correlations.csv,
#         spi_type_summary.csv, spi_kendall.csv, spi_diff_summary.csv,
#         spi_diff_top5.csv (the figure of the supplementary is fig_sens_spi.R)
# Seed  : none (no random step)

source("analysis/scripts/setup.R")
OUT <- "sens_spi_weighting"

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
sdg   <- sdg_sample()
stopifnot(nrow(meta) == 58L, nrow(sdg) == 49L, all(sdg$ID %in% names(specs)))

spi_pair <- function(sp) {
  c(n = sp$n_kept,
    SPI_unit = sqrt(sum(colSums(sp$v_hat)^2)) / nrow(sp$v_hat),
    SPI_weighted = sqrt(sum(colSums(sp$v)^2)) / sum(sp$L))
}
cores <- rbind(
  data.frame(assemblage = "EXP", ID = meta$ID, type = as.character(meta$Typology),
             t(vapply(meta$ID, function(i) spi_pair(specs[[i]]), numeric(3)))),
  data.frame(assemblage = "SDG", ID = sdg$ID, type = sdg$core_type,
             t(vapply(sdg$ID, function(i) spi_pair(specs[[i]]), numeric(3)))))
rownames(cores) <- NULL
cores$diff <- cores$SPI_weighted - cores$SPI_unit

fabric <- sens_read("fabric", "fabric.csv")
fb <- fabric[match(cores$ID, fabric$ID), ]
sens_check(sens_near(cores$SPI_unit, fb$SPI) && identical(as.integer(cores$n), as.integer(fb$n_used)),
      "unit-vector SPI = fabric.csv SPI for all 107 cores (58 EXP + 49 SDG)")
save_result(cores, "spi_cores.csv", OUT)

TYPES <- list(EXP = TYPOLOGY_ORDER, SDG = SDG_TYPE_ORDER)

# ---- correlations ----------------------------------------------------------------------
cor_row <- function(a, g, d) {
  ok <- nrow(d) >= 3L
  data.frame(assemblage = a, group = g, n = nrow(d),
             pearson = if (ok) stats::cor(d$SPI_unit, d$SPI_weighted) else NA_real_,
             spearman = if (ok) stats::cor(d$SPI_unit, d$SPI_weighted, method = "spearman") else NA_real_)
}
cors <- do.call(rbind, lapply(names(TYPES), function(a) {
  d <- cores[cores$assemblage == a, ]
  rbind(cor_row(a, "all", d),
        do.call(rbind, lapply(TYPES[[a]], function(ty) cor_row(a, ty, d[d$type == ty, ]))))
}))
save_result(cors, "spi_correlations.csv", OUT)
print(cors, digits = 3, row.names = FALSE)

# ---- type means, medians, ranks ------------------------------------------------------
type_sum <- do.call(rbind, lapply(names(TYPES), function(a) {
  d <- cores[cores$assemblage == a, ]
  s <- do.call(rbind, lapply(TYPES[[a]], function(ty) {
    x <- d[d$type == ty, ]
    data.frame(assemblage = a, type = ty, n = nrow(x),
               mean_unit = mean(x$SPI_unit), mean_weighted = mean(x$SPI_weighted),
               median_unit = stats::median(x$SPI_unit), median_weighted = stats::median(x$SPI_weighted))
  }))
  # rank 1 = highest SPI
  s$rank_mean_unit       <- rank(-s$mean_unit)
  s$rank_mean_weighted   <- rank(-s$mean_weighted)
  s$rank_median_unit     <- rank(-s$median_unit)
  s$rank_median_weighted <- rank(-s$median_weighted)
  s
}))
save_result(type_sum, "spi_type_summary.csv", OUT)
print(type_sum, digits = 3, row.names = FALSE)

kend <- do.call(rbind, lapply(names(TYPES), function(a) {
  s <- type_sum[type_sum$assemblage == a, ]
  data.frame(assemblage = a, types = nrow(s),
             tau_means = stats::cor(s$mean_unit, s$mean_weighted, method = "kendall"),
             tau_medians = stats::cor(s$median_unit, s$median_weighted, method = "kendall"),
             same_order_means = identical(order(-s$mean_unit), order(-s$mean_weighted)),
             same_order_medians = identical(order(-s$median_unit), order(-s$median_weighted)))
}))
save_result(kend, "spi_kendall.csv", OUT)
print(kend, digits = 3, row.names = FALSE)

# ---- weighted minus unit ----------------------------------------------------------------
diff_sum <- do.call(rbind, lapply(c("EXP", "SDG", "all"), function(a) {
  x <- if (a == "all") cores$diff else cores$diff[cores$assemblage == a]
  data.frame(assemblage = a, n = length(x), median = stats::median(x), min = min(x), max = max(x),
             median_abs = stats::median(abs(x)), n_weighted_higher = sum(x > 0))
}))
save_result(diff_sum, "spi_diff_summary.csv", OUT)
print(diff_sum, digits = 3, row.names = FALSE)
top5 <- cores[order(-abs(cores$diff)), ][1:5, ]
save_result(top5, "spi_diff_top5.csv", OUT)
print(top5, digits = 3, row.names = FALSE)
