# shuidonggou12/R/03_parameters.R
# -----------------------------------------------------------------------------
# The relations among scars (SPI, ER, IR) of the SDG12 cores, read as the
# framework reads them, for each scar class and for the whole core.
#
# SETS. platform scars, microblade scars, body scars, and every scar of the
# core. A set enters a reading only with at least 3 scars.
#
# SINGLE CORE. SPI, ER and IR (spharmlithic, as R/debitage_params/fabric.R)
# against the 95% random interval of the same scar count (scar_baseline(),
# results/baseline/); organised = SPI or ER above, or IR below. Past
# n = 60 (every scar of L5-8521, n = 62) scar_baseline() reads its fitted
# formulae.
#   Platform scars lie in the platform by construction, so their sphere
#   interval is not the right floor: they are ALSO read in the plane (00:
#   planar_baseline(); directions projected into the platform plane, SPI and
#   ER against directions uniform on the circle), on the cores with a usable
#   platform frame. The planar reading is the one counted for platform scars;
#   IR of platform scars says only that they are flat and is not read. The
#   sphere reading of the same cores is counted beside it, to show what the
#   wrong floor does.
#
# GROUPS. Dolomite (37) against chert (19) on the rarefied indices
# (rarefied_indices(), m = 3), Welch t, means reported, plus a label permutation
# (00: welch_mat()). The raw values are tested beside them to show what the
# scar count does. For the platform scars also Clarkson's length-weighted SPI
# (the form Cao et al. use) and the published scar pattern index.
#
# Output: shuidonggou12/results/sdg12_parameters.csv       one row per core x set
#         shuidonggou12/results/sdg12_verdict_counts.csv   per material x set
#         shuidonggou12/results/sdg12_parameter_tests.csv  dolomite vs chert
#         shuidonggou12/results/sdg12_scar_count_check.csv raw vs rarefied
#                                                           against scar count
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))

scars <- read_s12_scars()
cores <- read_s12_cores() %>% filter(has_vectors)
SETS  <- list(platform = "p", microblade = "f", body = "b", all = c("p", "f", "b"))

sphere_verdict <- function(p, value, n) {
  b <- suppressWarnings(scar_baseline(p, value, n))
  v <- if (value > b$band95[["upper95"]]) "above"
       else if (value < b$band95[["lower05"]]) "below" else "indistinguishable"
  list(verdict = v, pct = b$percentile, lo = b$band95[["lower05"]], hi = b$band95[["upper95"]])
}

rows <- list()
for (cc in cores$core) {
  g  <- scars[scars$core == cc, ]
  fr <- platform_frame(g)
  for (s in names(SETS)) {
    gg <- g[g$class %in% SETS[[s]], , drop = FALSE]
    n  <- nrow(gg)
    r  <- tibble::tibble(core = cc, material = cores$material[cores$core == cc], set = s, n = n)
    if (n >= 3L) {
      U  <- unit_dirs(gg)
      fb <- par_fabric(U)
      rar <- rarefied_indices(list(v_hat = U), m = 3L)
      r$SPI <- fb[["SPI"]]; r$ER <- fb[["ER"]]; r$IR <- fb[["IR"]]
      r$rarefied_SPI <- rar$rarefied_SPI; r$rarefied_ER <- rar$rarefied_ER
      r$rarefied_IR <- rar$rarefied_IR
      for (p in NULL_PARAMS) {
        v <- sphere_verdict(p, fb[[p]], n)
        r[[paste0(p, "_verdict")]] <- v$verdict
        r[[paste0(p, "_pct")]] <- v$pct
        r[[paste0(p, "_lo")]] <- v$lo
        r[[paste0(p, "_hi")]] <- v$hi
      }
      r$organised_sphere <- r$SPI_verdict == "above" | r$ER_verdict == "above" |
                            r$IR_verdict == "below"
    }
    if (s == "platform" && n >= 1L) {
      v3 <- pts_end(gg) - pts_start(gg)
      r$SPI_clarkson <- sqrt(sum(colSums(v3)^2)) / sum(sqrt(rowSums(v3^2)))
    }
    if (s == "platform" && n >= 3L && !is.null(fr) && fr$usable) {
      U  <- unit_dirs(gg)
      U2 <- cbind(U %*% fr$e1, U %*% fr$e2); U2 <- U2 / sqrt(rowSums(U2^2))
      pp <- planar_par(U2)
      r$SPI_plane <- pp[["SPI"]]; r$ER_plane <- pp[["ER"]]
      for (p in c("SPI", "ER")) {
        b <- planar_baseline(p, pp[[p]], n)
        r[[paste0(p, "_plane_verdict")]] <- b$verdict
        r[[paste0(p, "_plane_pct")]] <- b$percentile
        r[[paste0(p, "_plane_lo")]] <- b$lower05
        r[[paste0(p, "_plane_hi")]] <- b$upper95
        r[[paste0(p, "_plane_median")]] <- b$median
      }
      r$organised_plane <- r$SPI_plane_verdict == "above" | r$ER_plane_verdict == "above"
    }
    rows[[length(rows) + 1L]] <- r
  }
}
par <- dplyr::bind_rows(rows)
par$organised <- ifelse(par$set == "platform", par$organised_plane, par$organised_sphere)
par$spi_published <- cores$spi_published[match(par$core, cores$core)]

# --- verdict counts --------------------------------------------------------------------------
cnt <- par %>% filter(!is.na(material)) %>%
  group_by(material, set) %>%
  summarise(cores = dplyr::n(), read = sum(!is.na(organised)),
            SPI_above = sum(ifelse(set == "platform", SPI_plane_verdict, SPI_verdict) == "above", na.rm = TRUE),
            ER_above = sum(ifelse(set == "platform", ER_plane_verdict, ER_verdict) == "above", na.rm = TRUE),
            IR_below = sum(ifelse(set == "platform", NA, IR_verdict) == "below", na.rm = TRUE),
            sphere_reading_organised = sum(organised_sphere & !is.na(organised), na.rm = TRUE),
            organised = sum(organised, na.rm = TRUE),
            .groups = "drop") %>%
  relocate(sphere_reading_organised, .after = organised)
cnt <- dplyr::bind_rows(cnt, cnt %>% group_by(set) %>%
  summarise(dplyr::across(c(cores, read, SPI_above, ER_above, IR_below, organised,
                            sphere_reading_organised), sum), .groups = "drop") %>%
  mutate(material = "both", .before = 1)) %>%
  mutate(set = factor(set, levels = names(SETS))) %>% arrange(set, material) %>%
  mutate(set = as.character(set))
# share organised, dolomite against chert (Fisher's exact test), per set
cnt <- cnt %>% left_join(dplyr::bind_rows(lapply(names(SETS), function(s) {
  z <- par %>% filter(set == s, !is.na(material), !is.na(organised))
  tb <- table(factor(z$material, levels = MAT_ORDER), factor(z$organised, levels = c(FALSE, TRUE)))
  tibble::tibble(set = s, material = "both", fisher_p_material = stats::fisher.test(tb)$p.value)
})), by = c("set", "material"))

# --- dolomite against chert ---------------------------------------------------------------------
tests <- list()
for (s in names(SETS)) {
  dd <- par %>% filter(set == s)
  tests[[length(tests) + 1L]] <- welch_mat(dd, "n", paste(s, "scars: count"))
  for (p in NULL_PARAMS) {
    if (s == "platform" && p == "IR") next
    tests[[length(tests) + 1L]] <- welch_mat(dd, p, paste(s, "scars: raw"))
    tests[[length(tests) + 1L]] <- welch_mat(dd, paste0("rarefied_", p), paste(s, "scars: rarefied index"))
  }
}
pp <- par %>% filter(set == "platform")
tests[[length(tests) + 1L]] <- welch_mat(pp, "SPI_clarkson", "platform scars: Clarkson SPI (length-weighted, Cao et al.)")
tests[[length(tests) + 1L]] <- welch_mat(pp, "SPI_plane", "platform scars: SPI in the plane")
tests[[length(tests) + 1L]] <- welch_mat(pp, "SPI_plane_pct", "platform scars: percentile of SPI in the planar random interval")
tests[[length(tests) + 1L]] <- welch_mat(pp, "ER_plane", "platform scars: ER in the plane")
tests[[length(tests) + 1L]] <- welch_mat(cores %>% mutate(material = material), "spi_published",
                                         "published scar pattern index (Cao et al.)")
tests <- dplyr::bind_rows(tests)

# --- what the scar count does to the platform SPI ------------------------------------------------
sp <- function(x, y) { k <- stats::cor.test(x, y, method = "spearman", exact = FALSE)
  c(rho = unname(k$estimate), p = k$p.value) }
pq <- pp %>% filter(!is.na(SPI), !is.na(material))
cc_rows <- dplyr::bind_rows(lapply(c("SPI", "SPI_clarkson", "rarefied_SPI", "SPI_plane", "SPI_plane_pct"), function(v) {
  z <- pq[!is.na(pq[[v]]), ]
  a <- sp(z[[v]], z$n)
  tibble::tibble(set = "platform", value = v, cores = nrow(z), rho_with_n = a[["rho"]], p = a[["p"]])
}))
for (s in c("microblade", "body", "all")) for (v in c("SPI", "ER", "IR", "rarefied_SPI", "rarefied_ER", "rarefied_IR")) {
  z <- par %>% filter(set == s, !is.na(.data[[v]]), !is.na(material))
  a <- sp(z[[v]], z$n)
  cc_rows <- dplyr::bind_rows(cc_rows, tibble::tibble(set = s, value = v, cores = nrow(z),
                                                      rho_with_n = a[["rho"]], p = a[["p"]]))
}

s12_write(par, "sdg12_parameters.csv")
s12_write(cnt, "sdg12_verdict_counts.csv")
s12_write(tests, "sdg12_parameter_tests.csv")
s12_write(cc_rows, "sdg12_scar_count_check.csv")

cat("\n=== 03  SPI, ER, IR by scar class, SDG12 ===\n")
cat("  single cores against the random interval of their own scar count\n")
cat("  (platform scars: in the plane, against directions uniform on the circle):\n")
print(as.data.frame(cnt), row.names = FALSE)
cat("\n  dolomite against chert (Welch; permutation check):\n")
print(as.data.frame(tests %>% transmute(reading, variable, n_dolomite, n_chert, mean_dolomite,
                                        mean_chert, diff, ci_lo, ci_hi, p_welch, p_perm)),
      row.names = FALSE, digits = 3)
cat("\n  values against scar count (Spearman):\n")
print(as.data.frame(cc_rows), row.names = FALSE, digits = 3)
