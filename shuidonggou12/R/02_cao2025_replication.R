# shuidonggou12/R/02_cao2025_replication.R
# -----------------------------------------------------------------------------
# What of Cao et al. (2025) comes back from the shared data.
#
#   SAMPLE      the material counts; which count the published means use
#   SIZE        mean volume by material; t test of log volume (Table S1)
#   INTENSITY   t test of log SDI; t test of log(cortex% + 1) with the 0%
#               cores left out (the paper: p = 0.2656)
#   PLATFORM    the published "scar pattern index" (SPI of the core platform,
#   SPI         Clarkson et al. 2006: |sum of vectors| / sum of lengths):
#               by material, and whether it can be recomputed from the vectors
#               (platform scars, every scar, length-weighted or unit, 3-D or
#               in the platform plane)
#   PLUNGE      the plunge of the body scars on the platform plane (Fig. 6A):
#               the modes of its distribution by material, the share above 0
#
# The tests of the paper are R's t.test() defaults (Welch); its alpha is 0.01.
# Its morphometric part (3D GM, PC1 / PC2 and their regressions on SDI and
# cortex) needs the landmark configurations, which are not in the data.
#
# Output: shuidonggou12/results/sdg12_cao2025_replication.csv
#         shuidonggou12/results/sdg12_spi_recompute.csv
#         shuidonggou12/results/sdg12_plunge_modes.csv
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))

scars <- read_s12_scars()
cores <- read_s12_cores()
tab   <- cores %>% filter(raw_material != "quartzite")       # the 57 cores with vectors
d     <- tab %>% filter(!is.na(material))                     # chert + dolomite
rep_rows <- list()
add <- function(item, paper, ours, note = "") {
  rep_rows[[length(rep_rows) + 1L]] <<- tibble::tibble(item = item, paper = paper,
                                                       recomputed = ours, note = note)
}

# --- sample -------------------------------------------------------------------------------
add("cores analysed", "57 (19 chert, 38 dolomite)",
    sprintf("%d with vectors: %d chert, %d dolomite, 1 'Metamorphic Rocks' (L1-151)",
            nrow(tab), sum(tab$material %in% "chert"), sum(tab$material %in% "dolomite")),
    "L4-4894 (quartzite) is in the table but has no scar file")
add("previously classified", "27 wedge-shaped + 32 other (= 59)", "not in the data",
    "the two counts add to 59, not 57")

# --- size -----------------------------------------------------------------------------------
mv <- function(m) mean(cores$volume[cores$raw_material %in% m])
add("mean volume, dolomite (mm3)", "4511.2", sprintf("%.1f (37 dolomite); %.1f with L1-151",
    mv("dolomite"), mv(c("dolomite", "Metamorphic Rocks"))), "the published mean uses 37 cores")
add("mean volume, chert (mm3)", "1318.2", sprintf("%.1f", mv("chert")))
tv <- stats::t.test(log(volume) ~ material, d)
add("t test, log volume", "p < 0.01", sprintf("t = %.2f, df = %.1f, p = %.2g", tv$statistic, tv$parameter, tv$p.value))

# --- reduction intensity --------------------------------------------------------------------
ts <- stats::t.test(log(SDI) ~ material, d)
add("t test, log SDI (chert higher)", "p < 0.01",
    sprintf("chert %.3f, dolomite %.3f; t = %.2f, p = %.2g",
            mean(log(d$SDI[d$material == "chert"])), mean(log(d$SDI[d$material == "dolomite"])),
            ts$statistic, ts$p.value))
dc <- d %>% filter(cortex_pct > 0)
tc <- stats::t.test(log(cortex_pct + 1) ~ material, dc)
add("t test, log(cortex% + 1), 0% excluded", "p = 0.2656",
    sprintf("p = %.4f (%d dolomite, %d chert with cortex)", tc$p.value,
            sum(dc$material == "dolomite"), sum(dc$material == "chert")))

# --- the published platform SPI --------------------------------------------------------------
tp <- stats::t.test(spi_published ~ material, d)
add("platform SPI, dolomite lower than chert", "described from the violin plot (Fig. 6B), no test",
    sprintf("published values: dolomite mean %.3f (median %.3f), chert %.3f (%.3f); Welch p = %.2f",
            mean(d$spi_published[d$material == "dolomite"]), stats::median(d$spi_published[d$material == "dolomite"]),
            mean(d$spi_published[d$material == "chert"]), stats::median(d$spi_published[d$material == "chert"]),
            tp$p.value), "the published values do not show the difference")

V3 <- function(g) pts_end(g) - pts_start(g)
spi_len  <- function(v) sqrt(sum(colSums(v)^2)) / sum(sqrt(rowSums(v^2)))
spi_unit <- function(v) { u <- v / sqrt(rowSums(v^2)); sqrt(sum(colMeans(u)^2)) }
SETS <- list("platform scars" = "p", "microblade scars" = "f", "body scars" = "b",
             "platform + body" = c("p", "b"), "every scar" = c("p", "f", "b"))
recomp <- dplyr::bind_rows(lapply(split(scars, scars$core), function(g) {
  fr <- platform_frame(g)
  dplyr::bind_rows(lapply(names(SETS), function(s) {
    v <- V3(g[g$class %in% SETS[[s]], , drop = FALSE])
    inpl <- if (!is.null(fr) && nrow(v)) v - outer(as.vector(v %*% fr$normal), fr$normal) else NULL
    tibble::tibble(core = g$core[1], set = s, n = nrow(v),
                   length_weighted = if (nrow(v)) spi_len(v) else NA_real_,
                   unit = if (nrow(v)) spi_unit(v) else NA_real_,
                   length_weighted_in_platform = if (!is.null(inpl)) spi_len(inpl) else NA_real_)
  }))
}))
recomp$spi_published <- cores$spi_published[match(recomp$core, cores$core)]
rc <- recomp %>%
  tidyr::pivot_longer(c(length_weighted, unit, length_weighted_in_platform),
                      names_to = "form", values_to = "value") %>%
  group_by(set, form) %>%
  summarise(cores = sum(!is.na(value)),
            exact = sum(abs(value - spi_published) < 1e-4, na.rm = TRUE),
            pearson_r = stats::cor(value, spi_published, use = "complete.obs"),
            median_abs_diff = stats::median(abs(value - spi_published), na.rm = TRUE),
            .groups = "drop") %>% arrange(desc(pearson_r))
few_p <- cores %>% filter(has_vectors, n_platform < 2)
add("platform SPI recomputed from the platform scars", "-",
    sprintf("exact for %d of %d cores; best of %d recomputations: %s, %s (r = %.2f, none exact)",
            rc$exact[rc$set == "platform scars" & rc$form == "length_weighted"],
            rc$cores[rc$set == "platform scars" & rc$form == "length_weighted"],
            nrow(rc), rc$set[1], rc$form[1], rc$pearson_r[1]),
    sprintf("%s have 0-1 platform scars yet a published SPI of %s",
            paste(few_p$core, collapse = ", "), paste(sprintf("%.2f", few_p$spi_published), collapse = ", ")))

# --- plunge of the body scars (Fig. 6A) ---------------------------------------------------------
pl <- dplyr::bind_rows(lapply(split(scars, scars$core), function(g) {
  fr <- platform_frame(g); b <- g[g$class == "b", , drop = FALSE]
  if (is.null(fr) || !fr$usable || !nrow(b)) return(NULL)
  tibble::tibble(core = g$core[1], material = g$material[1],
                 plunge = signed_plunge(unit_dirs(b), fr$normal))
})) %>% filter(!is.na(material))
modes <- dplyr::bind_rows(lapply(MAT_ORDER, function(m) {
  a <- pl$plunge[pl$material == m]
  k <- stats::density(a, from = -90, to = 90, n = 721)
  i <- which(diff(sign(diff(k$y))) == -2) + 1
  i <- i[k$y[i] >= 0.25 * max(k$y)]
  tibble::tibble(material = m, scars = length(a), cores = length(unique(pl$core[pl$material == m])),
                 bandwidth = k$bw, mode_deg = round(k$x[i], 1),
                 relative_height = round(k$y[i] / max(k$y), 2),
                 share_above_0 = mean(a > 0))
}))
fmt_modes <- function(m) { z <- modes[modes$material == m, ]
  paste(sprintf("%.0f", z$mode_deg), collapse = " / ") }
add("plunge modes, dolomite (deg)", "about 40-50 and -70 to -80", fmt_modes("dolomite"),
    "kernel density, R default bandwidth; modes at least 25% of the highest")
add("plunge modes, chert (deg)", "'very similar' to dolomite", fmt_modes("chert"))
add("share of body scars plunging upwards (> 0)", "dolomite higher ('more intensive trimming along basal margins')",
    sprintf("dolomite %.2f, chert %.2f (scars pooled; tested at core level in 04)",
            modes$share_above_0[modes$material == "dolomite"][1], modes$share_above_0[modes$material == "chert"][1]))

out <- dplyr::bind_rows(rep_rows)
s12_write(out, "sdg12_cao2025_replication.csv")
s12_write(rc, "sdg12_spi_recompute.csv")
s12_write(modes, "sdg12_plunge_modes.csv")

cat("\n=== 02  Cao et al. (2025) from the shared data ===\n")
for (i in seq_len(nrow(out)))
  cat(sprintf("* %s\n    paper: %s\n    here:  %s%s\n", out$item[i], out$paper[i], out$recomputed[i],
              if (nzchar(out$note[i])) paste0("\n    note:  ", out$note[i]) else ""))
cat("\n  recomputing the published SPI (best first):\n")
print(as.data.frame(head(rc, 6)), row.names = FALSE, digits = 3)
