# R/debitage_params/sdg_cpi_pra.R
# -----------------------------------------------------------------------------
# The SDG cores read with the two per-scar angles, beside the experimental
# Discoid cores.
#
# WHY THIS IS A SEPARATE SCRIPT. cpi.R and pra.R compute the two parameters on
# the sample they were validated on -- the EXP peripheral cores and the ideal
# models -- and `filter_peripheral()` drops the archaeological block outright,
# because a Discoid / Levallois label is what it keys on and the SDG specimens
# carry none. That is deliberate and stays: the validation sample must not move
# when archaeological specimens are added. This script reads the same two
# angles on the SDG specimens using the same helpers and puts them on one plate
# with the EXP Discoid values, so the reading learnt on the experimental cores
# transfers directly.
#
# WHY DISCOID ONLY. The comparison is against a reference whose technological
# concept is unambiguous. The experimental Discoid cores were struck by an
# expert to one stated intention, so the five of them are pooled into a SINGLE
# reference sample rather than kept apart -- between-core variation inside that
# set is variation in execution, not in intention, and pooling is what makes it
# a reference. The Levallois cores are not a second reference and are not
# drawn: they would invite a two-way choice, and this script assigns no type.
#
# NO TYPE IS ASSIGNED HERE, AND NOTHING IS BINNED. Both angles are treated as
# continuous throughout: there is no centripetal / edge-directed cut on CPI, no
# parallel / inclined cut on PRA, and no share-of-scars statistic anywhere. A
# proportion either side of a cut answers a question the cut has already
# decided; the distributions themselves, and a rank test on them, do not.
#
#   1. how far do the scar starts girdle the core?   P_gird, continuous
#   2. where do the removals run in the ring plane?  CPI per scar
#   3. how do they meet the flaking surface?         PRA per scar
#
# Criterion 1 needs no outline and is already computed for every specimen, so
# it is re-read from results/params/p_gird.csv. Criteria 2 and 3 are computed
# here on the outline basis exactly as cpi.R and pra.R do it (`outline_basis`
# + `ring_angles`).
#
# TESTS. Kruskal-Wallis over the groups that enter each panel -- the pooled EXP
# Discoid reference and one group per SDG core -- followed by Dunn's post-hoc.
# Dunn's z is built on the ranks of the whole pooled sample, which is what
# makes it the correct follow-up to that Kruskal-Wallis. Only the comparisons
# that were asked for are reported and adjusted: each SDG core against the EXP
# Discoid reference, a many-to-one family of `n_sdg` comparisons, Holm-adjusted
# over that family and not over all 91 pairs. Adjusting over pairs nobody asked
# about would only cost power.
#
# SAMPLE. Every SDG specimen with a peripheral outline. `outline_frame_check()`
# asks whether an outline shares its specimen's coordinate frame, and one
# specimen fails it for a reason that is not a lost pose; see FRAME_ADMITTED
# below, where the evidence is re-measured on every run rather than asserted.
#
# NO P_gird GATE. Retired project-wide on 2026-09-17; see the note at the head
# of R/utils/filters.R. P_gird is reported as a continuous reading and no point
# in the figure is drawn differently because of it.
#
# SELF-CHECK. The EXP per-scar values recomputed here are compared against
# results/params/{cpi,pra}_per_scar.csv, so the reference in the figure cannot
# drift from the numbers the experimental section reports. Tolerance 1e-9.
#
# Input : data/raw/Scar_orientation_data.xlsx
#         data/raw/outlines/<ID>.igs
#         results/params/p_gird.csv, {cpi,pra}_per_scar.csv
# Output: results/params/sdg_cpi_pra.csv           one row per specimen
#         results/params/sdg_cpi_pra_per_scar.csv  one row per scar
#         results/params/sdg_cpi_pra_dunn.csv      the post-hoc comparisons
#         figures/params/sdg_cpi_pra.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(forcats)
})

TOL      <- 1e-9
REF      <- "EXP Discoid"     # the pooled reference group
P_ADJUST <- "holm"

REF_COLOR <- CLASS_COLORS[["Discoid"]]
GRP_COLORS <- c(SDG = SDG_COLOR, Discoid = REF_COLOR)

# --- specimens admitted although outline_frame_check() fails them ------------
# The frame check measures the distance from every scar start to the peripheral
# curve, because the starts were digitised ON that curve. It is a test for a
# LOST POSE, and it cannot by itself tell a lost pose apart from a core whose
# starts genuinely sit inboard of the rim. SDG_L3_1066 is the second case:
#
#   * three of its twelve starts sit 0.08, 0.54 and 0.75 from the curve, i.e.
#     ON it, in the coordinates the workbook holds. A specimen in the wrong
#     pose has no start on the curve at all.
#   * its start cloud is centred where the outline is: the centroid offset is
#     19% of the loop diagonal, inside the range of every specimen that passes
#     the check (SDG 3-22%, EXP 1-24%). Two specimens that PASS sit further out.
#   * fitting the pose back does not help. `fit_pose_repair()` moves the median
#     start-to-curve distance from 10.00 only to 8.53 and is refused on all
#     four admissibility grounds. The 13 EXP specimens that really had lost
#     their pose went from 17-57% of the diagonal down to about 1%.
#
# So there is no pose to repair, and storing a fitted transform would rotate a
# specimen that is already correctly posed -- which R/model_processing/pose.R
# forbids for exactly this reason. What the residual reports is a fact about
# the core: most of its removals initiate on the flaking surface rather than at
# the rim. CPI and PRA need only a centre and a plane, both taken from the
# outline alone, and neither depends on where the starts sit; an inboard start
# still has a well-defined radius from the outline's area centroid.
#
# The first two bullets are re-measured below on every run. If either stops
# holding, the specimen is dropped and the run says so.
FRAME_ADMITTED <- c(SDG_L3_1066 = "starts sit inboard of the rim; the frame is right and there is no pose to fit")

raw    <- read_scar_orientation()
specs  <- specimen_vectors(raw)
frames <- outline_frame_check(raw = raw)
pg     <- readr::read_csv(here::here("results", "params", "p_gird.csv"),
                          show_col_types = FALSE)

# Re-measure the evidence for each admitted specimen. `on_curve` is how many
# starts sit within 1% of the loop diagonal of the curve; `centroid_frac` is
# the start-cloud centroid to outline-centre distance over that diagonal.
frame_evidence <- function(sid) {
  loop <- read_outline(outline_path(sid))
  ob <- outline_basis(outline_path(sid), 64L)
  S <- specs[[sid]]$S
  dg <- sqrt(sum((apply(loop, 2, max) - apply(loop, 2, min))^2))
  d <- point_to_polyline(S, loop)$dist
  list(n_scar = nrow(S), diagonal = dg,
       on_curve = sum(d <= 0.01 * dg), nearest = min(d),
       centroid_frac = sqrt(sum((colMeans(S) - ob$centroid_area)^2)) / dg)
}

# the widest centroid offset among the specimens that pass the check, which is
# the bar an admitted specimen has to stay inside
pass_ids <- frames$ID[frames$in_frame]
pass_cf <- vapply(pass_ids, function(i) frame_evidence(i)$centroid_frac, 0)
CF_MAX <- max(pass_cf)

admitted <- character(0)
if (length(FRAME_ADMITTED)) {
  cat("=== specimens admitted past outline_frame_check(), evidence re-measured ===\n")
  for (sid in names(FRAME_ADMITTED)) {
    if (isTRUE(frames$in_frame[match(sid, frames$ID)])) {
      cat(sprintf("  %-12s now PASSES the check -- entry no longer needed\n", sid))
      next
    }
    ev <- frame_evidence(sid)
    ok <- ev$on_curve >= 1 && ev$centroid_frac <= CF_MAX
    cat(sprintf("  %-12s %d of %d starts on the curve (nearest %.2f); centroid off %.1f%% of the diagonal (passing specimens reach %.1f%%) -- %s\n",
                sid, ev$on_curve, ev$n_scar, ev$nearest,
                100 * ev$centroid_frac, 100 * CF_MAX,
                if (ok) "ADMITTED" else "*** DROPPED, evidence no longer holds"))
    cat(sprintf("               reason on file: %s\n", FRAME_ADMITTED[[sid]]))
    if (ok) admitted <- c(admitted, sid)
  }
}

usable <- function(sid) isTRUE(frames$in_frame[match(sid, frames$ID)]) ||
                        sid %in% admitted

# ---- the two angles on the outline basis ------------------------------------
# Identical to what cpi.R and pra.R do; only the sample differs.
angles_of <- function(sid) {
  sp <- specs[[sid]]
  if (is.null(sp) || sp$n_good < 3) return(NULL)
  if (!usable(sid)) return(NULL)
  ob <- outline_basis(outline_path(sid), 64L)
  a <- ring_angles(sp$S, sp$v_hat, ob$centroid_area, ob$normal)
  tibble::tibble(ID = sid, block = sp$block, Typology = sp$Typology,
                 scar = seq_along(a$cpi), CPI = a$cpi, PRA = a$pra, L = sp$L)
}

sdg_ids <- sort(intersect(names(specs)[block_of(names(specs)) == "SDG"],
                          outline_ids()))
# the EXP reference: Discoid only, pooled
exp_all <- filter_peripheral(
  tibble::tibble(ID = names(specs),
                 Typology = vapply(specs, function(s) s$Typology, "")),
  blocks = "EXP")
ref_ids <- exp_all$ID[exp_all$cls == "Discoid"]

scar <- bind_rows(lapply(c(ref_ids, sdg_ids), angles_of))
scar$grp <- ifelse(scar$block == "SDG", "SDG", "Discoid")

cat("\n=== the SDG cores read with CPI and PRA, beside the pooled EXP Discoid reference ===\n")
cat(sprintf("  SDG specimens in the workbook: %d; with an outline on disk: %d; carrying the two angles: %d\n",
            sum(block_of(names(specs)) == "SDG"), length(sdg_ids),
            dplyr::n_distinct(scar$ID[scar$grp == "SDG"])))
dropped <- setdiff(sdg_ids, unique(scar$ID))
if (length(dropped))
  cat(sprintf("  dropped: %s\n", paste(dropped, collapse = ", ")))
cat(sprintf("  SDG %d scars over %d cores (%d-%d per core); reference %d scars over %d EXP Discoid cores\n",
            sum(scar$grp == "SDG"), dplyr::n_distinct(scar$ID[scar$grp == "SDG"]),
            min(table(scar$ID[scar$grp == "SDG"])),
            max(table(scar$ID[scar$grp == "SDG"])),
            sum(scar$grp == "Discoid"), length(ref_ids)))

# ---- self-check against the experimental section's own tables ----------------
check_against <- function(file, col) {
  p <- here::here("results", "params", file)
  if (!file.exists(p)) {
    cat(sprintf("  %-20s not on disk -- run cpi.R / pra.R to enable the check\n",
                file))
    return(invisible(NA_real_))
  }
  ref <- readr::read_csv(p, show_col_types = FALSE)
  ref <- ref[ref$block == "EXP", c("ID", "scar", col)]
  j <- dplyr::inner_join(scar[scar$block == "EXP", c("ID", "scar", col)],
                         ref, by = c("ID", "scar"), suffix = c("", "_ref"))
  d <- max(abs(j[[col]] - j[[paste0(col, "_ref")]]), na.rm = TRUE)
  cat(sprintf("  %-20s %d scars matched, max abs diff %.2e  %s\n",
              file, nrow(j), d, if (d <= TOL) "OK" else "*** ABOVE TOLERANCE"))
  invisible(d)
}
cat("\n  self-check, EXP per-scar values against the tables cpi.R / pra.R wrote:\n")
check_against("cpi_per_scar.csv", "CPI")
check_against("pra_per_scar.csv", "PRA")

# ---- one row per specimen ---------------------------------------------------
# NOTE the `_med` names and the rename: summarise() evaluates its arguments in
# order, so an output column called `CPI` would be read as a scalar by every
# later expression and the IQR would silently come back 0. The same trap is
# flagged in cpi.R.
spec_tbl <- scar %>%
  group_by(ID, block, Typology, grp) %>%
  summarise(n_scar = n(),
            n_undef = sum(is.na(CPI)),
            CPI_med = median(CPI, na.rm = TRUE),
            CPI_IQR = IQR(CPI, na.rm = TRUE),
            CPI_min = min(CPI, na.rm = TRUE),
            CPI_max = max(CPI, na.rm = TRUE),
            PRA_med = median(PRA),
            PRA_IQR = IQR(PRA),
            PRA_min = min(PRA),
            PRA_max = max(PRA),
            .groups = "drop") %>%
  rename(CPI = CPI_med, PRA = PRA_med) %>%
  left_join(pg[, c("ID", "P_gird")], by = "ID")

# ---- criterion 1: how far do the starts girdle the core? --------------------
cat("\n--- criterion 1: P_gird, continuous, no threshold ---\n")
spec_tbl %>%
  group_by(grp) %>%
  summarise(n_core = n(), median = median(P_gird), IQR = IQR(P_gird),
            min = min(P_gird), max = max(P_gird), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE, digits = 3)
mw <- wilcox.test(P_gird ~ factor(grp, c("SDG", "Discoid")), data = spec_tbl)
cat(sprintf("  SDG vs EXP Discoid, per core, Mann-Whitney: W = %.0f, p = %.4g\n",
            mw$statistic, mw$p.value))
cat("  (one value per core, so there is nothing for a per-scar test to do here)\n")

# ---- criteria 2 and 3: Kruskal-Wallis, then Dunn against the reference ------
# The grouping variable is the reference as ONE group plus one group per SDG
# core. `short()` is what the figure prints, so the test and the figure name
# the same rows.
short <- function(id) ifelse(startsWith(id, "SDG_"), sub("^SDG_", "", id), REF)
scar$g <- ifelse(scar$grp == "SDG", short(scar$ID), REF)

dunn_vs_ref <- function(value) {
  d <- scar[!is.na(scar[[value]]), c("g", value)]
  names(d) <- c("g", "y")
  d$g <- factor(d$g)
  kw <- kruskal.test(y ~ g, data = d)
  # method = "none": Dunn's z and its unadjusted p for every pair, so the
  # adjustment can be applied to the many-to-one family alone. dunnTest prints
  # the full 91-pair matrix on its way out; only the returned table is wanted.
  # ... and it prints the matrix on the MESSAGE stream, not stdout, so both are
  # captured; only the returned table is wanted.
  dt <- NULL
  invisible(utils::capture.output(
    invisible(utils::capture.output(
      dt <- FSA::dunnTest(y ~ g, data = d, method = "none")$res,
      type = "message")),
    type = "output"))
  parts <- strsplit(as.character(dt$Comparison), " - ", fixed = TRUE)
  a <- trimws(vapply(parts, `[`, "", 1)); b <- trimws(vapply(parts, `[`, "", 2))
  keep <- (a == REF) | (b == REF)
  out <- tibble::tibble(
    parameter = value,
    specimen = ifelse(a[keep] == REF, b[keep], a[keep]),
    # sign it so that positive always means "the SDG core reads higher"
    Z = ifelse(a[keep] == REF, -dt$Z[keep], dt$Z[keep]),
    p_unadj = dt$P.unadj[keep])
  out$p_adj <- p.adjust(out$p_unadj, method = P_ADJUST)
  out$differs <- out$p_adj < 0.05
  list(kw = kw, res = out[order(out$p_adj), ], n_group = nlevels(d$g))
}

dunn <- lapply(c("CPI", "PRA"), dunn_vs_ref)
names(dunn) <- c("CPI", "PRA")

for (v in c("CPI", "PRA")) {
  cat(sprintf("\n--- criterion %s: %s per scar, continuous ---\n",
              if (v == "CPI") "2" else "3", v))
  scar %>%
    group_by(grp) %>%
    summarise(n_core = dplyr::n_distinct(ID), n_scar = sum(!is.na(.data[[v]])),
              median = median(.data[[v]], na.rm = TRUE),
              q1 = quantile(.data[[v]], .25, na.rm = TRUE),
              q3 = quantile(.data[[v]], .75, na.rm = TRUE),
              min = min(.data[[v]], na.rm = TRUE),
              max = max(.data[[v]], na.rm = TRUE), .groups = "drop") %>%
    as.data.frame() %>% print(row.names = FALSE, digits = 4)
  cat("  per-core median, and the spread within a core:\n")
  spec_tbl %>%
    group_by(grp) %>%
    summarise(med_of_med = median(.data[[v]]),
              med_lo = min(.data[[v]]), med_hi = max(.data[[v]]),
              IQR_med = median(.data[[paste0(v, "_IQR")]]),
              IQR_lo = min(.data[[paste0(v, "_IQR")]]),
              IQR_hi = max(.data[[paste0(v, "_IQR")]]), .groups = "drop") %>%
    as.data.frame() %>% print(row.names = FALSE, digits = 4)
  k <- dunn[[v]]
  cat(sprintf("  Kruskal-Wallis over %d groups (pooled %s + one per SDG core): chi2 = %.2f, df = %d, p = %.4g\n",
              k$n_group, REF, k$kw$statistic, k$kw$parameter, k$kw$p.value))
  cat(sprintf("  Dunn against %s, %s-adjusted over the %d comparisons asked for:\n",
              REF, P_ADJUST, nrow(k$res)))
  print(as.data.frame(k$res[, c("specimen", "Z", "p_unadj", "p_adj", "differs")]),
        row.names = FALSE, digits = 3)
  cat(sprintf("  %d of %d SDG cores differ from %s at p_adj < 0.05%s\n",
              sum(k$res$differs), nrow(k$res), REF,
              if (any(k$res$differs))
                sprintf(": %s", paste(k$res$specimen[k$res$differs], collapse = ", "))
              else ""))
}

save_result(spec_tbl, "sdg_cpi_pra.csv", "params")
save_result(scar, "sdg_cpi_pra_per_scar.csv", "params")
save_result(bind_rows(lapply(dunn, `[[`, "res")), "sdg_cpi_pra_dunn.csv", "params")

cat("\n--- the SDG specimens one by one, ordered as the figure draws them ---\n")
spec_tbl %>%
  filter(grp == "SDG") %>%
  arrange(desc(CPI)) %>%
  transmute(ID, n_scar, P_gird, CPI, CPI_IQR, PRA, PRA_IQR,
            CPI_p_adj = dunn$CPI$res$p_adj[match(short(ID), dunn$CPI$res$specimen)],
            PRA_p_adj = dunn$PRA$res$p_adj[match(short(ID), dunn$PRA$res$specimen)]) %>%
  as.data.frame() %>% print(row.names = FALSE, digits = 3)

# ---- figure -----------------------------------------------------------------
# One panel per angle, both on the format the experimental section uses for a
# per-scar reading: every scar as a point, one row per unit, with a box over it
# for the quartiles. Rows are in the same order in both panels, so one specimen
# can be followed from one angle to the other; SDG rows are ordered by their
# CPI median. The pooled reference sits above a rule as the thing the reader
# already has a reading for. An asterisk beside a row label marks a core that
# differs from the reference on THAT panel's Dunn test (Holm-adjusted p < 0.05),
# so the two panels carry their own marks and each carries its own y labels.

sdg_order <- spec_tbl %>% filter(grp == "SDG") %>% arrange(desc(CPI)) %>% pull(ID)
row_levels <- rev(c(REF, short(sdg_order)))   # ggplot draws level 1 lowest
SEP <- length(row_levels) - 0.5               # rule under the reference row

scar_p <- scar %>%
  mutate(row = factor(g, levels = row_levels),
         grp = factor(grp, levels = names(GRP_COLORS)))

panel <- function(value, xlab, lim, brk) {
  res <- dunn[[value]]$res
  marked <- res$specimen[res$differs]
  labs_of <- function(x) ifelse(x %in% marked, paste0(x, " *"), x)
  ggplot(scar_p, aes(.data[[value]], row)) +
    geom_hline(yintercept = SEP, colour = "grey75", linewidth = 0.4) +
    geom_boxplot(aes(fill = grp, colour = grp), width = 0.62, alpha = 0.22,
                 outlier.shape = NA, linewidth = 0.4, show.legend = FALSE) +
    geom_point(aes(colour = grp), size = 1.5, alpha = 0.75, shape = 16,
               position = position_jitter(height = 0.16, width = 0)) +
    scale_colour_manual(values = GRP_COLORS, guide = "none") +
    scale_fill_manual(values = GRP_COLORS, guide = "none") +
    # pinned, not inferred: a discrete scale trains layer by layer and drops
    # levels a layer does not carry, so the row order could come out rotated
    scale_y_discrete(limits = row_levels, labels = labs_of,
                     expand = expansion(add = c(0.7, 0.7))) +
    scale_x_continuous(limits = lim, breaks = brk) +
    labs(x = xlab, y = NULL) +
    theme_spharm(base_size = 10) +
    theme(axis.text.y = element_text(size = 8))
}

# CPI is bounded at 180 and nothing in the sample comes near 0, so the axis
# starts at the 15 deg mark below the smallest reading. PRA keeps its full 0-90.
p_a <- panel("CPI", expression(CPI ~ "per scar" ~ (degree)),
             c(floor(min(scar$CPI, na.rm = TRUE) / 15) * 15, 180),
             seq(0, 180, 45))
p_b <- panel("PRA", expression(PRA ~ "per scar" ~ (degree)),
             c(0, 90), seq(0, 90, 15))

fig <- p_a + p_b +
  patchwork::plot_layout(widths = c(1, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
save_figure(fig, "sdg_cpi_pra.png", "params", width = 9.6, height = 5.2)
