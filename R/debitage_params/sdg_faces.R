# R/debitage_params/sdg_faces.R
# -----------------------------------------------------------------------------
# The two faces of a peripherally reduced core, split on its own intersection
# plane, and whether the removals on them differ.
#
# THE SPLIT. A core flaked from its periphery has two flaking surfaces meeting
# at the rim. The rim is already in hand: it is the peripheral outline, and its
# least-squares plane is the reference CPI and PRA are measured against
# (R/debitage_params/cpi.R). That plane is therefore also the surface that
# separates the two faces, and a scar can be put on one of them by the sign of
#
#     off_end_i = (E_i - o) . n_hat
#
# the signed distance of the scar's END POINT from the plane, with o the
# outline's area centroid and n_hat its normal. The start sits on the rim, so
# the end is what says which surface the removal travelled across.
#
# THE SIGN OF n_hat IS ARBITRARY -- fit_plane() returns whichever orientation
# the SVD produced -- so "+" and "-" mean nothing across specimens. The faces
# are named PER SPECIMEN by how many scars they carry: A is the face with more
# scars, B the other. A is therefore "the more heavily flaked face of this
# core", not a fixed side, and that is what makes A comparable between cores.
# On a tie the face whose scars are longer in total is A; no specimen in the
# present sample ties.
#
# TWO ROBUSTNESS CHECKS, both printed on every run.
#   * the same split read off the DIRECTION instead of the end point,
#     sign(v_hat . n_hat) -- which is the signed form of the quantity PRA
#     reports the magnitude of. The two rules can only disagree on removals
#     that run nearly in the plane.
#   * how far the scars of a one-face core actually sit from the plane,
#     against the plane's own out-of-plane roughness. A core counted as
#     unifacial because its scars cluster just off a badly fitting plane would
#     show up here.
#
# THE REFERENCE. The experimental Discoid cores are carried through the same
# split. They are bifacial by definition -- discoid reduction alternates
# removals between the two surfaces -- so they say what a balanced core looks
# like under this measurement, and they are what makes an unbalanced one
# readable. They are kept as individual cores here rather than pooled, because
# the quantity of interest (how the scars divide between two faces) only exists
# per core.
#
# NO TYPE IS ASSIGNED, AND NOTHING IS BINNED. CPI and PRA stay continuous.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines/<ID>.igs
#         results/params/sdg_cpi_pra.csv        defines the sample
#         results/params/sdg_cpi_pra_per_scar.csv  for the self-check
# Output: results/params/sdg_faces.csv           one row per specimen
#         results/params/sdg_faces_per_scar.csv  one row per scar
#         figures/params/sdg_faces.png
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

TOL <- 1e-9
FACE_COLORS <- c(A = "#0072B2", B = "#E69F00")   # Okabe-Ito, colour-blind safe

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# The sample is not redefined here. sdg_cpi_pra.R decides which specimens carry
# the two angles -- including the one admitted past outline_frame_check() on
# evidence -- and this script inherits that decision by reading its table.
samp <- readr::read_csv(here::here("results", "params", "sdg_cpi_pra.csv"),
                        show_col_types = FALSE)

face_of <- function(sid) {
  sp <- specs[[sid]]
  ob <- outline_basis(outline_path(sid), 64L)
  n <- ob$normal; o <- ob$centroid_area
  E <- sp$S + sp$v_hat * sp$L                     # scar end points
  dg <- sqrt(sum((apply(ob$loop, 2, max) - apply(ob$loop, 2, min))^2))
  a <- ring_angles(sp$S, sp$v_hat, o, n)
  d <- tibble::tibble(
    ID = sid, scar = seq_len(nrow(E)),
    CPI = a$cpi, PRA = a$pra, L = sp$L,
    off_end = as.vector(sweep(E, 2, o) %*% n),     # signed, plane units
    off_dir = as.vector(sp$v_hat %*% n),           # signed form of PRA
    diagonal = dg,
    rms_oop = ob$rms_out_of_plane)                 # how flat the rim itself is
  d$side_end <- ifelse(d$off_end >= 0, "+", "-")
  d$side_dir <- ifelse(d$off_dir >= 0, "+", "-")
  # name the faces by scar count, breaking a tie on total scar length
  cnt <- table(factor(d$side_end, levels = c("+", "-")))
  big <- if (cnt[["+"]] != cnt[["-"]]) names(cnt)[which.max(cnt)] else {
    len <- tapply(d$L, d$side_end, sum)
    names(len)[which.max(len)]
  }
  d$face <- ifelse(d$side_end == big, "A", "B")
  d
}

ids <- samp$ID
scar <- bind_rows(lapply(ids, face_of))
scar$grp <- samp$grp[match(scar$ID, samp$ID)]

cat("=== the two faces of a peripherally reduced core, split on its own rim plane ===\n")
cat(sprintf("  %d cores, %d scars: SDG %d cores, EXP Discoid %d cores\n",
            dplyr::n_distinct(scar$ID), nrow(scar),
            sum(samp$grp == "SDG"), sum(samp$grp == "Discoid")))

# ---- self-check: same angles as the table sdg_cpi_pra.R wrote ----------------
ref <- readr::read_csv(here::here("results", "params", "sdg_cpi_pra_per_scar.csv"),
                       show_col_types = FALSE)
j <- inner_join(scar[, c("ID", "scar", "CPI", "PRA")],
                ref[, c("ID", "scar", "CPI", "PRA")],
                by = c("ID", "scar"), suffix = c("", "_ref"))
cat(sprintf("\n  self-check against sdg_cpi_pra_per_scar.csv: %d scars matched, max abs diff CPI %.2e, PRA %.2e  %s\n",
            nrow(j), max(abs(j$CPI - j$CPI_ref), na.rm = TRUE),
            max(abs(j$PRA - j$PRA_ref)),
            if (max(abs(j$CPI - j$CPI_ref), abs(j$PRA - j$PRA_ref), na.rm = TRUE) <= TOL)
              "OK" else "*** ABOVE TOLERANCE"))

# ---- robustness of the split ------------------------------------------------
agree <- mean((scar$side_end == scar$side_dir))
cat(sprintf("\n  the same split read off the removal direction instead of the end point\n"))
cat(sprintf("  agrees on %d of %d scars (%.1f%%); the %d that disagree run nearly in\n",
            sum(scar$side_end == scar$side_dir), nrow(scar), 100 * agree,
            sum(scar$side_end != scar$side_dir)))
cat(sprintf("  the plane -- their median PRA is %.1f deg against %.1f for the rest\n",
            median(scar$PRA[scar$side_end != scar$side_dir]),
            median(scar$PRA[scar$side_end == scar$side_dir])))

# ---- one row per specimen ---------------------------------------------------
spec <- scar %>%
  group_by(ID, grp) %>%
  summarise(n_scar = n(), n_A = sum(face == "A"), n_B = sum(face == "B"),
            minor_share = 100 * min(sum(face == "A"), sum(face == "B")) / n(),
            # How far the scars actually sit from the plane, against the rim's
            # own out-of-plane roughness. A scar inside that band is where the
            # plane itself is uncertain, so its face is the ambiguous case; the
            # MEDIAN offset and the COUNT inside the band are what say whether
            # a core reads as one-faced for real (the minimum would only ever
            # report the single worst scar).
            off_med = 100 * median(abs(off_end)) / first(diagonal),
            off_min = 100 * min(abs(off_end)) / first(diagonal),
            n_within_rms = sum(abs(off_end) <= first(rms_oop)),
            rms_oop = 100 * first(rms_oop) / first(diagonal),
            CPI_A = median(CPI[face == "A"], na.rm = TRUE),
            CPI_B = if (any(face == "B")) median(CPI[face == "B"], na.rm = TRUE) else NA_real_,
            PRA_A = median(PRA[face == "A"]),
            PRA_B = if (any(face == "B")) median(PRA[face == "B"]) else NA_real_,
            .groups = "drop") %>%
  mutate(bifacial = n_B > 0)

cat("\n--- how the scars divide between the two faces ---\n")
spec %>%
  group_by(grp) %>%
  summarise(n_core = n(),
            minor_median = median(minor_share),
            minor_min = min(minor_share), minor_max = max(minor_share),
            n_one_face_only = sum(!bifacial), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE, digits = 3)
mw_share <- wilcox.test(minor_share ~ factor(grp, c("SDG", "Discoid")), data = spec)
cat(sprintf("  SDG vs EXP Discoid, minor-face share, Mann-Whitney: W = %.0f, p = %.4g\n",
            mw_share$statistic, mw_share$p.value))

uni <- spec[!spec$bifacial, ]
cat(sprintf("\n  scars lying within the rim's own out-of-plane roughness of the plane,\n"))
cat(sprintf("  where the face assignment is least certain: %d of %d (%.1f%%)\n",
            sum(spec$n_within_rms), nrow(scar),
            100 * sum(spec$n_within_rms) / nrow(scar)))
if (nrow(uni)) {
  cat(sprintf("\n  the %d cores with every scar on one face. off_med / off_min are how far\n", nrow(uni)))
  cat("  the typical / nearest scar sits off the plane, rms_oop is the rim's own\n")
  cat("  roughness, all as % of the loop diagonal; n_within_rms counts the scars\n")
  cat("  inside that roughness band:\n")
  print(as.data.frame(uni[, c("ID", "n_scar", "off_med", "off_min", "rms_oop",
                              "n_within_rms")]),
        row.names = FALSE, digits = 3)
}

# ---- do the two faces carry different removals? -----------------------------
# Two views, because neither alone is honest. The pooled per-scar test has the
# scars but ignores that they come in cores; the paired per-core test respects
# the core but has only the cores that HAVE a second face.
compare_faces <- function(g, value) {
  d <- scar[scar$grp == g & !is.na(scar[[value]]), ]
  p <- spec[spec$grp == g & spec$bifacial, ]
  A <- d[[value]][d$face == "A"]; B <- d[[value]][d$face == "B"]
  mw <- suppressWarnings(wilcox.test(A, B))
  a <- p[[paste0(value, "_A")]]; b <- p[[paste0(value, "_B")]]
  sr <- suppressWarnings(wilcox.test(a, b, paired = TRUE))
  cat(sprintf("  %-9s %s: A %d scars, median %.1f (IQR %.1f); B %d scars, median %.1f (IQR %.1f)\n",
              g, value, length(A), median(A), IQR(A), length(B), median(B), IQR(B)))
  cat(sprintf("            pooled per scar, Mann-Whitney W = %.0f, p = %.4g\n",
              mw$statistic, mw$p.value))
  cat(sprintf("            per core paired over the %d cores with a second face,\n", nrow(p)))
  cat(sprintf("            Wilcoxon signed-rank V = %.0f, p = %.4g; median A - B = %+.1f deg\n",
              sr$statistic, sr$p.value, median(a - b)))
  invisible(NULL)
}

cat("\n--- CPI and PRA on the two faces ---\n")
for (g in c("Discoid", "SDG")) for (v in c("CPI", "PRA")) compare_faces(g, v)

# The one SDG core whose second face carries enough scars to be read on its own.
big_b <- spec %>% filter(grp == "SDG") %>% arrange(desc(n_B)) %>% slice(1)
cat(sprintf("\n  the only SDG core whose second face is more than a handful is %s (%d on A, %d on B):\n",
            big_b$ID, big_b$n_A, big_b$n_B))
for (v in c("CPI", "PRA")) {
  d <- scar[scar$ID == big_b$ID, ]
  w <- suppressWarnings(wilcox.test(d[[v]][d$face == "A"], d[[v]][d$face == "B"]))
  cat(sprintf("    %s  A median %.1f, B median %.1f; Mann-Whitney W = %.0f, p = %.4g\n",
              v, median(d[[v]][d$face == "A"], na.rm = TRUE),
              median(d[[v]][d$face == "B"], na.rm = TRUE), w$statistic, w$p.value))
}

save_result(spec, "sdg_faces.csv", "params")
save_result(scar, "sdg_faces_per_scar.csv", "params")

cat("\n--- core by core, as the figure draws them ---\n")
spec %>% arrange(grp, desc(minor_share)) %>%
  select(ID, grp, n_scar, n_A, n_B, minor_share, CPI_A, CPI_B, PRA_A, PRA_B) %>%
  as.data.frame() %>% print(row.names = FALSE, digits = 4)

# ---- figure -----------------------------------------------------------------
# (a) how the scars divide: one bar per core, A and B stacked to 100%, so a
#     core with no second face reads as a full bar. This is the definition of
#     the split made visible, and it is what makes (b) and (c) readable.
# (b, c) the two angles, scar by scar, one row per core with A and B drawn
#     apart and a bar on each median -- the per-scar format the experimental
#     section uses, with a median bar rather than a box because a face can
#     carry as few as one scar.
# Rows: the EXP Discoid reference above a rule, then the SDG cores, each block
# ordered by how evenly its scars divide between the faces.

short <- function(id) sub("^SDG_|_Discoid$", "", id)
ord <- spec %>%
  mutate(blk = factor(grp, c("SDG", "Discoid"))) %>%
  arrange(blk, minor_share)
row_levels <- short(ord$ID)                    # level 1 lowest: SDG, least even
SEP <- sum(ord$grp == "SDG") + 0.5

scar_p <- scar %>%
  mutate(row = factor(short(ID), levels = row_levels),
         face = factor(face, levels = c("A", "B")))
spec_p <- spec %>%
  mutate(row = factor(short(ID), levels = row_levels))

DODGE <- 0.42
med <- scar_p %>%
  group_by(row, face) %>%
  summarise(CPI = median(CPI, na.rm = TRUE), PRA = median(PRA), .groups = "drop")

share <- spec_p %>%
  tidyr::pivot_longer(c(n_A, n_B), names_to = "face", values_to = "n") %>%
  mutate(face = factor(sub("^n_", "", face), levels = c("B", "A")),
         share = 100 * n / n_scar)

p_a <- ggplot(share, aes(share, row, fill = face)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.25) +
  geom_hline(yintercept = SEP, colour = "grey75", linewidth = 0.4) +
  # the shared legend is carried by the colour scale of (b) and (c); a second,
  # identical fill legend here would only be collected beside it
  scale_fill_manual(values = FACE_COLORS, guide = "none") +
  scale_y_discrete(limits = row_levels, expand = expansion(add = c(0.7, 0.7))) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "share of the core's scars (%)", y = NULL) +
  theme_spharm(base_size = 10) +
  theme(axis.text.y = element_text(size = 8))

angle_panel <- function(value, xlab, lim, brk) {
  ggplot(scar_p, aes(.data[[value]], row, colour = face)) +
    geom_hline(yintercept = SEP, colour = "grey75", linewidth = 0.4) +
    geom_point(size = 1.4, alpha = 0.8, shape = 16,
               position = position_jitterdodge(jitter.height = 0.10,
                                               jitter.width = 0,
                                               dodge.width = DODGE)) +
    stat_summary(data = med, fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.40, linewidth = 0.85,
                 orientation = "y", show.legend = FALSE,
                 position = position_dodge(width = DODGE)) +
    scale_colour_manual(values = FACE_COLORS, name = NULL,
                        labels = c(A = "face A", B = "face B")) +
    guides(colour = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
    scale_y_discrete(limits = row_levels, expand = expansion(add = c(0.7, 0.7))) +
    scale_x_continuous(limits = lim, breaks = brk) +
    labs(x = xlab, y = NULL) +
    theme_spharm(base_size = 10) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

p_b <- angle_panel("CPI", expression(CPI ~ "per scar" ~ (degree)),
                   c(floor(min(scar$CPI, na.rm = TRUE) / 15) * 15, 180),
                   seq(0, 180, 45))
p_c <- angle_panel("PRA", expression(PRA ~ "per scar" ~ (degree)),
                   c(0, 90), seq(0, 90, 15))

fig <- p_a + p_b + p_c +
  patchwork::plot_layout(widths = c(1, 1.15, 1.15), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.margin = margin(t = -4))
save_figure(fig, "sdg_faces.png", "params", width = 11.4, height = 6.2)
