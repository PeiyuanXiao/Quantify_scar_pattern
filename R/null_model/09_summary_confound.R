# R/null_model/09_summary_confound.R
# -----------------------------------------------------------------------------
# SUMMARY_confound.md, built from the result tables rather than typed. The word
# count is enforced and printed; tables and headings do not count.
#
# Output: results/null_model/SUMMARY_confound.md
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "confound_common.R"))

R_ <- function(f) readr::read_csv(NULL_DIR(f), show_col_types = FALSE)
conf <- R_("confound_tables.csv")
verd <- R_("contrast_verdicts.csv")
uni  <- R_("adjust_univariate.csv")
glob <- R_("adjust_global.csv")
mat  <- R_("matched_subsamples.csv")

tb <- function(nm) { d <- conf[conf$table == nm, ]; d[, colSums(!is.na(d)) > 0] }
cnt <- tb("scar_count_by_type")
kw  <- tb("scar_count_kruskal")
dn  <- tb("scar_count_dunn")
dp  <- tb("null_displacement_by_pair")
sdi <- tb("sdi_proxy_correlation")

g  <- function(d, col, key, val) d[[col]][d[[key]] == val][1]
up <- function(par, col) uni[[col]][uni$parameter == par][1]

pairs <- verd[!is.na(verd$p_raw), ]
n_rob <- sum(pairs$verdict == "robust")
n_att <- sum(pairs$verdict == "attenuated")
n_con <- sum(pairs$verdict == "confounded")
n_nr  <- sum(pairs$verdict == "not resolved raw")
att   <- pairs[pairs$verdict == "attenuated", ]
nores <- pairs[pairs$verdict == "not resolved raw", ]

lev_med <- g(cnt, "median_n", "core_type", "Levallois")
oth_rng <- range(cnt$median_n[!cnt$core_type %in%
                                c("Levallois", "SDG (no type label)")])
dn_worst <- dn[which.min(dn$p_holm), ]

# the single worst pair-parameter combination, and the spread over all of them
dp2 <- dp[is.finite(dp$share_of_observed), ]
w <- dp2[which.max(dp2$share_of_observed), ]

verd_rows <- vapply(seq_len(nrow(pairs)), function(i) sprintf(
  "| %s | %.3f | %.3f | %.3f | %g / %g | %s |",
  pairs$contrast[i], pairs$p_raw_holm[i], pairs$p_adj_holm[i],
  pairs$p_std_holm[i], pairs$median_n_A[i], pairs$median_n_B[i],
  pairs$verdict[i]), character(1))

txt <- c(
"# Is scar count confounded with core type?",
"",
sprintf("**Yes, in EXP, strongly.** Scar count differs by core type (Kruskal-Wallis H = %.1f, df = %d, p = %.1g, epsilon-squared = %.2f): Levallois cores carry a median of %g scars against %g-%g for every other type (%s separates at Dunn p = %.4f). **SDG cannot be checked** -- it carries no core-type label anywhere in this project, so the cited PERMANOVA (R2 = 0.168, p = 0.038) cannot be reproduced or re-tested.",
        kw$H[1], kw$df[1], kw$p[1], kw$epsilon2[1],
        lev_med, oth_rng[1], oth_rng[2], dn_worst$pair[1], dn_worst$p_holm[1]),
"",
sprintf("The scar-count gap alone displaces the null %s median by %.3f between %s -- %.1f times the observed gap of %.3f, and opposite in sign, so it masks the type difference. Over all %d pair-parameter combinations the median share is %.2f; %d exceed one half.",
        w$parameter[1], abs(w$null_displacement[1]), w$pair[1],
        w$share_of_observed[1], abs(w$observed_difference[1]), nrow(dp2),
        stats::median(dp2$share_of_observed),
        sum(dp2$share_of_observed > 0.5)),
"",
"## Verdicts",
"",
"| contrast | raw p (Holm) | n-adjusted p | null-standardised p | median n per group | verdict |",
"|---|---|---|---|---|---|",
verd_rows,
sprintf("| SDG core-type PERMANOVA | - | - | - | - | untestable: no core-type label exists |"),
"",
sprintf("%d of the ten are robust. **%s is attenuated**: it survives null-standardisation (p = %.4f) but not covariate adjustment (p = %.2f); the matched subsample (%d vs %d cores, n = %s) fails too (p = %.2f). No pair is untestable: every pair shares a scar-count window. The block-level type effect barely moves, R2 %.3f alone against %.3f with scar count entered first.",
        n_rob, att$contrast[1], att$p_std_holm[1], att$p_adj_holm[1],
        att$matched_kept_A[1], att$matched_kept_B[1],
        mat$window[mat$contrast == att$contrast[1]][1],
        mat$p_holm[mat$contrast == att$contrast[1]][1],
        glob$R2_type_raw[1], glob$R2_type_given_n[1]),
"",
sprintf("Per parameter the damage is confined: scar count explains %.3f of SPI, %.4f of Elong, %.2f of P_gird -- but %.2f of PRA, more than core type does (%.3f). PRA tracks scar count better than core type.",
        up("SPI", "R2_n_first"), up("Elong", "R2_n_first"),
        up("P_gird", "R2_n_first"), up("PRA", "R2_n_first"),
        up("PRA", "R2_type_alone")),
"",
"## Two corrections",
"",
sprintf("Scar count and reduction intensity are **not** the same confound: n correlates negatively with a scar-density proxy (EXP rho = %.2f, SDG rho = %.2f) and positively with flaking-surface area (%.2f, %.2f), which varies twice as much as n. Bigger cores carry more scars at lower density: a core-SIZE confound. The proxy is n / start-point hull area, so only the negative sign is trustworthy.",
        g(sdi, "rho_n_vs_SDIproxy", "assemblage", "EXP"),
        g(sdi, "rho_n_vs_SDIproxy", "assemblage", "SDG"),
        g(sdi, "rho_n_vs_hullarea", "assemblage", "EXP"),
        g(sdi, "rho_n_vs_hullarea", "assemblage", "SDG")),
"",
"The null-model run called the exact synthetic basis conservative. Wrong, and `null_common.R` is corrected: the isotropic null is rotation-invariant, so basis error changes it not at all -- that side is exact. The error sits only on the observed side, making band-edge calls unreliable in both directions. The exception is CPI: capped at 180 with observations at 150-180, a perturbed basis can only pull a specimen toward the null, so there alone it is conservative.")

writeLines(txt, NULL_DIR("SUMMARY_confound.md"))
nw <- sum(lengths(strsplit(txt[!grepl("^\\||^#|^$", txt)], "\\s+")))
cat(sprintf("  09: SUMMARY_confound.md, %d words of prose (limit 400)\n", nw))
if (nw > 400) warning("SUMMARY_confound.md exceeds the 400-word limit", call. = FALSE)
