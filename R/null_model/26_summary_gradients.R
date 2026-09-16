# R/null_model/26_summary_gradients.R
# -----------------------------------------------------------------------------
# SUMMARY_gradients.md, built from the gradient result tables so the prose and
# the numbers cannot drift apart. The 300-word limit counts everything,
# tables included (any token holding a letter or digit); the count is printed.
#
# Output: results/gradients/SUMMARY_gradients.md
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_plot_common.R"))

t0 <- proc.time()[["elapsed"]]
G <- function(f) readr::read_csv(GRAD_DIR(f), show_col_types = FALSE)
rm <- G("response_matrix.csv")
nd <- G("strip_nodes.csv")
DEG <- "°"
PM  <- "±"
r_of <- function(f, p) rm$R_star[rm$gradient == f & rm$parameter == p]

# ---- response matrix ------------------------------------------------------------------
cell <- function(f, p) {
  r <- rm[rm$gradient == f & rm$parameter == p, ]
  if (r$is_target) sprintf("**%.2f**", r$R_star) else sprintf("%.2f", r$R_star)
}
mat_rows <- vapply(PARAMS, function(p) sprintf("| %s | %s |", p,
  paste(vapply(FAMILY_ORDER, function(f) cell(f, p), character(1)), collapse = " | ")),
  character(1))
and_list <- function(x) if (length(x) < 2) x else
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
off <- rm[!rm$is_target & rm$R_star > 1, ]
off_by_fam <- vapply(unique(off$gradient), function(f)
  sprintf("%s on %s", tolower(GRADIENTS[[f]]$label),
          and_list(off$parameter[off$gradient == f])), character(1))
tgt_min <- rm[rm$is_target, ][which.min(rm$R_star[rm$is_target]), ]

# ---- non-monotone cells ------------------------------------------------------------------
c20 <- SIM$curves %>% filter(method == "subsample", n == N_MATRIX)
nm <- rm[rm$responds_but_unordered, ]
nm_text <- vapply(seq_len(nrow(nm)), function(i) {
  f <- nm$gradient[i]; p <- nm$parameter[i]
  d <- c20 %>% filter(family == f, parameter == p) %>% arrange(step)
  xd <- disp_x(f, d$x)
  pk <- which.max(d$median)
  if (pk > 1 && pk < nrow(d)) {
    sprintf("%s on %s (rho %.2f) peaks at %.2f near %g%s, then returns to %.2f.",
            p, tolower(GRADIENTS[[f]]$label), nm$rho_steps[i], d$median[pk], xd[pk],
            DEG, d$median[nrow(d)])
  } else {
    # a rising curve: the plateau ends at the last step still within 10% of the
    # range above its start (a dip inside the plateau does not end it)
    flat <- max(which(d$median <= d$median[1] + 0.1 * diff(range(d$median))))
    sprintf("%s on %s (rho %.2f) stays at %.2f-%.2f to %g%s, then climbs to %.2f.",
            p, tolower(GRADIENTS[[f]]$label), nm$rho_steps[i],
            min(d$median[seq_len(flat)]), max(d$median[seq_len(flat)]), xd[flat], DEG,
            d$median[nrow(d)])
  }
}, character(1))
min_rho_ok <- min(abs(rm$rho_steps[rm$usable & !rm$responds_but_unordered]))

# ---- subsampling vs fresh generation ----------------------------------------------------
b <- SIM$curves %>% select(family, step, x, n, method, parameter, median) %>%
  tidyr::pivot_wider(names_from = method, values_from = median) %>%
  mutate(width = mapply(function(p, k) band_at(p, k)$width, parameter, n),
         rel = abs(subsample - independent) / width,
         target = parameter == unlist(TARGET_OF)[family])
tgt_other <- max(b$rel[b$target & b$family != "polarity"])
pol <- b[b$family == "polarity" & b$parameter == "SPI", ]
off_max <- b[!b$target & b$family != "polarity", ] %>% arrange(desc(rel)) %>% slice(1)
off_n <- max(b$n[!b$target & b$family != "polarity" & b$rel > 0.25])

crossing <- function(m, xd) {
  s <- which(diff(sign(m)) != 0); if (!length(s)) return(NA_real_)
  i <- s[1]; xd[i] + (0 - m[i]) * (xd[i + 1] - xd[i]) / (m[i + 1] - m[i])
}
contour_shift <- function(f, p) {
  e <- b[b$family == f & b$parameter == p, ]
  s <- vapply(sort(unique(e$n)), function(k) {
    ek <- e[e$n == k, ]; ek <- ek[order(ek$step), ]; xd <- disp_x(f, ek$x)
    abs(crossing(margin_at(p, ek$subsample, k), xd) -
          crossing(margin_at(p, ek$independent, k), xd))
  }, numeric(1))
  stats::setNames(s, sort(unique(e$n)))
}
sh_pol <- contour_shift("polarity", "SPI")
sh_pg  <- contour_shift("start_org", "P_gird")
n_pg   <- as.integer(names(sh_pg)[which.max(sh_pg)])

# ---- clearing nodes ------------------------------------------------------------------------
node_val <- function(f, x) switch(f,
  polarity = sprintf("%g%% flipped", 100 * x), start_org = sprintf("arc %s%g%s", PM, x, DEG),
  radial = sprintf("%g%s", x, DEG), plunge = sprintf("%g%s", x, DEG),
  sprintf("%s%g%s", PM, x, DEG))
node_rows <- vapply(FAMILY_ORDER, function(f) {
  d <- nd[nd$gradient == f, ]; d <- d[order(d$step), ]
  m <- d[!is.na(d$mark), ]
  if (f == "plunge")
    return(sprintf("| %s | %s flat side; %s steep side | %s |", GRADIENTS[[f]]$label,
                   node_val(f, m$x[1]), node_val(f, m$x[2]),
                   node_val(f, d$x[d$letter == "C"])))
  i <- match(m$step[1], d$step)
  first <- grepl("^first", m$mark[1])
  nxt <- if (first) d[i - 1, ] else d[i + 1, ]
  sprintf("| %s | %s%s | %s |", GRADIENTS[[f]]$label, node_val(f, m$x[1]),
          if (first) " (first)" else "", node_val(f, nxt$x))
}, character(1))

# ---- the earlier PRA reading ------------------------------------------------------------------
obs <- readr::read_csv(here::here("results", "null_model", "observed_vs_null.csv"),
                       show_col_types = FALSE)
pra <- obs[obs$parameter == "PRA" & obs$block == "EXP", ]

txt <- c(
"# Synthetic gradients",
"",
sprintf("Six gradients, 40 scars on one synthetic core, %d realisations per step; scar count by random subsampling.", R_REAL),
"",
sprintf("## Response matrix (R*, n = %d; targets bold)", N_MATRIX),
"",
"| | polarity | dispersion | filling | start org | radial | plunge |",
"|---|---|---|---|---|---|---|",
mat_rows,
"",
sprintf("Every target exceeds 1; %s only just (%.2f). Off-target above 1: %s.",
        tgt_min$parameter, tgt_min$R_star, paste(off_by_fam, collapse = "; ")),
"",
"## Non-monotone",
"",
paste(c(nm_text, sprintf("Every other usable cell: |rho| >= %.2f.", min_rho_ok)), collapse = " "),
"",
"## Subsampling vs fresh generation",
"",
sprintf("Targets agree within %.2f null widths, except polarity: fresh generation flips exactly round(f × n) scars, subsampling draws the count, so SPI differs up to %.2f widths at n = 3 and %.2f at n >= 21; its contour moves <= %.1f points. P_gird's contour shifts %.0f%s at n = %d, where it first forms, <= %.0f%s elsewhere. Off-target, %s on %s differs up to %.2f at n <= %d, from SPI's discrete values.",
        tgt_other, max(pol$rel[pol$n == 3]), max(pol$rel[pol$n >= 21]), max(sh_pol, na.rm = TRUE),
        max(sh_pg, na.rm = TRUE), DEG, n_pg, max(sh_pg[names(sh_pg) != n_pg], na.rm = TRUE), DEG,
        off_max$parameter, off_max$family, off_max$rel, off_n),
"",
sprintf("## Clearing nodes, n = %d", N_MATRIX),
"",
"| gradient | last clearing | first not clearing |",
"|---|---|---|",
node_rows,
"",
"## Against earlier runs",
"",
sprintf("SUMMARY.md said PRA separates almost nothing (%d of %d EXP cores inside its band). Here it has the largest R* (%.1f); the cores (median %.0f%s) sit in its middle zone, near the steep edge. New: plunge alone drives SPI (%.1f), so SPI cannot separate unipolar from steep centripetal working.",
        sum(pra$inside_95), nrow(pra), r_of("plunge", "PRA"), stats::median(pra$value), DEG,
        r_of("plunge", "SPI")))

con <- file(GRAD_DIR("SUMMARY_gradients.md"), open = "w", encoding = "UTF-8")
writeLines(txt, con); close(con)
tok <- unlist(strsplit(txt, "\\s+"))
nw <- sum(grepl("[[:alnum:]]", tok))
cat(sprintf("  26: SUMMARY_gradients.md, %d words incl. tables (limit 300); runtime %.1f s\n",
            nw, proc.time()[["elapsed"]] - t0))
if (nw > 300) warning("SUMMARY_gradients.md exceeds the 300-word limit", call. = FALSE)
